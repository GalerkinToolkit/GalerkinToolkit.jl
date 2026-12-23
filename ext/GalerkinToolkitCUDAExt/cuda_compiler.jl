# Private, statically sized storage for each generated device invocation.
struct CUDAThreadLocalArray{T,N,S} <: DenseArray{T,N}
    ptr::Core.LLVMPtr{T,0}
end

Base.size(::CUDAThreadLocalArray{T,N,S}) where {T,N,S} = S
Base.IndexStyle(::Type{<:CUDAThreadLocalArray}) = IndexLinear()

@inline @generated function local_alignment(::Type{T}) where T
    :(Val{$(Base.datatype_alignment(T))}())
end

# The custom getindex and setindex! methods provide CUDA-compatible indexing for
# thread-local buffers. Plain MArray indexing can emit host pointer intrinsics.
@inline function Base.getindex(array::CUDAThreadLocalArray{T},index::Int) where T
    unsafe_load(array.ptr,index,local_alignment(T))
end

@inline function Base.setindex!(array::CUDAThreadLocalArray{T},value,index::Int) where T
    unsafe_store!(array.ptr,convert(T,value),index,local_alignment(T))
    array
end

cuda_scratch_shape(dims::Integer...) = Val(Tuple(Int.(dims)))

@inline @generated function local_scratch(::Type{T},::Val{S}) where {T,S}
    isbitstype(T) || return :(throw(ArgumentError("CUDA assembly scratch requires an isbits element type")))
    bytes = Base.aligned_sizeof(T)*prod(S)
    alignment = Base.datatype_alignment(T)
    # Align matrix bases for vectorized accesses to adjacent entries (also element matrices
    # with node and component dimensions, GT.field_dof_layouts).
    length(S) in (2,4) && (alignment = max(alignment,16))
    # Raw stack storage avoids the zeroing emitted for MArray allocations. The
    # lifetime starts here and lasts through the inlined caller's use of the buffer.
    pointer_type, lifetime_start = VERSION < v"1.11" ? ("i8*", "llvm.lifetime.start.p0i8") :
        ("ptr", "llvm.lifetime.start.p0")
    ir = """
    declare void @$lifetime_start(i64, $pointer_type)
    define $pointer_type @alloc_scratch() alwaysinline {
        %buffer = alloca i8, i64 $bytes, align $alignment
        call void @$lifetime_start(i64 $bytes, $pointer_type %buffer)
        ret $pointer_type %buffer
    }
    """
    quote
        ptr = Base.llvmcall(($ir,"alloc_scratch"),Core.LLVMPtr{$T,0},Tuple{})
        CUDAThreadLocalArray{$T,$(length(S)),$S}(ptr)
    end
end

# Element matrices with node and component dimensions (GT.field_dof_layouts) as DOF-indexed matrices: the
# same storage with a 2-D static shape (column-major, so the linear order is unchanged).
@inline GT.element_matrix(a::CUDAThreadLocalArray{T,4,S}) where {T,S} =
    CUDAThreadLocalArray{T,2,(S[1]*S[2],S[3]*S[4])}(a.ptr)

@inline function local_zeros(::Type{T},shape::Val) where T
    array = local_scratch(T,shape)
    fill!(array,zero(T))
end

@inline function Base.fill!(array::CUDAThreadLocalArray{T},value) where T
    n = cuda_index_type(length(array))(length(array))
    i = zero(n)
    while i < n
        i += one(i)
        @inbounds array[Int(i)] = value
    end
    array
end

# Internal result of compilation, rather than a user-supplied kernel contract.
# `refresh` is nothing, or a host function of the parameters that fills the
# parameter-dependent tables (host arrays) before each launch.
struct CUDAAssemblyProgram{K,D,R}
    kernel::K
    data::D
    refresh::R
end

CUDAAssemblyProgram(kernel,data) = CUDAAssemblyProgram(kernel,data,nothing)

# The refresh function and the host data it reads stay on the host.
Adapt.adapt_structure(to,program::CUDAAssemblyProgram) = CUDAAssemblyProgram(
    Adapt.adapt(to,program.kernel),Adapt.adapt(to,program.data),program.refresh)

struct CUDAType{T} end
cuda_capture(::Type{T}) where T = CUDAType{T}()
cuda_capture(value) = value
@inline cuda_input(::CUDAType{T}) where T = T
@inline cuda_input(value) = value

# Initialization placement has already identified invariant data, parameter
# refresh, and private buffers. Host initialization produces explicit numeric
# inputs; the generated device function owns all scratch and parameter refresh,
# except element-independent tables (loops of the initialization, see
# ast_initialization_code_motion): one copy in device memory for all threads,
# filled on the host once, or at every launch if it depends on the parameters.
function GT.ast_assembly_workspaces(::GT.CUDAExecution,captured,parameters,kernel,
        setup,refresh,execution,buffer_names,scopes,guard,guard_node,guard_scope)
    private_names = Set{Symbol}()
    shared_setup,private_setup = Any[],Any[]
    function uses_name(node,names)
        name = GT.ast_leaf_value(node)
        name isa Symbol && return name in names
        GT.ast_head(node) === :quote && return false
        any(child -> uses_name(child,names),GT.ast_children(node))
    end
    binding_of(statement) = GT.ast_is_definition(statement) ?
        GT.ast_leaf_value(GT.ast_lhs(statement)) : nothing
    value_of(statement) = GT.ast_is_definition(statement) ? GT.ast_rhs(statement) : statement
    for statement in setup
        binding = binding_of(statement)
        if binding in buffer_names || uses_name(value_of(statement),private_names)
            push!(private_setup,statement)
            binding isa Symbol && push!(private_names,binding)
        else
            push!(shared_setup,statement)
        end
    end
    # CPU initialization can hoist thousands of individual reference-table
    # entries. Keep their tables in device memory instead of expanding the
    # kernel argument into one scalar/static vector per tabulated entry.
    numeric_getters = (:face_nodes,:node_coordinates,:reference_gradients,
        :reference_tabulator,:domain_faces,:reference_weights,
        :face_side_cells,:face_side_lfaces,:face_side_traces,:reference_normals)
    function symbols!(names,node)
        name = GT.ast_leaf_value(node)
        if name isa Symbol
            push!(names,name)
        elseif GT.ast_head(node) !== :quote
            foreach(child -> symbols!(names,child),GT.ast_children(node))
        end
        names
    end
    function scratch_allocation(statement)
        children = GT.ast_children(GT.ast_rhs(statement))
        if GT.ast_leaf_value(first(children)) === :alloc_zeros
            # Element matrices are cleared per element and tabulated values are filled before use.
            return local_scratch, children[3], children[4:end]
        end
        local_zeros, children[2], children[3:end]
    end
    is_scratch(statement) = GT.ast_is_definition(statement) &&
        GT.ast_leaf_value(GT.ast_lhs(statement)) in buffer_names
    # Tables: arrays written by the fill loops of the initialization.
    function written!(names,node)
        if (GT.ast_is_definition(node) || GT.ast_is_incremental(node)) && GT.ast_is_index(GT.ast_lhs(node))
            push!(names,GT.ast_leaf_value(first(GT.ast_children(GT.ast_lhs(node)))))
        elseif GT.ast_is_loop(node)
            written!(names,GT.ast_loop_body(node))
        elseif GT.ast_is_block(node)
            foreach(child -> written!(names,child),GT.ast_children(node))
        end
        names
    end
    setup_tables,refresh_tables = Set{Symbol}(),Set{Symbol}()
    foreach(s -> GT.ast_is_loop(s) && written!(setup_tables,s),shared_setup)
    foreach(s -> GT.ast_is_loop(s) && written!(refresh_tables,s),refresh)
    # Parameter-dependent tables are filled on the host: the fill loops and the
    # refresh definitions they use (definitions may also stay on the device).
    host_refresh = Any[]
    refresh_required = Set{Symbol}()
    for statement in reverse(refresh)
        binding = binding_of(statement)
        if GT.ast_is_loop(statement) || binding in refresh_required
            pushfirst!(host_refresh,statement)
            symbols!(refresh_required,value_of(statement))
        end
    end
    device_refresh_statements = filter(refresh) do statement
        !GT.ast_is_loop(statement) && !(binding_of(statement) in refresh_tables)
    end
    # Prototype computations determine scratch element types on the CPU. Keep
    # their dependency chain there, even when it reads a reference-table entry.
    # Host fill loops read their inputs on the host as well.
    host_required = Set{Symbol}()
    foreach(s -> GT.ast_is_loop(s) && symbols!(host_required,s),shared_setup)
    foreach(s -> symbols!(host_required,value_of(s)),host_refresh)
    for statement in private_setup
        is_scratch(statement) && symbols!(host_required,GT.ast_rhs(statement))
    end
    for statement in refresh
        is_scratch(statement) || continue
        _,_,dims = scratch_allocation(statement)
        foreach(dim -> symbols!(host_required,dim),dims)
    end
    for statement in reverse(shared_setup)
        GT.ast_is_definition(statement) || continue
        binding = GT.ast_leaf_value(GT.ast_lhs(statement))
        binding in host_required && symbols!(host_required,GT.ast_rhs(statement))
    end
    numeric_arrays,device_names = copy(setup_tables),Set{Symbol}()
    host_setup,device_reads = Any[],Any[]
    for statement in shared_setup
        if !GT.ast_is_definition(statement)
            push!(host_setup,statement)
            continue
        end
        binding = GT.ast_leaf_value(GT.ast_lhs(statement))
        rhs = GT.ast_rhs(statement)
        if GT.ast_is_call(rhs) && GT.ast_leaf_value(first(GT.ast_children(rhs))) in numeric_getters
            push!(numeric_arrays,binding)
        end
        table_read = GT.ast_is_index(rhs) && GT.ast_leaf_value(first(GT.ast_children(rhs))) in numeric_arrays
        if !(binding in host_required) && (table_read || uses_name(rhs,device_names))
            push!(device_reads,statement)
            push!(device_names,binding)
        else
            push!(host_setup,statement)
        end
    end
    shared_setup = host_setup
    # Evaluate scratch dimensions on the host and encode them in the descriptor
    # type. The element type can depend on the types of the runtime parameters.
    host_descriptors = Any[]
    function lower_scratch(statement)
        is_scratch(statement) || return statement
        binding = GT.ast_lhs(statement)
        constructor,element_type,dims = scratch_allocation(statement)
        dim_names = Set{Symbol}()
        foreach(dim -> symbols!(dim_names,dim),dims)
        any(name -> get(scopes,name,0) != 0 || name in private_names,dim_names) &&
            throw(ArgumentError("CUDA assembly requires parameter-independent scratch dimensions"))
        shape = GT.ast_leaf(GT.codegen_name(:scratch_shape))
        descriptor = GT.ast_call(GT.ast_leaf(cuda_scratch_shape),dims...)
        push!(host_descriptors,GT.ast_definition(shape,descriptor))
        GT.ast_definition(binding,GT.ast_call(GT.ast_leaf(constructor),element_type,shape))
    end
    device_setup = map(lower_scratch,private_setup)
    device_refresh = map(lower_scratch,device_refresh_statements)

    argument_nodes(args) = GT.ast_leaf_value(args) isa Symbol ? (args,) : GT.ast_children(args)
    allocation,worker = GT.ast_children(first(GT.ast_children(kernel)))
    data,params = GT.ast_leaf(GT.codegen_name(:data)),GT.ast_leaf(GT.codegen_name(:parameters))
    parameter_args = first(GT.ast_children(parameters))
    parameter_nodes = argument_nodes(parameter_args)
    device_used = symbols!(Set{Symbol}(),GT.ast_block(Any[device_reads...,device_setup...,
        device_refresh...,execution...]))
    refresh_table_names = sort!(collect(intersect(refresh_tables,device_used)))
    # Parameter-dependent tables follow the parameters in the launch argument.
    parameter_bindings = [GT.ast_definition(node,GT.ast_index(params,GT.ast_leaf(i)))
        for (i,node) in enumerate((parameter_nodes...,map(GT.ast_leaf,refresh_table_names)...))]
    device_body = GT.ast_block(Any[parameter_bindings...,device_reads...,device_setup...,
        device_refresh...,execution...,GT.ast_leaf(nothing)])
    # Only values actually used by numeric code enter the device argument. Mesh,
    # space, quadrature and other host-only intermediates remain in preparation.
    captured_args = first(GT.ast_children(captured))
    candidates = Any[argument_nodes(captured_args)...]
    append!(candidates,[GT.ast_lhs(s) for s in vcat(shared_setup,host_descriptors) if
        GT.ast_is_definition(s) && !(GT.ast_leaf_value(GT.ast_lhs(s)) in refresh_tables)])
    used = symbols!(Set{Symbol}(),device_body)
    inputs = unique(GT.ast_leaf_value,filter(node -> GT.ast_leaf_value(node) in used,candidates))
    # Fresh local names are essential: assigning an outer preparation binding
    # inside a nested lambda would capture a Core.Box instead of a device value.
    locals = Dict(name => GT.ast_leaf(GT.codegen_name(name)) for name in map(GT.ast_leaf_value,inputs))
    function rename(node)
        name = GT.ast_leaf_value(node)
        name isa Symbol && return get(locals,name,node)
        GT.ast_head(node) === :quote && return node
        children = GT.ast_children(node)
        isempty(children) && return node
        GT.ast_replace_children(node,map(rename,children)...)
    end
    input_bindings = map(enumerate(inputs)) do (i,node)
        input = GT.ast_call(GT.ast_leaf(cuda_input),GT.ast_index(data,GT.ast_leaf(i)))
        GT.ast_definition(locals[GT.ast_leaf_value(node)],input)
    end
    device_args = GT.ast_expr(:tuple,allocation,data,worker,params)
    device_kernel = GT.ast_replace_children(kernel,device_args,
        GT.ast_block(Any[input_bindings...,rename(device_body)]))
    captured_inputs = map(node -> GT.ast_call(GT.ast_leaf(cuda_capture),node),inputs)
    captured_data = GT.ast_expr(:tuple,captured_inputs...)
    host_refresh_function = if isempty(refresh_table_names)
        GT.ast_leaf(nothing)
    else
        tables = GT.ast_expr(:tuple,map(GT.ast_leaf,refresh_table_names)...)
        GT.ast_replace_children(parameters,parameter_args,GT.ast_block(Any[host_refresh...,tables]))
    end
    prepared = GT.ast_expr(:tuple,device_kernel,captured_data,host_refresh_function)
    host_body = GT.ast_block(Any[shared_setup...,host_descriptors...,prepared])
    GT.ast_replace_children(captured,captured_args,host_body)
end

function GT.generate_assemble_matrix(execution::GT.CUDAExecution,contribution,trial_space,test_space,
        prototype;parameters,optimize_options)
    only(GT.generate_assemble_matrices(execution,(contribution,),trial_space,test_space,(prototype,);
        parameters,optimize_options))
end

# Adapt to CuArray, uploading each host array once: kernels of one form share
# their fused initialization, so shared integration arrays are identical objects.
struct SharedCuArrayAdaptor
    uploads::IdDict{Any,Any}
end

SharedCuArrayAdaptor() = SharedCuArrayAdaptor(IdDict{Any,Any}())

function Adapt.adapt_storage(adaptor::SharedCuArrayAdaptor,array::AbstractArray)
    get!(() -> Adapt.adapt_storage(CuArray,array),adaptor.uploads,array)
end

function GT.generate_assemble_matrices(execution::GT.CUDAExecution,contributions,trial_space,test_space,
        prototypes;parameters=(),optimize_options=nothing)
    upload_cuda_programs(GT.with_codegen_names() do
        generate_cuda_matrices(execution,contributions,trial_space,test_space,prototypes;
            parameters,optimize_options)
    end)
end

function GT.generate_assemble_vectors(execution::GT.CUDAExecution,contributions,space::GT.AbstractSpace,
        prototypes;parameters=(),optimize_options=nothing)
    upload_cuda_programs(GT.with_codegen_names() do
        generate_cuda_vectors(execution,contributions,space,prototypes;parameters,optimize_options)
    end)
end

function upload_cuda_programs(prepared)
    devices = Adapt.adapt(SharedCuArrayAdaptor(),prepared)
    for device in devices
        isbitstype(typeof(CUDA.cudaconvert((device.kernel,device.data)))) || throw(ArgumentError(
            "Generated CUDA kernel inputs must be device-compatible numeric data"))
    end
    devices
end

# Bake the prepared lookup width and packed dimensions into the device call.
function ast_cuda_contributions(node,index_type)
    GT.ast_is_leaf(node) && return node
    GT.ast_head(node) === :quote && return node
    children = GT.ast_children(node)
    if GT.ast_is_call(node) && length(children) == 7 &&
            GT.ast_leaf_value(first(children)) == :(GT.contribute_element_block_atomic!)
        _,alloc,values,face,base,rows,cols = children
        dims = (GT.ast_leaf_value(rows),GT.ast_leaf_value(cols))
        if all(d -> d isa Integer,dims)
            shape = Val(dims)
            return GT.ast_call(GT.ast_leaf(cuda_contribute_element_block_atomic!),alloc,values,face,base,
                GT.ast_leaf(shape),GT.ast_leaf(index_type))
        end
    end
    # Component block of a tensor-valued field: strided packed entries.
    if GT.ast_is_call(node) && length(children) == 9 &&
            GT.ast_leaf_value(first(children)) == :(GT.contribute_element_block_atomic!)
        _,alloc,values,face,base,rows,cols,row_stride,col_stride = children
        dims = (GT.ast_leaf_value(rows),GT.ast_leaf_value(cols))
        strides = (GT.ast_leaf_value(row_stride),GT.ast_leaf_value(col_stride))
        if all(d -> d isa Integer,(dims...,strides...))
            return GT.ast_call(GT.ast_leaf(cuda_contribute_element_block_atomic!),alloc,values,face,base,
                GT.ast_leaf(Val(dims)),GT.ast_leaf(Val(strides)),GT.ast_leaf(index_type))
        end
    end
    GT.ast_replace_children(node,map(child->ast_cuda_contributions(child,index_type),children)...)
end

# Host-side programs (kernel and host data) of all contributions of a form, with
# one fused initialization. Device upload happens in upload_cuda_programs.
function generate_cuda_matrices(execution,contributions,trial_space,test_space,prototypes;
        parameters,optimize_options)
    check_cuda_domains(contributions,(GT.fields(trial_space)...,GT.fields(test_space)...))
    terms = map(contributions,prototypes) do contribution,prototype
        GT.optimize(GT.write_assemble_matrix(contribution,trial_space,test_space;
            optimize_options,allocation=prototype,workspace_backend=execution))
    end
    generate_cuda_programs(execution,contributions,terms,prototypes,parameters)
end

function generate_cuda_vectors(execution,contributions,space,prototypes;parameters,optimize_options)
    check_cuda_domains(contributions,GT.fields(space))
    terms = map(contributions,prototypes) do contribution,prototype
        GT.optimize(GT.write_assemble_vector(contribution,space;
            optimize_options,allocation=prototype,workspace_backend=execution))
    end
    generate_cuda_programs(execution,contributions,terms,prototypes,parameters)
end

# Single- and multi-field spaces: the kernel loops over fields (pairs) like the CPU one.
# Volume integrals, and boundary/skeleton integrals of traces on (D-1)-faces. Checked
# per field, since fields may live on different domains: a field on lower-dimensional
# faces than the integration faces (e.g. a boundary multiplier) is inactive there.
function check_cuda_domains(contributions,fields)
    field_dims = map(space->GT.num_dims(GT.domain(space)),fields)
    for contribution in contributions
        d = GT.num_dims(GT.domain(contribution))
        all(D -> D < d || d == D || d+1 == D,field_dims) ||
            throw(ArgumentError("CUDA assembly supports volume, boundary and skeleton integrals"))
    end
end

function generate_cuda_programs(execution,contributions,terms,prototypes,parameters)
    # Bake each kernel's lookup index width before fusing the initialization.
    function lower_piece(i,lowered)
        storage = GT.element_csc_matrix_storage(prototypes[i].allocation)
        positions = GT.element_csc_single_domain_cache(storage).positions
        ast_cuda_contributions(lowered,cuda_index_type(length(positions)))
    end
    fused,values,active = GT.fused_assembly_expression(terms,map(GT.domain,contributions),parameters;
        workspaces=true,lowering_backend=execution,lower_piece)
    programs = Any[CUDAAssemblyProgram(empty_cuda_assembly!,()) for _ in contributions]
    isempty(active) && return Tuple(programs)
    for (i,(kernel,data,refresh)) in zip(active,GT.evaluate(fused,values,execution))
        programs[i] = CUDAAssemblyProgram(kernel,data,refresh)
    end
    Tuple(programs)
end

@inline empty_cuda_assembly!(allocation,data,worker,parameters) = nothing
