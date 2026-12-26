
# Measure

function measure(domain::AbstractDomain,degree)
    measure(quadrature,domain,degree)
end

function measure(f,domain::AbstractFaceDomain,degree)
    f(domain,degree)
end

function measure(f,domain::AbstractMeshDomain,degree)
    mesh = GT.mesh(domain)
    d = GT.num_dims(domain)
    dface_to_drefid = GT.face_reference_id(mesh,d)
    drefid_refdface = GT.reference_spaces(mesh,Val(d))
    refid_to_quad = map(drefid_refdface) do refdface
        geo = GT.domain(refdface)
        f(geo,degree)
    end
    mesh_quadrature(;
        domain,
        face_reference_id=dface_to_drefid,
        reference_quadratures=refid_to_quad)
end

# Integrals

function integrate(f,quadrature::AbstractQuadrature)
    coefficient = nothing # no factor (a number could be equal to a parameter of the form)
    contribution = DomainContribution(f,quadrature,coefficient)
    integral(contribution)
end
const ∫ = integrate

struct DomainContribution{A,B,C}
    integrand::A
    quadrature::B
    coefficient::C
end

domain(a::DomainContribution) = domain(a.quadrature)
quadrature(a::DomainContribution) = a.quadrature
coefficient(a::DomainContribution) = a.coefficient

function prototype(a::DomainContribution)
    term = optimize(GT.term(a,index(Val(0))))
    prototype(term)
end

function replace_coefficient(a::DomainContribution,coefficient)
    DomainContribution(a.integrand,a.quadrature,coefficient)
end

function quantity(contribution::DomainContribution)
    (;integrand,quadrature) = contribution
    domain = GT.domain(contribution)
    x = coordinate_quantity(quadrature)
    dV = weight_quantity(quadrature)
    coefficient = GT.coefficient(contribution)
    coefficient === nothing && return integrand(x)*dV
    alpha = uniform_quantity(coefficient)
    alpha*integrand(x)*dV
end

function term(contribution::DomainContribution,index)
    domain = GT.domain(contribution)
    opts = QuantityOptions(domain,index)
    qty = quantity(contribution)
    term(qty,opts)
end

function integral(contributions...)
    Integral(contributions)
end

struct Integral{A} <: AbstractType
    contributions::A
end

contributions(i::Integral) = i.contributions

function contributions(i::Number)
    @assert i == 0
    ()
end

function contribution(i::Integral,domain::AbstractDomain)
    for contribution in contributions(i)
        if domain == GT.domain(contribution)
            return contribution
        end
    end
    error("domain is not found")
end

function Base.:+(int1::Integral,int2::Integral)
    contribs = (GT.contributions(int1)...,GT.contributions(int2)...)
    Integral(merge_contributions(contribs))
end

# Integrals over the same quadrature (measure) share one contribution, so they
# are assembled by one kernel in one pass over the domain. Contributions on the
# same domain with different quadratures remain separate.
function merge_contributions(contribs::Tuple)
    merged = ()
    for contribution in contribs
        i = findfirst(other -> GT.quadrature(other) === GT.quadrature(contribution),merged)
        merged = if i === nothing
            (merged...,contribution)
        else
            Base.setindex(merged,merge_contribution(merged[i],contribution),i)
        end
    end
    merged
end

function merge_contribution(a::DomainContribution,b::DomainContribution)
    scaled(coefficient,f,x) = as_quantity(coefficient === nothing ? f(x) : coefficient*f(x))
    fa,ca = a.integrand,a.coefficient
    fb,cb = b.integrand,b.coefficient
    integrand = x -> scaled(ca,fa,x) + scaled(cb,fb,x)
    DomainContribution(integrand,a.quadrature,nothing)
end

as_quantity(v::AbstractQuantity) = v
as_quantity(v) = uniform_quantity(v)

function Base.:*(v::Number,int::Integral)
    contribs = map(GT.contributions(int)) do contribution
        coefficient = GT.coefficient(contribution)
        replace_coefficient(contribution,coefficient === nothing ? v : v*coefficient)
    end
    Integral(contribs)
end

function Base.:-(int1::Integral,int2::Integral)
    int1 + (-1)*int2
end

function Base.:-(int1::Real,int2::Integral)
    @assert int1 == 0
    (-1)*int2
end

function Base.:*(int::Integral,v::Number)
    v*int
end

function Base.:/(int::Integral,v::Number)
    (1/v)*int
end

"""
    AbstractAssemblyExecution

Execution policy for assembly, independent of the storage method. The built-in
policies enable `fastmath` by default.
"""
abstract type AbstractAssemblyExecution <: AbstractType end

"""
    SerialExecution(; fastmath=true)

Sequential assembly using the selected storage method. This is the default.
"""
struct SerialExecution <: AbstractAssemblyExecution
    fastmath::Bool
end

SerialExecution(;fastmath::Bool=true) = SerialExecution(fastmath)


# TODO: Support other assembly methods for multithreading.
# Matrix storage currently needs `element_csc_assembly()` and vector storage needs
# `direct_vector_assembly()`; both are the defaults.
"""
    CPUThreadedExecution(; workers=Threads.nthreads(), distribution=:contiguous, fastmath=true)

CPU assembly with one reusable workspace per logical worker and atomic global
updates. `workers` is the number of tasks, capped at the number of elements;
it does not change Julia's thread pool. `distribution` is `:contiguous` or
`:cyclic`, specialized through the policy type.

Hardware properties and GPU launch settings belong to their own backend's
policy/descriptor when needed, rather than fields shared by every backend.
"""
struct CPUThreadedExecution{Distribution} <: AbstractAssemblyExecution
    workers::Int
    fastmath::Bool
    function CPUThreadedExecution{D}(workers::Integer,fastmath::Bool=true) where D
        workers > 0 || throw(ArgumentError("workers must be positive"))
        D in (:contiguous,:cyclic) || throw(ArgumentError("distribution must be :contiguous or :cyclic"))
        new{D}(Int(workers),fastmath)
    end
end

CPUThreadedExecution(;workers=Threads.nthreads(),distribution=:contiguous,fastmath::Bool=true) =
    CPUThreadedExecution{distribution}(workers,fastmath)

assembly_uses_workers(::SerialExecution) = false
assembly_uses_workers(::CPUThreadedExecution) = true

"""
    CUDAExecution(; threads=128, opt_level=3, fastmath=true)

Single-GPU matrix and vector assembly. Load CUDA; the storage methods must be
`element_csc_assembly()` and `direct_vector_assembly()` (the defaults). Prepared numeric
inputs and matrix/vector storage persist in the assembly cache. Each GPU thread constructs
its own scratch space.

The variational form is compiled automatically for the GPU. Geometry and reference
tabulations are prepared on the host and uploaded once during assembly setup.
`opt_level` selects the GPUCompiler optimization level (0-3) before PTX generation.
CUDA assembly requires a CUDA.jl toolchain whose GPUCompiler supports this option.
`fastmath=true` compiles the kernels with CUDA.jl fast math, except that the square
roots of face measures and unit normals stay correctly rounded.
"""
struct CUDAExecution <: AbstractAssemblyExecution
    threads::Int
    opt_level::Int
    fastmath::Bool
    function CUDAExecution(;threads::Integer=128,opt_level::Integer=3,fastmath::Bool=true)
        threads > 0 || throw(ArgumentError("threads must be positive"))
        0 <= opt_level <= 3 || throw(ArgumentError("opt_level must be between 0 and 3"))
        new(Int(threads),Int(opt_level),fastmath)
    end
end

assembly_uses_workers(::CUDAExecution) = false

assembly_fastmath(::AbstractAssemblyExecution) = true
assembly_fastmath(execution::Union{SerialExecution,CPUThreadedExecution,CUDAExecution}) = execution.fastmath

# Hooks of an execution backend, for matrices and vectors.
function validate_assembly(execution::AbstractAssemblyExecution)
    throw(ArgumentError("No assembly backend for $(typeof(execution)); load its extension"))
end

validate_assembly(::Union{SerialExecution,CPUThreadedExecution}) = nothing

prepare_matrix_allocation(::Union{SerialExecution,CPUThreadedExecution},allocation) = allocation
prepare_vector_allocation(::Union{SerialExecution,CPUThreadedExecution},allocation) = allocation

# A host vector as an array that the matrices of the backend can be multiplied with.
backend_vector(::AbstractAssemblyExecution,x) = x

finish_assembly!(::AbstractAssemblyExecution) = nothing
validate_parameters(::AbstractAssemblyExecution,parameters) = check_parameter_values(parameters)

# Parameters are recognized in a form by their value. A quantity built by uniform_quantity
# or an operation is not a value of the form, so updates would silently ignore it.
function check_parameter_values(parameters)
    parameters isa Tuple && any(p -> p isa Quantity,parameters) && throw(ArgumentError(
        "a quantity cannot be an assembly parameter: pass the value used in the form, " *
        "e.g. parameters=(c,) for c or uniform_quantity(c), or GT.parameter(c)"))
    nothing
end
function validate_update(execution,parameters,cache)
    validate_parameters(execution,parameters)
    check_field_spaces(cache.parameter_spaces,parameters)
end

# The values that replace the given parameters in the terms of a form. A form uses the
# fields of a multi-field function (u,p = x), not the function itself.
assembly_parameters(parameters) = parameters
assembly_parameters(::Tuple{}) = ()
assembly_parameters(parameters::Tuple) =
    (parameter_values(first(parameters))...,assembly_parameters(Base.tail(parameters))...)
parameter_values(p) = (p,)
parameter_values(p::DiscreteField{A,<:CartesianProductSpace} where A) = fields(p)

# Generated code captures the space of a field and reads only its values from the parameters.
parameter_spaces(parameters) = ()
parameter_spaces(parameters::Tuple) = map(p -> p isa DiscreteField ? GT.space(p) : nothing,parameters)

function check_field_spaces(spaces,parameters)
    parameters isa Tuple || return nothing
    foreach(spaces,parameters) do space,p
        space === nothing || (p isa DiscreteField && GT.space(p) === space) || throw(ArgumentError(
            "a field given as a parameter must be defined on the same space object in every update"))
    end
end

# A generated prepare function that checks the spaces of its field parameters, for the
# assembly functions without an update cache.
struct FieldSpacesCheck{F,S}
    prepare::F
    spaces::S
end

function (check::FieldSpacesCheck)(parameters...)
    check_field_spaces(check.spaces,parameters)
    check.prepare(parameters...)
end

check_field_spaces_at_update(prepare,parameters) = any(p -> p isa DiscreteField,parameters) ?
    FieldSpacesCheck(prepare,parameter_spaces(parameters)) : prepare

# Device storage for the values of host fields given as parameters, reused by the updates,
# and the parameters of a kernel launch.
parameter_buffers(::AbstractAssemblyExecution,parameters) = nothing
launch_parameters(::AbstractAssemblyExecution,buffers,parameters) = parameters

# The field `uh`, given as the only parameter when `buffers` were allocated, with its free
# values stored where the kernels read them.
backend_field(::AbstractAssemblyExecution,uh,buffers) = uh

"""
    AssemblyWorker(id, count, nelements, Val(distribution))

Compact logical worker coordinates passed to a generated assembly kernel.
`id` is one-based and independent of the CPU thread that runs the task. The
caller supplies valid coordinates. All fields are integers; a device launcher
can use Int32 coordinates and its global work-item ID without CPU APIs.
"""
struct AssemblyWorker{Distribution,I<:Integer}
    id::I
    count::I
    nelements::I
end

AssemblyWorker(id::I,count::I,nelements::I,::Val{D}) where {D,I<:Integer} =
    AssemblyWorker{D,I}(id,count,nelements)

@inline function assembly_element_range(worker::AssemblyWorker{:contiguous,I}) where I
    # Give the first remainder workers one extra element. Products stay within
    # nelements, including when a device uses Int32 coordinates.
    width,remainder = divrem(worker.nelements,worker.count)
    before = worker.id-one(I)
    lo = before*width+min(before,remainder)+one(I)
    hi = worker.id*width+min(worker.id,remainder)
    lo:hi
end

@inline assembly_element_range(worker::AssemblyWorker{:cyclic}) =
    worker.id:worker.count:worker.nelements

# Keep generated closures and immutable allocation arguments inside a mutable
# runner, so only its reference crosses the latest-world boundary.
mutable struct AssemblyRunner{F,A}
    prepare::F
    argument::A
end

function (runner::AssemblyRunner)(parameters::P) where P
    kernel = runner.prepare(parameters...)
    kernel(runner.argument)
    nothing
end

# The generated kernel closes over shared inputs. The buffers of the marked
# allocation sites are private to a worker: `workspace_factory()` allocates them.
struct PreparedElementAssembly{K,F}
    kernel::K
    workspace_factory::F
end

mutable struct ThreadedAssemblyRunner{F,A,E}
    prepare::F
    argument::A
    execution::E
    nelements::Int
    nworkers::Int
    # One workspace per worker, allocated at the first run and kept for all updates:
    # nothing, or a Vector with the concrete workspace type.
    workspaces::Any
    tasks::Vector{Task}
end

function ThreadedAssemblyRunner(prepare,argument,nelements,execution::CPUThreadedExecution)
    nworkers = min(nelements,execution.workers)
    ThreadedAssemblyRunner(prepare,argument,execution,Int(nelements),nworkers,
        nothing,Vector{Task}(undef,nworkers))
end

assembly_runner(::SerialExecution,prepare,argument,nelements) = AssemblyRunner(prepare,argument)
assembly_runner(execution::CPUThreadedExecution,prepare,argument,nelements) =
    ThreadedAssemblyRunner(prepare,argument,nelements,execution)

function (runner::ThreadedAssemblyRunner)(parameters::P) where P
    runner.nworkers == 0 && return nothing
    if runner.workspaces === nothing
        workspaces = Vector{Any}(undef,runner.nworkers)
        run_element_workers!(runner,parameters,workspaces)
        runner.workspaces = map(identity,workspaces) # concrete element type
    else
        run_element_workers!(runner,parameters,runner.workspaces)
    end
    nothing
end

# Function barrier: specialized on the workspace type.
function run_element_workers!(runner::ThreadedAssemblyRunner{F,A,CPUThreadedExecution{D}},
        parameters::P,workspaces) where {F,A,D,P}
    (;argument,nelements,nworkers,tasks) = runner
    prepared = runner.prepare(parameters...)
    if nworkers == 1
        run_element_worker!(prepared,argument,workspaces,AssemblyWorker(1,1,nelements,Val(D)))
        return nothing
    end
    @sync for id in 1:nworkers
        worker = AssemblyWorker(id,nworkers,nelements,Val(D))
        tasks[id] = Threads.@spawn run_element_worker!(prepared,argument,workspaces,worker)
    end
    nothing
end

# First run: each worker allocates its workspace in its own task.
function run_element_worker!(prepared,argument,workspaces::Vector{Any},worker)
    workspace = prepared.workspace_factory()
    workspaces[worker.id] = workspace
    prepared.kernel(argument,workspace,worker)
    nothing
end

function run_element_worker!(prepared,argument,workspaces,worker)
    prepared.kernel(argument,workspaces[worker.id],worker)
    nothing
end

# Store scalar results instead of boxing them on return from invokelatest.
mutable struct ScalarAssemblyRunner{F,T}
    prepare::F
    init::T
    result::T
end

ScalarAssemblyRunner(prepare,init) = ScalarAssemblyRunner(prepare,init,init)

function (runner::ScalarAssemblyRunner)(parameters::P) where P
    kernel = runner.prepare(parameters...)
    runner.result = kernel(runner.init)
    nothing
end

function run_assembly!(runner,parameters)
    Base.invokelatest(runner,parameters)
    nothing
end

function run_assembly!(runner::AssemblyRunner{F,A},argument::A,parameters) where {F,A}
    runner.argument = argument
    run_assembly!(runner,parameters)
end

# Reusing a cache with a different output type needs a matching specialization.
function run_assembly!(runner::AssemblyRunner,argument,parameters)
    run_assembly!(AssemblyRunner(runner.prepare,argument),parameters)
end

# Sample on the quadrature points. This is needed to visualize fields

function sample(f,quadrature::AbstractQuadrature;kwargs...)
    x = coordinate_quantity(quadrature)
    fx = f(x)
    index = GT.index(Val(0))
    domain = GT.domain(quadrature)
    opts = QuantityOptions(domain,index)
    term = GT.optimize(GT.term(fx,opts))
    T = typeof(GT.prototype(term))
    nfaces = num_faces(domain)
    face_npoints = num_points_accessor(quadrature)
    ptrs = zeros(Int32,nfaces+1)
    for face in 1:nfaces
        ptrs[face+1] = face_npoints(face)
    end
    length_to_ptrs!(ptrs)
    ndata = ptrs[end]-1
    data = zeros(T,ndata)
    vals = JaggedArray(data,ptrs)
    sample!(f,vals,quadrature;kwargs...)
end

function sample!(f,vals,quadrature::AbstractQuadrature;
        parameters = (),
        reuse = isempty(parameters) ? Val(false) : Val(true),
    )
    parameters = assembly_parameters(parameters)
    params_loop = generate_sample(f,quadrature;parameters)
    runner = AssemblyRunner(check_field_spaces_at_update(params_loop,parameters),vals)
    run_assembly!(runner,parameters)
    if val_parameter(reuse)
        vals, runner
    else
        vals
    end
end

function update_sample!(vals,runner;parameters=())
    run_assembly!(runner,vals,assembly_parameters(parameters))
    vals
end

# 0-forms
function assemble_scalar(integral::Integral;
        parameters = (),
        reuse = isempty(parameters) ? Val(false) : Val(true),
        execution::SerialExecution = SerialExecution(),
    )
    parameters = assembly_parameters(parameters)
    contributions = GT.contributions(integral)
    loops = map(contributions) do contribution
        init = zero(prototype(contribution))
        params_loop = generate_assemble_scalar(execution,contribution;parameters)
        runner = ScalarAssemblyRunner(check_field_spaces_at_update(params_loop,parameters),init)
        run_assembly!(runner,parameters)
        runner
    end
    b = sum(runner -> runner.result,loops)
    if val_parameter(reuse)
        b, loops
    else
        b
    end
end

function update_scalar(loops; parameters=())
    parameters = assembly_parameters(parameters)
    sum(loops) do runner
        run_assembly!(runner,parameters)
        runner.result
    end
end

function Base.sum(int::Integral)
    assemble_scalar(int)
end

function assemble_face_contribution!(face_to_val,contribution::DomainContribution;
        parameters = (),
        reuse = isempty(parameters) ? Val(false) : Val(true),
        execution::SerialExecution = SerialExecution(),
    )
    parameters = assembly_parameters(parameters)
    params_loop = generate_assemble_face_contribution(execution,contribution;parameters)
    runner = AssemblyRunner(check_field_spaces_at_update(params_loop,parameters),face_to_val)
    run_assembly!(runner,parameters)
    if val_parameter(reuse)
        face_to_val, runner
    else
        face_to_val
    end
end

function update_face_contribution!(face_to_val,runner;parameters=())
    run_assembly!(runner,face_to_val,assembly_parameters(parameters))
    face_to_val
end

function face_contribution(int::Integral,domain::AbstractDomain;execution::SerialExecution=SerialExecution())
    contribution = GT.contribution(int,domain)
    nfaces = num_faces(GT.domain(contribution))
    T = typeof(prototype(contribution))
    face_to_val = zeros(T,nfaces)
    assemble_face_contribution!(face_to_val,contribution;execution)
end

function face_contribution!(a,int::Integral,domain::AbstractDomain;execution::SerialExecution=SerialExecution())
    contribution = GT.contribution(int,domain)
    assemble_face_contribution!(a,contribution;execution)
end

# 1-forms

"""
    assemble_vector(f, T, space; execution=SerialExecution(), kwargs...)

Assemble a linear form. `execution` selects hardware execution and scheduling;
`assembly_method.vector` independently selects the output storage/update method.
Use `CPUThreadedExecution(workers=n, distribution=:contiguous)` for threaded
direct-vector assembly and `CUDAExecution()` for assembly into a `CuVector`.
`reuse=Val(true)` returns an update cache.
Set `fastmath=false` on the execution policy to disable Julia's `@fastmath`
annotation on the generated assembly code.
"""
function assemble_vector(f,::Type{T},space;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    execution::AbstractAssemblyExecution = SerialExecution(),
    kwargs...
    ) where T
    ((b,cache),) = assemble_forms(execution,parameters) do
        (vector_form(f,T,space;execution,kwargs...),)
    end
    if val_parameter(reuse)
        b, cache
    else
        b
    end
end

function update_vector!(b,cache;parameters=())
    update_forms!((b,),(cache,),parameters)
    b
end

# A linear or bilinear form, as assemble_forms needs it. For each contribution, `arguments`
# holds the allocation that its kernel fills, `prototypes` the host allocation that the code
# generation inspects, and `write(contribution,prototype)` returns its assembly term.
# The fields are not concretely typed on purpose: only the setup reads them, and compiling it
# for the types of the forms and spaces doubled the setup time of the Stokes equations.
struct AssemblyForm
    contributions::Tuple
    fields::Tuple # of the test and trial spaces
    alloc::Any
    arguments::Tuple
    prototypes::Tuple
    write::Any
end

function vector_form(f,::Type{T},space;execution,optimize_options=nothing,kwargs...) where T
    haskey(kwargs,:fastmath) && throw(ArgumentError("set fastmath on the execution policy"))
    dv = form_argument_quantity(space,1)
    contributions = GT.contributions(f(dv))
    host_alloc = allocate_vector(T,space,map(GT.domain,contributions)...;kwargs...)
    alloc = prepare_vector_allocation(execution,host_alloc)
    if assembly_uses_workers(execution) && !is_direct_vector_allocation(alloc.allocation)
        throw(ArgumentError("threaded vector assembly requires direct_vector_assembly()"))
    end
    # Each kernel scatters with the prepared positions of its domain.
    domain_ids = ntuple(identity,length(contributions))
    arguments = map(i -> vector_assembly_contribution_allocation(alloc,i),domain_ids)
    prototypes = map(i -> vector_assembly_contribution_allocation(host_alloc,i),domain_ids)
    AssemblyForm(contributions,fields(space),alloc,arguments,prototypes,
        (contribution,allocation) -> write_assemble_vector(contribution,space;
            optimize_options,allocation,workspace_backend=execution))
end

# Assemble the forms returned by `build_forms()` with kernels that share a single fused
# initialization (see generate_assembly). Returns a tuple with the output and the update
# cache of each form. The caches share the device storage of the parameters, and each of
# them can be updated alone.
function assemble_forms(build_forms,execution,parameters)
    validate_assembly(execution)
    parameters = assembly_parameters(parameters)
    validate_parameters(execution,parameters)
    forms = build_forms()
    prepares = generate_assembly(execution,forms;parameters)
    buffers = parameter_buffers(execution,parameters)
    arguments = launch_parameters(execution,buffers,parameters)
    results = map(forms,prepares) do form,form_prepares
        loops = map(form_prepares,form.arguments,form.contributions) do prepare,argument,contribution
            runner = assembly_runner(execution,prepare,argument,num_faces(GT.domain(contribution)))
            run_assembly!(runner,arguments)
            runner
        end
        output,output_cache = compress(form.alloc;reuse=Val(true))
        output,(;loops,alloc=form.alloc,output_cache,execution,
            parameter_count=parameters isa Tuple ? length(parameters) : nothing,
            parameter_spaces=parameter_spaces(parameters),parameter_buffers=buffers)
    end
    finish_assembly!(execution)
    results
end

# Update outputs assembled with the same parameters, given with their caches.
function update_forms!(outputs::Tuple,caches::Tuple,parameters)
    cache = first(caches)
    (;execution,parameter_buffers) = cache
    parameters = assembly_parameters(parameters)
    validate_update(execution,parameters,cache)
    arguments = launch_parameters(execution,parameter_buffers,parameters)
    map((output,cache) -> update_form!(output,cache,arguments),outputs,caches)
    finish_assembly!(execution)
    nothing
end

function update_form!(output,cache,arguments)
    (;loops,alloc,output_cache) = cache
    reset!(alloc)
    run_assembly_loops!(loops,arguments)
    compress!(alloc,output,output_cache)
    nothing
end

# Runners of different kernels have different types: recurse over the tuple so
# each call is statically dispatched (a `for` loop over it boxes the runner).
run_assembly_loops!(::Tuple{},parameters) = nothing
function run_assembly_loops!(loops::Tuple,parameters)
    run_assembly!(first(loops),parameters)
    run_assembly_loops!(Base.tail(loops),parameters)
end
function run_assembly_loops!(loops,parameters)
    for runner in loops
        run_assembly!(runner,parameters)
    end
end

# 1-forms (dual)

function assemble_values!(f,uh::DiscreteField,space::AbstractSpace;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    free_or_dirichlet = FREE_AND_DIRICHLET, 
    location=1,
    )

    ds = dual_operator_quantity(space)
    qty = ds(f)
    params_loop = generate_assemble_values(space;parameters,free_or_dirichlet,location) do index
        opts = QuantityOptions(domain,index)
        term(qty,opts)
    end
    loop! = params_loop(parameters...)
    loop!(uh)
    if val_parameter(reuse)
        uh, params_loop
    else
        uh
    end
end

function update_values!(uh,params_loop;parameters=())
    loop! = params_loop(parameters...)
    loop!(uh)
    uh
end

# 2-forms

"""
    assemble_matrix(f, T, trial_space, test_space; execution=SerialExecution(), kwargs...)

Assemble a bilinear form. `execution` selects hardware execution and scheduling;
`assembly_method.matrix` independently selects the output storage/update method.
The default is `monolithic_assembly(element_csc_assembly())`, which is also
the method required by `CPUThreadedExecution(workers=n)` and `CUDAExecution()`.
Sequential execution remains the default. `reuse=Val(true)` returns a cache for
`update_matrix!`.

For `CUDAExecution()`, the form is compiled for CUDA automatically. Subsequent updates reuse the
prepared numeric inputs and device matrix storage.

Set `fastmath=false` on the execution policy to disable Julia's `@fastmath`
annotation on the generated assembly code. CUDA also applies the setting to device compilation,
including user functions called by the kernel. An update cache reuses the mode
selected at assembly time.
"""
function assemble_matrix(f,::Type{T},trial_space,test_space;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    execution::AbstractAssemblyExecution = SerialExecution(),
    kwargs...
    ) where T
    ((A,cache),) = assemble_forms(execution,parameters) do
        (matrix_form(allocate_matrix,f,T,trial_space,test_space;execution,kwargs...),)
    end
    if val_parameter(reuse)
        A, cache
    else
        A
    end
end

function update_matrix!(A,cache;parameters=())
    update_forms!((A,),(cache,),parameters)
    A
end

# `allocate` is allocate_matrix, or allocate_matrix_with_free_and_dirichlet_columns to fill
# the pair (A,Ad) with the same kernels.
function matrix_form(allocate,f,::Type{T},trial_space,test_space;
        execution,optimize_options=nothing,kwargs...) where T
    haskey(kwargs,:fastmath) && throw(ArgumentError("set fastmath on the execution policy"))
    dv = form_argument_quantity(test_space,1)
    du = form_argument_quantity(trial_space,2)
    contributions = GT.contributions(f(du,dv))
    host_alloc = allocate(T,test_space,trial_space,map(GT.domain,contributions)...;kwargs...)
    alloc = prepare_matrix_allocation(execution,host_alloc)
    if assembly_uses_workers(execution) && !is_element_csc_allocation(alloc)
        throw(ArgumentError("threaded matrix assembly requires element_csc_assembly()"))
    end
    domain_ids = ntuple(identity,length(contributions))
    arguments = map(i -> matrix_assembly_contribution_allocation(alloc,i),domain_ids)
    prototypes = map(i -> matrix_assembly_contribution_allocation(host_alloc,i),domain_ids)
    AssemblyForm(contributions,(fields(trial_space)...,fields(test_space)...),alloc,arguments,prototypes,
        (contribution,allocation) -> write_assemble_matrix(contribution,trial_space,test_space;
            optimize_options,allocation,workspace_backend=execution))
end

"""
    assemble_matrix_with_free_and_dirichlet_columns(f, T, trial_space, test_space; kwargs...)

Assemble `A` and `Ad`, the free and the Dirichlet columns of a bilinear form, e.g. to impose
strong Dirichlet conditions: `A*x = b - Ad*xd`. Both are filled by the same kernels, at the
cost of assembling `A` alone. `free_or_dirichlet` selects the rows of both matrices; the other
keyword arguments are those of [`assemble_matrix`](@ref). `reuse=Val(true)` returns a cache
for `update_matrix_with_free_and_dirichlet_columns!`.

With `CUDAExecution()`, the values of `A` and `Ad` are views of one device array: do not
resize `nonzeros(A)`.
"""
function assemble_matrix_with_free_and_dirichlet_columns(f,::Type{T},trial_space,test_space;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    execution::AbstractAssemblyExecution = SerialExecution(),
    free_or_dirichlet = FREE, # Rows
    kwargs...
    ) where T
    (((A,Ad),cache),) = assemble_forms(execution,parameters) do
        (matrix_form(allocate_matrix_with_free_and_dirichlet_columns,f,T,trial_space,test_space;
            execution,free_or_dirichlet,kwargs...),)
    end
    if val_parameter(reuse)
        A,Ad,cache
    else
        A,Ad
    end
end

function update_matrix_with_free_and_dirichlet_columns!(A,Ad,cache;parameters=())
    update_matrix!((A,Ad),cache;parameters)
end

# 1 and 2 forms.

"""
    assemble_matrix_and_vector(a, l, T, U, V; execution=SerialExecution(), kwargs...)

Assemble the matrix of the bilinear form `a` and the vector of the linear form `l`. The
kernels of both share one initialization: integration data of the spaces, measures and
fields that both forms use (the same objects) is prepared once, and on a device it is stored
once. `reuse=Val(true)` returns a cache for `update_matrix_and_vector!`, which passes the
parameters to the kernels of both. To update only one of them, use
`update_matrix!(A,cache.matrix_cache)` or `update_vector!(b,cache.vector_cache)`.
"""
function assemble_matrix_and_vector(a,l,::Type{T},U,V;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    execution::AbstractAssemblyExecution = SerialExecution(),
    kwargs...
    ) where T
    (A,matrix_cache),(b,vector_cache) = assemble_forms(execution,parameters) do
        (matrix_form(allocate_matrix,a,T,U,V;execution,kwargs...),
            vector_form(l,T,V;execution,kwargs...))
    end
    cache = (;matrix_cache,vector_cache)
    if val_parameter(reuse)
        A,b,cache
    else
        A,b
    end
end

function update_matrix_and_vector!(A,b,cache;parameters=())
    update_forms!((A,b),(cache.matrix_cache,cache.vector_cache),parameters)
    A,b
end

function assemble_matrix_and_vector_with_free_and_dirichlet_columns(a,l,::Type{T},U,V;
    parameters = (),
    reuse = isempty(parameters) ? Val(false) : Val(true),
    execution::AbstractAssemblyExecution = SerialExecution(),
    free_or_dirichlet = FREE, #Rows
    kwargs...
    ) where T
    ((A,Ad),matrix_cache),(b,vector_cache) = assemble_forms(execution,parameters) do
        (matrix_form(allocate_matrix_with_free_and_dirichlet_columns,a,T,U,V;
                execution,free_or_dirichlet,kwargs...),
            vector_form(l,T,V;execution,free_or_dirichlet,kwargs...))
    end
    cache = (;matrix_cache,vector_cache)
    if val_parameter(reuse)
        A,Ad,b,cache
    else
        A,Ad,b
    end
end

# Returns what assemble_matrix_and_vector_with_free_and_dirichlet_columns assembles.
function update_matrix_and_vector_with_free_and_dirichlet_columns!(A,Ad,b,cache;parameters=())
    update_forms!(((A,Ad),b),(cache.matrix_cache,cache.vector_cache),parameters)
    A,Ad,b
end

# Linear problems

function PartitionedSolvers_linear_problem(uhd::DiscreteField,a,l,V=GT.space(uhd);
        assembly_method = (;),
        execution::AbstractAssemblyExecution = SerialExecution(),
        kwargs...
    )
    U = GT.space(uhd)
    diri_vals = dirichlet_values(uhd)
    method = vector_assembly_method(;assembly_method...)
    xd = vector_from_values(method,diri_vals)
    T = eltype(xd)
    A,Ad,b = assemble_matrix_and_vector_with_free_and_dirichlet_columns(a,l,T,U,V;assembly_method,execution,kwargs...)
    mul!(b,Ad,backend_vector(execution,xd),-1,1)
    x = similar(b,axes(A,2))
    fill!(x,zero(eltype(x)))
    PS.linear_problem(x,A,b)
end

function PartitionedSolvers_linear_problem(::Type{T},U::AbstractSpace,a,l,V=U;
    kwargs...
    ) where T
    A,b = assemble_matrix_and_vector(a,l,T,U,V;kwargs...)
    x = similar(b,axes(A,2))
    fill!(x,zero(eltype(x)))
    PS.linear_problem(x,A,b)
end

# Nonlinear problems

"""
    PartitionedSolvers_nonlinear_problem(uh, r, j, V=GT.space(uh); execution=SerialExecution(), kwargs...)

Nonlinear problem with residual `r(uh)` and Jacobian `j(uh)`, assembled together with
[`assemble_matrix_and_vector`](@ref). The free values of `uh` are the initial guess and its
Dirichlet values are read in every evaluation. Get the solution with
`GT.solution_field(uh,solver)` or `GT.solution_field!(uh,solver)`.

With `CUDAExecution()`, the matrix, the residual and the solution vector are device arrays,
and an evaluation takes the free values from the solution vector on the device. Thus, the
free values of a `uh` stored on the host are not changed by the solver.
"""
function PartitionedSolvers_nonlinear_problem(uh::DiscreteField,r,j,V=GT.space(uh);
        assembly_method = (;),
        execution::AbstractAssemblyExecution = SerialExecution(),
        kwargs...
    )
    U = GT.space(uh)
    parameters = (uh,)
    method = vector_assembly_method(;assembly_method...)
    x = backend_vector(execution,vector_from_values(method,free_values(uh)))
    T = eltype(x)
    A,b,cache = assemble_matrix_and_vector(j(uh),r(uh),T,U,V;
        parameters,reuse=Val(true),assembly_method,execution,kwargs...)
    uh = backend_field(execution,uh,cache.vector_cache.parameter_buffers)
    workspace = (;uh,cache,assembly_method)
    PS.nonlinear_problem(nonlinear_problem_update,x,b,A,workspace)
end

function nonlinear_problem_update(p)
    (;uh,cache,assembly_method) = PS.workspace(p)
    x = PS.solution(p)
    solution_field!(uh,x;assembly_method)
    A = PS.jacobian(p)
    b = PS.residual(p)
    parameters = (uh,)
    if b !== nothing && A !== nothing
        update_matrix_and_vector!(A,b,cache;parameters)
    elseif b !== nothing
        update_vector!(b,cache.vector_cache;parameters)
    elseif A !== nothing
        update_matrix!(A,cache.matrix_cache;parameters)
    end
    p = PS.update(p,solution=x,residual=b,jacobian=A)
end

# Solvers

"""
    default_solver(problem; kwargs...)

A PartitionedSolvers solver for a linear or nonlinear problem that suits the storage of its
matrix, e.g. `PS.solve(GT.default_solver(problem))`.

- Matrices on the host: the default solver of PartitionedSolvers, a sparse LU factorization.
- Matrices assembled with `CUDAExecution()`: a direct solver on the device. This is the LU
  factorization of cuDSS if the package CUDSS is loaded, and the much slower sparse QR
  factorization of cuSOLVER otherwise.
- Nonlinear problems: `PS.newton_raphson` with this function as its linear solver. The keyword
  arguments are those of `PS.newton_raphson`; `solver` replaces the linear solver.
"""
default_solver(p::PS.AbstractLinearProblem) = default_linear_solver(PS.matrix(p),p)
default_solver(p::PS.AbstractNonlinearProblem;solver=default_solver,kwargs...) =
    PS.newton_raphson(p;solver,kwargs...)
default_linear_solver(A,p) = PS.default_solver(p)

"""
    jacobi_preconditioner(problem)

The inverse of the diagonal of the matrix of a linear problem as a preconditioner, e.g.
`PS.cg(problem; Pl=GT.jacobi_preconditioner(problem))`. The preconditioner of a matrix
assembled with `CUDAExecution()` is computed on the device, whenever the matrix changes.
"""
jacobi_preconditioner(p::PS.AbstractLinearProblem) = jacobi_preconditioner(PS.matrix(p),p)
jacobi_preconditioner(A,p) = PS.preconditioner(PS.jacobi_correction,p)

# Solution fields

function solution_field(U::AbstractSpace,x::AbstractVector;kwargs...)
    T = eltype(x)
    uhd = zero_dirichlet_field(T,U)
    solution_field(uhd,x;kwargs...)
end

function solution_field(uhd::DiscreteField,x::AbstractVector;
        assembly_method = (;)
    )
    diri_vals = dirichlet_values(uhd)
    T = eltype(diri_vals)
    U = GT.space(uhd)
    method = vector_assembly_method(;assembly_method...)
    free_vals = values_from_vector(method,free_dofs(U),x)
    uh = discrete_field(U,free_vals,diri_vals)
end

function solution_field!(uh::DiscreteField,x::AbstractVector;
        assembly_method = (;)
    )
    U = GT.space(uh)
    free_vals = free_values(uh)
    method = vector_assembly_method(;assembly_method...)
    values_from_vector!(method,free_vals,x)
    uh
end

function solution_field(U::AbstractSpace,p::PS.AbstractProblem)
    # TODO add a workspace in LinearProblem
    #(;assembly_method) = PS.workspace(p)
    assembly_method = (;)
    solution_field(U,PS.solution(p);assembly_method)
end

function solution_field(U::DiscreteField,p::PS.AbstractProblem)
    #(;assembly_method) = PS.workspace(p)
    assembly_method = (;)
    solution_field(U,PS.solution(p);assembly_method)
end

function solution_field(U::AbstractSpace,p::PS.AbstractSolver)
    #(;assembly_method) = PS.workspace(PS.problem(p))
    assembly_method = (;)
    solution_field(U,PS.solution(p);assembly_method)
end

function solution_field(U::DiscreteField,p::PS.AbstractSolver)
    #(;assembly_method) = PS.workspace(PS.problem(p))
    assembly_method = (;)
    solution_field(U,PS.solution(p);assembly_method)
end

function solution_field!(uh::DiscreteField,p::PS.AbstractProblem)
    #(;assembly_method) = PS.workspace(p)
    assembly_method = (;)
    solution_field!(uh,PS.solution(p);assembly_method)
end

function solution_field!(uh::DiscreteField,p::PS.AbstractSolver)
    #(;assembly_method) = PS.workspace(PS.problem(p))
    assembly_method = (;)
    solution_field!(uh,PS.solution(p);assembly_method)
end

# Functions to be extended in the extension modules

function SciMLBase_LinearProblem end
function SciMLBase_NonlinearProblem end
function SciMLBase_ODEProblem end

