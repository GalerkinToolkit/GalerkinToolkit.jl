const CUDACompilerBackend = parentmodule(CUDA.cufunction)

struct CUDAAssemblyCompilerOptions
    opt_level::Int
    fastmath::Bool
end

# CUDA.jl forwards `name` to compiler_config and includes it in the kernel cache.
# Only our option type intercepts that keyword to set GPUCompiler's opt_level.
function Core.kwcall(kwargs::NamedTuple{(:name,),Tuple{CUDAAssemblyCompilerOptions}},
        ::typeof(CUDACompilerBackend.compiler_config),device::CUDA.CuDevice)
    options = kwargs.name
    config = CUDACompilerBackend.compiler_config(device;always_inline=true,fastmath=options.fastmath)
    CUDACompilerBackend.CompilerConfig(config;opt_level=options.opt_level)
end

# `fastmath=true` flags every floating-point instruction, including `llvm.sqrt`,
# which GPUCompiler then approximates. The NVVM intrinsics stay correctly rounded,
# so face measures and unit normals keep full accuracy at no measurable cost.
CUDA.@device_override GT.ieee_sqrt(x::Float64) =
    ccall("llvm.nvvm.sqrt.rn.d",llvmcall,Float64,(Float64,),x)
CUDA.@device_override GT.ieee_sqrt(x::Float32) =
    ccall("llvm.nvvm.sqrt.rn.f",llvmcall,Float32,(Float32,),x)

function GT.validate_assembly(execution::GT.CUDAExecution)
    CUDA.functional(true) || throw(ArgumentError("CUDA assembly requires a functional GPU"))
    hasfield(CUDACompilerBackend.CompilerConfig,:opt_level) || throw(ArgumentError(
        "CUDA assembly requires a GPUCompiler version with opt_level support"))
    limit = CUDA.attribute(CUDA.device(),CUDA.DEVICE_ATTRIBUTE_MAX_THREADS_PER_BLOCK)
    execution.threads <= limit || throw(ArgumentError("threads exceeds the device's per-block limit"))
    nothing
end

function check_cuda_matrix_allocation(allocation)
    GT.is_element_csc_allocation(allocation) || throw(ArgumentError(
        "CUDA matrix assembly currently requires element_csc_assembly()"))
end

function GT.prepare_matrix_allocation(::GT.CUDAExecution,allocation)
    check_cuda_matrix_allocation(allocation)
    # One thread per element reads entry e of its element: the entry-major layout keeps
    # consecutive elements of an entry contiguous, so a warp's position loads coalesce.
    Adapt.adapt(CuArray,GT.to_layout(allocation,GT.EntryMajorLayout()))
end

# The values of A and Ad are two views of one device array, which the kernels index with the
# positions of the tables. Selecting one of two arrays for each entry would cost 37 % for
# Poisson Q1 on the A100 (3 % for Q2).
function GT.prepare_matrix_allocation(::GT.CUDAExecution,allocation::GT.FreeAndDirichletAllocation)
    check_cuda_matrix_allocation(allocation)
    (;free,dirichlet,domain_allocations) = allocation
    nfree,ndirichlet = map((free,dirichlet)) do malloc
        length(GT.element_csc_matrix_storage(malloc.allocation).nzval)
    end
    values = CUDA.zeros(eltype(allocation),nfree+ndirichlet)
    GT.FreeAndDirichletAllocation(
        Adapt.adapt(CuArray,GT.with_element_csc_values(free,view(values,1:nfree))),
        Adapt.adapt(CuArray,GT.with_element_csc_values(dirichlet,view(values,nfree+1:nfree+ndirichlet))),
        map(domain_allocations) do argument
            argument = GT.with_element_csc_values(argument,values)
            Adapt.adapt(CuArray,GT.to_layout(argument,GT.EntryMajorLayout()))
        end)
end

GT.backend_vector(::GT.CUDAExecution,x) = CuArray(x)

function GT.prepare_vector_allocation(::GT.CUDAExecution,allocation)
    GT.is_direct_vector_allocation(allocation.allocation) || throw(ArgumentError(
        "CUDA vector assembly currently requires direct_vector_assembly()"))
    # Unlike matrices, vectors keep the element-major position table: the scatter of Q2
    # hexahedra then compiles with the element vector in registers (A100: 0.33 ms instead of
    # 0.76 ms for 64^3 elements), and the layouts differ by at most 2 % at Q1 and Q3.
    Adapt.adapt(CuArray,allocation)
end

struct CUDAAssemblyRunner{K,D,A,R}
    kernel::K
    data::D
    argument::A
    nelements::Int
    execution::GT.CUDAExecution
    # Parameter-dependent tables: host refresh function (or nothing) and their
    # device copies, allocated at the first launch.
    refresh::R
    tables::Base.RefValue{Any}
end

function GT.assembly_runner(execution::GT.CUDAExecution,prepared::CUDAAssemblyProgram,
        argument,nelements)
    CUDAAssemblyRunner(prepared.kernel,prepared.data,argument,Int(nelements),execution,
        prepared.refresh,Base.RefValue{Any}(nothing))
end

# Fill the parameter-dependent tables on the host and copy them to the device;
# they follow the parameters in the launch argument. Copies are ordered after
# the previous launches on the task's stream.
function cuda_launch_parameters(runner::CUDAAssemblyRunner,parameters)
    (;refresh,tables) = runner
    refresh === nothing && return parameters
    hosts = refresh(parameters...)
    if tables[] === nothing
        tables[] = map(CuArray,hosts)
    else
        foreach(copyto!,tables[],hosts)
    end
    (parameters...,tables[]...)
end

struct CUDAAssemblyElementRange{I<:Integer}
    first::I
    stride::I
    last::I
end

GT.assembly_element_range(elements::CUDAAssemblyElementRange) = elements

@inline function Base.iterate(elements::CUDAAssemblyElementRange,element=elements.first)
    element <= elements.last || return nothing
    element, element + elements.stride
end

function cuda_assembly_kernel!(kernel,argument,data,parameters,nelements::I) where I<:Integer
    threads = I(blockDim().x)
    id = (I(blockIdx().x)-one(I))*threads + I(threadIdx().x)
    stride = threads*I(gridDim().x)
    if id <= nelements
        elements = CUDAAssemblyElementRange(id,stride,nelements)
        @inline kernel(argument,data,elements,parameters)
    end
    nothing
end

function (runner::CUDAAssemblyRunner)(parameters::Tuple)
    runner.nelements == 0 && return nothing
    launch_assembly_kernel(runner,cuda_launch_parameters(runner,parameters))
end

function launch_assembly_kernel(runner::CUDAAssemblyRunner,parameters::Tuple)
    threads = runner.execution.threads
    blocks = cld(runner.nelements,threads)
    # Keep even the final grid-stride increment representable in the index type.
    index_type = blocks <= div(typemax(Int32)-runner.nelements,threads) ? Int32 : Int
    options = CUDAAssemblyCompilerOptions(runner.execution.opt_level,runner.execution.fastmath)
    nelements = index_type(runner.nelements)
    kernel = @cuda launch=false name=options cuda_assembly_kernel!(
        runner.kernel,runner.argument,runner.data,parameters,nelements)
    launch() = kernel(runner.kernel,runner.argument,runner.data,parameters,nelements;threads,blocks)
    try
        launch()
    catch error
        reason = cuda_launch_failure_reason(kernel,error)
        reason === :other && rethrow()
        throw(cuda_local_memory_error(kernel,reason))
    end
    nothing
end

# One thread assembles one element, with its element matrices and per-DOF workspaces in
# thread-local memory (the kernel's stack frame). At launch, the driver reserves that memory
# for every thread the GPU can keep resident (multiprocessors x resident threads per
# multiprocessor), so large element matrices (e.g. Stokes Q3-Q2 on hexahedra) fail to launch
# even when little device memory is in use. A frame above the per-thread limit fails with an
# invalid value instead.
const CUDA_MAX_LOCAL_BYTES_PER_THREAD = 512*1024

function cuda_local_memory(kernel)
    device = CUDA.device()
    resident_threads = CUDA.attribute(device,CUDA.DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT)*
        CUDA.attribute(device,CUDA.DEVICE_ATTRIBUTE_MAX_THREADS_PER_MULTIPROCESSOR)
    (;per_thread=Int(CUDA.memory(kernel).local),resident_threads)
end

"""
    cuda_launch_failure_reason(kernel, error)
    cuda_launch_failure_reason(error, per_thread, resident_threads; total, free)

Why a kernel launch failed: `:per_thread` (a frame above the per-thread limit of
thread-local memory), `:device_memory` (its reservation for all resident threads exceeds the
device memory), `:free_memory` (it exceeds the free device memory: other allocations are in
the way), or `:other` (unrelated to thread-local memory). The reservation is an estimate.
"""
function cuda_launch_failure_reason(kernel,error)
    error isa Union{CUDA.CuError,CUDA.OutOfGPUMemoryError} || return :other
    (;per_thread,resident_threads) = cuda_local_memory(kernel)
    cuda_launch_failure_reason(error,per_thread,resident_threads;
        total=CUDA.total_memory(),free=CUDA.free_memory())
end

function cuda_launch_failure_reason(error,per_thread,resident_threads;total,free)
    if error isa CUDA.CuError
        error.code == CUDA.ERROR_INVALID_VALUE && per_thread > CUDA_MAX_LOCAL_BYTES_PER_THREAD ?
            :per_thread : :other
    elseif error isa CUDA.OutOfGPUMemoryError && per_thread > 0
        reservation = per_thread*resident_threads
        reservation > total ? :device_memory : reservation > free ? :free_memory : :other
    else
        :other
    end
end

cuda_gib(bytes) = round(bytes/2^30;digits=1)

function cuda_local_memory_error(kernel,reason)
    (;per_thread,resident_threads) = cuda_local_memory(kernel)
    cuda_local_memory_error(reason,per_thread,resident_threads;
        total=CUDA.total_memory(),free=CUDA.free_memory())
end

function cuda_local_memory_error(reason,per_thread,resident_threads;total,free)
    need = "The generated CUDA assembly kernel needs $(cld(per_thread,1024)) KiB of thread-local " *
        "memory per thread (element matrices and per-DOF workspaces of one element)"
    reservation = "the driver reserves it for all $resident_threads threads the GPU can keep " *
        "resident: $(cuda_gib(per_thread*resident_threads)) GiB"
    smaller = "Use lower polynomial orders or fewer fields, or assemble on the CPU " *
        "(SerialExecution or CPUThreadedExecution)."
    message = if reason === :per_thread
        "$need, more than the $(CUDA_MAX_LOCAL_BYTES_PER_THREAD ÷ 1024) KiB a CUDA thread can have. $smaller"
    elseif reason === :device_memory
        "$need; $reservation, more than the $(cuda_gib(total)) GiB of the GPU. $smaller"
    elseif reason === :free_memory
        "$need; $reservation, but only $(cuda_gib(free)) of the $(cuda_gib(total)) GiB of the " *
            "GPU are free (after releasing cached memory). Free GPU arrays that are no longer " *
            "needed, or: $smaller"
    else
        throw(ArgumentError("unknown launch failure reason $(repr(reason))"))
    end
    ArgumentError(message)
end

function GT.validate_parameters(::GT.CUDAExecution,parameters)
    parameters isa Tuple || throw(ArgumentError("CUDA assembly parameters must be a tuple"))
    GT.check_parameter_values(parameters)
    foreach(parameters) do p
        if p isa GT.DiscreteField
            all(v -> v isa Union{DenseVector,GT.FillArrays.AbstractFill},field_values(p)) || throw(ArgumentError(
                "the values of a field given as a CUDA assembly parameter must be plain vectors"))
        else
            isbitstype(typeof(CUDA.cudaconvert(p))) || throw(ArgumentError(
                "CUDA assembly parameters must be scalars, discrete fields, or explicitly adapted device-compatible data"))
        end
    end
    nothing
end

field_values(p::GT.DiscreteField) = (GT.free_values(p),GT.dirichlet_values(p))

# The values of a field that is a parameter are read from the device at each update. Host
# values are copied to a buffer of the cache; device values are read in place.
GT.parameter_buffers(::GT.CUDAExecution,parameters) = map(parameters) do p
    p isa GT.DiscreteField ? map(cuda_values_buffer,field_values(p)) : nothing
end

GT.launch_parameters(::GT.CUDAExecution,buffers,parameters) = map(cuda_field_parameter,buffers,parameters)

cuda_field_parameter(::Nothing,p) = p
cuda_field_parameter(buffers::Tuple,p::GT.DiscreteField) =
    GT.FieldValues(map(cuda_device_values!,buffers,field_values(p))...)

# The number of values cannot change between updates (check_field_spaces), and neither can
# their element type or location, as for the parameter-dependent tables.
const CUDADeviceValues = Union{CuArray,GT.FillArrays.AbstractFill}
cuda_values_buffer(::CUDADeviceValues) = nothing
cuda_values_buffer(values) = CuArray{eltype(values)}(undef,length(values))
cuda_device_values!(buffer,values::CUDADeviceValues) = values
cuda_device_values!(buffer,values) = copyto!(buffer,values)

# The free values are the buffers of the cache (or the values of `uh`, if they are already on
# the device). The Dirichlet values remain those of `uh`: they are inputs, which can be
# changed on the host between updates.
function GT.backend_field(::GT.CUDAExecution,uh,buffers)
    free_values = map(first,buffers)
    any(isnothing,free_values) && return uh
    backend_values(::GT.DiscreteField) = only(free_values)
    backend_values(::GT.DiscreteField{A,<:GT.CartesianProductSpace} where A) = GT.BVector(collect(free_values))
    GT.discrete_field(GT.space(uh),backend_values(uh),GT.dirichlet_values(uh))
end

function GT.validate_update(execution::GT.CUDAExecution,parameters,cache)
    GT.validate_parameters(execution,parameters)
    parameter_count = cache.parameter_count
    if length(parameters) != parameter_count
        throw(ArgumentError("CUDA assembly expects $parameter_count parameters, got $(length(parameters))"))
    end
    GT.check_field_spaces(cache.parameter_spaces,parameters)
end

# Reset, all contribution launches, and compression/copies use the calling task's
# stream. Complete once at the public assembly/update boundary, not per domain.
GT.finish_assembly!(::GT.CUDAExecution) = CUDA.synchronize(CUDA.stream())
