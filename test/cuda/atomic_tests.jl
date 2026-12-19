module CUDAAtomicTests

using Test, CUDA, StaticArrays
import ForwardDiff
import GalerkinToolkit as GT

CUDA.allowscalar(false)

# Element types for the strategies of GT.atomic_add! (see test/atomic_assembly_tests.jl).
struct MaxPlus32 # + is not fieldwise: compare-and-swap on 8 bytes
    x::Float32
    y::Float32
end
Base.:+(a::MaxPlus32,b::MaxPlus32) = MaxPlus32(max(a.x,b.x),a.y+b.y)
Base.zero(::Type{MaxPlus32}) = MaxPlus32(-Inf32,0f0)
Base.zero(::MaxPlus32) = zero(MaxPlus32)

primitive type Saturating32 32 end # compare-and-swap on 4 bytes
Saturating32(x::Integer) = reinterpret(Saturating32,UInt32(x))
Base.UInt32(x::Saturating32) = reinterpret(UInt32,x)
Base.:+(a::Saturating32,b::Saturating32) = Saturating32(min(UInt64(UInt32(a))+UInt32(b),typemax(UInt32)))
Base.zero(::Type{Saturating32}) = Saturating32(0)
Base.zero(::Saturating32) = zero(Saturating32)
Base.iszero(x::Saturating32) = iszero(UInt32(x))

struct Quaternion # fieldwise by declaration
    a::Float64
    b::Float64
    c::Float64
    d::Float64
end
Base.:+(p::Quaternion,q::Quaternion) = Quaternion(p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d)
Base.zero(::Type{Quaternion}) = Quaternion(0,0,0,0)
Base.zero(::Quaternion) = zero(Quaternion)
GT.atomic_add_style(::Type{Quaternion}) = GT.FieldwiseAtomicAdd()

# A user style for a supported type, as a user would write it: two Atomix additions on
# the real view of the (device) array.
struct SplitComplexAdd <: GT.AtomicAddStyle end
Base.@propagate_inbounds function GT.atomic_add!(::SplitComplexAdd,a,i,v)
    parts = reinterpret(real(eltype(a)),a)
    GT.Atomix.@atomic :monotonic parts[2i-1] += real(v)
    GT.Atomix.@atomic :monotonic parts[2i] += imag(v)
    nothing
end

function add_kernel!(a,v,repetitions)
    t = (blockIdx().x-Int32(1))*blockDim().x+threadIdx().x
    i = (t-Int32(1))%length(a)+Int32(1)
    for _ in 1:repetitions
        @inbounds GT.atomic_add!(a,i,v)
    end
    nothing
end

const THREADS,BLOCKS,ENTRIES,REPETITIONS = 128,64,8,10
const ADDS_PER_ENTRY = THREADS*BLOCKS÷ENTRIES*REPETITIONS

function device_adds(v::T) where T
    a = CUDA.fill(zero(T),ENTRIES)
    CUDA.@sync @cuda threads=THREADS blocks=BLOCKS add_kernel!(a,v,REPETITIONS)
    Array(a)
end

repeated_sum(v,n) = foldl((s,_)->s+v,1:n;init=zero(v))

const Dual3 = ForwardDiff.Dual{Nothing,Float64,3}

@testset "Device atomic additions of other element types" begin
    dual = Dual3(1.0,ForwardDiff.Partials((2.0,-3.0,0.5)))
    cases = Any[Float64(1.5),Float32(1.5),Int32(3),ComplexF32(1,2),ComplexF64(1,-2),Complex{Int32}(1,-2),
        dual,SVector(1f0,2f0,3f0),Quaternion(1,2,3,4),MaxPlus32(1f0,1f0),Saturating32(3)]
    # Exact sums: the order of the additions does not matter.
    for v in cases
        @test all(==(repeated_sum(v,ADDS_PER_ENTRY)),device_adds(v))
    end
    @test all(x->UInt32(x) == typemax(UInt32),Array(let a = CUDA.fill(Saturating32(typemax(UInt32)-10),ENTRIES)
        CUDA.@sync @cuda threads=THREADS blocks=BLOCKS add_kernel!(a,Saturating32(1),REPETITIONS)
        a
    end))
end

# A supported type given another style (see test/atomic_assembly_tests.jl); the kernel is
# compiled again in the latest world.
@testset "Device custom atomic add of a supported type" begin
    T = Complex{Int32}
    v = T(1,-2)
    for S in (GT.CASAtomicAdd,SplitComplexAdd)
        @eval GT.atomic_add_style(::Type{$T}) = $S()
        try
            @test Base.invokelatest(GT.atomic_add_style,T) isa S
            @test all(==(ADDS_PER_ENTRY*v),Base.invokelatest(device_adds,v))
        finally
            Base.delete_method(which(GT.atomic_add_style,(Type{T},)))
        end
    end
    @test all(==(ADDS_PER_ENTRY*v),Base.invokelatest(device_adds,v))
end

# The instructions: one native atomic per real number, a compare-and-swap loop for CAS types.
# One addition per thread (LLVM may unroll the loop of add_kernel!).
function add_once_kernel!(a,v)
    @inbounds GT.atomic_add!(a,threadIdx().x,v)
    nothing
end

function device_atomics(v)
    a = CUDA.fill(zero(v),ENTRIES)
    io = IOBuffer()
    CUDA.@device_code_ptx io=io @cuda launch=false add_once_kernel!(a,v)
    filter(l->occursin(r"\b(atom|red)\.",l),split(String(take!(io)),'\n'))
end

@testset "Device atomic instructions" begin
    @test count(l->occursin("add.f64",l),device_atomics(1.0)) == 1
    @test count(l->occursin("add.f64",l),device_atomics(ComplexF64(1,2))) == 2
    @test count(l->occursin("add.f64",l),device_atomics(Dual3(1.0,ForwardDiff.Partials((1.0,1.0,1.0))))) == 4
    lines = device_atomics(MaxPlus32(1f0,1f0))
    @test !isempty(lines) && all(l->occursin("cas.b64",l),lines)
end

end # module
