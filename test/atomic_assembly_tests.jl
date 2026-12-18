module AtomicAssemblyTests

using Test
using LinearAlgebra
using StaticArrays
import ForwardDiff
import GalerkinToolkit as GT

function matrix_argument(nzval,positions,shapes,offsets=zeros(eltype(positions),1,1))
    cache = GT.ElementCSCDomainCache(positions,offsets,shapes)
    GT.MatrixAllocation(GT.ElementCSCDomainAllocation(nzval,cache),
        (GT.FREE,GT.FREE),(identity,identity))
end

function no_warm_allocations(f::F) where F
    for _ in 1:3
        f()
    end
    (@allocated(f()),@allocations(f())) == (0,0)
end

# Values 1:6, with imaginary parts 7:12 for complex types.
test_values(::Type{T},n) where T = T <: Complex ? T.(complex.(1:n,n+1:2n)) : T.(1:n)

@testset "Atomic element CSC contributions" begin
    for T in (Float32,Float64,ComplexF32,ComplexF64),Ti in (Int32,Int64)
        positions = reshape(Ti.(1:90),30,3)
        positions[5,2] = 0
        nzval = zeros(T,90)
        argument = matrix_argument(nzval,positions,reshape(Ti[4,5,1,1],4,1,1))
        values = reshape(test_values(T,6),2,3)
        expected = zeros(T,90)
        expected[[34,38,39,42,43]] = values[[1,3,4,5,6]]
        @test GT.contribute_element_block_atomic!(argument,values,2,3,4,5) === nothing
        @test nzval == expected
        @test GT.contribute_element_block_atomic!(argument,values,2,-1,4,5) === nothing
        @test nzval == expected
        for empty_values in (zeros(T,0,3),zeros(T,2,0))
            GT.contribute_element_block_atomic!(argument,empty_values,2,3,4,5)
            @test nzval == expected
        end
        block_call = let argument=argument,values=values
            ()->GT.contribute_element_block_atomic!(argument,values,2,3,4,5)
        end
        @test no_warm_allocations(block_call)

        # The buffer-only primitive has no allocation-wrapper return contract.
        direct = zeros(T,length(nzval))
        @test GT.contribute_element_csc_block_atomic!(direct,positions,values,2,3,(4,5)) === nothing
        @test direct == expected

        #= TODO: Re-enable DG side contributions.
        # Two test/trial sides with a rectangular block and shared global entries.
        positions = reshape(Ti[mod(i,13)+1 for i in 0:95],24,4)
        positions[3,2] = 0
        shapes = reshape(Ti[2,3,2,2],4,1,1)
        nzval = zeros(T,13)
        atomic = matrix_argument(nzval,positions,shapes)
        sequential = matrix_argument(zeros(T,13),positions,shapes)
        for face in reverse(axes(positions,2)),side_j in 1:2,side_i in 1:2
            values = fill(T(10side_i+side_j),2,3)
            GT.contribute_element!(sequential,values,1,1,face,side_i,side_j)
            @test GT.contribute_element_atomic!(atomic,values,1,1,face,side_i,side_j) === nothing
        end
        @test nzval == sequential.allocation.nzval
        values = ones(T,2,3)
        element_call = let atomic=atomic,values=values
            ()->GT.contribute_element_atomic!(atomic,values,1,1,1,2,2)
        end
        @test no_warm_allocations(element_call)

        =#
        # Single-field CG contributions, including a constrained entry.
        positions = reshape(Ti[mod(i,13)+1 for i in 0:23],6,4)
        positions[3,2] = 0
        shapes = reshape(Ti[2,3,1,1],4,1,1)
        nzval = zeros(T,13)
        atomic = matrix_argument(nzval,positions,shapes)
        sequential = matrix_argument(zeros(T,13),positions,shapes)
        values = reshape(test_values(T,6),2,3)
        for face in reverse(axes(positions,2))
            GT.contribute_element!(sequential,values,1,1,face)
            @test GT.contribute_element_atomic!(atomic,values,1,1,face) === nothing
        end
        @test nzval == sequential.allocation.nzval
        element_call = let atomic=atomic,values=values
            ()->GT.contribute_element_atomic!(atomic,values,1,1,1)
        end
        @test no_warm_allocations(element_call)

        # Both domain selectors share numerical storage; no mesh is retained.
        cache = atomic.allocation.cache
        parent_storage = GT.ElementCSCMatrixAllocation(13,1,Ti[1,14],Ti.(1:13),nzval,(cache,cache))
        parent = GT.MatrixAllocation(parent_storage,(GT.FREE,GT.FREE),(identity,identity))
        fill!(nzval,0)
        for domain_id in 1:2
            selected = GT.element_csc_domain(parent,domain_id)
            GT.contribute_element_block_atomic!(selected,values,1,0,2,3)
        end
        expected = zeros(T,13)
        for (p,v) in zip(positions[1:6,1],values)
            p != 0 && (expected[p] += 2v)
        end
        @test nzval == expected
        @test parent_storage.nzval === atomic.allocation.nzval
    end
end

#= TODO: Re-enable multi-field masks and direct vectors.
@testset "Atomic field masks and direct vector contributions" begin
    for T in (Float32,Float64)
        positions = reshape(Int32[1,2,3,4],2,2)
        shapes = zeros(Int32,4,2,2)
        shapes[:,1,1] = Int32[1,1,1,1]
        shapes[:,2,2] = Int32[1,1,1,1]
        offsets = Int32[0 -1; -1 1]
        argument = matrix_argument(zeros(T,4),positions,shapes,offsets)
        mask = Bool[true false; false true]
        wrapped = GT.MatrixAllocation(GT.MonolithicAssemblyAllocation(argument.allocation,
            (Int32[0,2],Int32[0,2]),mask),argument.free_or_dirichlet,argument.dof_maps)
        GT.contribute_element_atomic!(wrapped,ones(T,1,1),1,1,1)
        GT.contribute_element_atomic!(wrapped,ones(T,1,1),2,2,2)
        GT.contribute_element_atomic!(wrapped,ones(T,1,1),1,2,1)
        @test argument.allocation.nzval == T[1,0,0,1]

        dofs = Int32[-1,1,-2,2]
        values = T[1,2,3,4]
        for selection in (GT.FREE,GT.DIRICHLET)
            direct = GT.DirectVectorAllocation(zeros(T,4))
            block = GT.MonolithicAssemblyAllocation(direct,(Int32[0,2],),Bool[false,true])
            map_i = selection == GT.FREE ? identity : -
            vector = GT.VectorAllocation(block,selection,map_i)
            @test GT.contribute_atomic!(vector,values,dofs,2) === nothing
            @test direct.vector == (selection == GT.FREE ? T[0,0,2,4] : T[0,0,1,3])
            expected = copy(direct.vector)
            GT.contribute_atomic!(vector,values,dofs,1)
            @test direct.vector == expected
            @test no_warm_allocations(()->GT.contribute_atomic!(vector,values,dofs,2))
        end
    end
end

=#
function concurrent_matrix!(argument,values,repetitions)
    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn begin
            for _ in 1:repetitions,face in 1:4
                GT.contribute_element_block_atomic!(argument,values,face,0,2,2)
            end
        end
    end
end

#= TODO: Re-enable concurrent vector assembly.
function concurrent_vector!(argument,values,dofs,repetitions)
    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn begin
            for _ in 1:repetitions
                GT.contribute_atomic!(argument,values,dofs)
            end
        end
    end
end

=#
@testset "Concurrent atomic matrix updates" begin
    for T in (Float32,Float64,ComplexF32,ComplexF64)
        positions = repeat(reshape(Int32[1,2,0,3],4,1),1,4)
        nzval = zeros(T,3)
        argument = matrix_argument(nzval,positions,reshape(Int32[2,2,1,1],4,1,1))
        unit = T <: Complex ? T(1+2im) : one(T)
        values = fill(unit,2,2)
        repetitions = 1_000
        for _ in 1:3
            fill!(nzval,0)
            concurrent_matrix!(argument,values,repetitions)
            @test nzval == fill(T(4repetitions*Threads.nthreads())*unit,3)
        end
        #= TODO: Re-enable concurrent vector assembly.
        storage = GT.DirectVectorAllocation(zeros(T,2))
        vector = GT.VectorAllocation(storage,GT.FREE,identity)
        values,dofs = ones(T,4),Int32[1,2,1,2]
        for _ in 1:3
            GT.reset!(vector)
            concurrent_vector!(vector,values,dofs,repetitions)
            @test storage.vector == fill(T(2repetitions*Threads.nthreads()),2)
        end
        =#
    end
end

# The added value is converted to the element type of the array (here a ComplexF64 and an
# Int into ComplexF32 storage, and an Int into Float64 storage).
@testset "Atomic adds convert the value" begin
    a = zeros(ComplexF32,3)
    GT.atomic_add!(a,2,1.5+2.5im)
    GT.atomic_add!(a,2,1)
    @test a == ComplexF32[0,2.5+2.5im,0]
    b = zeros(Float64,2)
    GT.atomic_add!(b,1,2)
    @test b == [2.0,0.0]
    @test_throws BoundsError GT.atomic_add!(a,4,1)
    @test_throws BoundsError GT.atomic_add!(b,0,1)
end

function concurrent_direct_vector!(storage,value,repetitions)
    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn begin
            for _ in 1:repetitions,i in (1,2,1,2)
                GT.contribute_atomic!(storage,value,i,1)
            end
        end
    end
end

@testset "Concurrent atomic direct vector updates" begin
    for T in (Float32,Float64,ComplexF32,ComplexF64)
        storage = GT.DirectVectorAllocation(zeros(T,2))
        value = T <: Complex ? T(1+2im) : one(T)
        repetitions = 1_000
        for _ in 1:3
            GT.reset!(storage)
            concurrent_direct_vector!(storage,value,repetitions)
            @test storage.vector == fill(T(2repetitions*Threads.nthreads())*value,2)
        end
        call = let storage=storage,value=value
            ()->GT.contribute_atomic!(storage,value,2,1)
        end
        @test no_warm_allocations(call)
    end
end

# Types for the strategies of GT.atomic_add!. MaxPlus32 has a + that is not fieldwise:
# without a declaration it gets the compare-and-swap loop.
struct MaxPlus32
    x::Float32
    y::Float32
end
Base.:+(a::MaxPlus32,b::MaxPlus32) = MaxPlus32(max(a.x,b.x),a.y+b.y)
Base.zero(::Type{MaxPlus32}) = MaxPlus32(-Inf32,0f0)
Base.zero(::MaxPlus32) = zero(MaxPlus32)

# A 4-byte primitive type with a saturating + (no padding, not native to Atomix).
primitive type Saturating32 32 end
Saturating32(x::Integer) = reinterpret(Saturating32,UInt32(x))
Base.UInt32(x::Saturating32) = reinterpret(UInt32,x)
Base.:+(a::Saturating32,b::Saturating32) = Saturating32(min(UInt64(UInt32(a))+UInt32(b),typemax(UInt32)))
Base.zero(::Type{Saturating32}) = Saturating32(0)
Base.zero(::Saturating32) = zero(Saturating32)
Base.iszero(x::Saturating32) = iszero(UInt32(x))

# A quaternion-like type, fieldwise by declaration (32 bytes: too large for CAS).
struct Quaternion
    a::Float64
    b::Float64
    c::Float64
    d::Float64
end
Base.:+(p::Quaternion,q::Quaternion) = Quaternion(p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d)
Base.:*(n::Integer,q::Quaternion) = Quaternion(n*q.a,n*q.b,n*q.c,n*q.d)
Base.zero(::Type{Quaternion}) = Quaternion(0,0,0,0)
Base.zero(::Quaternion) = zero(Quaternion)
GT.atomic_add_style(::Type{Quaternion}) = GT.FieldwiseAtomicAdd()

# Undeclared, 32 bytes: no atomic addition.
struct Undeclared
    a::NTuple{4,Float64}
end
Base.zero(::Type{Undeclared}) = Undeclared((0.0,0.0,0.0,0.0))

# Padding (Int8 followed by Int32): CAS would compare padding bytes.
struct Padded
    a::Int8
    b::Int32
end

# A field that is not a native Atomix type cannot be added fieldwise.
struct BoolPair
    a::Bool
    b::Bool
end
GT.atomic_add_style(::Type{BoolPair}) = GT.FieldwiseAtomicAdd()

# A type of the user's own with its own atomic_add! method (the general way): a lock,
# CPU only, for a type no hardware atomic can add (BigFloat is not isbits).
struct LockedBig
    x::BigFloat
end
Base.:+(a::LockedBig,b::LockedBig) = LockedBig(a.x+b.x)
Base.zero(::Type{LockedBig}) = LockedBig(big(0))
Base.zero(::LockedBig) = zero(LockedBig)
Base.iszero(a::LockedBig) = iszero(a.x)
Base.:(==)(a::LockedBig,b::LockedBig) = a.x == b.x
const BIG_LOCK = ReentrantLock()
function GT.atomic_add!(a::AbstractArray{LockedBig},i,v)
    @lock BIG_LOCK a[i] += v
    nothing
end

# A user style for an already supported type, as a user would write it: the real and
# imaginary parts as two Atomix additions on the real view of the array.
struct SplitComplexAdd <: GT.AtomicAddStyle end
Base.@propagate_inbounds function GT.atomic_add!(::SplitComplexAdd,a,i,v)
    parts = reinterpret(real(eltype(a)),a)
    GT.Atomix.@atomic :monotonic parts[2i-1] += real(v)
    GT.Atomix.@atomic :monotonic parts[2i] += imag(v)
    nothing
end

function concurrent_adds!(a,v,repetitions)
    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn for _ in 1:repetitions,i in eachindex(a)
            @inbounds GT.atomic_add!(a,i,v)
        end
    end
    a
end

# The expected sum of n additions of v to a zero entry.
repeated_sum(v,n) = foldl((s,_)->s+v,1:n;init=zero(v))

const Dual3 = ForwardDiff.Dual{Nothing,Float64,3}
const dual3 = Dual3(1.0,ForwardDiff.Partials((2.0,-3.0,0.5)))
const NestedDual = ForwardDiff.Dual{Nothing,Dual3,2}

@testset "Atomic add styles" begin
    styles = [
        Float16=>GT.AtomixAtomicAdd,Float32=>GT.AtomixAtomicAdd,Float64=>GT.AtomixAtomicAdd,
        Int32=>GT.AtomixAtomicAdd,UInt64=>GT.AtomixAtomicAdd,
        ComplexF32=>GT.FieldwiseAtomicAdd,ComplexF64=>GT.FieldwiseAtomicAdd,Complex{Int32}=>GT.FieldwiseAtomicAdd,
        Dual3=>GT.FieldwiseAtomicAdd,NestedDual=>GT.FieldwiseAtomicAdd,
        SVector{3,Float32}=>GT.FieldwiseAtomicAdd,SMatrix{2,2,Float64,4}=>GT.FieldwiseAtomicAdd,
        Quaternion=>GT.FieldwiseAtomicAdd,
        MaxPlus32=>GT.CASAtomicAdd,Saturating32=>GT.CASAtomicAdd,
        Undeclared=>GT.NoAtomicAdd,Padded=>GT.NoAtomicAdd,BigFloat=>GT.NoAtomicAdd,Bool=>GT.NoAtomicAdd,
        # Its atomic_add! method is used instead of a style.
        LockedBig=>GT.NoAtomicAdd,
    ]
    for (T,S) in styles
        @test GT.atomic_add_style(T) isa S
    end
    # Without an implementation (BoolPair: declared fieldwise, but a field has no native atomic
    # addition), the first atomic addition throws.
    @test GT.atomic_add_style(BoolPair) isa GT.FieldwiseAtomicAdd
    for v in (zero(Undeclared),Padded(1,2),BoolPair(true,true),big(1.0),complex(big(1.0)))
        T = typeof(v)
        err = try GT.atomic_add!(fill(v,2),1,v); nothing catch e; e end
        @test err isa ArgumentError
        @test occursin(string(T),err.msg) && occursin("GT.atomic_add!(a::AbstractArray{$T}, i, v)",err.msg)
    end
end

@testset "Concurrent atomic adds of other element types" begin
    n = Threads.nthreads()
    repetitions = 2_000
    cases = Any[
        (Int32,Int32(3)),(UInt64,UInt64(5)),(Complex{Int32},Complex{Int32}(1,-2)),
        (Dual3,dual3),(NestedDual,NestedDual(dual3,ForwardDiff.Partials((dual3,2dual3)))),
        (SVector{3,Float32},SVector(1f0,2f0,3f0)),(SMatrix{2,2,Float64,4},SMatrix{2,2}(1.0,2.0,3.0,4.0)),
        (Quaternion,Quaternion(1,2,3,4)),(MaxPlus32,MaxPlus32(1f0,1f0)),
        (Saturating32,Saturating32(3)),(LockedBig,LockedBig(big(3))),
    ]
    # Exact sums (integers and halves), so the order of the additions does not matter.
    for (T,v) in cases
        a = fill(zero(T),5)
        concurrent_adds!(a,v,repetitions)
        @test all(==(repeated_sum(v,n*repetitions)),a)
    end
    # A saturating sum stops at typemax: the CAS loop applies the user's + to the whole value.
    a = fill(Saturating32(typemax(UInt32)-10),2)
    concurrent_adds!(a,Saturating32(1),repetitions)
    @test all(x->UInt32(x) == typemax(UInt32),a)
    # Warm hardware atomics do not allocate.
    for (T,v) in ((Float64,1.0),(ComplexF64,1.0+2im),(Dual3,dual3),(MaxPlus32,MaxPlus32(1f0,1f0)))
        a = fill(zero(T),2)
        call = let a=a,v=v
            ()->(@inbounds GT.atomic_add!(a,2,v))
        end
        @test no_warm_allocations(call)
    end
end

# The compare-and-swap loop converts values to bits from their layout (Base's reinterpret
# of structs is not folded with --check-bounds=no, a dynamic call in GPU code).
struct TupleField
    t::NTuple{2,Float32}
end
struct MixedFields
    a::Int16
    b::Int16
    c::Float32
end

@testset "Compare-and-swap bits follow the layout" begin
    for v in (MaxPlus32(1f0,-2f0),Saturating32(7),ComplexF32(1,2),Complex{Int32}(3,-4),
            TupleField((1f0,-2f0)),MixedFields(1,-2,0.5f0),1.5,-3f0)
        T = typeof(v)
        U = GT.cas_bits_type(T)
        @test GT.cas_atomic_type(T)
        @test GT.cas_bits(U,v) === reinterpret(U,v)
        @test GT.cas_value(T,GT.cas_bits(U,v)) === v
    end
end

@testset "Atomic scatter skips zeros field by field" begin
    @test GT.skip_atomic_add(0.0) && !GT.skip_atomic_add(1.0)
    @test GT.skip_atomic_add(0.0+0.0im) && !GT.skip_atomic_add(0.0+1.0im)
    # A dual with a zero value and nonzero partials must be added (with ForwardDiff 0.10,
    # iszero of a Dual looks at the value only).
    derivative = Dual3(0.0,ForwardDiff.Partials((1.0,0.0,0.0)))
    @test GT.skip_atomic_add(zero(Dual3)) && !GT.skip_atomic_add(derivative)
    @test !GT.skip_atomic_add(MaxPlus32(0f0,0f0)) # its zero is MaxPlus32(-Inf32,0)
    positions = reshape(Int32[1,2,3,4],4,1)
    nzval = zeros(Dual3,4)
    argument = matrix_argument(nzval,positions,reshape(Int32[2,2,1,1],4,1,1))
    values = [derivative zero(Dual3); dual3 derivative]
    GT.contribute_element_block_atomic!(argument,values,1,0,2,2)
    @test nzval == vec(values)
end

# A type GT already supports can be given another style: the method for the concrete
# type is more specific than GT's. It is global (all assemblies of the session), so it
# is removed again at the end. Complex{Int32}: exact sums, used by no other test.
function custom_style_checks(::Type{T},v,::Type{S}) where {T,S}
    n,repetitions = Threads.nthreads(),2_000
    @test GT.atomic_add_style(T) isa S
    @test all(==(n*repetitions*v),concurrent_adds!(fill(zero(T),5),v,repetitions))
    # The element CSC scatter dispatches on the new style too.
    positions = repeat(reshape(Int32[1,2,0,3],4,1),1,4)
    nzval = zeros(T,3)
    concurrent_matrix!(matrix_argument(nzval,positions,reshape(Int32[2,2,1,1],4,1,1)),
        fill(v,2,2),repetitions)
    @test nzval == fill(T(4repetitions*n)*v,3)
end

@testset "Custom atomic add of a supported type" begin
    T = Complex{Int32}
    @test GT.atomic_add_style(T) isa GT.FieldwiseAtomicAdd
    for S in (GT.CASAtomicAdd,SplitComplexAdd)
        # A testset body runs in one world age: call the checks in the latest one.
        @eval GT.atomic_add_style(::Type{$T}) = $S()
        try
            Base.invokelatest(custom_style_checks,T,T(1,-2),S)
        finally
            Base.delete_method(which(GT.atomic_add_style,(Type{T},)))
        end
    end
    @test Base.invokelatest(GT.atomic_add_style,T) isa GT.FieldwiseAtomicAdd
end

# The same with an atomic_add! method for the type, which is more specific than GT's.
const DIRECT_CALLS = Threads.Atomic{Int}(0)

function direct_overload_checks(::Type{T},v) where T
    n,repetitions = Threads.nthreads(),2_000
    DIRECT_CALLS[] = 0
    @test all(==(n*repetitions*v),concurrent_adds!(fill(zero(T),5),v,repetitions))
    @test DIRECT_CALLS[] == 5n*repetitions
    positions = repeat(reshape(Int32[1,2,0,3],4,1),1,4)
    nzval = zeros(T,3)
    DIRECT_CALLS[] = 0
    concurrent_matrix!(matrix_argument(nzval,positions,reshape(Int32[2,2,1,1],4,1,1)),
        fill(v,2,2),repetitions)
    @test nzval == fill(T(4repetitions*n)*v,3)
    @test DIRECT_CALLS[] == 12n*repetitions # 3 of the 4 entries per face have a position
end

@testset "Custom atomic_add! method of a supported type" begin
    T = Complex{Int32}
    @eval Base.@propagate_inbounds function GT.atomic_add!(a::AbstractArray{$T},i,v)
        Threads.atomic_add!(DIRECT_CALLS,1)
        GT.atomic_add!(SplitComplexAdd(),a,i,convert($T,v))
    end
    try
        Base.invokelatest(direct_overload_checks,T,T(1,-2))
    finally
        Base.delete_method(which(GT.atomic_add!,(AbstractArray{T},Any,Any)))
    end
end

@testset "Element CSC scatter with an atomic_add! method of a user type" begin
    n,repetitions = Threads.nthreads(),200
    positions = repeat(reshape(Int32[1,2,0,3],4,1),1,4)
    nzval = fill(zero(LockedBig),3)
    concurrent_matrix!(matrix_argument(nzval,positions,reshape(Int32[2,2,1,1],4,1,1)),
        fill(LockedBig(big(3)),2,2),repetitions)
    @test all(==(LockedBig(big(12repetitions*n))),nzval)
end

end # module
