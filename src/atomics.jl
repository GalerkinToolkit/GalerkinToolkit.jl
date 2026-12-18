# Atomic additions for assembly with concurrent writers (CPUThreadedExecution, CUDAExecution).

"""
    abstract type AtomicAddStyle

The implementations of [`atomic_add!`](@ref) for an element type, as chosen by
[`atomic_add_style`](@ref): [`AtomixAtomicAdd`](@ref), [`FieldwiseAtomicAdd`](@ref),
[`CASAtomicAdd`](@ref) and [`NoAtomicAdd`](@ref). Declaring a style reuses an
implementation for a type of your own; a method of `atomic_add!` for the type is
the general way to add one.
"""
abstract type AtomicAddStyle end

"""
    AtomixAtomicAdd()

`Atomix.@atomic a[i] += v`. The default for the types Atomix adds natively
(`Base.BitInteger`, `Float16`, `Float32`, `Float64`). Select it for another type
for which a method of `Atomix.modify!` is defined.
"""
struct AtomixAtomicAdd <: AtomicAddStyle end

"""
    FieldwiseAtomicAdd()

For an isbits type whose `+` adds every primitive field of its memory layout
independently (nested structs and tuples included), such as `Complex`,
`ForwardDiff.Dual` and `StaticArrays.SArray`: one native atomic addition per
field. The value is not updated as a whole, so a concurrent reader can see some
fields updated and others not; assembly reads the result only after all
additions finished. Every field must be of a type in `AtomixAtomicAdd`'s list.
"""
struct FieldwiseAtomicAdd <: AtomicAddStyle end

"""
    CASAtomicAdd()

A compare-and-swap loop on the whole value, valid for any `+`. The default for
isbits types without padding of 4 or 8 bytes that no other style covers. More
expensive than a native addition when threads update the same entry.
"""
struct CASAtomicAdd <: AtomicAddStyle end

"""
    NoAtomicAdd()

No atomic addition for the type: [`atomic_add!`](@ref) throws an `ArgumentError`
(on the CPU; in a GPU kernel it does not compile).
"""
struct NoAtomicAdd <: AtomicAddStyle end

const AtomixNativeType = Union{Base.BitInteger,Float16,Float32,Float64}

# Defined before the generators below, which call it.
function no_atomic_add_message(::Type{T}) where T
    "No atomic addition for element type $T (threaded and GPU assembly add atomically). " *
    "Add a method GT.atomic_add!(a::AbstractArray{$T}, i, v) that adds v to a[i] atomically, " *
    "or, if + adds every primitive field of $T independently (all of them integers or " *
    "Float16/32/64), define GT.atomic_add_style(::Type{$T}) = GT.FieldwiseAtomicAdd()."
end

# The primitive fields (byte offset, getfield path, type) of the layout of T, in order.
# Only Base reflection: the generators below must not call methods that users extend.
function atomic_layout_fields(::Type{T},offset=0,path=()) where T
    isprimitivetype(T) && return Any[(offset,path,T)]
    fields = Any[]
    for k in 1:fieldcount(T)
        append!(fields,atomic_layout_fields(fieldtype(T,k),offset+Int(fieldoffset(T,k)),(path...,k)))
    end
    fields
end

fieldwise_atomic_type(::Type{T}) where T =
    isbitstype(T) && all(f->f[3] <: AtomixNativeType,atomic_layout_fields(T))

# Compare-and-swap on 4 and 8 bytes is available on every CPU and GPU we target.
# Padding bytes would make two equal values compare different. cas_bits assumes a
# little-endian layout.
cas_atomic_type(::Type{T}) where T =
    ENDIAN_BOM == 0x04030201 && isbitstype(T) && sizeof(T) in (4,8) &&
    sum(f->sizeof(f[3]),atomic_layout_fields(T);init=0) == sizeof(T)

cas_bits_type(::Type{T}) where T = sizeof(T) == 4 ? UInt32 : UInt64

unsigned_of_size(n) = n == 1 ? UInt8 : n == 2 ? UInt16 : n == 4 ? UInt32 : n == 8 ? UInt64 : UInt128

# The bits of a padding-free isbits value as an unsigned integer U of the same size, and
# back, assembled from its layout. Base's reinterpret between a struct and an integer
# computes the padding of the struct, which the compiler does not always fold (not with
# --check-bounds=no): a dynamic call in GPU code, allocations on the CPU.
@inline @generated function cas_bits(::Type{U},x::T) where {U,T}
    isprimitivetype(T) && return :(Core.Intrinsics.bitcast(U,x))
    terms = map(atomic_layout_fields(T)) do (offset,path,F)
        leaf = foldl((e,k)->:(getfield($e,$k)),path;init=:x)
        :(convert(U,Core.Intrinsics.bitcast($(unsigned_of_size(sizeof(F))),$leaf)) << $(8offset))
    end
    foldl((a,b)->:($a | $b),terms;init=:(zero(U)))
end

@inline @generated function cas_value(::Type{T},bits::U) where {T,U}
    function build(S,offset)
        if isprimitivetype(S)
            :(Core.Intrinsics.bitcast($S,(bits >> $(8offset)) % $(unsigned_of_size(sizeof(S)))))
        else
            fields = [build(fieldtype(S,k),offset+Int(fieldoffset(S,k))) for k in 1:fieldcount(S)]
            S <: Tuple ? Expr(:tuple,fields...) : Expr(:new,S,fields...)
        end
    end
    build(T,0)
end

"""
    atomic_add_style(::Type{T}) -> AtomicAddStyle

The strategy [`atomic_add!`](@ref) uses for elements of type `T`. Add a method
for a type of your own, e.g.
`GT.atomic_add_style(::Type{<:MyNumber}) = GT.FieldwiseAtomicAdd()`.
"""
atomic_add_style(::Type{<:AtomixNativeType}) = AtomixAtomicAdd()
atomic_add_style(::Type{<:Complex}) = FieldwiseAtomicAdd()
atomic_add_style(::Type{<:ForwardDiff.Dual}) = FieldwiseAtomicAdd()
atomic_add_style(::Type{<:StaticArrays.SArray}) = FieldwiseAtomicAdd()
atomic_add_style(::Type{T}) where T = default_atomic_add_style(T)

# A generator makes the default a compile-time constant (the layout walk allocates and
# would not compile for the GPU).
@generated default_atomic_add_style(::Type{T}) where T =
    cas_atomic_type(T) ? CASAtomicAdd() : NoAtomicAdd()

"""
    atomic_add!(a, i, v)

Add `v` to `a[i]` atomically. Every atomic assembly scatter calls it: threaded CPU
assembly and the GPU kernels. This method converts `v` to `eltype(a)` and uses the
implementation `atomic_add_style(eltype(a))`; it inherits the caller's `@inbounds`.

Integers and `Float16/32/64` (native atomics), `Complex`, `ForwardDiff.Dual` and
`StaticArrays.SArray` (one atomic per field) and other isbits types of 4 or 8 bytes
without padding (a compare-and-swap loop) work as they are. For another element type
`MyT`, either

  - add a method, e.g. `Base.@propagate_inbounds GT.atomic_add!(a::AbstractArray{MyT}, i, v) = ...`;
    it receives `v` as given (not converted) and, for GPU assembly, runs in the kernel, or
  - if `+` on `MyT` adds every primitive field independently, reuse the fieldwise
    implementation: `GT.atomic_add_style(::Type{MyT}) = GT.FieldwiseAtomicAdd()`.

Otherwise the first atomic addition fails: an `ArgumentError` on the CPU, a kernel
compilation error on the GPU.
"""
Base.@propagate_inbounds function atomic_add!(a,i,v)
    T = eltype(a)
    atomic_add!(atomic_add_style(T),a,i,convert(T,v))
end

Base.@propagate_inbounds function atomic_add!(::AtomixAtomicAdd,a,i,v)
    Atomix.@atomic :monotonic a[i] += v
    nothing
end

Base.@propagate_inbounds function atomic_add!(::FieldwiseAtomicAdd,a,i,v)
    @boundscheck checkbounds(a,i)
    GC.@preserve a fieldwise_atomic_add!(pointer(a,i),v)
    nothing
end

Base.@propagate_inbounds function atomic_add!(::CASAtomicAdd,a,i,v::T) where T
    @boundscheck checkbounds(a,i)
    U = cas_bits_type(T)
    GC.@preserve a begin
        ref = AtomicPointerRef{U}(atomic_field_pointer(pointer(a,i),U,0))
        old = Atomix.get(ref,Atomix.monotonic)
        while true
            new = cas_bits(U,convert(T,cas_value(T,old)+v))
            (;old,success) = Atomix.replace!(ref,old,new,Atomix.monotonic,Atomix.monotonic)
            success && break
        end
    end
    nothing
end

@noinline atomic_add!(::NoAtomicAdd,a,i,v) =
    throw(ArgumentError(no_atomic_add_message(eltype(a))))

"""
    skip_atomic_add(v)

Whether the atomic scatter may skip adding `v`, a zero. For fieldwise types every
field must be zero (`iszero` of a type may look at some fields only).
"""
@inline skip_atomic_add(v) = skip_atomic_add(atomic_add_style(typeof(v)),v)
@inline skip_atomic_add(::AtomicAddStyle,v) = iszero(v)
@inline skip_atomic_add(::FieldwiseAtomicAdd,v) = fieldwise_iszero(v)

# A pointer as an Atomix reference: Atomix keeps choosing the instructions and the
# memory scope. The caller preserves the array that owns the memory.
struct AtomicPointerRef{T,P}
    pointer::P
end
@inline AtomicPointerRef{T}(p::P) where {T,P} = AtomicPointerRef{T,P}(p)
@inline Atomix.pointer(ref::AtomicPointerRef) = ref.pointer
Base.eltype(::Type{<:AtomicPointerRef{T}}) where T = T

# The address `offset` bytes past `p`, as a pointer to `F`. GPU extensions add
# methods for their pointer types (Core.LLVMPtr).
@inline atomic_field_pointer(p::Ptr,::Type{F},offset) where F = Ptr{F}(p+offset)

# One generator for the whole layout: recursing through dispatch over nested types hits
# the inference recursion limit (a dynamic call, invalid in GPU code).
@inline @generated function fieldwise_atomic_add!(p,v::T) where T
    fieldwise_atomic_type(T) ||
        return :(throw(ArgumentError($(no_atomic_add_message(T)))))
    adds = map(atomic_layout_fields(T)) do (offset,path,F)
        x = foldl((e,k)->:(getfield($e,$k)),path;init=:v)
        :(Atomix.modify!(AtomicPointerRef{$F}(atomic_field_pointer(p,$F,$offset)),+,$x,Atomix.monotonic))
    end
    Expr(:block,adds...,nothing)
end

@inline @generated function fieldwise_iszero(v::T) where T
    isbitstype(T) || return :(iszero(v))
    checks = map(atomic_layout_fields(T)) do (offset,path,F)
        :(iszero($(foldl((e,k)->:(getfield($e,$k)),path;init=:v))))
    end
    isempty(checks) ? true : foldl((a,b)->:($a && $b),checks)
end
