# GT.atomic_add! for fieldwise and compare-and-swap styles addresses the fields of an
# entry through its device pointer (pointer arithmetic on Core.LLVMPtr comes from LLVM.jl).
@inline GT.atomic_field_pointer(p::Core.LLVMPtr{T,A},::Type{F},offset) where {T,A,F} =
    reinterpret(Core.LLVMPtr{F,A},reinterpret(Core.LLVMPtr{UInt8,A},p)+offset)

# The prepared position table is read-only during device assembly.
@inline function GT.element_csc_position(positions::CUDA.CuDeviceArray{Ti,2},entry,face) where Ti<:Integer
    @inbounds CUDA.Const(positions)[entry,face]
end

const CUDAElementCSCPositions = Union{
    CUDA.CuDeviceArray{<:Integer,2},
    Transpose{<:Integer,<:CUDA.CuDeviceArray{<:Integer,2}},
}

@inline cuda_index_type(n) = n <= typemax(Int32) ? Int32 : Int

@inline function cuda_scatter_lookup(positions::CUDA.CuDeviceArray,face,base,::Type{I}) where I
    offset = (I(face)-one(I))*I(size(positions,1)) + I(base)
    CUDA.Const(positions),offset,one(I)
end

@inline function cuda_scatter_lookup(positions::Transpose,face,base,::Type{I}) where I
    data = parent(positions)
    stride = I(size(data,1))
    offset = I(face)-one(I) + I(base)*stride
    CUDA.Const(data),offset,stride
end

@inline function GT.contribute_element_csc_block_atomic!(
        nzval,positions::CUDAElementCSCPositions,vals,face,base,shape)
    # A packed table can exceed Int32 even when all its stored slots fit.
    if length(positions) <= typemax(Int32)
        cuda_scatter_packed!(nzval,positions,vals,face,base,shape[1],Int32)
    else
        cuda_scatter_packed!(nzval,positions,vals,face,base,shape[1],Int)
    end
end

# An element vector is a block with one column.
@inline block_size(vals::AbstractVector) = (length(vals),1)
@inline block_size(vals) = size(vals)

# The generated caller supplies the packed shape and lookup width from the host.
# Plain loops for every block size: one lookup and one atomic per entry. (Grouped lookups
# raise register pressure, which can worsen the schedule of the whole kernel.)
@inline function cuda_contribute_element_block_atomic!(malloc,vals,face,base,
        shape::Val{S},::Type{I}) where {S,I}
    base == -1 && return nothing
    alloc = GT.element_csc_matrix_storage(malloc.allocation)
    cache = GT.element_csc_single_domain_cache(alloc)
    if block_size(vals) == S
        lookup,offset,stride = cuda_scatter_lookup(cache.positions,face,base,I)
        cuda_scatter_dofs!(alloc.nzval,lookup,vals,offset,stride,shape)
    else
        cuda_scatter_packed!(alloc.nzval,cache.positions,vals,face,base,S[1],I)
    end
    nothing
end

# A unit-stride block is a strided block with row stride 1 and column stride `rows`.
@inline cuda_scatter_dofs!(nzval,lookup,vals,offset,stride,::Val{S}) where S =
    cuda_scatter_dofs!(nzval,lookup,vals,offset,stride,Val(S),Val((1,S[1])))

# Component block of a tensor-valued field (see GT.contribute_element_block! with strides):
# entry (row, col) of vals goes to packed entry base + row*row_stride + col*col_stride.
# A valid component-block base: no base == -1 check (disabled pairs are dropped at code generation).
@inline function cuda_contribute_element_block_atomic!(malloc,vals,face,base,
        shape::Val{S},strides::Val{R},::Type{I}) where {S,R,I}
    alloc = GT.element_csc_matrix_storage(malloc.allocation)
    cache = GT.element_csc_single_domain_cache(alloc)
    if block_size(vals) == S
        lookup,offset,stride = cuda_scatter_lookup(cache.positions,face,base,I)
        cuda_scatter_dofs!(alloc.nzval,lookup,vals,offset,stride,shape,strides)
    else
        GT.contribute_element_csc_strided_block_atomic!(alloc.nzval,cache.positions,vals,face,base,R)
    end
    nothing
end

# One entry, given its packed entry `entry` and value index `value` (both zero-based; they
# coincide for unit-stride blocks).
@inline function cuda_scatter_dof!(nzval,lookup,vals,offset::I,stride,entry,value) where I
    @inbounds begin
        slot = lookup[offset + I(entry)*stride + one(I)]
        v = vals[Int(value+one(value))]
        # Zero values (e.g. structural zeros of tensor-valued fields) need no atomic.
        if slot != 0 && !GT.skip_atomic_add(v)
            GT.atomic_add!(nzval,slot,v)
        end
    end
    nothing
end

# Loops over the compile-time block shape: a dimension up to MAX_UNROLL_SIZE is unrolled,
# a larger one is a loop with constant bounds. The generated bodies are plain Julia
# expressions (no GT pass reads them), so they are built without the GT.ast_* wrappers.
# The row and column loops have distinct index names (a row loop repeated for each
# unrolled column reuses its name, sequentially).
function scatter_loop(body,name,n,::Type{T}) where T
    n <= GT.MAX_UNROLL_SIZE && return Expr(:block,(body(T(i)) for i in 0:n-1)...)
    i = Symbol(name,"_index")
    quote
        $i = $(zero(T))
        while $i < $(T(n))
            $(body(i))
            $i += $(one(T))
        end
    end
end

@inline @generated function cuda_scatter_dofs!(nzval,lookup,vals,offset,stride,::Val{S},::Val{R}) where {S,R}
    rows,cols = S
    row_stride,col_stride = R
    T = cuda_index_type(max(prod(S),(rows-1)*row_stride+(cols-1)*col_stride+1))
    loops = scatter_loop(:col,cols,T) do col
        scatter_loop(:row,rows,T) do row
            entry = :($col * $(T(col_stride)) + $row * $(T(row_stride)))
            value = :($col * $(T(rows)) + $row)
            :(cuda_scatter_dof!(nzval,lookup,vals,offset,stride,$entry,$value))
        end
    end
    Expr(:block,loops,nothing)
end

# Runtime block shape (generic entry, or a block smaller than its packed capacity).
@inline function cuda_scatter_packed!(nzval,positions,vals,face,base,nrows,::Type{I}) where I
    lookup,offset,stride = cuda_scatter_lookup(positions,face,base,I)
    if length(vals) <= typemax(Int32)
        cuda_scatter_atomic!(nzval,lookup,vals,offset,stride,nrows,Int32)
    else
        cuda_scatter_atomic!(nzval,lookup,vals,offset,stride,nrows,Int)
    end
end

@inline function cuda_scatter_atomic!(nzval,lookup,vals,offset::I,stride::I,nrows,::Type{J}) where {I,J}
    rows,cols = J(size(vals,1)),J(size(vals,2))
    packed_rows = I(nrows)
    col = zero(J)
    @inbounds while col < cols
        lookup_col = offset + I(col)*packed_rows*stride
        tile_col = col*rows
        row = zero(J)
        while row < rows
            slot = lookup[lookup_col + I(row)*stride + one(I)]
            v = vals[Int(tile_col + row + one(J))]
            if slot != 0 && !GT.skip_atomic_add(v) # zero values need no atomic, see cuda_scatter_dof!
                GT.atomic_add!(nzval,slot,v)
            end
            row += one(J)
        end
        col += one(J)
    end
    nothing
end

# The output shares the numeric buffer used by all selected domain arguments.
# Keep sparse construction on the host; only array storage lives on the device.
@static if isdefined(CUDA,:cuSPARSE)
    const CuSparseMatrixCSC = CUDA.cuSPARSE.CuSparseMatrixCSC
else
    const CuSparseMatrixCSC = CUDA.CUSPARSE.CuSparseMatrixCSC
end

# Repeat the index/value bounds so this specializes the CPU fallback's signature.
function GT.compress(alloc::GT.ElementCSCMatrixAllocation{Tv,Ti,C,P,R,V};
        reuse=Val(false)) where {Tv,Ti,C,P<:CuVector{Ti},R<:CuVector{Ti},V<:CuVector{Tv}}
    A = CuSparseMatrixCSC{Tv,Ti}(alloc.colptr,alloc.rowval,alloc.nzval,
        (alloc.nrows,alloc.ncols))
    GT.val_parameter(reuse) ? (A,nothing) : A
end

function GT.compress!(alloc::GT.ElementCSCMatrixAllocation,
        A::CuSparseMatrixCSC,cache)
    values = nonzeros(A)
    values === alloc.nzval || copyto!(values,alloc.nzval)
    A
end
