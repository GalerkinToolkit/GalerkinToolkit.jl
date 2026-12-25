# Solvers for the systems assembled with CUDAExecution. The functions extended here belong
# to GT: methods of PS functions for CUDA types would be type piracy.

@static if isdefined(CUDA,:cuSOLVER)
    using CUDA: cuSOLVER, cuSPARSE
else
    using CUDA: CUSOLVER as cuSOLVER, CUSPARSE as cuSPARSE
end

# The inverse of the diagonal of A. Entries that are zero or not stored give a non-finite value.
function cuda_inverse_diagonal!(inverse,A::CuSparseMatrixCSC)
    inverse .= cuda_inverse_diagonal_entry.(1:length(inverse),Ref(A.colPtr),Ref(A.rowVal),Ref(nonzeros(A)))
end

@inline function cuda_inverse_diagonal_entry(column,colptr,rowval,nzval)
    @inbounds begin
        first,last = Int(colptr[column]),Int(colptr[column+1])-1
        position = searchsortedfirst(rowval,column,first,last,Base.Order.Forward)
        stored = position <= last && rowval[position] == column
        inv(stored ? nzval[position] : zero(eltype(nzval)))
    end
end

function GT.jacobi_preconditioner(A::CuSparseMatrixCSC,problem)
    function update!(inverse,A)
        cuda_inverse_diagonal!(inverse,A)
        all(isfinite,inverse) || throw(ArgumentError(
            "the Jacobi preconditioner needs a matrix with nonzero diagonal entries"))
        inverse
    end
    function step!(x,inverse,b,phase=:start;kwargs...)
        x .= inverse .* b
        x,inverse,:stop
    end
    size(A,1) == size(A,2) || throw(DimensionMismatch("the Jacobi preconditioner needs a square matrix"))
    PS.preconditioner(problem) do problem
        inverse = update!(similar(PS.rhs(problem)),A)
        PS.linear_solver(update!,step!,problem,inverse;uses_initial_guess=Val(false))
    end
end

# Sparse QR factorization of cuSOLVER, for all nonsingular matrices (also nonsymmetric and
# saddle-point systems). cuSOLVER reads CSR and does not reorder the matrix, so the workspace
# has a CSR copy of A[order,order]. `positions` are the positions of its values in A.
# NVIDIA has deprecated the sparse solvers of cuSOLVER in favor of cuDSS: this is the fallback
# if CUDSS is not loaded (see GalerkinToolkitCUDSSExt).
function GT.default_linear_solver(A::CuSparseMatrixCSC,problem)
    size(A,1) == size(A,2) || throw(DimensionMismatch("a direct solver needs a square matrix"))
    function update!(workspace,A)
        # The analysis is reused for new values in the same sparsity pattern.
        same = A.colPtr === workspace.colptr && A.rowVal === workspace.rowval
        cuda_sparse_qr_factorize!(same ? workspace : cuda_sparse_qr(A),A)
    end
    function step!(x,workspace,b,phase=:start;kwargs...)
        (;qr,order,y,z) = workspace
        y .= view(b,order)
        cuSOLVER.spqr_solve(qr,y,z)
        view(x,order) .= z
        x,workspace,:stop
    end
    workspace = cuda_sparse_qr_factorize!(cuda_sparse_qr(A),A)
    PS.linear_solver(update!,step!,problem,workspace;uses_initial_guess=Val(false))
end

function cuda_sparse_qr(A)
    n,colptr,rowval = size(A,1),A.colPtr,A.rowVal
    pattern = SparseMatrixCSC(n,n,Vector{Int}(Array(colptr)),Vector{Int}(Array(rowval)),collect(1:length(rowval)))
    # Nested dissection. In 3D, symrcm and symamd are much slower.
    # The indices start from 0.
    order = Int.(cuSOLVER.metisnd(pattern)) .+ 1
    # The CSC arrays of the transpose are the CSR arrays of the matrix.
    reordered = copy(transpose(pattern[order,order]))
    positions = CuArray(Int32.(reordered.nzval))
    matrix = cuSPARSE.CuSparseMatrixCSR(CuArray(Cint.(reordered.colptr)),
        CuArray(Cint.(reordered.rowval)),nonzeros(A)[positions],(n,n))
    qr = cuSOLVER.SparseQR(matrix)
    y,z = ntuple(_ -> similar(nonzeros(A),n),2)
    (;qr,matrix,positions,order=CuArray(Int32.(order)),y,z,colptr,rowval)
end

# Throws a SingularException. The tolerance is the rounding error of the largest value: only
# matrices with a condition number above 1/eps can have a smaller pivot.
function cuda_sparse_qr_factorize!(workspace,A)
    (;qr,matrix,positions) = workspace
    nonzeros(matrix) .= view(nonzeros(A),positions)
    tolerance = eps(real(eltype(A)))*mapreduce(abs,max,nonzeros(A))
    cuSOLVER.spqr_factorise(qr,matrix,tolerance)
    workspace
end
