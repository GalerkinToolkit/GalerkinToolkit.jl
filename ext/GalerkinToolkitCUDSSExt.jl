# A direct solver for the matrices assembled with CUDAExecution, if CUDSS is loaded.
module GalerkinToolkitCUDSSExt

import GalerkinToolkit as GT
using GalerkinToolkit: PS
using CUDA, CUDSS
using CUDA.cuSPARSE: CuSparseMatrixCSC, CuSparseMatrixCSR
using LinearAlgebra: SingularException, ldiv!, lu, lu!

# LU factorization of cuDSS. The type of `problem` makes this method more specific than the
# one of GalerkinToolkitCUDAExt, which uses cuSOLVER. cuDSS reads CSR. The conversion takes
# much less time than the factorization, so the copy is made again for every new matrix.
function GT.default_linear_solver(A::CuSparseMatrixCSC,problem::PS.AbstractLinearProblem)
    size(A,1) == size(A,2) || throw(DimensionMismatch("a direct solver needs a square matrix"))
    function setup(A)
        factors = lu(CuSparseMatrixCSR(A))
        has_replaced_pivots(factors) && throw(SingularException(0)) # unknown position
        (;factors,colptr=A.colPtr,rowval=A.rowVal)
    end
    function update!(workspace,A)
        # The analysis is reused for new values in the same sparsity pattern.
        same = A.colPtr === workspace.colptr && A.rowVal === workspace.rowval
        same || return setup(A)
        lu!(workspace.factors,CuSparseMatrixCSR(A))
        # The scaling of the matrix is a part of the analysis. If the values are much smaller
        # now, regular pivots are below the tolerance.
        has_replaced_pivots(workspace.factors) ? setup(A) : workspace
    end
    function step!(x,workspace,b,phase=:start;kwargs...)
        ldiv!(x,workspace.factors,b)
        # The scaling gives NaN for a row of stored zeros.
        all(isfinite,x) || !all(isfinite,b) || throw(SingularException(0))
        x,workspace,:stop
    end
    PS.linear_solver(update!,step!,problem,setup(A);uses_initial_guess=Val(false))
end

# cuDSS replaces the zero pivots of a singular matrix and continues: the solution would be
# wrong without notice.
has_replaced_pivots(factors) = cudss_get(factors,"npivots") > 0

end # module
