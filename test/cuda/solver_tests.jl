module CUDASolverTests

using Test, CUDA, LinearAlgebra, SparseArrays
import ForwardDiff
import GalerkinToolkit as GT
using GalerkinToolkit: PS, ×

CUDA.allowscalar(false)

const ∇ = ForwardDiff.gradient
const execution = GT.CUDAExecution()

mesh = GT.cartesian_mesh((0,1,0,1),(6,5))
omega,boundary = GT.interior(mesh),GT.boundary(mesh)
measure = GT.measure(omega,4)
V = GT.lagrange_space(omega,2;dirichlet_boundary=boundary)
f = GT.analytical_field(x->1+x[1]*x[2],omega)
uhd = GT.interpolate_dirichlet(GT.analytical_field(x->x[1]-2x[2],omega),V)
a = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x),measure)
l = v -> GT.∫(x->f(x)*v(x),measure)

# A linear problem on the device with a given matrix.
function device_problem(A,b=ones(eltype(A),size(A,1)))
    PS.linear_problem(CuArray(zero(b)),CUDA.CUSPARSE.CuSparseMatrixCSC(A),CuArray(b))
end

@testset "CUDA Jacobi preconditioner" begin
    problem = GT.PartitionedSolvers_linear_problem(uhd,a,l;execution)
    A,b = PS.matrix(problem),PS.rhs(problem)
    host = SparseMatrixCSC(A)
    P = GT.jacobi_preconditioner(problem)
    x = similar(b)
    @test Array(ldiv!(x,P,b)) ≈ Array(b)./diag(host)
    # The values of the matrix change, or the matrix.
    nonzeros(A) .*= 2
    P = PS.update(P,matrix=A)
    @test Array(ldiv!(x,P,b)) ≈ Array(b)./(2diag(host))
    other = spdiagm(0=>collect(1.0:length(b)))
    P = PS.update(P,matrix=CUDA.CUSPARSE.CuSparseMatrixCSC(other))
    @test Array(ldiv!(x,P,b)) ≈ Array(b)./(1:length(b))
    # Fewer iterations for a badly scaled matrix.
    D = Diagonal(10.0.^range(0,3,length=length(b)))
    scaled = D*host*D
    iterations(;kwargs...) = PS.solve(PS.cg(device_problem(scaled);reltol=1e-8,kwargs...)).workspace.state.iteration
    p = device_problem(scaled)
    @test iterations(Pl=GT.jacobi_preconditioner(p)) < iterations()/2
    # Diagonal entries that are zero or not stored.
    for matrix in (sparse([1,2,2],[1,1,2],[1.0,1.0,0.0]),sparse([1,2],[1,1],[1.0,1.0],2,2))
        @test_throws ArgumentError GT.jacobi_preconditioner(device_problem(matrix))
    end
    for T in (Float32,ComplexF64)
        p = device_problem(sparse(T[4 1 0; 1 3 0; 0 0 2]),T[1,2,3])
        @test Array(ldiv!(similar(PS.rhs(p)),GT.jacobi_preconditioner(p),PS.rhs(p))) ≈ T[1/4,2/3,3/2]
    end
end

solve(problem) = PS.solution(PS.solve(GT.default_solver(problem)))

# `factorization` is a name in the workspace of the solver that is expected.
function test_default_solver(name,factorization)
    @testset "CUDA default linear solver: $name" begin
        expected = solve(GT.PartitionedSolvers_linear_problem(uhd,a,l))
        problem = GT.PartitionedSolvers_linear_problem(uhd,a,l;execution)
        fill!(PS.solution(problem),NaN) # not used as a start vector
        solver = PS.solve(GT.default_solver(problem))
        @test PS.solution(solver) isa CuVector{Float64}
        @test haskey(PS.workspace(solver),factorization)
        @test Array(PS.solution(solver)) ≈ expected rtol=1e-12
        # Another right-hand side, other values, and a matrix with another sparsity pattern.
        solver = PS.solve(PS.update(solver,rhs=2 .* PS.rhs(problem)))
        @test Array(PS.solution(solver)) ≈ 2expected rtol=1e-12
        nonzeros(PS.matrix(problem)) .*= 4
        solver = PS.solve(PS.update(solver,matrix=PS.matrix(problem)))
        @test Array(PS.solution(solver)) ≈ expected/2 rtol=1e-12
        n = length(expected)
        other = spdiagm(0=>collect(1.0:n),1=>ones(n-1),-3=>fill(-2.0,n-3))
        solver = PS.solve(PS.update(solver,matrix=CUDA.CUSPARSE.CuSparseMatrixCSC(other),rhs=CuArray(ones(n))))
        @test Array(PS.solution(solver)) ≈ other\ones(n) rtol=1e-10
        for T in (Float32,ComplexF32,ComplexF64)
            A,b = sparse(T[4 1 0; 0 3 2; 1 0 2]),T[1,2,3]
            T <: Complex && (A[1,2] = 1+2im)
            @test Array(solve(device_problem(A,b))) ≈ Array(A)\b
        end
        # The size of the values does not matter, also if it changes in an update.
        stiffness = SparseMatrixCSC(PS.matrix(problem))
        solver = GT.default_solver(problem)
        for scale in (1e-20,1e20)
            scaled = device_problem(scale .* stiffness,scale .* Array(PS.rhs(problem)))
            @test Array(solve(scaled)) ≈ expected/4 rtol=1e-12
            nonzeros(PS.matrix(problem)) .= scale .* CuArray(nonzeros(stiffness))
            solver = PS.solve(PS.update(solver,matrix=PS.matrix(problem),rhs=PS.rhs(scaled)))
            @test Array(PS.solution(solver)) ≈ expected/4 rtol=1e-12
        end
        # Singular matrices, also in an update. Zero values and rows without values.
        nonzeros(PS.matrix(problem)) .= 0
        @test_throws SingularException PS.solve(PS.update(solver,matrix=PS.matrix(problem)))
        for matrix in (sparse([1.0 2.0; 2.0 4.0]),spdiagm([1.0,0.0,1.0]),sparse([1,3,3],[1,2,3],ones(3),3,3))
            @test_throws SingularException solve(device_problem(matrix))
        end
        @test_throws DimensionMismatch GT.default_linear_solver(CUDA.CUSPARSE.CuSparseMatrixCSC(sparse(ones(2,3))),problem)
    end

    @testset "CUDA default linear solver: $name, nonsymmetric and saddle-point systems" begin
        function check(args...)
            serial = GT.PartitionedSolvers_linear_problem(args...)
            device = GT.PartitionedSolvers_linear_problem(args...;execution)
            x,expected = Array(solve(device)),solve(serial)
            @test norm(expected) > 0
            @test x ≈ expected rtol=1e-10
        end
        check(uhd,(u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x)+20*∇(u,x)[1]*v(x),measure),l)
        # Stokes equations. The diagonal of the pressure block is not stored or zero.
        X = GT.lagrange_space(omega,2;tensor_size=Val((2,)),dirichlet_boundary=boundary) ×
            GT.lagrange_space(omega,1;dirichlet_boundary=GT.last_dof())
        J = ForwardDiff.jacobian
        stokes = ((u,p),(v,q)) -> GT.∫(x->J(u,x)⋅J(v,x)-p(x)*tr(J(v,x))+q(x)*tr(J(u,x)),measure)
        force = GT.analytical_field(x->GT.SVector(x[2]^2,-x[1]),omega)
        check(Float64,X,stokes,((v,q),) -> GT.∫(x->force(x)⋅v(x),measure))
    end

    @testset "CUDA default nonlinear solver: $name" begin
        function solution(execution,residual,jacobian;kwargs...)
            uh = GT.zero_field(Float64,V)
            copyto!(GT.dirichlet_values(uh),GT.dirichlet_values(uhd))
            problem = GT.PartitionedSolvers_nonlinear_problem(uh,residual,jacobian;execution)
            solver = PS.solve(GT.default_solver(problem;residual_tol=1e-11,kwargs...))
            GT.free_values(GT.solution_field!(uh,solver))
        end
        residual(u) = v -> GT.∫(x->∇(u,x)⋅∇(v,x)+u(x)^3*v(x)-f(x)*v(x),measure)
        jacobian(u) = (du,v) -> GT.∫(x->∇(du,x)⋅∇(v,x)+3*u(x)^2*du(x)*v(x),measure)
        expected = solution(GT.SerialExecution(),residual,jacobian)
        @test norm(expected) > 1
        @test solution(execution,residual,jacobian) ≈ expected rtol=1e-9
        # Another linear solver, on the device.
        cg(p) = (fill!(PS.solution(p),0); PS.cg(p;Pl=GT.jacobi_preconditioner(p),reltol=1e-3))
        @test solution(execution,residual,jacobian;solver=cg) ≈ expected rtol=1e-9
        # A Jacobian that is not symmetric.
        burgers(u) = v -> GT.∫(x->∇(u,x)⋅∇(v,x)+u(x)*∇(u,x)[1]*v(x)-100*v(x),measure)
        dburgers(u) = (du,v) -> GT.∫(x->∇(du,x)⋅∇(v,x)+(du(x)*∇(u,x)[1]+u(x)*∇(du,x)[1])*v(x),measure)
        @test solution(execution,burgers,dburgers) ≈ solution(GT.SerialExecution(),burgers,dburgers) rtol=1e-9
    end
end

test_default_solver("cuSOLVER",:qr)

# CUDSS is optional: add it to the environment to test it. The statements at the top level are
# separate, so that the tests see the methods of the extension.
const has_cudss = Base.find_package("CUDSS") !== nothing
has_cudss || @info "The default solver is tested without CUDSS, which is not in the environment"
has_cudss && @eval using CUDSS
has_cudss && test_default_solver("CUDSS",:factors)

end # module
