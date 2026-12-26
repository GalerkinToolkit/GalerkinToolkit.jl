module ProblemsRunnerTests

using Test, LinearAlgebra, StaticArrays
import ForwardDiff
import GalerkinToolkit as GT
using GalerkinToolkit: ×

function warmed_update_allocations(update!::F,output,cache) where F
    for _ in 1:3
        update!(output,cache)
    end
    bytes = @allocated update!(output,cache)
    count = @allocations update!(output,cache)
    bytes,count
end

function runner_tests()
    # Evaluating these functions inside an already compiled caller exercises
    # the latest-world boundary, including parameter-dependent preparation.
    prepare = GT.evaluate(:((input,) -> ((scale,) -> begin
        factor = scale[]
        output -> begin
            for i in eachindex(input)
                output[i] = factor*input[i]
            end
            nothing
        end
    end)),([1.0,2.0],))
    output = zeros(2)
    runner = GT.AssemblyRunner(prepare,output)
    scale = Ref(2.0)
    GT.run_assembly!(runner,(scale,))
    @test output == [2,4]
    scale[] = 3
    GT.run_assembly!(runner,(scale,))
    @test output == [3,6]
    other = zeros(2)
    GT.run_assembly!(runner,other,(scale,))
    @test runner.argument === other
    @test other == [3,6]
    other32 = zeros(Float32,2)
    GT.run_assembly!(runner,other32,(scale,))
    @test other32 == [3,6]

    scalar_prepare = GT.evaluate(:(() -> ((scale,) -> begin
        factor = scale[]
        init -> init+factor
    end)),())
    scalar = GT.ScalarAssemblyRunner(scalar_prepare,1.0)
    @test GT.update_scalar((scalar,);parameters=(scale,)) == 4
    scale[] = 5
    @test GT.update_scalar((scalar,);parameters=(scale,)) == 6
    @test GT.update_scalar((scalar,);parameters=(scale,)) == 6

    fixed = GT.evaluate(:((input,) -> (() -> (output -> copyto!(output,input)))),([1.0,2.0],))
    fixed_runner = GT.AssemblyRunner(fixed,zeros(2))
    for _ in 1:3
        GT.run_assembly!(fixed_runner,())
    end
    @test (@allocated GT.run_assembly!(fixed_runner,())) == 0
    @test (@allocations GT.run_assembly!(fixed_runner,())) == 0

    fixed_scalar = GT.evaluate(:((input,) -> (() -> (init -> init+input[1]))),([2.0],))
    scalar_runner = GT.ScalarAssemblyRunner(fixed_scalar,1.0)
    scalar_loops = (scalar_runner,)
    for _ in 1:3
        GT.update_scalar(scalar_loops)
    end
    @test GT.update_scalar(scalar_loops) == 3
    @test (@allocated GT.update_scalar(scalar_loops)) == 0
    @test (@allocations GT.update_scalar(scalar_loops)) == 0
end

@testset "Generated assembly runners" begin
    runner_tests()
end

function public_runner_tests()
    mesh = GT.cartesian_mesh((0,1,0,1),(1,1);simplexify=false)
    omega = GT.interior(mesh)
    Q = GT.measure(omega,2)
    f = x -> GT.call(sum,x)

    samples,cache = GT.sample(f,Q;reuse=Val(true))
    expected_samples = collect.(samples)
    @test sum(sum,samples) ≈ 4
    foreach(values -> fill!(values,-1),samples)
    @test GT.update_sample!(samples,cache) === samples
    @test collect.(samples) ≈ expected_samples
    other = GT.sample(f,Q)
    foreach(values -> fill!(values,-2),other)
    GT.update_sample!(other,cache)
    @test collect.(other) ≈ expected_samples

    integral = GT.∫(x -> 1,Q)
    execution = GT.SerialExecution(fastmath=false)
    value,loops = GT.assemble_scalar(integral;execution,reuse=Val(true))
    @test value ≈ 1
    @test GT.update_scalar(loops) ≈ value
    doubled,double_loops = GT.assemble_scalar(integral+integral;reuse=Val(true))
    @test doubled ≈ 2
    @test GT.update_scalar(double_loops) ≈ doubled
    @test sum(integral) ≈ 1

    contribution = only(GT.contributions(integral))
    faces = zeros(GT.num_faces(omega))
    result,face_cache = GT.assemble_face_contribution!(faces,contribution;execution,reuse=Val(true))
    @test result === faces
    @test sum(faces) ≈ value
    fill!(faces,-1)
    @test GT.update_face_contribution!(faces,face_cache) === faces
    @test sum(faces) ≈ value
    other_faces = zeros(Float32,length(faces))
    GT.update_face_contribution!(other_faces,face_cache)
    @test sum(other_faces) ≈ value
    @test sum(GT.face_contribution(integral,omega;execution)) ≈ value

    V = GT.lagrange_space(omega,1)
    a = (u,v) -> GT.∫(x -> u(x)*v(x),Q)
    l = v -> GT.∫(x -> v(x),Q)
    A,matrix_cache = GT.assemble_matrix(a,Float64,V,V;execution,reuse=Val(true),assembly_method=(;))
    b,vector_cache = GT.assemble_vector(l,Float64,V;execution,reuse=Val(true),assembly_method=(;))
    @test sum(A) ≈ value
    @test sum(b) ≈ value
    @test warmed_update_allocations(GT.update_matrix!,A,matrix_cache) == (0,0)
    @test warmed_update_allocations(GT.update_vector!,b,vector_cache) == (0,0)
    @test sum(A) ≈ value
    @test sum(b) ≈ value
end

@testset "Public generated problem execution" begin
    public_runner_tests()
end

# A field that is a parameter: its values are read in every update, its space is fixed.
@testset "Discrete fields as parameters" begin
    ∇,J = ForwardDiff.gradient,ForwardDiff.jacobian
    mesh = GT.cartesian_mesh((0,1,0,1),(4,4))
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    dΩ = GT.measure(Ω,4)
    V = GT.lagrange_space(Ω,2;dirichlet_boundary=Γ)
    field(s) = GT.interpolate(GT.analytical_field(x->s+x[1]*x[2]*s^2,Ω),V)
    w1,w2,other = field(1.0),field(-2.0),GT.zero_field(Float64,GT.lagrange_space(Ω,2))
    l(w,c) = v -> GT.∫(x->c*w(x)*v(x)+∇(w,x)⋅∇(v,x),dΩ)
    a(w) = (u,v) -> GT.∫(x->w(x)^2*u(x)*v(x),dΩ)
    X = GT.lagrange_space(Ω,2;tensor_size=Val((2,)),dirichlet_boundary=Γ)×GT.lagrange_space(Ω,1)
    function xfield(s)
        xh = GT.zero_field(Float64,X)
        GT.interpolate!(GT.analytical_field(x->SVector(s*x[1]^2,x[2]-s),Ω),GT.field(xh,1))
        GT.interpolate!(GT.analytical_field(x->s*x[1]+1,Ω),GT.field(xh,2))
        xh
    end
    residual(xh) = ((u,p) = xh; ((v,q),) -> GT.∫(x->J(u,x)⋅J(v,x)+(J(u,x)*u(x))⋅v(x)-p(x)*tr(J(v,x))+q(x)*tr(J(u,x)),dΩ))
    jacobian(xh) = ((u,p) = xh; ((du,dp),(v,q)) -> GT.∫(x->J(du,x)⋅J(v,x)+(J(u,x)*du(x)+J(du,x)*u(x))⋅v(x)-
        dp(x)*tr(J(v,x))+q(x)*tr(J(du,x)),dΩ))
    x1,x2 = xfield(1.0),xfield(-0.5)
    vector(l,V;kwargs...) = GT.assemble_vector(l,Float64,V;kwargs...)
    matrix(a,V;kwargs...) = GT.assemble_matrix(a,Float64,V,V;kwargs...)
    for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=2))
        b,cache = vector(l(w1,2.0),V;parameters=(w1,2.0),reuse=Val(true),execution)
        @test b ≈ vector(l(w1,2.0),V)
        @test GT.update_vector!(b,cache;parameters=(w2,3.5)) ≈ vector(l(w2,3.5),V)
        @test_throws ArgumentError GT.update_vector!(b,cache;parameters=(other,2.0))
        A,cache = matrix(a(w1),V;parameters=(w1,),reuse=Val(true),execution)
        @test GT.update_matrix!(A,cache;parameters=(w2,)) ≈ matrix(a(w2),V)
        @test_throws ArgumentError GT.update_matrix!(A,cache;parameters=(other,))
        # The form uses the fields of the multi-field function.
        b,cache = vector(residual(x1),X;parameters=(x1,),reuse=Val(true),execution)
        @test GT.update_vector!(b,cache;parameters=(x2,)) ≈ vector(residual(x2),X)
        # Solvers change the free values through the solution vector of the problem.
        xh = xfield(1.0)
        problem = GT.PartitionedSolvers_nonlinear_problem(xh,residual,jacobian;execution)
        copyto!(GT.PS.solution(problem),collect(GT.free_values(x2)))
        foreach((a,b)->copyto!(GT.dirichlet_values(a),GT.dirichlet_values(b)),GT.fields(xh),GT.fields(x2))
        problem = GT.nonlinear_problem_update(problem)
        @test GT.PS.residual(problem) ≈ vector(residual(x2),X)
        @test GT.PS.jacobian(problem) ≈ matrix(jacobian(x2),X)
    end
    s,loops = GT.assemble_scalar(GT.∫(x->w1(x)^2,dΩ);parameters=(w1,))
    @test GT.update_scalar(loops;parameters=(w2,)) ≈ sum(GT.∫(x->w2(x)^2,dΩ))
    @test_throws ArgumentError GT.update_scalar(loops;parameters=(other,))
end

# The kernels of the matrix and the vector come from one initialization and one cache.
@testset "Joint assembly of matrix and vector" begin
    ∇ = ForwardDiff.gradient
    mesh = GT.cartesian_mesh((0,1,0,1),(4,4))
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    Λ = GT.skeleton(mesh)
    dΩ,dΓ,dΛ = GT.measure(Ω,4),GT.measure(Γ,4),GT.measure(Λ,4)
    V = GT.lagrange_space(Ω,2;dirichlet_boundary=Γ)
    field(s) = GT.interpolate(GT.analytical_field(x->s+x[1]*x[2]*s^2,Ω),V)
    w1,w2,other = field(1.0),field(-2.0),GT.zero_field(Float64,GT.lagrange_space(Ω,2))
    a(w,c) = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x)+c*w(x)^2*u(x)*v(x),dΩ) + GT.∫(x->(u[1](x)+u[2](x))*(v[1](x)-3*v[2](x)),dΛ)
    l(w,c) = v -> GT.∫(x->c*w(x)*v(x)+∇(w,x)⋅∇(v,x),dΩ) + GT.∫(x->w(x)*v(x),dΓ)
    matrix(args...) = GT.assemble_matrix(a(args...),Float64,V,V)
    vector(args...) = GT.assemble_vector(l(args...),Float64,V)
    for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=2))
        p1,p2 = (w1,2.0),(w2,3.5)
        A,b,cache = GT.assemble_matrix_and_vector(a(p1...),l(p1...),Float64,V,V;
            parameters=p1,reuse=Val(true),execution)
        @test A ≈ matrix(p1...) && b ≈ vector(p1...)
        updated = GT.update_matrix_and_vector!(A,b,cache;parameters=p2)
        @test updated === (A,b)
        @test A ≈ matrix(p2...) && b ≈ vector(p2...)
        # Each part of the cache updates its output only.
        GT.update_vector!(b,cache.vector_cache;parameters=p1)
        @test A ≈ matrix(p2...) && b ≈ vector(p1...)
        GT.update_matrix!(A,cache.matrix_cache;parameters=p1)
        GT.update_vector!(b,cache.vector_cache;parameters=p2)
        @test A ≈ matrix(p1...) && b ≈ vector(p2...)
        @test_throws ArgumentError GT.update_matrix_and_vector!(A,b,cache;parameters=(other,2.0))
        # The columns of the Dirichlet DOFs, and outputs without a cache.
        A,Ad,b = GT.assemble_matrix_and_vector_with_free_and_dirichlet_columns(a(p2...),l(p2...),Float64,V,V;execution)
        @test all(map(≈,(A,Ad),GT.assemble_matrix_with_free_and_dirichlet_columns(a(p2...),Float64,V,V)))
        @test b ≈ vector(p2...)
        # A form without contributions.
        A,b,cache = GT.assemble_matrix_and_vector(a(p1...),v->0,Float64,V,V;reuse=Val(true),execution)
        fill!(b,NaN)
        GT.update_matrix_and_vector!(A,b,cache)
        @test A ≈ matrix(p1...) && iszero(b)
    end
    # A joint update does not allocate either.
    A,b,cache = GT.assemble_matrix_and_vector(a(w1,2.0),l(w1,2.0),Float64,V,V;reuse=Val(true))
    update!(outputs,cache) = (GT.update_matrix_and_vector!(outputs...,cache); nothing)
    @test warmed_update_allocations(update!,(A,b),cache) == (0,0)
    @test_throws ArgumentError GT.assemble_matrix_and_vector(a(w1,2.0),l(w1,2.0),Float64,V,V;fastmath=true)
end

end
