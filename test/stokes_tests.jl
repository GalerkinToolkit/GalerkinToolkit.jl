module StokesTests

# Multi-field (Taylor-Hood) Stokes assembly on the CPU, serial and threaded. The manufactured
# solution lies in the discrete spaces, so its interpolant satisfies the discrete system; the
# divergence source g makes the check sensitive to the orientation and sign of each block.

import GalerkinToolkit as GT
using GalerkinToolkit: ×
using Test
import ForwardDiff
using LinearAlgebra
using SparseArrays
using StaticArrays

function stokes_problem(D,simplexify,k;pressure_space_type=:default,pressure_pin=:corner)
    mesh = GT.cartesian_mesh(D == 2 ? (0,1,0,1) : (0,1,0,1,0,1),ntuple(_->2,D);simplexify)
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,2k)
    # u = (x1²+2x2², -x2², 0...), p = x1+3x2: f = -Δu+∇p, g = div(u).
    u = GT.analytical_field(x->SVector(ntuple(i->i == 1 ? x[1]^2+2x[2]^2 : i == 2 ? -x[2]^2 : 0.0,Val(D))),Ω)
    p = GT.analytical_field(x->x[1]+3x[2],Ω)
    f = GT.analytical_field(x->SVector(ntuple(i->i == 1 ? -6.0+1.0 : i == 2 ? 2.0+3.0 : 0.0,Val(D))),Ω)
    g = GT.analytical_field(x->2x[1]-2x[2],Ω)
    V = GT.lagrange_space(Ω,k;tensor_size=Val((D,)),dirichlet_boundary=GT.boundary(mesh))
    # The pressure is fixed up to a constant: pin the DOF at the corner (1,...,1), as in the
    # FEniCSx reference, or GT's last DOF (a discontinuous pressure has no vertex DOFs).
    pin = pressure_pin === :corner ? GT.domain(mesh,0;group_names=["0-face-$(2^D)"]) : GT.last_dof()
    Q = pressure_space_type === :default ?
        GT.lagrange_space(Ω,k-1;dirichlet_boundary=pin) :
        GT.lagrange_space(Ω,k-1;space_type=pressure_space_type,dirichlet_boundary=pin)
    X = V × Q
    ∇ = ForwardDiff.jacobian
    div(w,x) = tr(∇(w,x))
    a((u,p),(v,q)) = GT.∫(x->∇(v,x)⋅∇(u,x)-div(v,x)*p(x)+q(x)*div(u,x),dΩ)
    l((v,q)) = GT.∫(x->v(x)⋅f(x)+q(x)*g(x),dΩ)
    exact = GT.zero_field(Float64,X)
    GT.interpolate!(u,GT.field(exact,1))
    GT.interpolate!(p,GT.field(exact,2))
    (;a,l,X,exact)
end

@testset "Stokes: exact solution of the discrete system" begin
    cases = ((3,false,2,:default,:corner),(3,false,3,:default,:corner),(3,true,2,:default,:corner),
        (3,true,3,:default,:corner),(2,false,2,:default,:corner),(2,true,3,:default,:corner),
        (3,false,2,:default,:last_dof),(3,false,2,:P,:last_dof))
    for (D,simplexify,k,pressure_space_type,pressure_pin) in cases
        (;a,l,X,exact) = stokes_problem(D,simplexify,k;pressure_space_type,pressure_pin)
        @test length(GT.dirichlet_dofs(GT.field(X,2))) == 1  # one pinned pressure DOF
        A,Ad,b = GT.assemble_matrix_and_vector_with_free_and_dirichlet_columns(a,l,Float64,X,X)
        x = collect(GT.free_values(exact))
        xd = collect(GT.dirichlet_values(exact))
        @test norm(b-A*x-Ad*xd) < 1e-11*norm(b)
        @test A\(b-Ad*xd) ≈ x rtol=1e-8
    end
end

@testset "Stokes: threaded assembly and update" begin
    for (D,simplexify,k) in ((3,false,2),(3,false,3),(3,true,3))
        (;a,X) = stokes_problem(D,simplexify,k)
        expected = GT.assemble_matrix(a,Float64,X,X)
        execution = GT.CPUThreadedExecution(workers=2)
        A,cache = GT.assemble_matrix(a,Float64,X,X;execution,reuse=Val(true))
        @test A.colptr == expected.colptr && A.rowval == expected.rowval
        @test A ≈ expected rtol=1e-12
        fill!(nonzeros(A),NaN)
        GT.update_matrix!(A,cache;parameters=())
        @test A ≈ expected rtol=1e-12
    end
end

end # module
