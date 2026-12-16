module MultiplierTests

# Dirichlet conditions imposed by a Lagrange multiplier on the boundary: Poisson on V × Q
# with Q a Lagrange space on the boundary faces only,
#   a((u,p),(v,q)) = ∫Ω ∇v⋅∇u + ∫Γ v p + q u  [+ SIPG on the interior faces for DG],
#   l((v,q)) = ∫Ω f v + ∫Γ g q.
# Q is inactive on the volume (and has no DOFs on interior faces). The exact solution
# u = (x+y+z)^k is in Q_k and p = -∂u/∂n is in Q_{k-1} on every boundary face, so DG with
# discontinuous Q_{k-1} multipliers reproduces both; CG with continuous Q_k multipliers
# reproduces u. The reference Frobenius norms were computed with Gridap and DOLFINx.

import GalerkinToolkit as GT
using GalerkinToolkit: ×
using Test
import ForwardDiff
using LinearAlgebra
using SparseArrays

function multiplier_problem(D,n,k;method,qdegree,qcontinuous)
    mesh = GT.cartesian_mesh(D == 2 ? (0,1,0,1) : (0,1,0,1,0,1),ntuple(_->n,D))
    Ω = GT.interior(mesh)
    Γ = GT.boundary(mesh)
    dΩ = GT.measure(Ω,2k)
    dΓ = GT.measure(Γ,2k)
    ∇ = ForwardDiff.gradient
    V = GT.lagrange_space(Ω,k;continuous=Val(method === :cg))
    Q = GT.lagrange_space(Γ,qdegree;continuous=Val(qcontinuous))
    X = V × Q
    u = GT.analytical_field(x->sum(x)^k,Ω)
    f = GT.analytical_field(x->k == 1 ? 0.0 : -D*k*(k-1)*sum(x)^(k-2),Ω)
    a_ΩΓ((u,p),(v,q)) = GT.∫(x->∇(v,x)⋅∇(u,x),dΩ) + GT.∫(x->v(x)*p(x)+q(x)*u(x),dΓ)
    a = if method === :dg
        GT.group_interior_faces!(mesh;group_name="__INTERIOR_FACES__")
        Λ = GT.skeleton(mesh;group_names=["__INTERIOR_FACES__"])
        dΛ = GT.measure(Λ,2k)
        n_Λ = GT.unit_normal(mesh,D-1)
        # Penalty with the cell diameter h√D of the uniform cells (the strict diameter of
        # the reference computations), no boundary penalty.
        h_Λ = GT.face_constant_field(fill(sqrt(D)/n,GT.num_faces(Λ)),Λ)
        γ = 4.0*k*(k+1)
        mean(f,u,x) = 0.5*(f(u[1],x)+f(u[2],x))
        jump(u,n,x) = u[2](x)*n[2](x) + u[1](x)*n[1](x)
        ((u,p),(v,q)) -> a_ΩΓ((u,p),(v,q)) +
            GT.∫(x->(γ/h_Λ(x))*jump(v,n_Λ,x)⋅jump(u,n_Λ,x)-jump(v,n_Λ,x)⋅mean(∇,u,x)-mean(∇,v,x)⋅jump(u,n_Λ,x),dΛ)
    else
        a_ΩΓ
    end
    l((v,q)) = GT.∫(x->v(x)*f(x),dΩ) + GT.∫(x->u(x)*q(x),dΓ)
    n_Γ = GT.unit_normal(mesh,D-1)
    (;mesh,Ω,Γ,dΩ,dΓ,V,Q,X,a,l,u,n_Γ)
end

const csc = (;matrix=GT.monolithic_assembly(GT.csc_assembly()))
const coo = (;matrix=GT.monolithic_assembly(GT.coo_assembly()))

@testset "Multiplier space: inactive on the volume, padded DOF table" begin
    P = multiplier_problem(3,2,2;method=:dg,qdegree=1,qcontinuous=false)
    @test GT.max_num_faces_around(GT.domain(P.Q),P.Ω) == 0
    @test GT.max_num_faces_around(GT.domain(P.Q),P.Γ) == 1
    @test GT.num_faces_around_accesor(GT.domain(P.Q),P.Ω)(1) == 0
    data = GT.element_csc_dof_arrays(P.Q,P.Ω)
    @test all(face->GT.element_csc_num_sides(data,face) == 0,1:GT.num_faces(P.Ω))
    # 36 mesh 2-faces, of which the 24 boundary faces have 4 DOFs each.
    dofs = GT.face_dofs(P.Q)
    table = GT.face_dofs(GT.DOFData(P.Q))
    @test size(table) == (4,length(dofs))
    @test count(face->isempty(dofs[face]),1:length(dofs)) == 12
    for face in 1:length(dofs)
        @test table[1:length(dofs[face]),face] == dofs[face]
        @test all(iszero,table[length(dofs[face])+1:end,face])
    end
    @test GT.skip_dof(0,GT.FREE) && GT.skip_dof(0,GT.DIRICHLET)
    # Uniform spaces keep the no-copy view.
    @test Base.mightalias(GT.face_dofs(GT.DOFData(P.V)),GT.face_dofs(P.V).data)
end

@testset "Multiplier assembly: reference values, assembly methods, update and solve" begin
    ∇ = ForwardDiff.gradient
    # (D, n, k, method, Q degree, Q continuous, reference Frobenius norm or nothing, solve)
    # solve: :up (u and p exact), :u (u exact; p is the projection of a discontinuous ∂u/∂n
    # on continuous multipliers) or :none.
    cases = ((3,3,1,:dg,0,false,7.535388469084,:up),
             (3,2,2,:dg,1,false,18.01344823358,:up),
             (3,2,2,:cg,2,true,9.829702782390,:u),
             # The legacy benchmark choice for CG: singular (multipliers too rich for the
             # continuous traces), but the matrix is still well defined.
             (3,2,2,:cg,1,false,9.819997988484,:none),
             (2,3,2,:dg,1,false,nothing,:up),
             (2,3,2,:cg,2,true,nothing,:u))
    for (D,n,k,method,qdegree,qcontinuous,frob,solve) in cases
        P = multiplier_problem(D,n,k;method,qdegree,qcontinuous)
        A,b = GT.assemble_matrix_and_vector(P.a,P.l,Float64,P.X,P.X)
        @test size(A,1) == length(GT.free_dofs(P.V)) + length(GT.free_dofs(P.Q))
        if frob !== nothing
            @test norm(nonzeros(A)) ≈ frob rtol=1e-10
        end
        @test norm(A-A',Inf) <= 1e-12*norm(A,Inf)
        # Element CSC (default), CSC and COO, then update from the cache.
        for assembly_method in ((;),csc,coo)
            A2,b2,cache = GT.assemble_matrix_and_vector(P.a,P.l,Float64,P.X,P.X;reuse=Val(true),assembly_method)
            @test A2 ≈ A rtol=1e-13
            @test b2 ≈ b rtol=1e-13
            fill!(nonzeros(A2),NaN); fill!(b2,NaN)
            GT.update_matrix_and_vector!(A2,b2,cache;parameters=())
            @test A2 ≈ A rtol=1e-13
            @test b2 ≈ b rtol=1e-13
        end
        solve === :none && continue
        uh,ph = GT.solution_field(P.X,A\b)
        u,n_Γ = P.u,P.n_Γ
        @test sqrt(sum(GT.∫(x->abs2(u(x)-uh(x)),P.dΩ))) < 1e-10
        if solve === :up
            @test sqrt(sum(GT.∫(x->abs2(ph(x)+n_Γ(x)⋅∇(u,x)),P.dΓ))) < 1e-8
        end
    end
end

@testset "Multiplier assembly: threaded execution" begin
    for (method,qdegree,qcontinuous) in ((:dg,1,false),(:cg,2,true))
        P = multiplier_problem(3,2,2;method,qdegree,qcontinuous)
        expected = GT.assemble_matrix(P.a,Float64,P.X,P.X)
        execution = GT.CPUThreadedExecution(workers=2)
        A,cache = GT.assemble_matrix(P.a,Float64,P.X,P.X;execution,reuse=Val(true))
        @test A.colptr == expected.colptr && A.rowval == expected.rowval
        @test A ≈ expected rtol=1e-12
        fill!(nonzeros(A),NaN)
        GT.update_matrix!(A,cache;parameters=())
        @test A ≈ expected rtol=1e-12
    end
end

@testset "Multiplier fields in volume integrals are an error" begin
    P = multiplier_problem(3,2,1;method=:cg,qdegree=1,qcontinuous=true)
    (;X,Q,dΩ,dΓ) = P
    # Form arguments of the multiplier field, in a multi-field and a single-field form.
    a_mixed((u,p),(v,q)) = GT.∫(x->q(x)*u(x),dΩ)
    a_Q(p,q) = GT.∫(x->q(x)*p(x),dΩ)
    l_Q((v,q),) = GT.∫(x->q(x),dΩ)
    for assembly_method in ((;),csc,coo)
        @test_throws ArgumentError GT.assemble_matrix(a_mixed,Float64,X,X;assembly_method)
    end
    @test_throws ArgumentError GT.assemble_matrix(a_Q,Float64,Q,Q)
    @test_throws ArgumentError GT.assemble_vector(l_Q,Float64,X)
    err = try GT.assemble_matrix(a_mixed,Float64,X,X); nothing catch e; e end
    @test occursin("Field 2",err.msg) && occursin("2-dimensional",err.msg) &&
        occursin("3-dimensional",err.msg)
    # A discrete field of the multiplier space.
    ph = GT.zero_field(Float64,Q)
    @test_throws ArgumentError sum(GT.∫(x->ph(x),dΩ))
    @test sum(GT.∫(x->ph(x),dΓ)) == 0
    # On the boundary, Q is active and V is a trace.
    a_Γ((u,p),(v,q)) = GT.∫(x->q(x)*u(x)+v(x)*p(x),dΓ)
    A = GT.assemble_matrix(a_Γ,Float64,X,X)
    @test norm(A-A',Inf) == 0
end

end # module
