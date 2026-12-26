module CUDAVectorAssemblyTests

using Test, CUDA, LinearAlgebra, SparseArrays, StaticArrays
import ForwardDiff
import GalerkinToolkit as GT

CUDA.allowscalar(false)

const ∇ = ForwardDiff.gradient

# Sheared cells, so that the Jacobians are not diagonal.
function sheared_mesh(dim,n,simplexify)
    mesh = GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2dim),ntuple(_->n,dim);simplexify)
    GT.replace_node_coordinates(mesh,
        [SVector{dim}(ntuple(i->1.2x[i]+0.1(sum(x)-x[i]),dim)) for x in GT.node_coordinates(mesh)])
end

@testset "Generated CUDA load vectors" begin
    for (dim,simplexify) in ((1,false),(2,false),(2,true),(3,false),(3,true)), k in 1:3
        omega = GT.interior(sheared_mesh(dim,3,simplexify))
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k)
        # f is in V: the load vector is the mass matrix times its nodal values.
        f = GT.analytical_field(x->1+2sum(x),omega)
        M = GT.assemble_matrix((u,v)->GT.∫(x->u(x)*v(x),measure),Float64,V,V)
        expected = M*GT.free_values(GT.interpolate(f,V))
        l = v -> GT.∫(x->f(x)*v(x),measure)
        b,cache = GT.assemble_vector(l,Float64,V;execution=GT.CUDAExecution(),reuse=Val(true))
        @test b isa CuVector{Float64}
        @test Array(b) ≈ expected rtol=1e-12
        # The kernel scatters through prepared positions instead of the DOF IDs.
        positions = only(cache.alloc.allocation.domain_caches).positions
        @test positions isa CuMatrix{Int32}
        @test size(positions) == (GT.max_num_reference_dofs(V),GT.num_faces(omega))
        # The output is the storage of the cache; an update overwrites it.
        @test cache.alloc.allocation.vector === b
        fill!(b,NaN)
        @test GT.update_vector!(b,cache) === b
        @test Array(b) ≈ expected rtol=1e-12
        # Another output, on the device or on the host.
        for other in (similar(b),zeros(length(b)))
            @test GT.update_vector!(other,cache) === other
            @test Array(other) ≈ expected rtol=1e-12
        end
    end
end

@testset "Generated CUDA load vectors with constants and parameters" begin
    omega = GT.interior(sheared_mesh(3,3,false))
    for k in 1:3
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k)
        M = GT.assemble_matrix((u,v)->GT.∫(x->u(x)*v(x),measure),Float64,V,V)
        ones_load = M*ones(size(M,2))
        c,s = 2.0,1.25
        # A constant load is tabulated once, a parameter at every update.
        b,cache = GT.assemble_vector(v->GT.∫(x->c*v(x),measure),Float64,V;
            execution=GT.CUDAExecution(),reuse=Val(true))
        @test Array(b) ≈ c*ones_load rtol=1e-12
        @test only(cache.loops).refresh === nothing
        g = GT.analytical_field(x->3.0,omega)
        b,cache = GT.assemble_vector(v->GT.∫(x->g(x)*v(x)+s*v(x),measure),Float64,V;
            execution=GT.CUDAExecution(),parameters=(s,),reuse=Val(true))
        @test Array(b) ≈ (3+s)*ones_load rtol=1e-12
        for factor in (3.0,0.5)
            @test GT.update_vector!(b,cache;parameters=(factor,)) === b
            @test Array(b) ≈ (3+factor)*ones_load rtol=1e-12
        end
        @test_throws ArgumentError GT.update_vector!(b,cache;parameters=(1.0,2.0))
        @test_throws ArgumentError GT.update_vector!(b,cache;parameters=([1.0],))
    end
    V = GT.lagrange_space(omega,1)
    measure = GT.measure(omega,2)
    l = v->GT.∫(x->v(x),measure)
    expected = GT.assemble_vector(l,Float64,V)
    for T in (Float32,ComplexF64)
        b = GT.assemble_vector(l,T,V;execution=GT.CUDAExecution())
        @test b isa CuVector{T}
        @test Array(b) ≈ expected rtol=(T === Float32 ? 1e-5 : 1e-12)
    end
    coo = (;vector=GT.monolithic_assembly(GT.coo_assembly()))
    @test_throws ArgumentError GT.assemble_vector(l,Float64,V;execution=GT.CUDAExecution(),assembly_method=coo)
end

@testset "CUDA load vectors over several domains" begin
    mesh = GT.cartesian_mesh((0,1,0,1),(4,3);simplexify=false)
    GT.group_faces(mesh,2)["subset"] = Int32[6,2,11]
    GT.group_faces(mesh,2)["empty"] = Int32[]
    omega,subset,empty = GT.interior(mesh),GT.interior(mesh;group_names=["subset"]),GT.interior(mesh;group_names=["empty"])
    V = GT.lagrange_space(omega,2)
    f = GT.analytical_field(x->1+x[1]*x[2],omega)
    l = v -> GT.∫(x->f(x)*v(x),GT.measure(omega,4)) + GT.∫(x->2v(x),GT.measure(subset,4)) +
        GT.∫(x->v(x),GT.measure(empty,2))
    expected = GT.assemble_vector(l,Float64,V)
    b,cache = GT.assemble_vector(l,Float64,V;execution=GT.CUDAExecution(),reuse=Val(true))
    @test length(cache.loops) == 3
    @test Array(b) ≈ expected rtol=1e-12
    GT.update_vector!(b,cache)
    @test Array(b) ≈ expected rtol=1e-12
end

# Poisson equation with strong Dirichlet conditions: A x = b - Ad xd.
@testset "CUDA Poisson system with strong Dirichlet conditions" begin
    for (dim,simplexify) in ((2,true),(3,false)), k in 1:3
        mesh = sheared_mesh(dim,3,simplexify)
        omega = GT.interior(mesh)
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k;dirichlet_boundary=GT.boundary(mesh))
        f = GT.analytical_field(x->sin(x[1])+sum(x),omega)
        a = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x),measure)
        l = v -> GT.∫(x->f(x)*v(x),measure)
        A,Ad,b = GT.assemble_matrix_and_vector_with_free_and_dirichlet_columns(a,l,Float64,V,V)
        execution = GT.CUDAExecution()
        dA,dAd,db,cache = GT.assemble_matrix_and_vector_with_free_and_dirichlet_columns(a,l,Float64,V,V;
            execution,reuse=Val(true))
        @test db isa CuVector{Float64}
        @test length(db) == GT.num_free_dofs(V)
        for _ in 1:2
            @test SparseMatrixCSC(dA) ≈ A rtol=1e-11
            @test SparseMatrixCSC(dAd) ≈ Ad rtol=1e-11
            @test Array(db) ≈ b rtol=1e-11
            fill!(db,NaN)
            GT.update_matrix_and_vector_with_free_and_dirichlet_columns!(dA,dAd,db,cache)
        end
        # One kernel fills both matrices, whose values are views of one array.
        kernel = only(cache.matrix_cache.loops)
        values = GT.element_csc_matrix_storage(kernel.argument.allocation).nzval
        @test values isa CuVector{Float64} && length(values) == nnz(A)+nnz(Ad)
        @test pointer(nonzeros(dA)) == pointer(values)
        @test pointer(nonzeros(dAd)) == pointer(values,nnz(A)+1)
        if k == 2 # The right-hand side b - Ad*xd is computed on the device.
            uhd = GT.zero_dirichlet_field(Float64,V)
            GT.interpolate_dirichlet!(f,uhd)
            problem = GT.PartitionedSolvers_linear_problem(uhd,a,l;execution)
            @test GT.PS.rhs(problem) isa CuVector{Float64} && GT.PS.solution(problem) isa CuVector{Float64}
            @test Array(GT.PS.rhs(problem)) ≈ b-Ad*GT.dirichlet_values(uhd) rtol=1e-11
            @test norm(Ad*GT.dirichlet_values(uhd)) > 1e-3*norm(b)
            @test SparseMatrixCSC(GT.PS.matrix(problem)) ≈ A rtol=1e-11
        end
        # The rows of the Dirichlet DOFs.
        bd = GT.assemble_vector(l,Float64,V;free_or_dirichlet=GT.DIRICHLET)
        dbd = GT.assemble_vector(l,Float64,V;free_or_dirichlet=GT.DIRICHLET,execution)
        @test length(dbd) == GT.num_dirichlet_dofs(V)
        @test Array(dbd) ≈ bd rtol=1e-11
    end
end

@testset "CUDA free and Dirichlet columns" begin
    mesh = sheared_mesh(2,3,false)
    GT.group_faces(mesh,2)["subset"] = Int32[6,2]
    omega,gamma = GT.interior(mesh),GT.boundary(mesh)
    measure,subset = GT.measure(omega,4),GT.measure(GT.interior(mesh;group_names=["subset"]),4)
    jac = ForwardDiff.jacobian
    U = GT.lagrange_space(omega,2;tensor_size=Val((2,)),dirichlet_boundary=gamma)
    X = GT.cartesian_product(U,GT.lagrange_space(omega,1))
    V = GT.lagrange_space(omega,2)
    stokes((u,p),(v,q)) = GT.∫(x->jac(v,x)⋅jac(u,x)-tr(jac(v,x))*p(x)+2q(x)*tr(jac(u,x)),measure)
    domains(u,v) = GT.∫(x->∇(u,x)⋅∇(v,x),measure) + GT.∫(x->u(x)*v(x),subset)
    # Two fields, one without Dirichlet DOFs; several domains; no Dirichlet DOFs at all.
    for (space,a) in ((X,stokes),(GT.lagrange_space(omega,2;dirichlet_boundary=gamma),domains),(V,domains))
        A,Ad = GT.assemble_matrix_with_free_and_dirichlet_columns(a,Float64,space,space)
        dA,dAd,cache = GT.assemble_matrix_with_free_and_dirichlet_columns(a,Float64,space,space;
            execution=GT.CUDAExecution(),reuse=Val(true))
        for _ in 1:2
            @test size(dA) == size(A) && size(dAd) == size(Ad)
            @test SparseMatrixCSC(dA) ≈ A rtol=1e-11
            @test Array(nonzeros(dAd)) ≈ nonzeros(Ad) rtol=1e-11
            fill!(nonzeros(dA),NaN)
            fill!(nonzeros(dAd),NaN)
            GT.update_matrix_with_free_and_dirichlet_columns!(dA,dAd,cache)
        end
    end
    coo = (;matrix=GT.monolithic_assembly(GT.coo_assembly()))
    @test_throws ArgumentError GT.assemble_matrix_with_free_and_dirichlet_columns(domains,Float64,V,V;
        execution=GT.CUDAExecution(),assembly_method=coo)
end

@testset "CUDA indexed arguments and plain values" begin
    omega = GT.interior(sheared_mesh(3,2,false))
    measure = GT.measure(omega,4)
    V = GT.lagrange_space(omega,2;tensor_size=Val((3,)))
    jac = ForwardDiff.jacobian
    f = GT.analytical_field(x->SVector(1+x[2],x[1]*x[3],2-x[3]),omega)
    c,c2 = SVector(1.0,2.0,3.0),SVector(0.5,-1.0,4.0)
    execution = GT.CUDAExecution()
    l(v) = GT.∫(x->v(x)[2]*x[1]+f(x)[1]*jac(v,x)[1,3]+c⋅v(x)+(1+x[2])*(f(x)-c)⋅v(x),measure)
    @test Array(GT.assemble_vector(l,Float64,V;execution)) ≈ GT.assemble_vector(l,Float64,V) rtol=1e-12
    a(u,v) = GT.∫(x->u(x)[1]*v(x)[3]*x[2]+jac(u,x)[1,2]*(c⋅v(x)),measure)
    @test SparseMatrixCSC(GT.assemble_matrix(a,Float64,V,V;execution)) ≈ GT.assemble_matrix(a,Float64,V,V) rtol=1e-12
    for (parameter,parameter2) in ((c,c2),(GT.parameter(c),GT.parameter(c2)))
        b,cache = GT.assemble_vector(v->GT.∫(x->parameter⋅v(x),measure),Float64,V;
            execution,parameters=(parameter,),reuse=Val(true))
        @test Array(b) ≈ GT.assemble_vector(v->GT.∫(x->c⋅v(x),measure),Float64,V) rtol=1e-12
        GT.update_vector!(b,cache;parameters=(parameter2,))
        @test Array(b) ≈ GT.assemble_vector(v->GT.∫(x->c2⋅v(x),measure),Float64,V) rtol=1e-12
    end
    q = GT.uniform_quantity(c)
    @test_throws ArgumentError GT.assemble_vector(v->GT.∫(x->q⋅v(x),measure),Float64,V;execution,parameters=(q,))
end

@testset "CUDA parameters equal to other values of the form" begin
    # As in compiler_tests.jl: an integer equal to a literal of the compiler (field and face
    # numbers), and two parameters with the same value.
    mesh = sheared_mesh(2,3,false)
    omega = GT.interior(mesh)
    measure = GT.measure(omega,2)
    skeleton_measure = GT.measure(GT.skeleton(mesh),2)
    V = GT.lagrange_space(omega,1)
    volume(s,t) = (u,v)->GT.∫(x->s*(u(x)*v(x))+t*(∇(u,x)⋅∇(v,x)),measure)
    skeleton(s,t) = (u,v)->GT.∫(x->s*(u[1](x)*v[2](x))+t*(u[2](x)*v[2](x)),skeleton_measure)
    P = GT.parameter
    for form in (volume,skeleton), (p,q) in (((1,2),(5,7)),((P(1.0),P(1.0)),(P(3.0),P(5.0))))
        A,cache = GT.assemble_matrix(form(p...),Float64,V,V;execution=GT.CUDAExecution(),parameters=p,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ GT.assemble_matrix(form(p...),Float64,V,V) rtol=1e-12
        GT.update_matrix!(A,cache;parameters=q)
        @test SparseMatrixCSC(A) ≈ GT.assemble_matrix(form(q...),Float64,V,V) rtol=1e-12
    end
end

@testset "CUDA components and fields without contributions" begin
    # Element vectors of the contributing components only, with strided positions.
    mesh = sheared_mesh(3,2,false)
    omega = GT.interior(mesh)
    measure = GT.measure(omega,4)
    skeleton_measure = GT.measure(GT.skeleton(mesh),4)
    space(k) = GT.lagrange_space(omega,k;tensor_size=Val((3,)),dirichlet_boundary=GT.boundary(mesh))
    X = GT.cartesian_product(space(2),GT.lagrange_space(omega,1))
    s = GT.analytical_field(x->1+x[1]*x[2],omega)
    for (l,V) in (
            (v->GT.∫(x->s(x)*v(x)[2],measure), space(1)), # nodes unrolled
            (v->GT.∫(x->s(x)*v(x)[2],measure), space(2)),
            (v->GT.∫(x->s(x)*(v(x)[1]+v(x)[2]),measure), space(2)), # one shared vector
            (v->GT.∫(x->v(x)[1]+s(x)*v(x)[3],measure), space(3)),
            (v->GT.∫(x->0*v(x)[1],measure), space(1)),
            (v->GT.∫(x->v[2](x)[1]-v[1](x)[2],skeleton_measure), space(1)),
            (((v,q),)->GT.∫(x->v(x)[3]+s(x)*q(x),measure), X),
            (((v,q),)->GT.∫(x->s(x)*q(x),measure), X))
        expected = GT.assemble_vector(l,Float64,V)
        b,cache = GT.assemble_vector(l,Float64,V;execution=GT.CUDAExecution(),reuse=Val(true))
        @test Array(b) ≈ expected rtol=1e-12
        GT.update_vector!(b,cache)
        @test Array(b) ≈ expected rtol=1e-12
    end
end

# Interpolated fields as coefficients. They are polynomials of their spaces, so the same
# form with analytical fields, assembled on the CPU, is the reference.
@testset "CUDA load vectors with discrete fields" begin
    J = ForwardDiff.jacobian
    mesh = sheared_mesh(2,4,false)
    GT.group_faces(mesh,2)["half"] = Int32.(1:8)
    Ω,Ωh,Γ = GT.interior(mesh),GT.interior(mesh;group_names=["half"]),GT.boundary(mesh)
    GT.group_interior_faces!(mesh;group_name="interior faces")
    Λ = GT.skeleton(mesh;group_names=["interior faces"])
    dΩ,dΩh,dΓ,dΛ = GT.measure(Ω,4),GT.measure(Ωh,4),GT.measure(Γ,4),GT.measure(Λ,4)
    n = GT.unit_normal(mesh,1)
    u_(x) = SVector(x[1]^2+x[2],x[1]*x[2]-1)
    p_(x) = 1+2sum(x)
    u,Du,p,Dp = map(f->GT.analytical_field(f,Ω),(u_,x->J(u_,x),p_,x->∇(p_,x)))
    V = GT.lagrange_space(Ω,2;tensor_size=Val((2,)),dirichlet_boundary=Γ)
    Q,Qd = GT.lagrange_space(Ω,1),GT.lagrange_space(Ω,1;continuous=Val(false))
    M,Qh = GT.lagrange_space(Γ,1),GT.lagrange_space(Ωh,1)
    X = GT.lagrange_space(Ω,2;tensor_size=Val((2,)))×Q
    # The fields of a product space, a multiplier and a field on a part of the cells.
    xh = GT.zero_field(Float64,V×Q)
    uh,ph = xh
    GT.interpolate!(u,GT.field(xh,1))
    GT.interpolate!(p,GT.field(xh,2))
    pd,ph_half = GT.interpolate(p,Qd),GT.interpolate(GT.analytical_field(p_,Ωh),Qh)
    ph_half = GT.discrete_field(Qh,view(GT.free_values(ph_half),:),view(GT.dirichlet_values(ph_half),:))
    mh = GT.interpolate(GT.analytical_field(p_,Γ),M)
    residual(u,Du,p) = ((v,q),) -> GT.∫(x->Du(x)⋅J(v,x)+(Du(x)*u(x))⋅v(x)-p(x)*tr(J(v,x))+q(x)*tr(Du(x)),dΩ)
    boundary(u,Dp,m) = ((v,q),) -> GT.∫(x->m(x)*(v(x)⋅n(x))+(n(x)⋅Dp(x)+u(x)⋅n(x))*q(x),dΓ)
    jumps(mean,flux) = q -> GT.∫(x->(mean(x)+flux(x))*(q[1](x)-q[2](x)),dΛ)
    for (l,l_ref,space) in (
            (residual(uh,x->J(uh,x),ph), residual(u,Du,p), X),
            (boundary(uh,x->∇(ph,x),mh), boundary(u,Dp,p), X),
            (jumps(x->(pd[1](x)+pd[2](x))/2,x->(∇(pd[1],x)+∇(pd[2],x))⋅n[1](x)/2),
                jumps(p,x->Dp(x)⋅n[1](x)), Qd),
            (q->GT.∫(x->ph_half(x)*q(x),dΩh), q->GT.∫(x->p(x)*q(x),dΩh), Q))
        expected = GT.assemble_vector(l_ref,Float64,space)
        b,cache = GT.assemble_vector(l,Float64,space;execution=GT.CUDAExecution(),reuse=Val(true))
        @test Array(b) ≈ expected rtol=1e-11
        fill!(b,NaN)
        @test GT.update_vector!(b,cache;parameters=()) === b
        @test Array(b) ≈ expected rtol=1e-11
    end
    # Values on the device are read in place: an update uses their current values.
    free = CuArray(GT.free_values(pd))
    pc = GT.discrete_field(Qd,free,CuArray(GT.dirichlet_values(pd)))
    b,cache = GT.assemble_vector(q->GT.∫(x->pc(x)*q(x),dΩ),Float64,Q;
        execution=GT.CUDAExecution(),reuse=Val(true))
    expected = GT.assemble_vector(q->GT.∫(x->p(x)*q(x),dΩ),Float64,Q)
    @test Array(b) ≈ expected rtol=1e-12
    free .*= 3
    GT.update_vector!(b,cache;parameters=())
    @test Array(b) ≈ 3expected rtol=1e-12
end

# Residuals of discontinuous spaces: volume, boundary and skeleton kernels in one update. The
# serial assembly is the reference (dg_assembly_tests.jl checks it independently).
@testset "CUDA DG residuals" begin
    jump(u,n,x) = u[1](x)*n[1](x)+u[2](x)*n[2](x)
    mean(f,u,x) = 0.5*(f(u[1],x)+f(u[2],x))
    d(u,x) = u[1](x)-u[2](x)
    values(V,f) = f.(1.0:GT.num_free_dofs(V))
    for (dim,simplexify,k) in ((2,false,2),(2,true,2),(3,false,1))
        mesh = sheared_mesh(dim,3,simplexify)
        GT.group_interior_faces!(mesh;group_name="interior faces")
        Ω,Γ,Λ = GT.interior(mesh),GT.boundary(mesh),GT.skeleton(mesh;group_names=["interior faces"])
        dΩ,dΓ,dΛ = GT.measure(Ω,2k),GT.measure(Γ,2k),GT.measure(Λ,2k)
        n,h_Γ,h_Λ = GT.unit_normal(mesh,dim-1),GT.face_diameter_field(Γ),GT.face_diameter_field(Λ)
        β = SVector(ntuple(i->isodd(i) ? 1.0 : -0.4,dim))
        g = GT.analytical_field(x->1+x[1]-x[2]^2,Ω)
        V = GT.lagrange_space(Ω,k;continuous=Val(false))
        penalty(u,v) = GT.∫(x->∇(u,x)⋅∇(v,x)-g(x)*v(x),dΩ) +
            GT.∫(x->(20/h_Γ(x))*(u(x)-g(x))*v(x)-v(x)*(n(x)⋅∇(u,x))-(n(x)⋅∇(v,x))*(u(x)-g(x)),dΓ) +
            GT.∫(x->(20/h_Λ(x))*(jump(v,n,x)⋅jump(u,n,x))-jump(v,n,x)⋅mean(∇,u,x)-mean(∇,v,x)⋅jump(u,n,x),dΛ)
        upwind(u,v) = GT.∫(x->-u(x)*(β⋅∇(v,x)),dΩ) + GT.∫(x->max(β⋅n(x),0.0)*u(x)*v(x),dΓ) +
            GT.∫(x->(β⋅n[1](x))*ifelse(β⋅n[1](x) > 0,u[1](x),u[2](x))*d(v,x),dΛ)
        for residual in (penalty,upwind)
            uh = GT.discrete_field(V,CuArray(values(V,sin)),CUDA.zeros(Float64,0))
            b,cache = GT.assemble_vector(v->residual(uh,v),Float64,V;
                execution=GT.CUDAExecution(),reuse=Val(true),parameters=(uh,))
            @test length(cache.loops) == 3
            for f in (sin,cos)
                host = GT.discrete_field(V,values(V,f),Float64[])
                fill!(b,NaN)
                GT.update_vector!(b,cache;parameters=(GT.discrete_field(V,CuArray(values(V,f)),CUDA.zeros(Float64,0)),))
                @test Array(b) ≈ GT.assemble_vector(v->residual(host,v),Float64,V) rtol=1e-11
            end
        end
    end
end

@testset "CUDA load vectors of several fields" begin
    J = ForwardDiff.jacobian
    for simplexify in (false,true)
        mesh = sheared_mesh(2,4,simplexify)
        Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
        dΩ,dΓ = GT.measure(Ω,4),GT.measure(Γ,4)
        n = GT.unit_normal(mesh,1)
        f = GT.analytical_field(x->SVector(1+x[1]*x[2],x[1]),Ω)
        g = GT.analytical_field(x->x[1]-2x[2],Ω)
        V = GT.lagrange_space(Ω,2;tensor_size=Val((2,)),dirichlet_boundary=Γ)
        Q,P,M = GT.lagrange_space(Ω,1),GT.lagrange_space(Ω,0;continuous=Val(false)),GT.lagrange_space(Γ,1)
        S,R = GT.lagrange_space(Ω,1;tensor_size=Val((2,2))),GT.raviart_thomas_space(Ω,0)
        dot2(f,v) = x->f(x)⋅v(x)
        for (l,space) in (
                (((v,q),)->GT.∫(x->f(x)⋅v(x)+g(x)*q(x)+tr(J(v,x)),dΩ), V×Q),
                (((v,q),)->GT.∫(x->f(x)⋅v(x)+g(x)*q(x),dΩ)+GT.∫(x->g(x)*(v(x)⋅n(x))-q(x),dΓ), V×Q),
                (((v,q,r),)->GT.∫(x->f(x)⋅v(x)+g(x)*q(x)+g(x)*r(x),dΩ), GT.cartesian_product(V,Q,Q)),
                (((v,m),)->GT.∫(dot2(f,v),dΩ)+GT.∫(x->g(x)*m(x),dΓ), V×M),
                (((s,v),)->GT.∫(x->g(x)*s(x)[1,2]+tr(s(x))+f(x)⋅v(x),dΩ), S×V),
                (((r,p),)->GT.∫(x->f(x)⋅r(x)+tr(J(r,x))+g(x)*p(x),dΩ), R×P))
            expected = GT.assemble_vector(l,Float64,space)
            b,cache = GT.assemble_vector(l,Float64,space;execution=GT.CUDAExecution(),reuse=Val(true))
            @test Array(b) ≈ expected rtol=1e-11
            fill!(b,NaN)
            GT.update_vector!(b,cache;parameters=())
            @test Array(b) ≈ expected rtol=1e-11
        end
    end
end

@testset "CUDA assembly with fields as parameters" begin
    J = ForwardDiff.jacobian
    execution = GT.CUDAExecution()
    mesh = sheared_mesh(2,4,false)
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    dΩ = GT.measure(Ω,4)
    V = GT.lagrange_space(Ω,2;dirichlet_boundary=Γ)
    field(s) = GT.interpolate(GT.analytical_field(x->s+x[1]*x[2]*s^2,Ω),V)
    w1,w2,other = field(1.0),field(-2.0),GT.zero_field(Float64,GT.lagrange_space(Ω,2))
    l(w,c) = v -> GT.∫(x->c*w(x)*v(x)+∇(w,x)⋅∇(v,x),dΩ)
    expected(w,c) = GT.assemble_vector(l(w,c),Float64,V)
    b,cache = GT.assemble_vector(l(w1,2.0),Float64,V;parameters=(w1,2.0),reuse=Val(true),execution)
    @test Array(b) ≈ expected(w1,2.0)
    @test Array(GT.update_vector!(b,cache;parameters=(w2,3.5))) ≈ expected(w2,3.5)
    # Host values are read again in every update; device values are read in place.
    GT.free_values(w1) .*= 3
    GT.dirichlet_values(w1) .+= 1
    @test Array(GT.update_vector!(b,cache;parameters=(w1,2.0))) ≈ expected(w1,2.0)
    device = GT.discrete_field(V,CuArray(GT.free_values(w2)),CuArray(GT.dirichlet_values(w2)))
    @test Array(GT.update_vector!(b,cache;parameters=(device,2.0))) ≈ expected(w2,2.0)
    GT.update_vector!(b,cache;parameters=(w1,2.0))
    @test Array(GT.free_values(device)) == GT.free_values(w2)
    @test_throws ArgumentError GT.update_vector!(b,cache;parameters=(other,2.0))
    @test_throws ArgumentError GT.update_vector!(b,cache;parameters=(2.0,2.0))
    # Nonlinear problem on the device with a multi-field solution.
    X = GT.lagrange_space(Ω,2;tensor_size=Val((2,)),dirichlet_boundary=Γ)×GT.lagrange_space(Ω,1)
    residual(xh) = ((u,p) = xh; ((v,q),) -> GT.∫(x->J(u,x)⋅J(v,x)+(J(u,x)*u(x))⋅v(x)-p(x)*tr(J(v,x))+q(x)*tr(J(u,x)),dΩ))
    jacobian(xh) = ((u,p) = xh; ((du,dp),(v,q)) -> GT.∫(x->J(du,x)⋅J(v,x)+(J(u,x)*du(x)+J(du,x)*u(x))⋅v(x)-
        dp(x)*tr(J(v,x))+q(x)*tr(J(du,x)),dΩ))
    xh = GT.zero_field(Float64,X)
    problem = GT.PartitionedSolvers_nonlinear_problem(xh,residual,jacobian;execution)
    x = sin.(1.0:length(GT.free_dofs(X)))
    copyto!(GT.PS.solution(problem),x)
    # The Dirichlet values are read from the host field in every update; its free values
    # belong to the solution vector on the device and are left as they are.
    GT.dirichlet_values(GT.field(xh,1)) .= 0.5
    problem = GT.nonlinear_problem_update(problem)
    @test all(iszero,GT.free_values(xh))
    r,A = GT.PS.residual(problem),GT.PS.jacobian(problem)
    @test r isa CuArray && A isa CUDA.CUSPARSE.CuSparseMatrixCSC
    @test GT.solution_field!(xh,problem) === xh
    @test collect(GT.free_values(xh)) == x
    A_cpu = GT.assemble_matrix(jacobian(xh),Float64,X,X)
    @test Array(r) ≈ GT.assemble_vector(residual(xh),Float64,X)
    @test norm(SparseMatrixCSC(A)-A_cpu) < 1e-11*norm(A_cpu)
    # The values are in the parameter buffers that the matrix and the vector share.
    (;uh,cache) = GT.PS.workspace(problem)
    buffers = cache.vector_cache.parameter_buffers
    @test cache.matrix_cache.parameter_buffers === buffers
    @test all(i -> GT.free_values(GT.field(uh,i)) === buffers[i][1],1:2)
    # A field with device values is used as it is.
    device_values(values) = GT.BVector(map(CuArray,collect(GT.blocks(values))))
    dxh = GT.discrete_field(X,device_values(GT.free_values(xh)),device_values(GT.dirichlet_values(xh)))
    problem = GT.PartitionedSolvers_nonlinear_problem(dxh,residual,jacobian;execution)
    @test GT.PS.workspace(problem).uh === dxh
    problem = GT.PS.update(problem,solution=GT.PS.solution(problem))
    @test Array(GT.PS.residual(problem)) ≈ Array(r)
end

@testset "CUDA joint assembly of matrix and vector" begin
    execution = GT.CUDAExecution()
    mesh = sheared_mesh(2,4,false)
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    dΩ,dΓ = GT.measure(Ω,4),GT.measure(Γ,4)
    V = GT.lagrange_space(Ω,2;dirichlet_boundary=Γ)
    field(s) = GT.interpolate(GT.analytical_field(x->s+x[1]*x[2]*s^2,Ω),V)
    w1,w2 = field(1.0),field(-2.0)
    a(w) = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x)+3*w(x)^2*u(x)*v(x),dΩ) + GT.∫(x->u(x)*v(x),dΓ)
    l(w) = v -> GT.∫(x->∇(w,x)⋅∇(v,x)+w(x)^3*v(x),dΩ) + GT.∫(x->w(x)*v(x),dΓ)
    matrix(w) = GT.assemble_matrix(a(w),Float64,V,V)
    vector(w) = GT.assemble_vector(l(w),Float64,V)
    A,b,cache = GT.assemble_matrix_and_vector(a(w1),l(w1),Float64,V,V;
        parameters=(w1,),reuse=Val(true),execution)
    (;matrix_cache,vector_cache) = cache
    check(wA,wb) = SparseMatrixCSC(A) ≈ matrix(wA) && Array(b) ≈ vector(wb)
    @test check(w1,w1)
    GT.update_matrix_and_vector!(A,b,cache;parameters=(w2,))
    @test check(w2,w2)
    GT.update_vector!(b,vector_cache;parameters=(w1,))
    @test check(w2,w1)
    GT.update_matrix!(A,matrix_cache;parameters=(w1,))
    GT.update_vector!(b,vector_cache;parameters=(w2,))
    @test check(w1,w2)
    # The integration data of both kernels of a domain are the same device arrays.
    device_arrays(runner) = Set(pointer(x) for x in runner.data if x isa CuArray && !isempty(x))
    for (matrix_kernel,vector_kernel) in zip(matrix_cache.loops,vector_cache.loops)
        @test !isempty(intersect(device_arrays(matrix_kernel),device_arrays(vector_kernel)))
    end
    # Tables that depend on a parameter are filled on the host in every update.
    c1,c2 = 2.0,-0.5
    ac(c) = (u,v) -> GT.∫(x->c*u(x)*v(x),dΩ)
    lc(c) = v -> GT.∫(x->c*v(x),dΩ)
    A,b,cache = GT.assemble_matrix_and_vector(ac(c1),lc(c1),Float64,V,V;
        parameters=(c1,),reuse=Val(true),execution)
    @test only(cache.matrix_cache.loops).refresh !== nothing
    for c in (c2,c1)
        GT.update_matrix_and_vector!(A,b,cache;parameters=(c,))
        @test SparseMatrixCSC(A) ≈ GT.assemble_matrix(ac(c),Float64,V,V)
        @test Array(b) ≈ GT.assemble_vector(lc(c),Float64,V)
        GT.update_vector!(b,cache.vector_cache;parameters=(2c,))
        @test Array(b) ≈ GT.assemble_vector(lc(2c),Float64,V)
    end
end

end # module
