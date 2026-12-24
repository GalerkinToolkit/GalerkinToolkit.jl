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

end # module
