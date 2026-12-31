module CUDANedelecTests

using Test, CUDA, LinearAlgebra, SparseArrays, StaticArrays
import ForwardDiff
import GalerkinToolkit as GT

const CuSparseCSC = Base.get_extension(GT,:GalerkinToolkitCUDAExt).CuSparseMatrixCSC
const assembly_method = (;matrix=GT.element_csc_assembly())
CUDA.allowscalar(false)

curl(J::SMatrix{3,3}) = SVector(J[3,2]-J[2,3],J[1,3]-J[3,1],J[2,1]-J[1,2])
curl(J::SMatrix{2,2}) = J[2,1]-J[1,2]

@testset "Generated CUDA Nédélec matrices" begin
    for dim in (2,3), dirichlet in (false,true), k in (0,1,2)
        cells = dim == 3 ? (3,3,2) : (4,3)
        mesh = GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2dim),cells;simplexify=true)
        mesh = GT.replace_node_coordinates(mesh,
            [SVector{dim}(ntuple(i->1.2x[i]+0.1(sum(x)-x[i]),dim)) for x in GT.node_coordinates(mesh)])
        omega = GT.interior(mesh)
        V = dirichlet ? GT.nedelec_space(omega,k;dirichlet_boundary=GT.boundary(mesh)) :
            GT.nedelec_space(omega,k)
        measure = GT.measure(omega,2k+2)
        # curl-curl plus a parameterized mass term; the CPU references are fresh forms with the scale baked in.
        form(scale) = (u,v)->GT.∫(x->dot(GT.call(curl,ForwardDiff.jacobian(u,x)),GT.call(curl,ForwardDiff.jacobian(v,x)))+
            scale*dot(u(x),v(x)),measure)
        scale = 1.25
        a = form(scale)
        expected = GT.assemble_matrix(a,Float64,V,V;assembly_method)
        execution = GT.CUDAExecution()
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution,assembly_method,parameters=(scale,),reuse=Val(true))
        @test A isa CuSparseCSC
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
        @test isbitstype(typeof(CUDA.cudaconvert(only(cache.loops).data)))
        for factor in (3.0,0.0)
            @test GT.update_matrix!(A,cache;parameters=(factor,)) === A
            reference = GT.assemble_matrix(form(factor),Float64,V,V;assembly_method)
            @test SparseMatrixCSC(A) ≈ reference rtol=2e-11 atol=1e-12
        end
    end
end

@testset "Generated CUDA Nédélec mass matrix in single and double precision" for k in (0,1)
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=true)
    omega = GT.interior(mesh)
    V = GT.nedelec_space(omega,k)
    measure = GT.measure(omega,2k+2)
    a = (u,v)->GT.∫(x->dot(u(x),v(x)),measure)
    for T in (Float32,Float64)
        expected = GT.assemble_matrix(a,T,V,V)
        A,cache = GT.assemble_matrix(a,T,V,V;execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
        @test eltype(nonzeros(A)) == T
        @test SparseMatrixCSC(A) ≈ expected
        @test GT.update_matrix!(A,cache) === A
        @test SparseMatrixCSC(A) ≈ expected
    end
end

# Cartesian meshes have all vertices in the same order: renumber the nodes to get cells of all orientations.
# `periodic`: identify the nodes on opposite sides, in all directions.
function shuffled_mesh(cells;periodic=false)
    mesh = GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2length(cells)),cells;simplexify=true)
    p = sortperm(sin.(100 .* (1:GT.num_nodes(mesh))))
    x = GT.node_coordinates(mesh)
    node_coordinates = similar(x)
    node_coordinates[p] = x
    face_nodes = map(faces->GT.PartitionedArrays.JaggedArray([Int32.(p[nodes]) for nodes in faces]),GT.face_nodes(mesh))
    slaves,masters = Int32[],Int32[]
    if periodic
        key(y) = round.(Int,1000y)
        point_node = Dict(key(y)=>i for (i,y) in enumerate(node_coordinates))
        for (i,y) in enumerate(node_coordinates)
            all(<(0.999),y) && continue
            push!(slaves,i)
            push!(masters,point_node[key(map(c->c > 0.999 ? 0.0 : c,y))])
        end
    end
    GT.mesh(;node_coordinates,face_nodes,face_reference_id=GT.face_reference_id(mesh),
        reference_spaces=GT.reference_spaces(mesh),periodic_nodes=slaves=>masters,is_cell_complex=Val(true))
end

@testset "Generated CUDA Nédélec forms on cells of all orientations, order $k" for (cells,k) in (((4,3),1),((3,3,2),0),((3,3,2),1))
    mesh = shuffled_mesh(cells)
    D = length(cells)
    omega = GT.interior(mesh)
    V,Q = GT.nedelec_space(omega,k),GT.lagrange_space(omega,k+1)
    @test length(unique(GT.nedelec_cell_orientation(V))) == factorial(D+1)
    measure = GT.measure(omega,2k+2)
    execution = GT.CUDAExecution()
    uh = GT.zero_field(Float64,V)
    GT.free_values(uh) .= sin.(1:GT.num_free_dofs(V))
    reference = (u,v)->GT.∫(x->dot(GT.call(curl,ForwardDiff.jacobian(u,x)),GT.call(curl,ForwardDiff.jacobian(v,x)))+dot(u(x),v(x)),measure)
    operator = (u,v)->GT.∫(x->dot(GT.curl(u,x),GT.curl(v,x))+dot(u(x),v(x)),measure)
    expected = GT.assemble_matrix(reference,Float64,V,V)
    for a in (reference,operator)
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11
        @test SparseMatrixCSC(GT.update_matrix!(A,cache)) ≈ expected rtol=2e-11
    end
    # Load vectors with a discrete field, captured and as a parameter.
    l = v->GT.∫(x->dot(GT.curl(uh,x),GT.curl(v,x))+dot(uh(x),v(x)),measure)
    @test collect(GT.assemble_vector(l,Float64,V;execution)) ≈ expected*GT.free_values(uh) rtol=2e-11
    b,cache = GT.assemble_vector(l,Float64,V;execution,parameters=(uh,),reuse=Val(true))
    wh = GT.zero_field(Float64,V)
    GT.free_values(wh) .= cos.(1:GT.num_free_dofs(V))
    @test collect(GT.update_vector!(b,cache;parameters=(wh,))) ≈ expected*GT.free_values(wh) rtol=2e-11
    # Mixed Nédélec × Lagrange space.
    m = ((u,p),(v,q))->GT.∫(x->dot(GT.curl(u,x),GT.curl(v,x))+dot(ForwardDiff.gradient(p,x),v(x))+dot(u(x),ForwardDiff.gradient(q,x)),measure)
    @test SparseMatrixCSC(GT.assemble_matrix(m,Float64,V×Q,V×Q;execution)) ≈ SparseMatrixCSC(GT.assemble_matrix(m,Float64,V×Q,V×Q)) rtol=2e-11
end

@testset "Generated CUDA Nédélec traces from cells of all orientations, order $k" for (cells,k) in (((4,3),1),((3,3,2),0),((3,3,2),1))
    mesh = shuffled_mesh(cells)
    D = length(cells)
    omega = GT.interior(mesh)
    V,Q = GT.nedelec_space(omega,k),GT.lagrange_space(omega,k+1)
    domega,dgamma,dlambda = map(domain->GT.measure(domain,2k+2),(omega,GT.boundary(mesh),GT.skeleton(mesh)))
    n = GT.unit_normal(mesh,D-1)
    execution = GT.CUDAExecution()
    boundary(u,v) = GT.∫(x->dot(GT.curl(u,x),GT.curl(v,x))+dot(u(x),v(x))-dot(n(x),u(x))*dot(n(x),v(x)),dgamma)
    skeleton(u,v) = GT.∫(x->dot(u[2](x)-u[1](x),v[2](x)-v[1](x))+dot(GT.curl(u[1],x),GT.curl(v[2],x)),dlambda)
    for a in (boundary,skeleton,(u,v)->GT.∫(x->dot(u(x),v(x)),domega)+boundary(u,v)+skeleton(u,v))
        expected = GT.assemble_matrix(a,Float64,V,V)
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11
        @test SparseMatrixCSC(GT.update_matrix!(A,cache)) ≈ expected rtol=2e-11
        @test all(loop->isbitstype(typeof(CUDA.cudaconvert(loop.data))),cache.loops)
    end
    # Load vectors with a discrete field as a parameter.
    A = GT.assemble_matrix((u,v)->boundary(u,v)+skeleton(u,v),Float64,V,V)
    uh,wh = GT.zero_field(Float64,V),GT.zero_field(Float64,V)
    GT.free_values(uh) .= sin.(1:GT.num_free_dofs(V))
    GT.free_values(wh) .= cos.(1:GT.num_free_dofs(V))
    l = v->boundary(uh,v)+skeleton(uh,v)
    b,cache = GT.assemble_vector(l,Float64,V;execution,parameters=(uh,),reuse=Val(true))
    @test collect(b) ≈ A*GT.free_values(uh) rtol=2e-11
    @test collect(GT.update_vector!(b,cache;parameters=(wh,))) ≈ A*GT.free_values(wh) rtol=2e-11
    # Mixed Nédélec × Lagrange space.
    m = ((u,p),(v,q))->GT.∫(x->dot(n(x),u(x))*q(x)+p(x)*dot(n(x),v(x)),dgamma)
    @test SparseMatrixCSC(GT.assemble_matrix(m,Float64,V×Q,V×Q;execution)) ≈ SparseMatrixCSC(GT.assemble_matrix(m,Float64,V×Q,V×Q)) rtol=2e-11
end

@testset "Generated CUDA forms on periodic spaces" for cells in ((4,3),(3,3,3))
    mesh = shuffled_mesh(cells;periodic=true)
    omega = GT.interior(mesh)
    V,Q = GT.nedelec_space(omega,1;periodic=Val(true)),GT.lagrange_space(omega,2;periodic=Val(true))
    @test GT.num_free_dofs(Q) == 2^length(cells)*prod(cells)
    measure = GT.measure(omega,4)
    execution = GT.CUDAExecution()
    a = (u,v)->GT.∫(x->dot(GT.curl(u,x),GT.curl(v,x))+dot(u(x),v(x)),measure)
    b = (p,q)->GT.∫(x->dot(ForwardDiff.gradient(p,x),ForwardDiff.gradient(q,x))+p(x)*q(x),measure)
    for (U,form) in ((V,a),(Q,b))
        expected = GT.assemble_matrix(form,Float64,U,U)
        A,cache = GT.assemble_matrix(form,Float64,U,U;execution,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11
        @test SparseMatrixCSC(GT.update_matrix!(A,cache)) ≈ expected rtol=2e-11
        uh = GT.zero_field(Float64,U)
        GT.free_values(uh) .= sin.(1:GT.num_free_dofs(U))
        @test collect(GT.assemble_vector(v->form(uh,v),Float64,U;execution)) ≈ expected*GT.free_values(uh) rtol=2e-11
    end
end

end # module
