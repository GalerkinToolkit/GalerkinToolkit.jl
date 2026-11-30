module DGAssemblyTests

using Test
using LinearAlgebra
import ForwardDiff
import GalerkinToolkit as GT

const ∇ = ForwardDiff.gradient

# Independent reference for the interior-penalty boundary and skeleton terms,
# assembled with the legacy accessors (the generated kernels use plain arrays).
function sipg_faces_reference(V,measure,h,γ;skeleton)
    n = GT.num_free_dofs(V)
    A = zeros(n,n)
    domain = GT.domain(measure)
    sides = skeleton ? (1,2) : (nothing,)
    values = GT.shape_function_accessor(GT.value,V,measure)
    gradients = GT.shape_function_accessor(∇,V,measure)
    normals = GT.unit_normal_accessor(measure)
    weights = GT.weight_accessor(measure)
    npoints = GT.num_points_accessor(measure)
    dofs = GT.dofs_accessor(V,domain)
    for face in 1:GT.num_faces(domain), point in 1:npoints(face)
        w = weights(face)(point)
        penalty = γ/h[face]
        for si in sides, sj in sides
            rows,columns = dofs(face,si),dofs(face,sj)
            vi,gi = values(face,si)(point),gradients(face,si)(point)
            uj,gj = values(face,sj)(point),gradients(face,sj)(point)
            ni,nj = normals(face,si)(point),normals(face,sj)(point)
            for (j,col) in enumerate(columns), (i,row) in enumerate(rows)
                if skeleton
                    jv,ju = vi(i)*ni,uj(j)*nj
                    value = penalty*(jv⋅ju) - jv⋅(0.5*gj(j)) - (0.5*gi(i))⋅ju
                else
                    value = penalty*vi(i)*uj(j) - vi(i)*(ni⋅gj(j)) - (ni⋅gi(i))*uj(j)
                end
                A[row,col] += value*w
            end
        end
    end
    A
end

update_bytes(A,cache) = @allocated GT.update_matrix!(A,cache;parameters=())

@testset "Generated DG boundary and skeleton assembly" begin
    for (D,cells) in ((2,(3,2)),(3,(2,2,2))), k in (1,2)
        box = ntuple(i->isodd(i) ? 0.0 : 1.0,2D)
        mesh = GT.cartesian_mesh(box,cells;simplexify=false)
        # Warp the nodes so that cell Jacobians and normals vary over the faces.
        mesh = GT.replace_node_coordinates(mesh,map(GT.node_coordinates(mesh)) do x
            x + 0.05*sin(π*x[1])*sin(π*x[2])*ones(typeof(x))
        end)
        Ω = GT.interior(mesh)
        Γ = GT.boundary(mesh)
        GT.group_interior_faces!(mesh;group_name="__INTERIOR_FACES__")
        Λ = GT.skeleton(mesh;group_names=["__INTERIOR_FACES__"])
        degree = 2k
        γ = 4.0*k*(k+1)
        dΩ,dΓ,dΛ = GT.measure(Ω,degree),GT.measure(Γ,degree),GT.measure(Λ,degree)
        n_Γ = GT.unit_normal(mesh,D-1)
        n_Λ = GT.unit_normal(mesh,D-1)
        h_Γ,h_Λ = GT.face_diameter_field(Γ),GT.face_diameter_field(Λ)
        V = GT.lagrange_space(Ω,k;continuous=Val(false))
        mean(f,u,x) = 0.5*(f(u[1],x)+f(u[2],x))
        jump(u,n,x) = u[2](x)*n[2](x) + u[1](x)*n[1](x)
        a_Γ = (u,v) -> GT.∫(x -> (γ/h_Γ(x))*v(x)*u(x)-v(x)*n_Γ(x)⋅∇(u,x)-n_Γ(x)⋅∇(v,x)*u(x),dΓ)
        a_Λ = (u,v) -> GT.∫(x -> (γ/h_Λ(x))*jump(v,n_Λ,x)⋅jump(u,n_Λ,x)-
            jump(v,n_Λ,x)⋅mean(∇,u,x)-mean(∇,v,x)⋅jump(u,n_Λ,x),dΛ)
        a = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x),dΩ) + a_Γ(u,v) + a_Λ(u,v)

        expected_Γ = sipg_faces_reference(V,dΓ,GT.face_diameter(Γ),γ;skeleton=false)
        expected_Λ = sipg_faces_reference(V,dΛ,GT.face_diameter(Λ),γ;skeleton=true)
        @test Matrix(GT.assemble_matrix(a_Γ,Float64,V,V)) ≈ expected_Γ rtol=1e-12 atol=1e-12
        @test Matrix(GT.assemble_matrix(a_Λ,Float64,V,V)) ≈ expected_Λ rtol=1e-12 atol=1e-12

        expected = GT.assemble_matrix((u,v)->GT.∫(x->∇(u,x)⋅∇(v,x),dΩ),Float64,V,V) + expected_Γ + expected_Λ
        @test Matrix(expected) ≈ Matrix(expected)' rtol=1e-12 atol=1e-12 # SIPG is symmetric
        coo = (;matrix=GT.monolithic_assembly(GT.coo_assembly()))
        @test Matrix(GT.assemble_matrix(a,Float64,V,V;assembly_method=coo)) ≈ expected rtol=1e-12 atol=1e-12
        for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=3))
            A,cache = GT.assemble_matrix(a,Float64,V,V;reuse=Val(true),execution)
            @test length(cache.loops) == 3
            @test Matrix(A) ≈ expected rtol=1e-12 atol=1e-12
            GT.update_matrix!(A,cache)
            @test Matrix(A) ≈ expected rtol=1e-12 atol=1e-12
            if execution isa GT.SerialExecution
                update_bytes(A,cache)
                @test update_bytes(A,cache) == 0
            end
        end
    end
end

@testset "Face-constant fields are per-face values" begin
    mesh = GT.cartesian_mesh((0,1,0,1),(3,2);simplexify=false)
    Γ = GT.boundary(mesh)
    dΓ = GT.measure(Γ,2)
    h = GT.face_diameter_field(Γ)
    # At an integration point the field is the value of the integration face: it
    # depends on neither the point nor a separate face lookup.
    x = GT.coordinate_quantity(dΓ)
    term = GT.optimize(GT.term(h(x),GT.QuantityOptions(Γ,GT.index(Val(0)))))
    @test term isa GT.FaceValueTerm
    # On segments the face diameter is the face length, so ∫_Γ h = Σ_f h_f^2.
    @test sum(GT.∫(x->h(x),dΓ)) ≈ sum(abs2,GT.face_diameter(Γ))
    # Used as a function (here differentiated), the field is constant on each face.
    @test sum(GT.∫(x->norm(ForwardDiff.gradient(h,x)),dΓ)) == 0
end

end # module
