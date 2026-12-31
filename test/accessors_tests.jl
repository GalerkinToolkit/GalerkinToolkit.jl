module AccessorsTests

using Test
import GalerkinToolkit as GT
using ForwardDiff
using LinearAlgebra
using StaticArrays
#using InteractiveUtils

domain = (0,1,0,1)
n = 4
cells = (n,n)
mesh = GT.cartesian_mesh(domain,cells)

Ω = GT.interior(mesh)
Γ = GT.boundary(mesh)
Λ = GT.skeleton(mesh)

k = 1
V = GT.lagrange_space(Ω,k)

dΩ = GT.measure(Ω,2*k)
dΓ = GT.measure(Γ,2*k)
dΛ = GT.measure(Λ,2*k)

D = GT.num_dims(mesh)
mesh_dΩ = GT.mesh_accessor(mesh,D,dΩ)
mesh_dΩ = GT.tabulate(GT.value,mesh_dΩ)
mesh_dΩ = GT.tabulate(ForwardDiff.gradient,mesh_dΩ)
mesh_faces = GT.each_face(mesh_dΩ)
mesh_face = mesh_faces[2]
@show GT.nodes(mesh_face)
@show GT.node_coordinates(mesh_face)
@show GT.diameter(mesh_face)
mesh_points = GT.each_point(mesh_face)
mesh_point = mesh_points[1]
@show GT.coordinate(GT.value,mesh_point)
@show GT.coordinate(ForwardDiff.jacobian,mesh_point)
@show GT.weight(mesh_point)

for mesh_face in GT.each_face(mesh_dΩ)
    GT.nodes(mesh_face)
    GT.node_coordinates(mesh_face)
    GT.num_nodes(mesh_face)
    for mesh_point in GT.each_point(mesh_face)
        GT.coordinate(mesh_point)
        GT.coordinate(GT.value,mesh_point)
        GT.coordinate(ForwardDiff.jacobian,mesh_point)
        GT.weight(mesh_point)
    end
end

mesh_dΓ = GT.mesh_accessor(mesh,D,dΓ)
mesh_dΓ = GT.tabulate(GT.value,mesh_dΓ)
mesh_dΓ = GT.tabulate(ForwardDiff.gradient,mesh_dΓ)
mesh_faces = GT.each_face(mesh_dΓ)
mesh_face = mesh_faces[2]
@show GT.nodes(mesh_face)
@show GT.node_coordinates(mesh_face)
mesh_points = GT.each_point(mesh_face)
mesh_point = mesh_points[1]
@show GT.coordinate(GT.value,mesh_point)
@show GT.coordinate(ForwardDiff.jacobian,mesh_point)
@show GT.weight(mesh_point)

for mesh_face in GT.each_face(mesh_dΓ)
    GT.nodes(mesh_face)
    GT.node_coordinates(mesh_face)
    GT.num_nodes(mesh_face)
    for mesh_point in GT.each_point(mesh_face)
        GT.coordinate(mesh_point)
        GT.coordinate(GT.value,mesh_point)
        GT.coordinate(ForwardDiff.jacobian,mesh_point)
        GT.weight(mesh_point)
    end
end

compute = (GT.unit_normal,GT.coordinate,GT.jacobian)
mesh_dΛ = GT.mesh_accessor(mesh,D,dΛ;compute)
mesh_dfaces = GT.each_face(mesh_dΛ)
mesh_dface = mesh_dfaces[2]
mesh_Dfaces = GT.each_face_around(mesh_dface)
mesh_Dface = mesh_Dfaces[2]
@show GT.nodes(mesh_Dface)
@show GT.node_coordinates(mesh_Dface)
mesh_points = GT.each_point(mesh_Dface)
mesh_point = mesh_points[1]
@show GT.coordinate(GT.value,mesh_point)
@show GT.coordinate(ForwardDiff.jacobian,mesh_point)
@show GT.weight(mesh_point)
@show GT.unit_normal(mesh_point)
@show GT.coordinate(mesh_point)
@show GT.jacobian(mesh_point)

for mesh_dface in GT.each_face(mesh_dΛ)
    for mesh_Dface in GT.each_face_around(mesh_dface)
        GT.nodes(mesh_Dface)
        GT.node_coordinates(mesh_Dface)
        GT.num_nodes(mesh_Dface)
        for mesh_point in GT.each_point(mesh_Dface)
            GT.coordinate(mesh_point)
            GT.coordinate(GT.value,mesh_point)
            GT.coordinate(ForwardDiff.jacobian,mesh_point)
            GT.weight(mesh_point)
            GT.unit_normal(mesh_point)
        end
    end
end

dΩ_faces = GT.each_face(dΩ)
dΩ_face = dΩ_faces[2]
dΩ_points = GT.each_point(dΩ_face)
dΩ_point = dΩ_points[2]
@show GT.coordinate(dΩ_point)
@show GT.weight(dΩ_point)

dΓ_faces = GT.each_face(dΓ)
dΓ_face = dΓ_faces[2]
dΓ_points = GT.each_point(dΓ_face)
dΓ_point = dΓ_points[2]
@show GT.coordinate(dΓ_point)
@show GT.weight(dΓ_point)

dΛ_dfaces = GT.each_face(dΛ)
dΛ_dface = dΛ_dfaces[2]
dΛ_points = GT.each_point(dΛ_dface)
dΛ_point = dΛ_points[2]
@show GT.coordinate(dΛ_point)
@show GT.weight(dΛ_point)

V_dΩ = GT.space_accessor(V,dΩ)
V_dΩ = GT.tabulate(GT.value,V_dΩ)
V_dΩ = GT.tabulate(ForwardDiff.gradient,V_dΩ)
V_faces = GT.each_face(V_dΩ)
V_face = V_faces[1]
V_points = GT.each_point(V_face)
V_point = V_points[1]
@show GT.shape_functions(GT.value,V_point)

uh = GT.zero_field(Float64,V)
uh_dΩ = GT.field_accessor(uh,dΩ;tabulate=(GT.value,))
uh_faces = GT.each_face(uh_dΩ)
uh_face = uh_faces[1]
uh_points = GT.each_point(uh_face)
uh_point = uh_points[1]
@show GT.field(GT.value,uh_point)

f_l_x = GT.node_coordinate_accessor(mesh,2)
@show f_l_x(2)(1)

f_refspace = GT.reference_space_accessor(mesh,2)
refspace = f_refspace(2)
@show refspace
f_nrefnodes = GT.reference_space_accessor(GT.num_nodes,mesh,2)
nrefnodes = f_nrefnodes(2)
@show nrefnodes

topo = GT.topology(mesh)
f_reftopo = GT.reference_topology_accessor(topo,2)
reftopo = f_reftopo(2)
@show reftopo
f_v = GT.reference_topology_accessor(GT.vertex_permutations,topo,1)
v = f_v(2)
@show v

# OK
#@code_warntype GT.shape_function_accessor_reference(GT.value,V,dΩ)

#@code_warntype GT.reference_spaces(V)
#@code_warntype map(GT.num_dofs,GT.reference_spaces(V))
#@code_warntype GT.num_dofs_accessor_interior(V,Ω)

#@code_warntype GT.shape_function_accessor_physical(GT.value,V,dΩ)

Ωface_point_x = GT.coordinate_accessor(dΩ)
Γface_point_x = GT.coordinate_accessor(dΓ)
Λface_point_x = GT.coordinate_accessor(dΛ)

@show Ωface_point_x(2)(4)
@show Γface_point_x(3)(2)
@show Λface_point_x(4)(2)

Ωface_point_w = GT.weight_accessor(dΩ)
Γface_point_w = GT.weight_accessor(dΓ)
Λface_point_w = GT.weight_accessor(dΛ)

@show Ωface_point_w(2)(4)
@show Γface_point_w(3)(2)
@show Λface_point_w(4)(2)

Ωface_point_J = GT.jacobian_accessor(dΩ)
Γface_point_J = GT.jacobian_accessor(dΓ)
Λface_point_J = GT.jacobian_accessor(dΛ)

@show Ωface_point_J(2)(4)
@show Γface_point_J(3)(2)
@show Λface_point_J(4)(2)

Ωface_point_J = GT.jacobian_accessor(dΩ,2)
Γface_point_J = GT.jacobian_accessor(dΓ,2)
Λface_point_J = GT.jacobian_accessor(dΛ,2)

@show Ωface_point_J(2)(4)
@show Γface_point_J(3)(2)
@show Λface_point_J(4,1)(2)

Ωface_point_J = GT.jacobian_accessor(dΩ,Val(2))
Γface_point_J = GT.jacobian_accessor(dΓ,Val(2))
Λface_point_J = GT.jacobian_accessor(dΛ,Val(2))


@show Ωface_point_J(2)(4)
@show Γface_point_J(3)(2)
@show Λface_point_J(4,1)(2)

face_phi = GT.physical_map_accessor(GT.value,mesh,2)
@show face_phi(2)([1,1])

face_phi = GT.physical_map_accessor(GT.value,mesh,1)
@show face_phi(2)([1])

face_phi = GT.physical_map_accessor(ForwardDiff.jacobian,mesh,1)
@show face_phi(2)([1])

face_point_phi = GT.physical_map_accessor(ForwardDiff.jacobian,dΓ,2)
@show face_point_phi(5)(1)

face_point_phi = GT.physical_map_accessor(ForwardDiff.jacobian,dΓ,1)
@show face_point_phi(5)(1)

face_npoints = GT.num_points_accessor(dΩ)
@show face_npoints(3)

face_dof_s = GT.shape_function_accessor(GT.value,V)
@show face_dof_s(3)(1)([1,1])

J = Ωface_point_J(3)(1)
face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΩ)
@show face_point_dof_s(3)(1,J)(4)

J = Γface_point_J(5)(1)
face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΓ)
@show face_point_dof_s(5)(1,J)(4)

face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΛ)
J = Λface_point_J(5,1)(1)
@show face_point_dof_s(5,1)(1,J)(4)
J = Λface_point_J(5,2)(1)
@show face_point_dof_s(5,2)(1,J)(4)

face_point_dof_s = GT.shape_function_accessor(GT.value,V,dΩ)
@show face_point_dof_s(3)(1)(4)

face_point_dof_s = GT.shape_function_accessor(GT.value,V,dΓ)
@show face_point_dof_s(5)(1)(4)

face_point_dof_s = GT.shape_function_accessor(GT.value,V,dΛ)
@show face_point_dof_s(5,1)(1)(4)
@show face_point_dof_s(5,2)(1)(4)

face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΩ)
@show face_point_dof_s(3)(1)(4)

face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΓ)
@show face_point_dof_s(5)(1)(4)

face_point_dof_s = GT.shape_function_accessor(ForwardDiff.gradient,V,dΛ)
@show face_point_dof_s(5,1)(1)(4)
@show face_point_dof_s(5,2)(1)(4)

#face_dof_s = GT.form_argument_accessor(GT.value,V)
#@show face_dof_s(3)(1)([1,1])
#
#face_point_dof_s = GT.form_argument_accessor(GT.value,V,dΩ)
#@show face_point_dof_s(3)(1)(4)
#
#face_point_dof_s = GT.form_argument_accessor(GT.value,V,dΓ)
#@show face_point_dof_s(5)(1)(4)
#
#face_point_dof_s = GT.form_argument_accessor(GT.value,V,dΛ)
#@show face_point_dof_s(5,1)(1)(4)
#@show face_point_dof_s(5,2)(1)(4)
#@show face_point_dof_s(5,1)(1)(4,1)
#@show face_point_dof_s(5,2)(1)(4,1)
#@show face_point_dof_s(5,1)(1)(4,2)
#@show face_point_dof_s(5,2)(1)(4,2)
#
#face_point_dof_s = GT.form_argument_accessor(ForwardDiff.gradient,V,dΩ)
#@show face_point_dof_s(3)(1)(4)
#
#face_point_dof_s = GT.form_argument_accessor(ForwardDiff.gradient,V,dΓ)
#@show face_point_dof_s(5)(1)(4)
#
#face_point_dof_s = GT.form_argument_accessor(ForwardDiff.gradient,V,dΛ)
#@show face_point_dof_s(5,1)(1)(4,1)
#@show face_point_dof_s(5,2)(1)(4,1)
#@show face_point_dof_s(5,1)(1)(4,2)
#@show face_point_dof_s(5,2)(1)(4,2)

uh = GT.rand_field(Float64,V)

J = Ωface_point_J(3)(1)
face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΩ)
@show face_point_dof_s(3)(1,J)

J = Γface_point_J(5)(1)
face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΓ)
@show face_point_dof_s(5)(1,J)

face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΛ)
J = Λface_point_J(5,1)(1)
@show face_point_dof_s(5,1)(1,J)
J = Λface_point_J(5,2)(1)
@show face_point_dof_s(5,2)(1,J)

face_point_dof_s = GT.discrete_field_accessor(GT.value,uh,dΩ)
@show face_point_dof_s(3)(1)

face_point_dof_s = GT.discrete_field_accessor(GT.value,uh,dΓ)
@show face_point_dof_s(5)(1)

face_point_dof_s = GT.discrete_field_accessor(GT.value,uh,dΛ)
@show face_point_dof_s(5,1)(1)
@show face_point_dof_s(5,2)(1)

face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΩ)
@show face_point_dof_s(3)(1)

face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΓ)
@show face_point_dof_s(5)(1)

face_point_dof_s = GT.discrete_field_accessor(ForwardDiff.gradient,uh,dΛ)
@show face_point_dof_s(5,1)(1)
@show face_point_dof_s(5,2)(1)

face_point_dof_s = GT.discrete_field_accessor(GT.value,uh,dΩ)
face_point_dof_s = GT.update(face_point_dof_s,discrete_field=uh)
@show face_point_dof_s(3)(1)

#face_diri! =  GT.dirichlet_accessor(uh,Ω)
#face_diri! =  GT.update(face_diri!,discrete_field=uh)
#A = ones(4,4)
#b = zeros(4)
#face_diri!(1)(A,b)
#@show b

face_point_n = GT.unit_normal_accessor(dΓ)
@show face_point_n(6)(1)

face_point_n = GT.unit_normal_accessor(dΛ)
@show face_point_n(6,1)(1)
@show face_point_n(6,2)(1)

diams = GT.face_diameter(Γ)
@show diams

diams = GT.face_diameter(Λ)
@show diams

# Physical points x = φ(ξ) of a cell of any mesh, from the reference points ξ.
function physical_points(mesh,d,cell,reference_points)
    face_phi = GT.physical_map_accessor(GT.value,mesh,Val(d))
    map(face_phi(cell),reference_points)
end

warp(x) = x + 0.05*sinpi(x[1])*sinpi(x[2])*SVector(1.0,-0.5)

@testset "Untabulated shape functions at physical points" begin
    # Cells other than the unit cell, where physical and reference coordinates differ.
    quads = GT.cartesian_mesh((0,2,0,2),(2,2))
    s = GT.shape_function_accessor(GT.value,GT.lagrange_space(GT.interior(quads),1))
    x = SVector(1.2,1.2) # ξ = (0.2,0.2) in the last cell
    @test s(4)(1)(x) ≈ 0.64
    @test sum(s(4)(i)(x) for i in 1:4) ≈ 1
    simplices = GT.cartesian_mesh((0,2,1,3),(2,2);simplexify=true)
    curved = GT.replace_node_coordinates(quads,map(x->2*warp(x/2),GT.node_coordinates(quads)))
    hexes = GT.cartesian_mesh((0,2,1,2,-1,1),(2,2,2))
    for (mesh,k) in ((curved,2),(simplices,1),(hexes,1))
        D = GT.num_dims(mesh)
        Ω = GT.interior(mesh)
        dΩ = GT.measure(Ω,2)
        V = GT.lagrange_space(Ω,k)
        W = GT.lagrange_space(Ω,k;tensor_size=Val((D,)))
        ξ = first(map(GT.coordinates,GT.reference_quadratures(dΩ)))
        cells = (1,GT.num_faces(Ω))
        for (space,f) in ((V,GT.value),(V,ForwardDiff.gradient),(W,ForwardDiff.jacobian))
            untabulated = GT.shape_function_accessor(f,space)
            tabulated = GT.shape_function_accessor(f,space,dΩ)
            for cell in cells
                x = physical_points(mesh,D,cell,ξ)
                ndofs = length(GT.face_dofs(space)[cell])
                @test all(untabulated(cell)(i)(x[q]) ≈ tabulated(cell)(q)(i) for i in 1:ndofs, q in eachindex(ξ))
            end
        end
    end
    # Second derivatives, untabulated at the points of a quadrature: x₁² + 3x₁x₂ is in the Q2 space.
    Ω = GT.interior(quads)
    dΩ = GT.measure(Ω,2)
    V = GT.lagrange_space(Ω,2)
    uh = GT.interpolate(GT.analytical_field(x->x[1]^2+3*x[1]*x[2],Ω),V)
    hessian = GT.shape_function_accessor(ForwardDiff.hessian,V,dΩ)
    for cell in 1:4
        u = GT.free_values(uh)[GT.face_dofs(V)[cell]]
        @test all(sum(u[i]*hessian(cell)(q)(i) for i in 1:9) ≈ [2 3; 3 0] for q in 1:4)
    end
    # A space on the boundary, with cells of lower dimension than the mesh coordinates.
    Γ = GT.boundary(quads)
    s = GT.shape_function_accessor(GT.value,GT.lagrange_space(Γ,1))
    x = GT.node_coordinates(quads)
    for face in GT.faces(Γ)
        a,b = x[GT.face_nodes(quads,1)[face]]
        @test [s(face)(i)(0.75*a+0.25*b) for i in 1:2] ≈ [0.75,0.25]
    end
end

# Largest error of a field accessor over the points of all faces and the number of points. The faces of a
# boundary know their cell (sides = 1); those of a skeleton are visited from both sides.
function field_accessor_error(accessor,sides,exact,derivative,slope)
    npoints,error = 0,0.0
    for i in 1:GT.num_faces(accessor)
        face = GT.at_face(accessor,i)
        for side in 1:sides
            cell = sides == 1 ? face : GT.at_face_around(face,side)
            for q in 1:GT.num_points(cell)
                point = GT.at_point(cell,q)
                error = max(error,norm(GT.field(GT.value,point)-exact(GT.coordinate(point))),norm(GT.field(derivative,point)-slope))
                npoints += 1
            end
        end
    end
    error,npoints
end

@testset "Field accessors on boundaries and skeletons" begin
    mesh = GT.cartesian_mesh((0,2,1,3),(3,2))
    D = GT.num_dims(mesh)
    Ω,Γ,Λ = GT.interior(mesh),GT.boundary(mesh),GT.skeleton(mesh)
    a = SVector(ntuple(i->Float64(i),D))
    A = SMatrix{D,D}(ntuple(i->Float64(i^2),D*D))
    u,w = x->a⋅x+1, x->A*x+a
    # A scalar field with Dirichlet values on Γ, and a vector-valued field.
    uh = GT.interpolate(GT.analytical_field(u,Ω),GT.lagrange_space(Ω,1;dirichlet_boundary=Γ))
    wh = GT.interpolate(GT.analytical_field(w,Ω),GT.lagrange_space(Ω,1;tensor_size=Val((D,))))
    for (field,exact,derivative,slope) in ((uh,u,ForwardDiff.gradient,a),(wh,w,ForwardDiff.jacobian,A)), (domain,sides) in ((Γ,1),(Λ,2))
        measure = GT.measure(domain,2)
        accessor = GT.field_accessor(field,measure;tabulate=(GT.value,derivative),compute=(GT.coordinate,))
        error,npoints = field_accessor_error(accessor,sides,exact,derivative,slope)
        @test error < 1e-12
        @test npoints == sides*GT.num_faces(domain)*GT.max_num_points(measure)
    end
    # The integral over the boundary, with the iterators, functions instead of keywords, and Float32 values.
    mesh = GT.cartesian_mesh((0,2,0,2),(2,2))
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    dΓ = GT.measure(Γ,2)
    uh = GT.zero_field(Float32,GT.lagrange_space(Ω,1))
    GT.interpolate!(GT.analytical_field(x->x[1]+2*x[2],Ω),uh)
    uh_faces = GT.each_face(GT.tabulate(GT.value,GT.field_accessor(uh,dΓ)))
    dΓ_faces = GT.each_face(GT.mesh_accessor(mesh,1,dΓ;tabulate=(ForwardDiff.gradient,)))
    total = 0.0
    for (uh_face,dΓ_face) in zip(uh_faces,dΓ_faces), (uh_point,dΓ_point) in zip(GT.each_point(uh_face),GT.each_point(dΓ_face))
        @test eltype(GT.values(uh_point)) === Float32
        total += GT.field(GT.value,uh_point)*GT.weight(dΓ_point)
    end
    @test total ≈ 24
end

end # module
