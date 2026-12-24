module SpaceTests

import GalerkinToolkit as GT
using GalerkinToolkit: ∫, ×
using Test
import ForwardDiff
using LinearAlgebra
using BlockArrays
using WriteVTK
using StaticArrays
using PartitionedArrays

#using InteractiveUtils

domain = (0,1,0,1)
cells_per_dir = (4,4)
parts_per_dir = (2,2)
mesh = GT.cartesian_mesh(domain,cells_per_dir)

Ω = GT.interior(mesh)
Γ = GT.boundary(mesh)
Λ = GT.skeleton(mesh)
F = GT.domain(mesh,1)

order = 2

V = GT.lagrange_space(Γ,order)
uh = GT.rand_field(Float64,V)
plt = GT.plot(F)
GT.plot!(plt,uh,label="uh")
vtk_grid("plt",plt) |> close

V = GT.lagrange_space(Ω,order)
V = GT.lagrange_space(Ω,order;dirichlet_boundary=Γ)
g = GT.analytical_field(sum,Ω)
GT.interpolate(g,V)
GT.interpolate_free(g,V)
GT.interpolate_dirichlet(g,V)

V = GT.lagrange_space(Λ,order)

#domain = (0,1,0,1)
#cells_per_dir = (4,4)
#parts_per_dir = (2,2)
#np = prod(parts_per_dir)
#parts = DebugArray(LinearIndices((np,)))
#mesh = GT.cartesian_pmesh(domain,cells_per_dir,parts,parts_per_dir)
#
#Ω = GT.interior(mesh)
#Γ = GT.boundary(mesh)
#Λ = GT.skeleton(mesh)
#
##vtk_grid("pgamma",Γ) |> close
##vtk_grid("plam",Λ) |> close
#
## TODO
##map(partition(Ω)) do dom
##    imesh = GT.mesh(dom)
##    ids = GT.face_local_indices(imesh,2)
##    local_to_owner(ids)
##end |> display
##vtk_grid("pdom",Ω) |> close
#
#order = 1
#
#V = GT.lagrange_space(Ω,order)
#V = GT.lagrange_space(Ω,order;dirichlet_boundary=Γ)
#
#@test GT.face_dofs(V) isa PVector
#
##map(partition(GT.free_dofs(V))) do ids
##    display(local_to_owner(ids))
##end
#
#map(partition(V)) do space
#    display(GT.face_dofs(space))
#end
#
##u = GT.analytical_field(sum,Ω)
##T = Float64
##uh = GT.undef_field(T,V)
##GT.interpolate!(u,uh)


#@code_warntype GT.unit_simplex(Val(3))

spx0 = GT.unit_simplex(0)
spx1 = GT.unit_simplex(1)
spx2 = GT.unit_simplex(2)
spx3 = GT.unit_simplex(3)
@test GT.num_dims(spx3) == 3
display(spx3)

cube0 = GT.unit_n_cube(0)
cube1 = GT.unit_n_cube(1)
cube2 = GT.unit_n_cube(2)
cube3 = GT.unit_n_cube(3)
@test GT.num_dims(cube3) == 3
display(cube3)

#@code_warntype GT.options(cube0)
#@code_warntype GT.options()

options = GT.options(cube0)
@show GT.real_type(options)
@show GT.int_type(options)

#@code_warntype GT.real_type(options)

degree = 2
qua = GT.quadrature(cube2,degree)

#@code_warntype GT.quadrature(spx2,2)

@test cube2 === GT.domain(qua)
x = GT.coordinates(qua)
@test sum(GT.weights(qua)) ≈ 1

degree = 2
qua = GT.quadrature(spx2,degree)
@test spx2 === GT.domain(qua)
x = GT.coordinates(qua)
@test sum(GT.weights(qua)) ≈ 0.5

fe = GT.lagrange_space(cube2,1)
display(fe)

fe2 = GT.lagrange_space(cube2,1)


@test isequal(fe,fe2)
@test hash(fe) == hash(fe2)

x = GT.monomial_exponents(fe)

#@code_warntype GT.monomial_exponents(fe)

display(x)

x = GT.node_coordinates(fe)
#@code_warntype GT.node_coordinates(fe)
display(x)

@test GT.num_dofs(fe) == GT.num_nodes(fe)

A = GT.tabulator(fe)(GT.value,x)
n = GT.num_dofs(fe)
@test A ≈ Matrix{Float64}(I,n,n)

t = GT.tabulator(fe)
#@code_warntype t(GT.value,x)

qua = GT.node_quadrature(fe)
#@code_warntype GT.node_quadrature(fe)

fe = GT.lagrange_space(cube2,1;tensor_size=Val((2,)))

@test GT.num_dofs(fe) == 2*GT.num_nodes(fe)

A = GT.tabulator(fe)(GT.value,x)

@show GT.node_dofs(fe)
@show GT.dof_node(fe)

fe = GT.lagrange_space(cube2,0)
x = GT.node_coordinates(fe)
@test x[1] ≈ [0.5,0.5]

fe = GT.lagrange_space(spx0,1)
x = GT.monomial_exponents(fe)
display(x)

x = GT.node_coordinates(fe)
display(x)

@test GT.order(fe) == 0

A = GT.tabulator(fe)(GT.value,x)
n = GT.num_dofs(fe)
@test A ≈ Matrix{Float64}(I,n,n)

mesh = GT.simplexify(fe)
mesh = GT.complexify(fe)
mesh = GT.simplexify(cube2)
mesh = GT.complexify(cube2)

D = 0
order = 1
fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order)
@test GT.interior_nodes(fe) == [1]

D = 1
order = 1
fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order)

@test GT.num_dims(fe) == 1
@test GT.num_nodes(fe) == 2
@test GT.order(fe) == 1
@test GT.conforming(fe) == true
@test GT.space_type(fe) == :Q

@test GT.interior_nodes(fe) == Int[]

D = 2
order = 1
fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order)
@show GT.interior_nodes(fe)

@test GT.face_nodes(fe,0) == [[1], [2], [3], [4]]
@test GT.face_nodes(fe,1) == [[1, 2], [3, 4], [1, 3], [2, 4]]
@test GT.face_nodes(fe,2) == [[1, 2, 3, 4]]

@test GT.face_interior_nodes(fe,0) == [[1], [2], [3], [4]]
@test GT.face_interior_nodes(fe,1) == [[], [], [], []]
@test GT.face_interior_nodes(fe,2) == [Int64[]]


GT.face_interior_node_permutations(fe,0)
GT.face_interior_node_permutations(fe,1)
GT.face_interior_node_permutations(fe,2)

GT.face_dofs(fe,0)
GT.face_dofs(fe,1)
GT.face_dofs(fe,2)

GT.face_own_dofs(fe,0)
GT.face_own_dofs(fe,1)
GT.face_own_dofs(fe,2)

GT.face_own_dof_permutations(fe,0)
GT.face_own_dof_permutations(fe,1)
GT.face_own_dof_permutations(fe,2)

D = 2
order = 3
fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order)

GT.face_nodes(fe,0)
GT.face_nodes(fe,1)
GT.face_nodes(fe,2)

GT.face_interior_nodes(fe,0)
GT.face_interior_nodes(fe,1)
GT.face_interior_nodes(fe,2)

GT.face_interior_node_permutations(fe,0)
GT.face_interior_node_permutations(fe,1)
GT.face_interior_node_permutations(fe,2)

GT.face_dofs(fe,0)
GT.face_dofs(fe,1)
GT.face_dofs(fe,2)

GT.face_own_dofs(fe,0)
GT.face_own_dofs(fe,1)
GT.face_own_dofs(fe,2)

GT.face_own_dof_permutations(fe,0)
GT.face_own_dof_permutations(fe,1)
GT.face_own_dof_permutations(fe,2)

# Tensor-valued DOFs are component-major (the components of a node are consecutive); the
# node-major numbering was never consistent with the shape functions and is rejected.
@test_throws ArgumentError GT.lagrange_space(GT.unit_n_cube(Val(D)),order;tensor_size=Val((2,)),major=Val(:node))
@test_throws ArgumentError GT.lagrange_space(GT.interior(GT.cartesian_mesh((0,1,0,1),(2,2))),order;
    tensor_size=Val((2,)),major=Val(:node))

for major in (:component,)

    fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order;tensor_size=Val((2,)),major=Val(major))
    @test GT.node_dofs(fe)[2] == [3,4]

    GT.face_nodes(fe,0)
    GT.face_nodes(fe,1)
    GT.face_nodes(fe,2)

    GT.face_dofs(fe,0)
    GT.face_dofs(fe,1)
    GT.face_dofs(fe,2)

    GT.face_own_dofs(fe,0)
    GT.face_own_dofs(fe,1)
    GT.face_own_dofs(fe,2)

    GT.face_own_dof_permutations(fe,0)
    GT.face_own_dof_permutations(fe,1)
    GT.face_own_dof_permutations(fe,2)

end

fe = GT.lagrange_space(GT.unit_n_cube(Val(D)),order;space_type=:P)

GT.face_nodes(fe,0)
GT.face_nodes(fe,1)
GT.face_nodes(fe,2)

GT.face_interior_nodes(fe,0)
GT.face_interior_nodes(fe,1)
GT.face_interior_nodes(fe,2)

GT.face_interior_node_permutations(fe,0)
GT.face_interior_node_permutations(fe,1)
GT.face_interior_node_permutations(fe,2)

GT.face_dofs(fe,0)
GT.face_dofs(fe,1)
GT.face_dofs(fe,2)

GT.face_own_dofs(fe,0)
GT.face_own_dofs(fe,1)
GT.face_own_dofs(fe,2)

GT.face_own_dof_permutations(fe,0)
GT.face_own_dof_permutations(fe,1)
GT.face_own_dof_permutations(fe,2)

for geo in (GT.unit_n_cube(Val(2)),GT.unit_simplex(Val(2)))
    for order in (0,1)
        fe = GT.raviart_thomas_space(geo,order)
        GT.face_dofs(fe,0)
        GT.face_dofs(fe,1)
        GT.face_dofs(fe,2)
        @show GT.face_own_dofs(fe,0)
        @show GT.face_own_dofs(fe,1)
        @show GT.face_own_dofs(fe,2)
        GT.face_own_dof_permutations(fe,0)
        GT.face_own_dof_permutations(fe,1)
        GT.face_own_dof_permutations(fe,2)
    end
end

domain = (0,1,0,1)
cells = (2,2)
mesh = GT.cartesian_mesh(domain,cells;simplexify=false)
GT.group_boundary_faces!(mesh;group_name="boundary_faces")
GT.group_interior_faces!(mesh;group_name="interior_faces")

order = 1

D = GT.num_dims(mesh)
Ω = GT.interior(mesh)
Λ = GT.skeleton(mesh;group_names=["interior_faces"])
dΛ = GT.measure(Λ,2*order)
#n = GT.unit_normal(mesh,D-1)

V = GT.lagrange_space(Ω,1)
GT.reference_face_own_dofs(V,0) |> display
GT.reference_face_own_dofs(V,1) |> display
GT.reference_face_own_dofs(V,2) |> display

display(GT.face_dofs(V))


#V = GT.raviart_thomas_space(Ω,order)
##V = GT.lagrange_space(Ω,order,shape=(D,))
#uh = GT.zero_field(Float64,V)
#u = GT.analytical_field(identity,Ω)
#GT.interpolate!(u,uh)
#rh = GT.rand_field(Float64,V)

#plt = GT.plot(Ω,refinement=10)
#GT.plot!(plt,uh;label="uh")
#GT.plot!(plt,rh;label="rh")
#
##foreach(1:GT.num_free_dofs(V)) do i
##    sh = GT.zero_field(Float64,V)
##    free_vals = GT.free_values(sh)
##    free_vals[i] = 1
##    GT.plot!(plt,sh;label="sh-$i")
##end
#vtk_grid("rt",plt) |> close
#

domain = (0,1,0,1)
cells = (3,3)
mesh = GT.cartesian_mesh(domain,cells)
GT.group_boundary_faces!(mesh;group_name="boundary_faces")

topo = GT.topology(mesh)

GT.face_permutation_ids(topo,2,0)
GT.face_permutation_ids(topo,2,1)
GT.face_permutation_ids(topo,2,2)

Ω = GT.interior(mesh)
Ωref = GT.interior(mesh;is_reference_domain=true)
D = GT.num_dims(mesh)
ϕ = GT.physical_map(mesh,D)

D = GT.num_dims(mesh)
Γdiri = GT.boundary(mesh;group_names=["boundary_faces"])

V = GT.lagrange_space(Ω,1;dirichlet_boundary=Γdiri)

#@test V.cache.face_dofs == GT.face_dofs(V)

v = GT.zero_field(Float64,V)
v2 = GT.zero_field(Float64,V)

u = GT.analytical_field(x->sum(x),Ω)
#uref = u∘ϕ
#
#GT.interpolate!(uref,v)
#GT.interpolate_dirichlet!(uref,v2)

Y = V×V
y = GT.zero_field(Float64,Y)
display(GT.free_values(y))
display(GT.free_dofs(Y))
y1, y2 = y

@test GT.free_values(y1) === blocks(GT.free_values(y))[1]
@test GT.free_values(y2) === blocks(GT.free_values(y))[2]

GT.interpolate!(u,y1)
#GT.interpolate!(uref,y,1)

GT.interpolate_free!(u,y1)
#GT.interpolate_free!(uref,y,1)

GT.interpolate_dirichlet!(u,y1)
#GT.interpolate_dirichlet!(uref,y,1)

order = 3
V = GT.lagrange_space(Ω,order)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

V = GT.lagrange_space(Ω,order;dirichlet_boundary=Γdiri)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

w = GT.zero_field(Float64,V)
w2 = GT.zero_field(Float64,V)
w3 = GT.zero_field(Float64,V)

GT.interpolate!(u,w)
GT.interpolate_dirichlet!(u,w2)
GT.interpolate_dirichlet!(u,w3)

x = GT.free_values(w3)
x .= rand(length(x))

uh = GT.zero_field(Float64,V)
GT.interpolate!(u,uh)
#eh(q) = u(ϕ(q)) - uh(q)
#tol = 1.e-12
#degree = 2
#dΩref = GT.measure(Ωref,degree)
#function dV(q)
#    J = ForwardDiff.jacobian(ϕ,q)
#    abs(det(J))
#end
#el2 = ∫( q->abs2(eh(q))*dV(q), dΩref) |> sum |> sqrt
#@test el2 < tol

uhd = GT.zero_dirichlet_field(Float64,V)
GT.interpolate_dirichlet!(u,uh)

# TODO
#udiri = GT.analytical_field(sum,Γdiri)
#uh = GT.zero_field(Float64,V)
#GT.interpolate_free!(uref,uh)
#GT.interpolate_dirichlet!(udiri,uh)
#eh(q) = u(ϕ(q)) - uh(q)
#el2 = ∫( q->abs2(eh(q))*dV(q), dΩref) |> sum |> sqrt
#@test el2 < tol

V = GT.lagrange_space(Γdiri,order)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

Γdiri = GT.boundary(mesh;group_names=["1-face-1","1-face-2","1-face-3"])
udiri = GT.analytical_field(Γdiri;piecewise=true) do x,name
    if name === "1-face-1"
        1.0
    elseif name == "1-face-2"
        2.0
    elseif name == "1-face-2"
        3.0
    else
        0.0
    end
end

order = 1
V = GT.lagrange_space(Ω,order;dirichlet_boundary=Γdiri)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

V |> GT.dirichlet_dof_location

uh2 = GT.zero_field(Float64,V)
GT.interpolate_dirichlet!(udiri,uh2)

order = 1
V = GT.lagrange_space(Ωref,order;dirichlet_boundary=Γdiri,continuous=false)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

V = GT.lagrange_space(Ωref,order-1;dirichlet_boundary=Γdiri,continuous=false)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

outdir = mkpath(joinpath(@__DIR__,"..","output"))
vtk_grid(joinpath(outdir,"omega_ref"),Ωref;plot_params=(;refinement=40)) do plt
    GT.plot!(plt,v;label="v")
    GT.plot!(plt,v2;label="v2")
    GT.plot!(plt,y1;label="y1")
    GT.plot!(plt,y2;label="y2")
    GT.plot!(plt,w;label="w")
    GT.plot!(plt,w2;label="w2")
    GT.plot!(plt,w3;label="w3")
    GT.plot!(plt,uh2;label="uh2")
end

Γ = GT.boundary(mesh;group_names=["boundary_faces"])

V = GT.lagrange_space(Γ,order;continuous=false)

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

V = GT.lagrange_space(Γ,order-1;continuous=false)
GT.reference_spaces(V) # TODO why 2 reference fes?

@test GT.workspace(V).face_dofs == GT.face_dofs(V)


#TODO
#order = 3
#m = GT.analytical_field(x->SVector(false,true),Γ)
#V = GT.lagrange_space(Ω,order;tensor_size=Val((2,)),dirichlet_boundary=m)
#
#@test GT.workspace(V).face_dofs == GT.face_dofs(V)
#
#uh = GT.rand_field(Float64,V)
#
#vtk_grid(joinpath(outdir,"Vvec"),Ω;plot_params=(;refinement=10)) do plt
#    GT.plot!(plt,uh;label="uh")
#    GT.plot!(plt,x->uh(x)[1];label="uh1")
#    GT.plot!(plt,x->uh(x)[2];label="uh2")
#end

Γ1 = GT.boundary(mesh;group_names=["1-face-1"])
Γ2 = GT.boundary(mesh;group_names=["1-face-3"])

order = 0
V = GT.lagrange_space(Ω,order,space_type=:P,dirichlet_boundary=GT.last_dof())

@test GT.workspace(V).face_dofs == GT.face_dofs(V)

uh = GT.rand_field(Float64,V)

vtk_grid(joinpath(outdir,"Vpdisc"),Ω;plot_params=(;refinement=10)) do plt
    GT.plot!(plt,uh;label="uh")
end

# Lagrange shape functions are exact nodal bases. The monomial/Vandermonde construction lost
# 6e-11 (Q3) and 3e-9 (Q4) on the 3D cube.
@testset "Lagrange shape functions are accurate for high orders" begin
    cases = (
        (GT.unit_n_cube(Val(3)),:Q,3), (GT.unit_n_cube(Val(3)),:Q,4), (GT.unit_n_cube(Val(2)),:Q,4),
        (GT.unit_n_cube(Val(3)),:P,3), (GT.unit_simplex(Val(3)),:P,3), (GT.unit_simplex(Val(3)),:P,4),
        (GT.unit_simplex(Val(2)),:P,4), (GT.unit_n_cube(Val(1)),:Q,4))
    for (domain,space_type,order) in cases
        D = GT.num_dims(domain)
        fe = GT.lagrange_space(domain,order;space_type)
        n = GT.num_dofs(fe)
        x = GT.node_coordinates(fe)
        @test GT.tabulator(fe)(GT.value,x) ≈ Matrix{Float64}(I,n,n) atol=1e-14
        points = [SVector{D}(ntuple(d->0.05+0.1*(d-1)+0.07*i,D)) for i in 0:4]
        values = GT.tabulator(fe)(GT.value,points)
        gradients = GT.tabulator(fe)(ForwardDiff.gradient,points)
        for p in eachindex(points)
            @test sum(values[p,:]) ≈ 1 atol=1e-14
            @test norm(sum(gradients[p,:])) < 1e-12
        end
        # Interpolation reproduces a polynomial of the space.
        poly = space_type === :Q ? (y->prod(y.^order)+y[1]) : (y->y[1]^order+y[end]*y[1])
        nodal = map(poly,x)
        for (p,y) in enumerate(points)
            @test sum(nodal .* values[p,:]) ≈ poly(y) atol=1e-14
            @test sum(nodal .* gradients[p,:]) ≈ ForwardDiff.gradient(poly,y) atol=1e-12
        end
        @test GT.shape_functions(fe)[2](points[1]) == values[1,2]
    end
    # Vector-valued: DOFs are node-major with the tensor components inside each node.
    fe = GT.lagrange_space(GT.unit_n_cube(Val(3)),3;tensor_size=Val((3,)))
    scalar = GT.lagrange_space(GT.unit_n_cube(Val(3)),3)
    y = SVector(0.3,0.6,0.2)
    shapes,scalar_shapes = GT.shape_functions(fe),GT.shape_functions(scalar)
    @test length(shapes) == 3*length(scalar_shapes)
    for node in eachindex(scalar_shapes), component in 1:3
        e = SVector(ntuple(j->j == component ? 1.0 : 0.0,3))
        @test shapes[3*(node-1)+component](y) == scalar_shapes[node](y)*e
    end
    x = GT.node_coordinates(fe)
    jacobians = GT.tabulator(fe)(ForwardDiff.jacobian,x)[:,1:3:end]
    @test map(J->J[1,:],jacobians) == GT.tabulator(scalar)(ForwardDiff.gradient,x)
    @test all(J->iszero(J[2:3,:]),jacobians)
end

# :P on n-cubes and order 0 have no nodes to share between cells: such spaces are
# discontinuous by default and reject an explicit continuous=true.
@testset "Continuity of non-conforming Lagrange spaces" begin
    hexes = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2))
    tets = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=true)
    Ωh,Ωt = GT.interior(hexes),GT.interior(tets)
    ncells = GT.num_faces(Ωh)
    P1 = GT.lagrange_space(Ωh,1;space_type=:P)
    @test GT.continuous(P1) == false
    @test length(GT.free_dofs(P1)) == 4*ncells
    @test length(GT.free_dofs(GT.lagrange_space(Ωh,1;space_type=:P,continuous=false))) == 4*ncells
    @test_throws ArgumentError GT.lagrange_space(Ωh,1;space_type=:P,continuous=true)
    @test_throws ArgumentError GT.lagrange_space(Ωh,1;space_type=Val(:P),continuous=Val(true))
    # The pressure space of a Q2-P1disc Stokes pair, as in the multi-field interface.
    Q = GT.lagrange_space(Ωh,1;space_type=:P,dirichlet_boundary=GT.last_dof())
    @test length(GT.free_dofs(Q)) == 4*ncells-1
    @test GT.continuous(GT.lagrange_space(Ωh,0)) == false
    @test_throws ArgumentError GT.lagrange_space(Ωh,0;continuous=true)
    # Conforming spaces stay continuous by default.
    @test GT.continuous(GT.lagrange_space(Ωh,1)) == true
    @test length(GT.free_dofs(GT.lagrange_space(Ωh,1))) == 27
    @test GT.continuous(GT.lagrange_space(Ωt,1)) == true
    @test length(GT.free_dofs(GT.lagrange_space(Ωt,1;continuous=true))) == 27
    @test GT.continuous(GT.lagrange_space(Ωh,2;continuous=false)) == false
    @test_throws ArgumentError GT.lagrange_space(Ωh,1;continuous=:yes)
end

# Reference spaces whose nodes are all owned by the cell (order 0, :P on n-cubes): the
# sub-faces own no DOFs but still need one (empty) permutation per vertex permutation, since
# the DOF numbering looks them up on meshes with differently oriented faces.
@testset "Permutations of faces without own DOFs" begin
    for geo in (GT.unit_simplex(Val(2)),GT.unit_n_cube(Val(2)),GT.unit_simplex(Val(3)),GT.unit_n_cube(Val(3)))
        for d in 0:GT.num_dims(geo)-1
            num_permutations(fe) = map(length,GT.face_own_dof_permutations(fe,d))
            conforming = num_permutations(GT.lagrange_space(geo,1))
            @test num_permutations(GT.lagrange_space(geo,0)) == conforming
            @test num_permutations(GT.lagrange_space(geo,0;tensor_size=Val((2,)))) == conforming
        end
    end
    tets = GT.with_gmsh(;options=["General.Terminal"=>0]) do gmsh
        gmsh.model.occ.addBox(0,0,0,1,1,1)
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin",1)
        gmsh.option.setNumber("Mesh.SaveAll",1)
        gmsh.model.mesh.generate(3)
        GT.mesh_from_gmsh(gmsh)
    end
    assets = joinpath(@__DIR__,"..","assets")
    hexes = GT.mesh_from_msh(joinpath(assets,"cube.msh"))
    quads = GT.mesh_from_msh(joinpath(assets,"quad.msh"))
    # The boundary triangles must see some edges reversed, or the checks below are void.
    Γt = GT.boundary(tets)
    face_edge_permutation = GT.face_permutation_ids(GT.topology(tets),2,1)
    @test maximum(face->maximum(face_edge_permutation[face]),GT.faces(Γt)) == 2
    function each_dof_once(V)
        face_dofs = GT.face_dofs(V)
        sort(reduce(vcat,map(collect,face_dofs))) == GT.free_dofs(V)
    end
    for mesh in (tets,hexes,quads), domain in (GT.interior(mesh),GT.boundary(mesh))
        V = GT.lagrange_space(domain,0;continuous=Val(false))
        @test length(GT.free_dofs(V)) == GT.num_faces(domain)
        @test each_dof_once(V)
    end
    for mesh in (hexes,quads)
        Ωm = GT.interior(mesh)
        V = GT.lagrange_space(Ωm,1;space_type=Val(:P),continuous=Val(false))
        @test length(GT.free_dofs(V)) == (GT.num_dims(mesh)+1)*GT.num_faces(Ωm)
        @test each_dof_once(V)
    end
    @test length(GT.free_dofs(GT.raviart_thomas_space(GT.interior(tets),0))) == GT.num_faces(tets,2)
end

# Matrix-valued spaces: same numbering and values as a vector-valued space with as many components.
@testset "Matrix-valued Lagrange spaces" begin
    J = ForwardDiff.jacobian
    for (dim,k,simplexify) in ((2,2,true),(3,1,false))
        mesh = GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2dim),ntuple(_->2,dim);simplexify)
        Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
        dΩ = GT.measure(Ω,2k)
        L = dim*dim
        V = GT.lagrange_space(Ω,k;tensor_size=Val((dim,dim)),dirichlet_boundary=Γ)
        W = GT.lagrange_space(Ω,k;tensor_size=Val((L,)),dirichlet_boundary=Γ)
        @test GT.face_dofs(V) == GT.face_dofs(W)
        @test length(GT.dirichlet_dofs(V)) == length(GT.dirichlet_dofs(W))
        c = SMatrix{dim,dim}(ntuple(Float64,L))
        s = GT.analytical_field(x->(1+x[1])*c,Ω)
        t = GT.analytical_field(x->(1+x[1])*SVector(Tuple(c)),Ω)
        vector(l,V) = GT.assemble_vector(l,Float64,V)
        @test vector(v->∫(x->s(x)⋅v(x),dΩ),V) ≈ vector(v->∫(x->t(x)⋅v(x),dΩ),W)
        @test vector(v->∫(x->v(x)[1,2],dΩ),V) ≈ vector(v->∫(x->v(x)[1+dim],dΩ),W)
        if dim == 2 # the loops of the 3D case are slow to compile
            mass = (u,v)->∫(x->u(x)⋅v(x),dΩ)
            @test GT.assemble_matrix(mass,Float64,V,V) ≈ GT.assemble_matrix(mass,Float64,W,W)
        end
        sh,th = GT.interpolate(s,V),GT.interpolate(t,W)
        @test GT.free_values(sh) ≈ GT.free_values(th)
        @test GT.dirichlet_values(sh) ≈ GT.dirichlet_values(th)
        @test sum(∫(x->(sh(x)-s(x))⋅(sh(x)-s(x)),dΩ)) < 1e-20
        @test vector(v->∫(x->sh(x)⋅v(x),dΩ),V) ≈ vector(v->∫(x->s(x)⋅v(x),dΩ),V)
    end
end

@testset "Products of product spaces" begin
    mesh = GT.cartesian_mesh((0,1,0,1),(2,2))
    Ω = GT.interior(mesh)
    V,Q,W = GT.lagrange_space(Ω,2),GT.lagrange_space(Ω,1),GT.lagrange_space(Ω,0;continuous=Val(false))
    for X in ((V×Q)×(Q×W),V×Q×Q×W,V×(Q×(Q×W)))
        @test map(field->GT.field(X,field),(1,2,3,4)) === (V,Q,Q,W)
    end
end

# The normal flux of a Raviart-Thomas field is continuous, on meshes whose facets are seen
# with different orientations by the two cells around them (tets) and on non-affine cells.
@testset "Raviart-Thomas spaces are div-conforming" begin
    J = ForwardDiff.jacobian
    tets = GT.with_gmsh(;options=["General.Terminal"=>0]) do gmsh
        gmsh.model.occ.addBox(0,0,0,1,1,1)
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin",1)
        gmsh.option.setNumber("Mesh.SaveAll",1)
        gmsh.model.mesh.generate(3)
        GT.mesh_from_gmsh(gmsh)
    end
    quads = GT.cartesian_mesh((0,1,0,2),(3,3))
    distorted = GT.replace_node_coordinates(quads,
        [x+0.08*sin(π*x[1])*sin(π*x[2]/2)*SVector(1.0,-0.7) for x in GT.node_coordinates(quads)])
    for (mesh,k,affine,nfacet_dofs) in ((tets,1,true,3),(distorted,1,false,2))
        D = GT.num_dims(mesh)
        Ω,Λ,Γ = GT.interior(mesh),GT.skeleton(mesh),GT.boundary(mesh)
        n = GT.unit_normal(mesh,D-1)
        dΩ,dΛ,dΓ = map(domain->GT.measure(domain,2k+4),(Ω,Λ,Γ))
        V = GT.raviart_thomas_space(Ω,k;dirichlet_boundary=Γ)
        @test length(GT.dirichlet_dofs(V)) == nfacet_dofs*GT.num_faces(Γ)
        c = SVector(ntuple(Float64,D))
        # The mapped spaces contain x only on affine cells.
        f = GT.analytical_field(affine ? (x->c+2x) : (x->c),Ω)
        u = GT.interpolate(f,V)
        @test sum(∫(x->(u(x)-f(x))⋅(u(x)-f(x)),dΩ)) < 1e-20
        GT.free_values(u) .= sin.(1:length(GT.free_values(u)))
        # Dirichlet values are the normal flux on the boundary.
        @test sum(∫(x->((u(x)-f(x))⋅n(x))^2,dΓ)) < 1e-20
        flux(u,x) = u[1](x)⋅n[1](x)
        jump(u,x) = u[1](x)⋅n[1](x)+u[2](x)⋅n[2](x)
        @test sum(∫(x->jump(u,x)^2,dΛ)) < 1e-20*sum(∫(x->flux(u,x)^2,dΛ))
        # Divergence theorem for each shape function: also on the boundary facets.
        X = GT.raviart_thomas_space(Ω,k)
        for execution in (affine ? GT.SerialExecution() : GT.CPUThreadedExecution(workers=2),)
            b = GT.assemble_vector(v->∫(x->tr(J(v,x)),dΩ),Float64,X;execution)
            @test b ≈ GT.assemble_vector(v->∫(x->v(x)⋅n(x),dΓ),Float64,X;execution)
            @test norm(b) > 0
            Q = GT.lagrange_space(Ω,k;continuous=Val(false))
            B = GT.assemble_matrix((u,q)->∫(x->tr(J(u,x))*q(x),dΩ),Float64,X,Q;execution)
            w = GT.rand_field(Float64,X)
            @test B*GT.free_values(w) ≈ GT.assemble_vector(q->∫(x->tr(J(w,x))*q(x),dΩ),Float64,Q;execution)
        end
    end
end

end # module
