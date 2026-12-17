module FieldsTests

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
dΩ = GT.quadrature(Ω,2)

order = 2

V = GT.lagrange_space(Γ,order)
uh = GT.rand_field(Float64,V)
plt = GT.plot(F)
GT.plot!(plt,uh,label="uh")
vtk_grid("plt",plt) |> close

V = GT.lagrange_space(Ω,order;dirichlet_boundary=Γ)

g = GT.analytical_field(Ω;piecewise=true) do x,name
    sum(x)
end

gx = GT.sample(g,dΩ)

GT.interpolate(g,V)
GT.interpolate_free(g,V)
GT.interpolate_dirichlet(g,V)

g = GT.analytical_field(Γ;piecewise=true) do x,name
    sum(x)
end

GT.interpolate(g,V)
GT.interpolate_free(g,V)
GT.interpolate_dirichlet(g,V)

g = GT.analytical_field(sum,Ω)
GT.interpolate(g,V)
GT.interpolate_free(g,V)
GT.interpolate_dirichlet(g,V)



VxV = V × V

v1xv2 = GT.zero_dirichlet_field(Float64,VxV)
v1,v2 = v1xv2

x = GT.free_values(v1xv2)
display(x)

x = GT.dirichlet_values(v1xv2)
display(x)

@testset "Discrete fields: boundary integrals and indexing of product fields" begin
    # A cell field on a boundary integral (value and normal derivative), CG and DG, and
    # xh[i] on a product-space field (it used to call the integer argument).
    ∇ = ForwardDiff.gradient
    mesh = GT.cartesian_mesh((0,1,0,1),(3,3))
    Ω = GT.interior(mesh)
    Γ = GT.boundary(mesh)
    n = GT.unit_normal(mesh,1)
    for k in (1,2), continuous in (true,false)
        dΩ = GT.measure(Ω,2k)
        dΓ = GT.measure(Γ,2k)
        V = GT.lagrange_space(Ω,k;continuous=Val(continuous))
        uh = GT.interpolate(GT.analytical_field(x->x[1]+2x[2],Ω),V)
        @test sum(∫(x->uh(x),dΓ)) ≈ 6
        @test sum(∫(x->(n(x)⋅∇(uh,x))^2,dΓ)) ≈ 10
        Q = GT.lagrange_space(Γ,1)
        xh = GT.solution_field(V × Q,vcat(GT.free_values(uh),fill(2.0,length(GT.free_dofs(Q)))))
        u1,u2 = xh
        @test GT.free_values(xh[1]) == GT.free_values(u1)
        @test GT.free_values(xh[2]) == GT.free_values(u2)
        @test sum(∫(x->xh[1](x),dΩ)) ≈ 1.5
        @test sum(∫(x->xh[2](x),dΓ)) ≈ 8
    end
end

end # module
