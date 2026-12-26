module CompilerTests

using Test
using StaticArrays
using LinearAlgebra
import ForwardDiff
import GalerkinToolkit as GT

function compile_term(term, parameters...; arguments=parameters, forbidden_accessors=(), hoist=false)
    term = GT.lambda_term(term,:face,:point,:node,:field,:face_around)
    term = GT.parametrize(term,parameters...)
    term,data = GT.capture(term)
    expr = GT.expression(term)
    for accessor in forbidden_accessors
        @test !occursin(accessor,string(expr))
    end
    f = GT.evaluate(hoist ? GT.statements_expr(expr) : expr,data)
    Base.invokelatest(f,arguments...)
end

scaled_map_operator(scale) = (phi,xi) -> scale*sum(abs2,phi(xi))

@testset "Generated fast-math mode and external arithmetic" begin
    expr = :((check,) -> x -> (isnan(x),check(x)))
    external_check = x -> isnan(x)
    default = GT.evaluate(expr,(external_check,))
    ordinary = GT.evaluate(expr,(external_check,),GT.SerialExecution(fastmath=false))
    fast = GT.evaluate(expr,(external_check,),GT.CPUThreadedExecution())
    @test Base.invokelatest(default,NaN) == (false,true)
    @test Base.invokelatest(ordinary,NaN) == (true,true)
    @test Base.invokelatest(fast,NaN) == (false,true)
end

@testset "DOF data and metadata-selected lookups" begin
    mesh = GT.cartesian_mesh((0,2,0,2),(2,2);simplexify=false)
    omega = GT.interior(mesh)
    boundary = GT.boundary(mesh)
    skeleton = GT.skeleton(mesh)
    GT.group_faces(mesh,2)["selected cells"] = Int32[2,4]
    selected = GT.interior(mesh;group_names=["selected cells"])
    second_side = GT.replace_faces_around(skeleton,fill(2,GT.num_faces(skeleton)))
    for continuous in (true,false)
        V = GT.lagrange_space(omega,2;continuous=Val(continuous),
            dirichlet_boundary=continuous ? boundary : nothing)
        data = GT.DOFData(V)
        dofs = GT.face_dofs(V)
        matrix = GT.face_dofs(data)
        @test matrix isa Matrix{eltype(dofs.data)}
        @test size(matrix) == (length(first(dofs)),length(dofs))
        @test vec(matrix) == dofs.data
        @test Base.mightalias(matrix,dofs.data)
        if continuous
            @test any(dof -> dof < 0,matrix)
        end
        for domain in (selected,skeleton,boundary,second_side)
            expr = GT.dofs_expr(V,domain,:V,:mesh,:face,:side)
            @test !occursin("dofs_accessor",string(expr))
            needs_side_data = GT.num_dims(domain) < GT.num_dims(V)
            @test occursin("mesh_face_side_data",string(expr)) == needs_side_data
            if needs_side_data
                # The side cells are the topology's face-to-cell incidence, per side.
                d,D = GT.num_dims(domain),GT.num_dims(V)
                cells = GT.face_side_cells(GT.mesh_face_side_data(mesh,Val(d),Val(D)))
                incidence = GT.face_incidence(GT.topology(mesh),d,D)
                @test all(face -> cells[1:length(incidence[face]),face] == incidence[face],eachindex(incidence))
            end
            kernel = GT.evaluate(:((V,mesh) -> ((face,side) -> $expr)),(V,mesh))
            Q = GT.quadrature(domain,4)
            domain_data = GT.domain_integration_data(domain)
            @test GT.domain_faces(domain_data) === GT.faces(domain)
            @test fieldnames(typeof(domain_data)) == (:domain_faces,)
            field_expr = GT.field_dofs_expr(V,domain,:V,:Q,1,:face,:side)
            @test !occursin("GT.faces(",string(field_expr))
            field_kernel = GT.evaluate(:((V,Q) -> ((face,side) -> $field_expr)),(V,Q))
            side_expr = GT.integration_side_expr(V,domain,:Q,:face,:side)
            side_kernel = GT.evaluate(:((Q,) -> ((face,side) -> $side_expr)),(Q,))
            expected = GT.dofs_accessor(V,domain)
            for face in 1:GT.num_faces(domain), side in 1:2
                selected_side = GT.faces_around(domain) === nothing ? side : GT.faces_around(domain)[face]
                mesh_face = GT.faces(domain)[face]
                @test Base.invokelatest(kernel,mesh_face,selected_side) == expected(face,side)
                @test Base.invokelatest(field_kernel,face,side) == expected(face,side)
                @test Base.invokelatest(side_kernel,face,side) == selected_side
            end
        end
    end
end

@testset "Metadata-specialized Jacobian callable" begin
    for (Di,Dj) in ((1,1),(2,1),(3,2),(2,3),(3,3)), T in (Float32,Float64),
            nlnodes in (2,3), simplex in (false,true)
        z = zero(T)
        compute = GT.JacobianSumCallable{Di,Dj,z,nlnodes,simplex}()
        @test isbits(compute)
        coordinates = [SVector{Di,T}(10node+i for i in 1:Di) for node in 1:5]
        nodes = Int32[4,1,3]
        gradients = [SVector{Dj,T}(node-2point+j for j in 1:Dj) for node in 1:3, point in 1:4]
        for point in axes(gradients,2)
            # The static node count controls the sum even with a larger input buffer.
            expected = sum(coordinates[nodes[node]]*transpose(gradients[node,point]) for node in 1:nlnodes)
            actual = compute(nodes,coordinates,gradients,point)
            @test actual isa SMatrix{Di,Dj,T,Di*Dj}
            @test actual == expected
        end
    end
end

@testset "Hoisted closure cache isolation" begin
    add = GT.statements_expr(:(() -> (data -> (x -> data+x))))
    multiply = GT.statements_expr(:(() -> (data -> (x -> data*x))))
    @test add.head === :(->)
    @test multiply.head === :(->)
    add_parameters = GT.evaluate(add,())
    multiply_parameters = GT.evaluate(multiply,())
    cached_add_parameters = GT.evaluate(add,())
    add_kernel = Base.invokelatest(add_parameters,2)
    multiply_kernel = Base.invokelatest(multiply_parameters,3)
    cached_add_kernel = Base.invokelatest(cached_add_parameters,4)
    @test Base.invokelatest(add_kernel,1) == 3
    @test Base.invokelatest(multiply_kernel,2) == 6
    @test Base.invokelatest(cached_add_kernel,1) == 5
end

@testset "Integration expression metadata" begin
    for simplex in (false,true), reference in (false,true)
        base = GT.cartesian_mesh((0,2,0,3),(2,1);boundary=false,simplexify=simplex)
        mesh = GT.replace_node_coordinates(base,
            [SVector(x[1]+0.2x[2],x[2]+0.1x[1]*x[2]) for x in GT.node_coordinates(base)])
        GT.group_faces(mesh,2)["selected"] = Int32[2]
        dom = GT.interior(mesh;group_names=["selected"],is_reference_domain=reference)
        Q = GT.quadrature(dom,2)
        V = GT.lagrange_space(dom,1)
        deps = map(GT.leaf_term,(Q,:face,:point))
        coordinate = compile_term(GT.CoordinateTerm(deps),Q)
        weight_term = GT.WeightTerm(deps,2)
        weight = compile_term(weight_term,Q)
        coordinates = GT.coordinate_accessor(Q)(1)
        weights = GT.weight_accessor(Q)(1)
        npoints = GT.num_points(only(GT.reference_quadratures(Q)))
        for point in 1:npoints
            @test Base.invokelatest(coordinate,1,point,1,1,1) ≈ coordinates(point)
            @test Base.invokelatest(weight,1,point,1,1,1) ≈ weights(point)
        end

        coordinates_term = GT.CoordinateTerm(deps)
        map_deps = map(GT.leaf_term,(GT.value,mesh,Val(2),:face))
        physical_map = GT.PhysicalMapTerm(map_deps)
        operators = (GT.value,ForwardDiff.jacobian,
            (phi,xi) -> sum(abs2,phi(xi)),
            (phi,xi) -> ForwardDiff.hessian(q -> phi(q)[2],xi),
            (phi,xi) -> phi(xi+SVector(0.03,-0.02)))
        points = GT.coordinates(only(GT.reference_quadratures(Q)))
        for func in operators
            call = func === GT.value ? GT.call_term(physical_map,coordinates_term) :
                GT.call_term(GT.leaf_term(func;is_compile_constant=true),physical_map,coordinates_term)
            term = GT.optimize(call)
            @test term isa GT.TabulatedTerm
            kernel = compile_term(term,Q,mesh;hoist=true,
                forbidden_accessors=("physical_map_accessor","shape_function_accessor","jacobian_accessor"))
            expected = GT.physical_map_accessor(func,mesh,Val(2))(GT.faces(dom)[1])
            for point in 1:npoints
                @test Base.invokelatest(kernel,1,point,1,1,1) ≈ expected(points[point])
            end
            if func !== GT.value && func !== ForwardDiff.jacobian
                @test GT.prototype(term) ≈ expected(first(points))
            end
        end

        original_operator = scaled_map_operator(2.0)
        call = GT.call_term(GT.leaf_term(original_operator),physical_map,coordinates_term)
        term = GT.optimize(call)
        scaled_map = compile_term(term,Q,mesh,original_operator;hoist=true,
            arguments=(Q,mesh,scaled_map_operator(3.0)))
        @test Base.invokelatest(scaled_map,1,1,1,1,1) ≈ 3sum(abs2,coordinates(1))

        shift = SVector(0.3,-0.1)
        shifted_mesh = GT.replace_node_coordinates(mesh,[x+shift for x in GT.node_coordinates(mesh)])
        term = GT.optimize(GT.call_term(physical_map,coordinates_term))
        shifted_map = compile_term(term,Q,mesh;arguments=(Q,shifted_mesh))
        @test Base.invokelatest(shifted_map,1,1,1,1,1) ≈ coordinates(1)+shift

        for func in (GT.value,ForwardDiff.gradient)
            deps = (GT.leaf_term(func;is_compile_constant=true),GT.leaf_term(V),GT.leaf_term(dom),
                GT.leaf_term(:face),GT.leaf_term(1;is_compile_constant=true),GT.leaf_term(:field),
                GT.leaf_term(1;is_compile_constant=true),GT.leaf_term(:face_around),
                GT.leaf_term(:node),GT.leaf_term(:component))
            parent = GT.FormArgumentTerm(deps,2,reference,:interior)
            term = GT.TabulatedTerm(parent,GT.leaf_term(Q),GT.leaf_term(:point))
            shape = compile_term(term,Q,V;
                forbidden_accessors=("form_argument_accessor","shape_function_accessor","jacobian_accessor"))
            expected = GT.shape_function_accessor(func,V,Q)(1)
            for point in 1:npoints, dof in 1:GT.num_dofs(only(GT.reference_spaces(V)))
                actual = Base.invokelatest(shape,1,point,dof,1,1)
                @test actual ≈ expected(point)(dof)
                @test Base.invokelatest(shape,1,point,dof,2,1) == zero(actual)
            end

            # Evaluate the callable argument away from the quadrature points.
            untabulated = compile_term(parent,V,dom;hoist=true,
                forbidden_accessors=("form_argument_accessor","shape_function_accessor"))
            xi = SVector(0.23,0.31)
            mesh_face = GT.faces(dom)[1]
            phi = GT.physical_map_accessor(GT.value,mesh,Val(2))(mesh_face)
            x = reference ? xi : phi(xi)
            J = ForwardDiff.jacobian(phi,xi)
            reference_shapes = GT.shape_functions(only(GT.reference_spaces(V)))
            expected_values = map(reference_shapes) do s
                if func === GT.value
                    s(xi)
                else
                    gradient = ForwardDiff.gradient(s,xi)
                    reference ? gradient : transpose(inv(J))*gradient
                end
            end
            for dof in eachindex(reference_shapes)
                argument = Base.invokelatest(untabulated,1,1,dof,1,1)
                @test Base.invokelatest(argument,x) ≈ expected_values[dof]
                for (field,side) in ((2,1),(1,2))
                    masked = Base.invokelatest(untabulated,1,1,dof,field,side)
                    @test Base.invokelatest(masked,x) == zero(expected_values[dof])
                end
            end
            @test GT.prototype(parent)(x) ≈ first(expected_values)

            call = GT.optimize(GT.call_term(parent,GT.leaf_term(x)))
            @test call isa GT.CallTerm
            @test GT.prototype(call) ≈ first(expected_values)
            direct = compile_term(call,V,dom;hoist=true)
            @test Base.invokelatest(direct,1,1,1,1,1) ≈ first(expected_values)
        end

        # Scalar assembly reuses data expressions derived from the captured quadrature.
        term = GT.lambda_term(weight_term,:face,:point)
        term,data = GT.capture(GT.parametrize(term,Q))
        f = GT.evaluate(GT.statements_expr(GT.expression(term)),data)
        kernel = Base.invokelatest(f,Q)
        @test Base.invokelatest(kernel,1,1) ≈ weights(1)

    end
end

@testset "Masked entries of tensor-valued form arguments" begin
    # The value or Jacobian of a tensor-valued Lagrange form argument (TensorLagrangeTerm)
    # and its masked scalar entries (tensor_lagrange_entries) agree for every node,
    # component and point, also when the field mask is false.
    mesh = GT.cartesian_mesh((0,2,0,3),(2,1);boundary=false)
    mesh = GT.replace_node_coordinates(mesh,
        [SVector(x[1]+0.2x[2],x[2]+0.1x[1]*x[2]) for x in GT.node_coordinates(mesh)])
    dom = GT.interior(mesh)
    Q = GT.quadrature(dom,2)
    npoints = GT.num_points(only(GT.reference_quadratures(Q)))
    function compile(term,parameters...)
        term = GT.lambda_term(term,:face,:point,:node,:component,:field,:face_around)
        term,data = GT.capture(GT.parametrize(term,parameters...))
        f = GT.evaluate(GT.expression(term),data)
        Base.invokelatest(f,parameters...)
    end
    # Two components (= number of dimensions) and three (Jacobian not square).
    for (C,k) in ((2,1),(3,2)), func in (GT.value,ForwardDiff.jacobian)
        V = GT.lagrange_space(dom,k;tensor_size=Val((C,)))
        nnodes = div(GT.num_dofs(only(GT.reference_spaces(V))),C)
        deps = (GT.leaf_term(func;is_compile_constant=true),GT.leaf_term(V),GT.leaf_term(dom),
            GT.leaf_term(:face),GT.leaf_term(1;is_compile_constant=true),GT.leaf_term(:field),
            GT.leaf_term(1;is_compile_constant=true),GT.leaf_term(:face_around),
            GT.leaf_term(:node),GT.leaf_term(:component))
        parent = GT.FormArgumentTerm(deps,2,false,:interior)
        term = GT.tensor_lagrange_term(GT.TabulatedTerm(parent,GT.leaf_term(Q),GT.leaf_term(:point)))
        @test term isa GT.TensorLagrangeTerm
        entries = GT.tensor_lagrange_entries(term)
        @test size(entries) == size(GT.prototype(term))
        dense = compile(term,Q,V)
        compiled = map(entry -> compile(entry,Q,V),entries)
        for face in 1:2, point in 1:npoints, node in 1:nnodes, component in 1:C, field in (1,2)
            A = Base.invokelatest(dense,face,point,node,component,field,1)
            @test all(i -> Base.invokelatest(compiled[i],face,point,node,component,field,1) == A[i],
                eachindex(A))
            @test iszero(A) == (field == 2)
        end
    end
end

@testset "Complex coefficients of tensor-valued form arguments" begin
    # The expansion into masked entries keeps Julia's semantics for complex values: dot
    # conjugates its first argument, and real and imag apply to the coefficient.
    mesh = GT.cartesian_mesh((0,1,0,1),(2,2))
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,2)
    V = GT.lagrange_space(Ω,1;tensor_size=Val((2,)))
    c = 1.0 + 2.0im
    w = GT.analytical_field(x -> SVector(1.0+x[2],-3.0),Ω)
    J = ForwardDiff.jacobian
    A0 = GT.assemble_matrix((u,v) -> GT.∫(x -> J(u,x)⋅J(v,x),dΩ),Float64,V,V)
    M0 = GT.assemble_matrix((u,v) -> GT.∫(x -> u(x)⋅v(x),dΩ),Float64,V,V)
    b0 = GT.assemble_vector(v -> GT.∫(x -> v(x)⋅w(x),dΩ),Float64,V)
    matrix_cases = (
        ((u,v) -> GT.∫(x -> (c*J(u,x))⋅J(v,x),dΩ),conj(c)*A0),
        ((u,v) -> GT.∫(x -> J(u,x)⋅(c*J(v,x)),dΩ),c*A0),
        ((u,v) -> GT.∫(x -> conj(c*J(u,x))⋅J(v,x),dΩ),c*A0),
        ((u,v) -> GT.∫(x -> real(c*J(u,x))⋅J(v,x),dΩ),real(c)*A0),
        ((u,v) -> GT.∫(x -> imag(c*J(u,x))⋅J(v,x),dΩ),imag(c)*A0),
        ((u,v) -> GT.∫(x -> (c*u(x))⋅v(x),dΩ),conj(c)*M0))
    for (a,expected) in matrix_cases
        @test GT.assemble_matrix(a,ComplexF64,V,V) ≈ expected
    end
    @test GT.assemble_vector(v -> GT.∫(x -> (c*v(x))⋅w(x),dΩ),ComplexF64,V) ≈ conj(c)*b0
end

@testset "Branches on symbolic entries" begin
    # Comparisons of symbolic entries depend on run-time values: they throw (instead of
    # Base's false), and an expanded call that branches on them stays a dense call.
    e = GT.symbolic_value(GT.leaf_term(:s;prototype=1.0))
    for f in (iszero,isone,isnan,isfinite,x -> x == x,x -> isequal(x,x),x -> x == 0)
        @test_throws GT.SymbolicBranchError f(e)
    end
    @test iszero(zero(e)) # no groups: zero for all loop indices
    mesh = GT.cartesian_mesh((0,1,0,1),(2,2))
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,2)
    V = GT.lagrange_space(Ω,1;tensor_size=Val((2,)))
    J = ForwardDiff.jacobian
    # J[1,1] is zero for the DOFs of the second component and nonzero at the integration
    # points for those of the first (Q1), i.e. f(J) = J + P1*J.
    f(M) = iszero(M[1,1]) ? M : 2*M
    P1 = GT.uniform_quantity(SMatrix{2,2}(1.0,0.0,0.0,0.0))
    A = GT.assemble_matrix((u,v) -> GT.∫(x -> GT.call(f,J(u,x))⋅J(v,x),dΩ),Float64,V,V)
    expected = GT.assemble_matrix((u,v) -> GT.∫(x -> (J(u,x)+P1*J(u,x))⋅J(v,x),dΩ),Float64,V,V)
    @test A ≈ expected
end

@testset "Indexed arguments and plain values" begin
    # A form at the DOF values of g and h equals the integral of the form at g and h.
    mesh = GT.cartesian_mesh((0,1,0,2),(3,2);simplexify=false)
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,4)
    V = GT.lagrange_space(Ω,2;tensor_size=Val((2,)))
    W = GT.lagrange_space(Ω,2)
    J,∇ = ForwardDiff.jacobian,ForwardDiff.gradient
    f_,s_ = x->SVector(1+x[2],x[1]*x[2]),x->1+x[1]*x[2]
    g_,h_,r_ = x->SVector(x[1]^2-x[2],3+x[1]*x[2]),x->SVector(1-x[2]^2,x[1]),x->x[1]+x[2]^2
    f,s,g,h,r = map(q->GT.analytical_field(q,Ω),(f_,s_,g_,h_,r_))
    c,E = SVector(2.0,-1.0),SMatrix{2,2}(1.0,2.0,0.5,3.0)
    dofs(q,space) = GT.free_values(GT.interpolate(q,space))
    integral(F,measure=dΩ) = sum(GT.∫(GT.analytical_field(F,Ω),measure))
    linear = (
        ((v,x)->v(x)[2]*s(x), x->g_(x)[2]*s_(x)),
        ((v,x)->s(x)*v(x)[2], x->g_(x)[2]*s_(x)),
        ((v,x)->v(x)[1]-3*v(x)[2], x->g_(x)[1]-3*g_(x)[2]),
        ((v,x)->f(x)[1]*v(x)[1]*x[2], x->f_(x)[1]*g_(x)[1]*x[2]),
        ((v,x)->x[1]*J(v,x)[1,2], x->x[1]*J(g_,x)[1,2]),
        ((v,x)->J(v,x)[2]*s(x), x->J(g_,x)[2,1]*s_(x)),
        ((v,x)->(J(v,x)+transpose(J(v,x)))[1,2]*x[2], x->(J(g_,x)[1,2]+J(g_,x)[2,1])*x[2]),
        ((v,x)->c⋅v(x), x->c⋅g_(x)),
        ((v,x)->v(x)⋅c+c'*v(x), x->2*(c⋅g_(x))),
        ((v,x)->(c*s(x)+f(x)-c)⋅(E*v(x)), x->(c*s_(x)+f_(x)-c)⋅(E*g_(x))),
        ((v,x)->(1+s(x))*(v(x)-c)[1]+(1+s(x))*c[1], x->(1+s_(x))*g_(x)[1]))
    for (l,F) in linear
        b = GT.assemble_vector(v->GT.∫(x->l(v,x),dΩ),Float64,V)
        @test b⋅dofs(g,V) ≈ integral(F)
    end
    @test GT.assemble_vector(w->GT.∫(x->x[1]*w(x),dΩ),Float64,W)⋅dofs(r,W) ≈ integral(x->x[1]*r_(x))
    bilinear = (
        ((u,v,x)->u(x)[1]*v(x)[2], x->h_(x)[1]*g_(x)[2]),
        ((u,v,x)->J(u,x)[1,2]*v(x)[1], x->J(h_,x)[1,2]*g_(x)[1]),
        ((u,v,x)->(E*u(x))⋅v(x)+x[2]*u(x)[2]*v(x)[2], x->(E*h_(x))⋅g_(x)+x[2]*h_(x)[2]*g_(x)[2]))
    for (a,F) in bilinear
        A = GT.assemble_matrix((u,v)->GT.∫(x->a(u,v,x),dΩ),Float64,V,V)
        @test dofs(g,V)⋅(A*dofs(h,V)) ≈ integral(F)
    end
    # Sides of a skeleton: the first index of v selects the side, not a component.
    Λ = GT.skeleton(mesh)
    dΛ = GT.measure(Λ,4)
    b = GT.assemble_vector(v->GT.∫(x->v[1](x)[2]+J(v[2],x)[1,1]+x[1]*v[2](x)[1],dΛ),Float64,V)
    gh = GT.interpolate(g,V)
    @test b⋅GT.free_values(gh) ≈ sum(GT.∫(x->gh[1](x)[2]+J(gh[2],x)[1,1]+x[1]*gh[2](x)[1],dΛ))
    # Only the indexed component is computed (one update for each of the 9 unrolled nodes).
    contribution = only(GT.contributions(GT.∫(x->s(x)*GT.form_argument_quantity(V,1)(x)[2],dΩ)))
    _,cache = GT.assemble_vector(v->GT.∫(x->s(x)*v(x)[2],dΩ),Float64,V;reuse=Val(true))
    code = string(GT.expression(GT.optimize(GT.write_assemble_vector(contribution,V;allocation=cache.alloc))))
    @test count("+=",code) == 9
    @test !occursin("SVector",code)
end

@testset "Components and fields without contributions" begin
    # Only the components that a form contributes to are accumulated and scattered: one
    # vector per component, equal ones shared. COO assembly takes whole element vectors.
    mesh = GT.cartesian_mesh((0,1,0,2),(3,2);simplexify=false)
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,4)
    dΛ = GT.measure(GT.skeleton(mesh),4)
    V = GT.lagrange_space(Ω,2;tensor_size=Val((3,)),dirichlet_boundary=GT.boundary(mesh;group_names=["1-face-1"]))
    V4 = GT.lagrange_space(Ω,4;tensor_size=Val((3,)))
    X = GT.cartesian_product(V,GT.lagrange_space(Ω,1))
    s = GT.analytical_field(x->1+x[1]*x[2],Ω)
    c = SVector(1.0,2.0,3.0)
    coo = (;vector=GT.monolithic_assembly(GT.coo_assembly()))
    scatter = r"contribute_element_block!\(alloc, (\w+), domain_face, (\d+), (\d+), (\d+)(?:, (\d+), (\d+))?\)"
    # Per form: space, the (base, rows, row stride) of each scatter, number of element vectors.
    forms = (
        (v->GT.∫(x->s(x)*v(x)[2],dΩ), V, [(1,9,3)], 1),
        (v->GT.∫(x->s(x)*v(x)[2],dΩ), V4, [(1,25,3)], 1), # nodes not unrolled
        (v->GT.∫(x->v(x)[1]+s(x)*v(x)[3],dΩ), V, [(0,9,3),(2,9,3)], 2),
        (v->GT.∫(x->s(x)*(v(x)[1]+v(x)[2]),dΩ), V, [(0,9,3),(1,9,3)], 1),
        (v->GT.∫(x->ForwardDiff.jacobian(v,x)[3,1]*s(x),dΩ), V, [(2,9,3)], 1),
        (v->GT.∫(x->s(x)*(c⋅v(x)),dΩ), V, [(0,27,1)], 1), # all components: one block
        (v->GT.∫(x->0*v(x)[1],dΩ), V, [], 0),
        (v->GT.∫(x->v[2](x)[1]-v[1](x)[2],dΛ), V, [(1,9,3),(27,9,3)], 2),
        (((v,q),)->GT.∫(x->s(x)*v(x)[2],dΩ), X, [(1,9,3)], 1),
        (((v,q),)->GT.∫(x->s(x)*q(x),dΩ), X, [(27,4,1)], 1),
        (((v,q),)->GT.∫(x->v(x)[3]+s(x)*q(x),dΩ), X, [(2,9,3),(27,4,1)], 2),
        (((v,q),)->GT.∫(x->c⋅v(x),dΩ), X, [(0,27,1)], 1))
    for (l,space,blocks,nvectors) in forms
        expected = GT.assemble_vector(l,Float64,space;assembly_method=coo)
        b,cache = GT.assemble_vector(l,Float64,space;reuse=Val(true))
        @test b ≈ expected atol=1e-14
        @test GT.update_vector!(b,cache) ≈ expected atol=1e-14
        argument = GT.form_argument_quantity(space,1)
        contribution = only(GT.contributions(l(argument)))
        term = GT.optimize(GT.write_assemble_vector(contribution,space;allocation=cache.alloc))
        code = string(Base.remove_linenums!(GT.expression(term)))
        calls = collect(eachmatch(scatter,code))
        numbers(m) = map(i->m[i] === nothing ? 1 : parse(Int,m[i]),(2,3,5))
        @test map(numbers,calls) == blocks
        @test count("contribute_element",code) == length(blocks)
        @test length(unique(m[1] for m in calls)) == nvectors
        @test count("fill!",code) == nvectors
    end
    for (l,space) in forms[[2,8,11]] # nodes not unrolled, two sides, two fields
        @test GT.assemble_vector(l,Float64,space;execution=GT.CPUThreadedExecution()) ≈
            GT.assemble_vector(l,Float64,space;assembly_method=coo) atol=1e-14
    end
end

@testset "Tables are reused only once filled" begin
    # The table of the shape functions for all points is filled in a node loop around the node
    # loop of the products: there, the products read the shape functions of all nodes, which are
    # not in this table yet. Nodes unrolled (k=2) and not (k=3).
    Ω = GT.interior(GT.cartesian_mesh((0,1,0,1),(2,2)))
    E = SMatrix{2,2}(1.0,2.0,0.5,3.0)
    for k in (2,3)
        dΩ = GT.measure(Ω,2k)
        V = GT.lagrange_space(Ω,k;tensor_size=Val((2,)))
        a(u,v,x) = (E*u(x))⋅v(x)
        b(u,v,x) = x[2]*u(x)[2]*v(x)[2]
        assemble(f) = GT.assemble_matrix((u,v)->GT.∫(x->f(u,v,x),dΩ),Float64,V,V)
        @test assemble((u,v,x)->a(u,v,x)+b(u,v,x)) ≈ assemble(a)+assemble(b)
    end
end

@testset "Tables shared by equal spaces" begin
    # Spaces created separately, also with other DOF numberings, use one table if their shape
    # functions are equal.
    mesh = GT.cartesian_mesh((0,1,0,1),(2,3))
    Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
    dΩ,dΓ = GT.measure(Ω,4),GT.measure(Γ,4)
    space(k=2;kwargs...) = GT.lagrange_space(Ω,k;kwargs...)
    V = space()
    f = GT.analytical_field(x->1+x[1]*x[2],Ω)
    ∇ = ForwardDiff.gradient
    l((v,w)) = GT.∫(x->f(x)*v(x)+x⋅∇(w,x),dΩ) + GT.∫(x->v(x)-w(x),dΓ)
    a((u,p),(v,q)) = GT.∫(x->∇(u,x)⋅∇(v,x)+p(x)*v(x)-f(x)*p(x)*q(x),dΩ) + GT.∫(x->u(x)*q(x),dΓ)
    count_tables(V) = begin
        integral = l(GT.form_argument_quantity(V,1))
        terms = map(c -> GT.optimize(GT.write_assemble_vector(c,V)),GT.contributions(integral))
        spaces = Base.IdSet{Any}()
        visit(t) = t isa GT.FormArgumentTerm ? push!(spaces,GT.value(GT.dependencies(t)[2])) : foreach(visit,GT.dependencies(t))
        foreach(visit,GT.share_form_argument_spaces(terms))
        length(spaces)
    end
    for (W,ntables) in ((V,1),(space(),1),(space(;dirichlet_boundary=Γ),1),(space(;continuous=Val(false)),1),(space(1),2),
            (GT.lagrange_space(GT.interior(mesh),2),1),(space(2;space_type=Val(:P)),2))
        X = V×W
        @test count_tables(X) == ntables
        # The blocks of the product space are those of the form with one space at a time.
        b = GT.assemble_vector(l,Float64,X)
        @test b ≈ vcat(GT.assemble_vector(v->GT.∫(x->f(x)*v(x),dΩ)+GT.∫(x->v(x),dΓ),Float64,V),
            GT.assemble_vector(w->GT.∫(x->x⋅∇(w,x),dΩ)-GT.∫(x->w(x),dΓ),Float64,W))
        A = GT.assemble_matrix(a,Float64,X,X)
        rectangular(form,U1,U2) = GT.assemble_matrix(form,Float64,U1,U2)
        @test A ≈ [rectangular((u,v)->GT.∫(x->∇(u,x)⋅∇(v,x),dΩ),V,V) rectangular((p,v)->GT.∫(x->p(x)*v(x),dΩ),W,V);
            rectangular((u,q)->GT.∫(x->u(x)*q(x),dΓ),V,W) rectangular((p,q)->GT.∫(x->-1.0*f(x)*p(x)*q(x),dΩ),W,W)]
    end
end

@testset "Values and quantities as parameters" begin
    Ω = GT.interior(GT.cartesian_mesh((0,1,0,1),(2,2)))
    dΩ = GT.measure(Ω,2)
    V = GT.lagrange_space(Ω,1;tensor_size=Val((2,)))
    c,c2 = SVector(1.0,2.0),SVector(-3.0,0.5)
    p = GT.parameter(c)
    form(q) = v->GT.∫(x->q⋅v(x),dΩ)
    expected = GT.assemble_vector(form(c2),Float64,V)
    for (q,parameter,parameter2) in ((c,c,c2),(GT.uniform_quantity(c),c,c2),(p,p,GT.parameter(c2)))
        b,cache = GT.assemble_vector(form(q),Float64,V;parameters=(parameter,),reuse=Val(true))
        @test b ≈ GT.assemble_vector(form(c),Float64,V)
        @test GT.update_vector!(b,cache;parameters=(parameter2,)) ≈ expected
        @test_throws ArgumentError GT.update_vector!(b,cache;parameters=(GT.uniform_quantity(c2),))
    end
    q = GT.uniform_quantity(c)
    @test_throws ArgumentError GT.assemble_vector(form(q),Float64,V;parameters=(q,))
    @test_throws ArgumentError GT.assemble_matrix((u,v)->GT.∫(x->(q⋅u(x))*(q⋅v(x)),dΩ),Float64,V,V;parameters=(q,))
end

@testset "Parameters equal to other values of the form" begin
    mesh = GT.cartesian_mesh((0,1,0,1),(2,2))
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,2)
    GT.group_interior_faces!(mesh;group_name="interior_faces")
    dΛ = GT.measure(GT.skeleton(mesh;group_names=["interior_faces"]),2)
    V = GT.lagrange_space(Ω,1)
    wh = GT.interpolate(GT.analytical_field(x->1+x[1],Ω),V)
    ∇ = ForwardDiff.gradient
    function test_update(form,p,q)
        A,cache = GT.assemble_matrix(form(p...),Float64,V,V;parameters=p,reuse=Val(true))
        @test A ≈ GT.assemble_matrix(form(p...),Float64,V,V)
        GT.update_matrix!(A,cache;parameters=q)
        @test A ≈ GT.assemble_matrix(form(q...),Float64,V,V)
    end
    # The literals of the compiler (field and face numbers, no factor of an integral) are no parameters.
    volume(s) = (u,v)->GT.∫(x->s*u(x)*v(x),dΩ)
    skeleton(s) = (u,v)->GT.∫(x->s*(wh[1](x)+wh[2](x))*u[1](x)*v[2](x),dΛ)
    factor(s) = (u,v)->s*GT.∫(x->u(x)*v(x),dΩ) + GT.∫(x->∇(u,x)⋅∇(v,x),dΩ)
    for p in (0,1,2,true), form in (volume,skeleton,factor)
        test_update(form,(p,),(p isa Bool ? !p : p+3,))
    end
    # Parameters with equal values: GT.parameter makes them distinct.
    two(s,t) = (u,v)->GT.∫(x->s*(u(x)*v(x))+t*(∇(u,x)⋅∇(v,x)),dΩ)
    test_update(two,(1.0,2.0),(3.0,3.0))
    test_update(two,map(GT.parameter,(1.0,1.0)),map(GT.parameter,(3.0,5.0)))
    p = GT.parameter(1.0)
    for parameters in ((1.0,1.0),(p,p))
        @test_throws ArgumentError GT.assemble_matrix(two(parameters...),Float64,V,V;parameters)
    end
    # A literal of the form equal to the parameter: GT.parameter(2.0) replaces only the parameter.
    literal(s) = (u,v)->GT.∫(x->s*(2.0*(u(x)*v(x))),dΩ)
    test_update(literal,(GT.parameter(2.0),),(GT.parameter(3.0),))
end

@testset "User matrix assembly and shared integration data" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    k = 2
    measure = GT.measure(omega,2*k)
    V = GT.lagrange_space(omega,k)
    a = (u,v) -> GT.∫(x -> dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure)
    integral = a(GT.form_argument_quantity(V,2),GT.form_argument_quantity(V,1))
    contribution = only(GT.contributions(integral))
    Q = GT.quadrature(contribution)
    # COO scatters through global DOF IDs, so the kernel also reads DOFData.
    coo = (;matrix=GT.monolithic_assembly(GT.coo_assembly()))
    A,cache = GT.assemble_matrix(a,Float64,V,V;reuse=Val(true),assembly_method=coo)
    term = GT.optimize(GT.write_assemble_matrix(contribution,V,V;allocation=cache.alloc))
    captured,data = GT.capture(GT.parametrize(term))
    assembly = captured.body.body
    @test GT.prototype(assembly.alloc) === cache.alloc
    @test !any(value -> value === cache.alloc,data)
    expr = GT.expression(assembly.term)
    constructors = Dict(:mesh_coordinate_data => Expr[], :mesh_face_node_data => Expr[],
        :reference_geometry_data => Expr[], :mesh_integration_data => Expr[],
        :space_integration_data => Expr[], :DOFData => Expr[], :domain_integration_data => Expr[],
        :mesh_face_side_data => Expr[])
    callables = GT.JacobianSumCallable[]
    function collect_constructors(node)
        node isa Expr || return
        if node.head === :call && node.args[1] isa Symbol && haskey(constructors,node.args[1])
            push!(constructors[node.args[1]],node)
        elseif node.head === :call && node.args[1] isa GT.JacobianSumCallable
            push!(callables,node.args[1])
        end
        foreach(collect_constructors,node.args)
    end
    collect_constructors(expr)
    @test count(value -> value === V,data) == 1
    @test count(value -> value === Q,data) == 1
    @test GT.expression(assembly.space_trial) == GT.expression(assembly.space_test)
    # Minimal bundles, each requested once; the combined bundle is not used.
    @test length(unique(constructors[:mesh_coordinate_data])) == 1
    @test length(unique(constructors[:mesh_face_node_data])) == 1
    @test length(unique(constructors[:reference_geometry_data])) == 1
    @test isempty(constructors[:mesh_integration_data])
    @test length(unique(constructors[:domain_integration_data])) == 1
    @test isempty(constructors[:mesh_face_side_data])
    @test length(unique(constructors[:space_integration_data])) == 1
    @test length(unique(callables)) == 1
    @test only(unique(callables)) === GT.JacobianSumCallable{3,3,0.0,8,false}()
    space_arg = only(arg for (arg,value) in zip(captured.args,data) if value === V)
    quadrature_arg = only(arg for (arg,value) in zip(captured.args,data) if value === Q)
    mesh_expr = :(GT.mesh(GT.domain($quadrature_arg)))
    coordinate_data_expr = first(constructors[:mesh_coordinate_data])
    face_node_data_expr = first(constructors[:mesh_face_node_data])
    geometry_data_expr = first(constructors[:reference_geometry_data])
    space_data_expr = first(constructors[:space_integration_data])
    @test coordinate_data_expr.args[2:end] == [mesh_expr]
    @test face_node_data_expr.args[2:end] == [mesh_expr,Val(3)]
    @test geometry_data_expr.args[2:end] == [mesh_expr,quadrature_arg]
    @test space_data_expr.args[3:4] == [space_arg,quadrature_arg]

    empty!(callables)
    assembly_expr = GT.expression(assembly)
    collect_constructors(assembly_expr)
    @test !isempty(callables)
    @test all(callable -> callable === GT.JacobianSumCallable{3,3,0.0,8,false}(),callables)
    @test !occursin("num_points_accessor",string(assembly_expr))
    @test !occursin("max_num_reference_dofs",string(assembly_expr))
    @test !occursin("dofs_accessor",string(assembly_expr))
    @test !occursin("mesh_face_side_data",string(assembly_expr))
    @test !occursin("eltype(alloc)",string(assembly_expr))
    @test length(unique(constructors[:DOFData])) == 1

    # Assemble the independent reference with the existing accessor kernels.
    expected = zeros(GT.num_free_dofs(V),GT.num_free_dofs(V))
    dofs = GT.dofs_accessor(V,omega)
    gradients = GT.shape_function_accessor(ForwardDiff.gradient,V,Q)
    weights = GT.weight_accessor(Q)
    npoints = GT.num_points_accessor(Q)
    for face in 1:GT.num_faces(omega)
        ids = dofs(face,1)
        point_gradients = gradients(face,1)
        point_weights = weights(face)
        for point in 1:npoints(face)
            dof_gradients = point_gradients(point)
            values = [dof_gradients(i) for i in eachindex(ids)]
            weight = point_weights(point)
            for j in eachindex(ids), i in eachindex(ids)
                expected[ids[i],ids[j]] += dot(values[i],values[j])*weight
            end
        end
    end
    @test size(A) == (125,125)
    @test Matrix(A) ≈ expected rtol=1e-12 atol=1e-13
    @test norm(A-A',Inf) < 1e-11
    @test norm(A*ones(size(A,2)),Inf) < 1e-11
    kernel = Base.invokelatest(only(cache.loops).prepare)
    element_buffers = [getfield(kernel,name) for name in fieldnames(typeof(kernel))
        if getfield(kernel,name) isa Matrix{Float64}]
    @test length(element_buffers) == 1
    GT.update_matrix!(A,cache)
    @test Matrix(A) ≈ expected rtol=1e-12 atol=1e-13
    updated_kernel = Base.invokelatest(only(cache.loops).prepare)
    @test any(name -> getfield(updated_kernel,name) === only(element_buffers),fieldnames(typeof(updated_kernel)))

    A32,cache32 = GT.assemble_matrix(a,Float32,V,V;reuse=Val(true),assembly_method=(;))
    @test eltype(A32) === Float32
    @test Matrix(A32) ≈ expected rtol=2e-6 atol=2e-6
    GT.update_matrix!(A32,cache32)
    @test Matrix(A32) ≈ expected rtol=2e-6 atol=2e-6
end

@testset "Metadata loop bounds for mixed DG fields" begin
    mesh = GT.cartesian_mesh((0,2,0,1),(2,1);boundary=false,simplexify=false)
    omega = GT.interior(mesh)
    measure = GT.measure(omega,4)
    V1 = GT.lagrange_space(omega,1;continuous=Val(false))
    V2 = GT.lagrange_space(omega,2;continuous=Val(false))
    trial = GT.cartesian_product(V1,V2)
    test = trial
    a = ((u1,u2),(v1,v2)) -> GT.∫(x -> (u1(x)+2u2(x))*(v1(x)+3v2(x)),measure)
    integral = a(GT.form_argument_quantity(trial,2),GT.form_argument_quantity(test,1))
    contribution = only(GT.contributions(integral))
    Q = GT.quadrature(contribution)
    matrix_term = GT.write_assemble_matrix(contribution,trial,test)
    @test GT.bindings(matrix_term) == (:alloc,:domain_face,:point,:field_2,:field_1,
        :face_around_2,:face_around_1,
        :dof_2_node,:dof_1_node,:dof_2_component,:dof_1_component)

    # The bounds must follow each field rather than the largest field.
    expected = zeros(GT.num_free_dofs(test),GT.num_free_dofs(trial))
    trial_shapes = map(V -> GT.shape_function_accessor(GT.value,V,Q),GT.fields(trial))
    test_shapes = map(V -> GT.shape_function_accessor(GT.value,V,Q),GT.fields(test))
    trial_dofs = map(V -> GT.dofs_accessor(V,omega),GT.fields(trial))
    test_dofs = map(V -> GT.dofs_accessor(V,omega),GT.fields(test))
    column_offsets = (0,GT.num_free_dofs(V1))
    row_offsets = (0,GT.num_free_dofs(V1))
    weights = GT.weight_accessor(Q)
    npoints = GT.num_points_accessor(Q)
    for face in 1:GT.num_faces(omega), point in 1:npoints(face)
        weight = weights(face)(point)
        for row_field in 1:2, column_field in 1:2
            rows = test_dofs[row_field](face,1)
            columns = trial_dofs[column_field](face,1)
            row_values = test_shapes[row_field](face,1)(point)
            column_values = trial_shapes[column_field](face,1)(point)
            for j in eachindex(columns), i in eachindex(rows)
                row = row_offsets[row_field]+rows[i]
                column = column_offsets[column_field]+columns[j]
                row_factor = row_field == 1 ? 1 : 3
                column_factor = column_field == 1 ? 1 : 2
                expected[row,column] += row_factor*column_factor*row_values(i)*column_values(j)*weight
            end
        end
    end
    A = GT.assemble_matrix(a,Float64,trial,test;assembly_method=(;))
    @test Matrix(A) ≈ expected rtol=1e-12 atol=1e-13

    # Vector templates use the same metadata bounds without quadrature accessors.
    l = v -> GT.∫(x -> v[1](x)+v[2](x),measure)
    vector_contribution = only(GT.contributions(l(GT.form_argument_quantity(test,1))))
    b,cache = GT.assemble_vector(l,Float32,test;reuse=Val(true),assembly_method=(;))
    vector_term = GT.optimize(GT.write_assemble_vector(vector_contribution,test;allocation=cache.alloc))
    captured,_ = GT.capture(GT.parametrize(vector_term))
    vector_expr = GT.expression(captured)
    @test !occursin("num_points_accessor",string(vector_expr))
    @test !occursin("max_num_reference_dofs",string(vector_expr))
    @test !occursin("dofs_accessor",string(vector_expr))
    # Prepared positions replace the DOF IDs, except for storage without them.
    @test occursin("contribute_element_block!",string(vector_expr))
    @test !occursin("DOFData",string(vector_expr))
    coo = GT.allocate_vector(Float32,test,GT.domain(vector_contribution);
        assembly_method=(;vector=GT.monolithic_assembly(GT.coo_assembly())))
    coo_term = GT.optimize(GT.write_assemble_vector(vector_contribution,test;allocation=coo))
    @test occursin("DOFData",string(GT.expression(first(GT.capture(GT.parametrize(coo_term))))))
    @test !occursin("eltype(alloc)",string(vector_expr))
    @test eltype(b) === Float32
    @test sum(b) ≈ 2prod((2,1))
    expected_b = copy(b)
    GT.update_vector!(b,cache)
    @test b ≈ expected_b
end

@testset "Order 2 preserves the inlined assembly scalar type" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    for k in (1,2)
        measure = GT.measure(omega,2*k)
        V = GT.lagrange_space(omega,k)
        a = (u,v) -> GT.∫(x -> dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure)
        expected = Matrix(GT.assemble_matrix(a,Float64,V,V;assembly_method=(;)))
        for T in (Float32,Float64), array_cse in (false,true)
            options = (;order=2,array_cse,topological_sort=true,array_aliasing=true,licm="binomial")
            A,cache = GT.assemble_matrix(a,T,V,V;reuse=Val(true),assembly_method=(;),optimize_options=options)
            tolerance = T === Float32 ? 2e-6 : 1e-12
            @test eltype(A) === T
            @test Matrix(A) ≈ expected rtol=tolerance atol=tolerance
            GT.update_matrix!(A,cache;parameters=())
            @test Matrix(A) ≈ expected rtol=tolerance atol=tolerance
        end
    end
end

# Terms with and without element-dependent factors in one integrand use the same shape
# function values in the element loop and in a table filled before it. The references are
# assembled term by term, or are multiples of the mass matrix, so that no reference
# contains such a combination.
@testset "Integrands with element-dependent and independent terms" begin
    gradient = ForwardDiff.gradient
    velocity = GT.uniform_quantity(SVector(1.0,2.0,3.0))
    s = 1.25
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    three = GT.analytical_field(x->3.0,omega)
    for k in (1,2,3)
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k)
        three_h = GT.interpolate(three,V)
        assemble = (f;kwargs...) -> GT.assemble_matrix((u,v)->GT.∫(x->f(u,v,x),measure),Float64,V,V;kwargs...)
        M = assemble((u,v,x)->u(x)*v(x))
        @test sum(M) ≈ 1
        C = assemble((u,v,x)->(gradient(u,x)⋅velocity)*v(x))
        convection_reaction = (u,v,x)->(gradient(u,x)⋅velocity)*v(x)+s*u(x)*v(x)
        for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=3))
            @test assemble(convection_reaction;execution) ≈ C+s*M rtol=1e-13
            @test assemble((u,v,x)->three(x)*u(x)*v(x)+s*u(x)*v(x);execution) ≈ (3+s)*M rtol=1e-13
        end
        # The reaction coefficient as a parameter: the table is refilled at every update.
        A,cache = GT.assemble_matrix((u,v)->GT.∫(x->convection_reaction(u,v,x),measure),Float64,V,V;
            parameters=(s,),reuse=Val(true))
        @test A ≈ C+s*M rtol=1e-13
        GT.update_matrix!(A,cache;parameters=(2.5,))
        @test A ≈ C+2.5*M rtol=1e-13
        # Two integrals over one measure are merged into one integrand.
        separate = (u,v)->GT.∫(x->three_h(x)*u(x)*v(x),measure)+GT.∫(x->s*u(x)*v(x),measure)
        @test GT.assemble_matrix(separate,Float64,V,V) ≈ (3+s)*M rtol=1e-13
        b = GT.assemble_vector(v->GT.∫(x->three(x)*v(x)+s*v(x),measure),Float64,V)
        @test b ≈ (3+s)*M*ones(size(M,2)) rtol=1e-13
    end
end

@testset "Merged measures and fused initialization" begin
    mesh = GT.cartesian_mesh((0,1,0,1),(4,3);simplexify=false)
    omega = GT.interior(mesh)
    GT.group_faces(mesh,2)["fused empty"] = Int32[]
    empty_domain = GT.interior(mesh;group_names=["fused empty"])
    measure4,measure2,empty_measure = GT.measure(omega,4),GT.measure(omega,2),GT.measure(empty_domain,2)
    V = GT.lagrange_space(omega,2)
    gradient = ForwardDiff.gradient
    stiffness = (u,v) -> GT.∫(x->gradient(u,x)⋅gradient(v,x),measure4)
    mass = (u,v) -> GT.∫(x->u(x)*v(x),measure4)
    lumped = (u,v) -> GT.∫(x->u(x)*v(x),measure2)
    A_stiffness = GT.assemble_matrix(stiffness,Float64,V,V)
    A_mass = GT.assemble_matrix(mass,Float64,V,V)
    A_lumped = GT.assemble_matrix(lumped,Float64,V,V)

    # Integrals over the same measure are one contribution and one kernel.
    merged = (u,v) -> stiffness(u,v) - 3*mass(u,v)
    integral = merged(GT.form_argument_quantity(V,2),GT.form_argument_quantity(V,1))
    @test length(GT.contributions(integral)) == 1
    @test GT.assemble_matrix(merged,Float64,V,V) ≈ A_stiffness - 3A_mass rtol=1e-13
    @test sum(GT.∫(x->1.0,measure4) + GT.∫(x->2.0,measure4)) ≈ 3
    @test length(GT.contributions(GT.∫(x->1.0,measure4) + GT.∫(x->1.0,measure2))) == 2

    # Different measures, including an empty domain, give one kernel each and
    # share one fused initialization.
    form = (u,v) -> stiffness(u,v) + lumped(u,v) + GT.∫(x->u(x)*v(x),empty_measure)
    expected = A_stiffness + A_lumped
    for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=3))
        A,cache = GT.assemble_matrix(form,Float64,V,V;reuse=Val(true),execution)
        @test length(cache.loops) == 3
        @test A ≈ expected rtol=1e-13
        GT.update_matrix!(A,cache)
        @test A ≈ expected rtol=1e-13
    end
    f = GT.analytical_field(x->1+x[1],omega)
    load = v -> GT.∫(x->v(x),measure4) + GT.∫(x->f(x)*v(x),measure2) + GT.∫(x->v(x),empty_measure)
    b = GT.assemble_vector(load,Float64,V)
    @test b ≈ GT.assemble_vector(v->GT.∫(x->v(x),measure4),Float64,V) +
        GT.assemble_vector(v->GT.∫(x->f(x)*v(x),measure2),Float64,V) rtol=1e-13

    # One copy of each integration array for all kernels of the form.
    A,cache = GT.assemble_matrix(form,Float64,V,V;reuse=Val(true))
    integral = form(GT.form_argument_quantity(V,2),GT.form_argument_quantity(V,1))
    contributions = GT.contributions(integral)
    terms = map(eachindex(contributions)) do i
        allocation = GT.matrix_assembly_contribution_allocation(cache.alloc,i)
        GT.optimize(GT.write_assemble_matrix(contributions[i],V,V;allocation))
    end
    fused,values,active = GT.fused_assembly_expression(terms,map(GT.domain,contributions),())
    @test active == [1,2]
    counts = Dict{Symbol,Int}()
    function count_calls(node)
        node isa Expr || return
        if node.head === :call && node.args[1] isa Symbol
            counts[node.args[1]] = get(counts,node.args[1],0)+1
        end
        foreach(count_calls,node.args)
    end
    count_calls(fused)
    @test counts[:mesh_coordinate_data] == 1
    @test counts[:mesh_face_node_data] == 1
    @test counts[:domain_integration_data] == 1
    @test counts[:reference_geometry_data] == 2 # one per quadrature rule
    @test count(value -> value === mesh,values) == 1 # folded navigation
    @test length(GT.evaluate(fused,values)) == 2

    # Serial re-assembly with several (differently typed) kernels does not allocate.
    update_bytes(update!,output,cache) = @allocated update!(output,cache;parameters=())
    b,vector_cache = GT.assemble_vector(load,Float64,V;reuse=Val(true))
    for _ in 1:2
        update_bytes(GT.update_matrix!,A,cache)
        update_bytes(GT.update_vector!,b,vector_cache)
    end
    @test update_bytes(GT.update_matrix!,A,cache) == 0
    @test update_bytes(GT.update_vector!,b,vector_cache) == 0
end

# Generated names are numbered per code generation (no gensym), so the same generation gives
# the same expression and GT.evaluate reuses the compiled code.
@testset "Code generation names" begin
    names = GT.with_codegen_names() do
        a = GT.codegen_name(:worker)
        inner = GT.with_codegen_names(() -> GT.codegen_name(:worker))
        (a,inner,GT.codegen_name(:workspace))
    end
    @test names == (:worker__1,:worker__1,:workspace__2)
    @test GT.with_codegen_names(() -> GT.codegen_name(:worker)) === :worker__1
    # Outside a code generation: unique, marked by "__u".
    a,b = GT.codegen_name(:worker),GT.codegen_name(:worker)
    @test a !== b && startswith(string(a),"worker__u")

    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2))
    Ω = GT.interior(mesh)
    dΩ = GT.measure(Ω,4)
    V = GT.lagrange_space(Ω,2)
    Vv = GT.lagrange_space(Ω,2;tensor_size=Val((3,)))
    a_scalar = (u,v)->GT.∫(x->dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),dΩ)
    a_vector = (u,v)->GT.∫(x->dot(ForwardDiff.jacobian(u,x),ForwardDiff.jacobian(v,x)),dΩ)
    l = v->GT.∫(x->v(x),dΩ)
    for execution in (GT.SerialExecution(),GT.CPUThreadedExecution(workers=2))
        builds = (()->GT.assemble_matrix(a_scalar,Float64,V,V;execution),
            ()->GT.assemble_matrix(a_vector,Float64,Vv,Vv;execution),
            ()->GT.assemble_vector(l,Float64,V;execution))
        for build in builds
            build()
            n = length(GT.EVALUATED_EXPRS)
            build()
            @test length(GT.EVALUATED_EXPRS) == n
        end
    end
end

# Operators that are not tabulated are evaluated on the shape functions of the cell, which on
# a facet is the cell on the selected side.
@testset "User-defined operators on form arguments" begin
    warp(x) = x+0.05*sin(3x[1]+x[2])*ones(typeof(x))
    J = ForwardDiff.jacobian
    scaled(v,x) = 2.0*v(x)
    slope(v,x) = ForwardDiff.gradient(v,x)[1]
    laplacian(v,x) = tr(ForwardDiff.hessian(v,x))
    divergence(v,x) = tr(J(v,x))
    for simplexify in (false,true)
        mesh = GT.cartesian_mesh((0,1,0,1),(3,3);simplexify)
        affine = mesh
        simplexify || (mesh = GT.replace_node_coordinates(mesh,map(warp,GT.node_coordinates(mesh))))
        GT.group_interior_faces!(mesh;group_name="interior faces")
        Ω,Γ,Λ = GT.interior(mesh),GT.boundary(mesh),GT.skeleton(mesh;group_names=["interior faces"])
        dΩ,dΓ,dΛ = map(domain->GT.measure(domain,4),(Ω,Γ,Λ))
        V = GT.lagrange_space(Ω,2;continuous=Val(false))
        for (operator,tabulated) in ((scaled,(v,x)->2.0*v(x)),(slope,(v,x)->ForwardDiff.gradient(v,x)[1]))
            for (l,l_ref) in (
                    (v->GT.∫(x->GT.call(operator,v,x),dΓ), v->GT.∫(x->tabulated(v,x),dΓ)),
                    (v->GT.∫(x->GT.call(operator,v[1],x)-3*GT.call(operator,v[2],x),dΛ),
                        v->GT.∫(x->tabulated(v[1],x)-3*tabulated(v[2],x),dΛ)))
                @test GT.assemble_vector(l,Float64,V) ≈ GT.assemble_vector(l_ref,Float64,V) rtol=1e-11
            end
            A = GT.assemble_matrix((u,v)->GT.∫(x->GT.call(operator,u[1],x)*v[2](x),dΛ),Float64,V,V)
            @test A ≈ GT.assemble_matrix((u,v)->GT.∫(x->tabulated(u[1],x)*v[2](x),dΛ),Float64,V,V) rtol=1e-11
        end
        # A quadratic function is in the space, so its Laplacian (2) is exact on each side.
        c = GT.free_values(GT.interpolate(GT.analytical_field(x->x[1]^2+3*x[1]*x[2],Ω),V))
        area(measure) = sum(GT.∫(x->1.0,measure))
        @test c⋅GT.assemble_vector(v->GT.∫(x->GT.call(laplacian,v,x),dΩ),Float64,V) ≈ 2*area(dΩ) rtol=1e-10
        @test c⋅GT.assemble_vector(v->GT.∫(x->GT.call(laplacian,v,x),dΓ),Float64,V) ≈ 2*area(dΓ) rtol=1e-10
        @test c⋅GT.assemble_vector(v->GT.∫(x->GT.call(laplacian,v[1],x)+3*GT.call(laplacian,v[2],x),dΛ),Float64,V) ≈
            8*area(dΛ) rtol=1e-10
        # Raviart-Thomas: with the Piola map and the signs of the DOFs.
        Ωa,Γa = GT.interior(affine),GT.boundary(affine)
        dΩa,dΓa,n = GT.measure(Ωa,2),GT.measure(Γa,2),GT.unit_normal(affine,1)
        R = GT.raviart_thomas_space(Ωa,0)
        w = SVector(1.0,2.0)
        b = GT.assemble_vector(v->GT.∫(x->w⋅GT.call(scaled,v,x)+GT.call(divergence,v,x),dΩa) +
            GT.∫(x->GT.call(scaled,v,x)⋅n(x),dΓa),Float64,R)
        @test b ≈ GT.assemble_vector(v->GT.∫(x->w⋅(2.0*v(x))+tr(J(v,x)),dΩa)+GT.∫(x->2.0*(v(x)⋅n(x)),dΓa),Float64,R) rtol=1e-11
    end
end

end
