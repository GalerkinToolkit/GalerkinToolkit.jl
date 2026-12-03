
struct TermInspector{A}
    term::A
end

struct BindingInspector{A}
    binding::A
end

AbstractTrees.children(a::TermInspector) = (map(BindingInspector,bindings(a.term))...,map(TermInspector,dependencies(a.term))...)

function print_term_node(io::IO, node::TermInspector)
    print(io,nameof(typeof(node.term)))
end

function print_term_node(io::IO, node::BindingInspector)
    show(io,node.binding)
end

function print_term_node(io::IO, node)
    show(io,node)
end

function inspect(term::AbstractTerm;maxdepth=5)
    ins = TermInspector(term)
    AbstractTrees.print_tree(print_term_node,stdout,ins;maxdepth)
end

# @term should put every symbol inside
# a LeafNode except the expressions being interpolated,
# which are assumed to to be terms already.
# I have not needed it for the moment.
macro term(expr)
end

const EVALUATED_EXPRS = Dict{Tuple{Expr,Bool},Any}()

function evaluate(expr,captured_data,execution::AbstractAssemblyExecution=SerialExecution())
    fastmath = assembly_fastmath(execution)
    f = get!(EVALUATED_EXPRS,(expr,fastmath)) do
        lowered = fastmath ?
            ast_expr(:macrocall,ast_leaf(GlobalRef(Base,Symbol("@fastmath"))),
                ast_leaf(LineNumberNode(0)),expr) : expr
        eval(lowered)
    end
    Base.invokelatest(f,captured_data...)
end

# No bindings by default
# Bindings are always symbols and dependencies are always terms
function bindings(term::AbstractTerm)
    ()
end

# By default, we just optimize the dependencies
function optimize(term::AbstractTerm)
    dependencies = map(optimize,GT.dependencies(term))
    replace_dependencies(term,dependencies)
end

# We want the leafs to be also AbstractTerm
struct LeafTerm <: AbstractTerm
    value::Any
    prototype::Any
    is_compile_constant::Bool
end

# The prototye is the same as the value by default
leaf_term(v; prototype=v, is_compile_constant = false) = LeafTerm(v, prototype, is_compile_constant)

is_compile_constant(t::LeafTerm) = val_parameter(t.is_compile_constant)

# TODO rename value
value(a::LeafTerm) = a.value
prototype(a::LeafTerm) = a.prototype

AbstractTrees.children(a::TermInspector{<:LeafTerm}) = (a.term.value,)

function dependencies(term::LeafTerm)
    ()
end

function replace_dependencies(term::LeafTerm,dependencies)
    term
end

function expression(term::LeafTerm)
    :( $(term.value) )
end

function lambda_term(body::AbstractTerm,args::Symbol...)
    LambdaTerm(body,args)
end

struct LambdaTerm <: AbstractTerm
    body::AbstractTerm
    args # Tuple of Symbols # all symbols in here get reduced,
end

# TODO this assumes that the prototype
# dos not depend on the arguments
# Maybe it is OK since the arguments
# are typically indices
function prototype(a::LambdaTerm)
    (args...) -> prototype(a.body)
end

# dependencies are always terms
function dependencies(term::LambdaTerm)
    (term.body,)
end

function replace_dependencies(term::LambdaTerm,dependencies)
    (body,) = dependencies
    LambdaTerm(body,term.args)
end

function bindings(term::LambdaTerm)
    term.args
end

function expression(term::LambdaTerm)
    args = Expr(:tuple, term.args...)
    body = expression(term.body)
    :($args -> ($body))
end

function call_term(callee::AbstractTerm,args::AbstractTerm...)
    CallTerm(callee,args)
end

struct CallTerm <: AbstractTerm
    callee::AbstractTerm
    args # Tuple of AbstractTerm
end

function return_prototype(f,args...)
    f(args...)
end

function return_prototype(::typeof(getindex),a,b)
    zero(eltype(a))
end

function return_prototype(::typeof(getindex),a,b::Integer)
    if length(a) != 0
        first(a)
    else
        zero(eltype(a))
    end
end

function prototype(a::CallTerm)
    return_prototype(prototype(a.callee),map(prototype,a.args)...)
end

function dependencies(term::CallTerm)
    (term.callee, term.args...)
end

function replace_dependencies(term::CallTerm,dependencies)
    (callee,args...) = dependencies
    CallTerm(callee,args)
end

function expression(term::CallTerm)
    callee = expression(term.callee)
    args = map(expression,term.args)
    :($(callee)($(args...)))
end

function optimize(term::CallTerm)
    optimize_CallTerm(term.callee,term.args...)
end

function optimize_CallTerm(callee,args...)
    callee2 = optimize(callee)
    args2 = map(optimize,args)
    CallTerm(callee2,args2)
end

function optimize_CallTerm(callee::LeafTerm,args...)
    optimize_CallTerm_LeafTerm(callee.value,callee,args...)
end

# TODO: Math rewriting of bilinear integrands (here in optimize, not in the AST passes).
# Factor DOF-independent vectors (unit normals and their scalar multiples) out of dot
# products, e.g. dot(φ_i*n, φ_j*n) -> φ_i*φ_j*dot(n,n) and dot(φ_i*n, ∇φ_j) ->
# φ_i*dot(n,∇φ_j), so that per-DOF operands are scalars. Then group the terms into few
# rank-one products, e.g. φ_i*r_j + r_i*φ_j with r_j = penalty*φ_j - n⋅∇φ_j/2 for the SIPG
# skeleton, as in the handwritten kernels. Today jump/mean terms keep SVector{3} operands
# per DOF, and the skeleton kernel does three 3-vector dot products per matrix entry.
function optimize_CallTerm_LeafTerm(value,callee,args...)
    callee2 = optimize(callee)
    args2 = map(optimize,args)
    CallTerm(callee2,args2)
end

struct RefTerm <: AbstractTerm
    container::AbstractTerm
    index::AbstractTerm
end

function optimize(term::RefTerm)
    optimize_RefTerm(term.container,term.index)
end

function optimize_RefTerm(container,index)
    container2 = optimize(container)
    index2 = optimize(index)
    RefTerm(container2,index2)
end

function optimize_CallTerm(callee::RefTerm,args...)
    optimize_CallTerm_RefTerm(callee.container,callee,args...)
end

function optimize_CallTerm_RefTerm(container,callee,args...)
    callee2 = optimize(callee)
    args2 = map(optimize,args)
    CallTerm(callee2,args2)
end

# TODO: Indexing the coordinate in an integrand (e.g. `x->x[1]*v(x)`) loops here
# forever: the RefTerm of a CoordinateTerm is not rewritten, so the rebuilt call
# is optimized again. Skeleton side selection (`u[1](x)`, `n[2](x)`) terminates
# because its RefTerm becomes the selected side. Use
# `analytical_field(x->x[1],Ω)` meanwhile; fix together with boundary
# conditions and vector assembly.
function optimize_CallTerm_LeafTerm(value,callee::LeafTerm,u::RefTerm,x)
    callee2 = optimize(callee)
    u2 = optimize(u)
    x2 = optimize(x)
    term = call_term(callee2,u2,x2)
    optimize(term)
end

function prototype(a::RefTerm)
    #zero(eltype(prototype(a.container)))
    if length(prototype(a.container)) > 0
        first(prototype(a.container))
    else
        zero(eltype(prototype(a.container)))
    end
end

function dependencies(term::RefTerm)
    (term.container,term.index)
end

function replace_dependencies(term::RefTerm,dependencies)
    (container,indices) = dependencies
    RefTerm(container,indices)
end

function expression(term::RefTerm)
    container = expression(term.container)
    index = expression(term.index)
    :($(container)[$(index)])
end

# Parametrizes all values in Leafs if they are in params.
function parametrize(term::AbstractTerm,params...)
    pairs = map(enumerate(params)) do (i,param)
        param=>Symbol("param_$i")
    end
    args = map(last,pairs)
    value_arg = IdDict{Any,Symbol}(pairs...)
    body = parametrize!(value_arg,term)
    lambda_term(body,args...)
end

function parametrize!(value_arg,term::LeafTerm)
    if haskey(value_arg,term.value)
        value = value_arg[term.value]
        leaf_term(value;prototype=prototype(term))
    else
        term
    end
end

function parametrize!(value_arg,term::AbstractTerm)
    dependencies = map(child->parametrize!(value_arg,child),GT.dependencies(term))
    replace_dependencies(term,dependencies)
end

# captures all values in Leafs that are not compile constants
# and have not been reduced
# Make sure that all indices have been reduced
# before using this function!
function capture(term::AbstractTerm)
    value_arg = IdDict{Any,Symbol}()
    reduced_symbols = Base.IdSet{Any}()
    arg = Ref(0)
    body = capture!(value_arg,arg,reduced_symbols,term)
    captured_pairs = collect(value_arg)
    sort!(captured_pairs, by=last)
    captured_values = map(first,captured_pairs)
    captured_args = map(last,captured_pairs)
    captured_term = lambda_term(body,captured_args...)
    captured_term, captured_values
end

# Capture several terms with one table, so that an object used by more than one
# term (mesh, space, quadrature, coefficient, ...) gets the same argument name in
# all of them. Each returned term is a lambda over all captured arguments.
function capture_terms(terms)
    value_arg = IdDict{Any,Symbol}()
    arg = Ref(0)
    bodies = map(term -> capture!(value_arg,arg,Base.IdSet{Any}(),term),terms)
    captured_pairs = collect(value_arg)
    sort!(captured_pairs, by=last)
    captured_values = map(first,captured_pairs)
    captured_args = map(last,captured_pairs)
    map(body -> lambda_term(body,captured_args...),bodies), captured_values
end

function capture!(value_arg,arg,reduced_symbols,term::LeafTerm)
    if is_compile_constant(term)
        return term
    end
    (;value) = term
    if value in reduced_symbols
        return term
    end
    if ! haskey(value_arg,value)
        arg[] += 1
        value_arg[value] = Symbol("captured_arg_$(arg[])")
        leaf_term(value_arg[value];prototype=prototype(term))
    else
        leaf_term(value_arg[value];prototype=prototype(term))
    end
end

function capture!(value_arg,arg,reduced_symbols,term::AbstractTerm)
    bindings = GT.bindings(term)
    if ! isempty(bindings)
        push!(reduced_symbols,bindings...)
    end
    dependencies = map(child->capture!(value_arg,arg,reduced_symbols,child),GT.dependencies(term))
    replace_dependencies(term,dependencies)
end

# Create default index for a form of a given arity.
function index(arity)
    domain_face = :domain_face
    point = :point
    arg_field = ntuple(i->Symbol("field_$i"),arity)
    arg_face_around = ntuple(i->Symbol("face_around_$i"),arity)
    arg_dof = ntuple(i->Symbol("dof_$i"),arity)
    Index(domain_face,point,arg_field,arg_face_around,arg_dof)
end

# All indices that get reduces in a form of arity N
# involving integrals,
# when using numerical integration to compute the integrals
struct Index{N} <: AbstractTerm
    domain_face_index::Symbol
    point_index::Symbol
    arg_field_index::NTuple{N,Symbol}
    arg_face_around_index::NTuple{N,Symbol}
    arg_dof_index::NTuple{N,Symbol}
end

domain_face_index(index::Index) = index.domain_face_index
point_index(index::Index) = index.point_index
field_index(index::Index,arg) = index.arg_field_index[arg]
face_around_index(index::Index,arg) = index.arg_face_around_index[arg]
dof_index(index::Index,arg) = index.arg_dof_index[arg]

# This is the data needed to transform a
# quantity into a term
struct QuantityOptions{A,B} <: AbstractType
    domain::A
    index::B
end

domain(a::QuantityOptions) = a.domain
index(a::QuantityOptions) = a.index

# The objects that are exposed to the user
# inside of an integral

# NB.To define a prototype for a quantity  we need a domain
# It is easier to add the prototype to terms instead
struct Quantity <: AbstractQuantity
    term::Any
end
function quantity(term)
    Quantity(term)
end

function term(qty::Quantity,opts)
    qty.term(opts)
end

function call(callee,args::AbstractQuantity...)
    # TODO: this is a solution for the lambda generated by face_quantity. We need a better call function to simplify this
    is_lambda = (callee isa Function) && !isdefined(Base, Symbol(callee)) && 
            !isdefined(GT, Symbol(callee)) && !isdefined(LinearAlgebra, Symbol(callee)) && !isdefined(ForwardDiff, Symbol(callee))
    f = uniform_quantity(callee;is_compile_constant=!is_lambda)
    call(f,args...)
end

function call(callee::AbstractQuantity,args::AbstractQuantity...)
    quantity() do opts
        f_term = term(callee,opts)
        args_term = map(arg->term(arg,opts),args)
        call_term(f_term,args_term...)
    end
end

function (f::AbstractQuantity)(x::AbstractQuantity)
    call(f,x)
end

function uniform_quantity(v;is_compile_constant=false)
    quantity() do opts
        leaf_term(v; is_compile_constant)
    end
end

function parameter(v)
    ParameterQuantity(v)
end

function parameter(v::DiscreteField)
    v
end

struct ParameterQuantity{A} <: AbstractQuantity
    value::A
end

value(q::ParameterQuantity) = q.value

function term(q::ParameterQuantity,opts)
    t1 = leaf_term(q)
    t2 = call_term(GT.value,t1)
end

function coordinate_quantity(quadrature)
    quantity() do opts
        face = domain_face_index(opts.index)
        point = point_index(opts.index)
        dependencies = map(leaf_term,(quadrature,face,point))
        CoordinateTerm(dependencies)
    end
end

struct CoordinateTerm <: AbstractTerm
    dependencies
end

function prototype(term::CoordinateTerm)
    (quadrature,face,point) = map(prototype,dependencies(term))
    prototype(coordinate_accessor(quadrature))
end

# dependencies are always terms
# Everything needed to compute the value
# including indices
function dependencies(term::CoordinateTerm)
    term.dependencies
end

function replace_dependencies(term::CoordinateTerm,dependencies)
    CoordinateTerm(dependencies)
end

# Keep shared dependencies identical and independent of assembly-local names.
function integration_mesh_expr(quadrature)
    :(GT.mesh(GT.domain($quadrature)))
end

function integration_face_expr(quadrature,face)
    data_expr = :(domain_integration_data(GT.domain($quadrature)))
    :(domain_faces($data_expr)[$face])
end

# Not clear if this can contain statements or not
# Not clear if this is even needed for DLS terms
function expression(term::CoordinateTerm)
    (quadrature,face,point) = map(expression,term.dependencies)
    Q = prototype(first(term.dependencies))
    mesh = integration_mesh_expr(quadrature)
    mesh_face = integration_face_expr(quadrature,face)
    coordinate_expr(Q,mesh,quadrature,mesh_face,point)
end

function weight_quantity(quadrature)
    quantity() do opts
        face = domain_face_index(opts.index)
        point = point_index(opts.index)
        dependencies = map(leaf_term,(quadrature,face,point))
        D = (num_dims(domain(quadrature)))
        WeightTerm(dependencies, D) # this is required to tabulate jacobian accessors, so that we cannot reuse the compiled code for a different dimension size
    end
end

struct WeightTerm <: AbstractTerm
    dependencies
    D::Int
end

function prototype(term::WeightTerm)
    (quadrature,face,point) = map(prototype,dependencies(term))
    prototype(weight_accessor(quadrature))
end

function dependencies(term::WeightTerm)
    term.dependencies
end

function replace_dependencies(term::WeightTerm,dependencies)
    WeightTerm(dependencies, term.D)
end

function expression(term::WeightTerm)
    (quadrature,face,point) = map(expression,term.dependencies)
    Q = prototype(first(term.dependencies))
    mesh = GT.mesh(GT.domain(Q))
    mesh_expr = integration_mesh_expr(quadrature)
    mesh_face = integration_face_expr(quadrature,face)
    weight_expr(mesh,Q,mesh_expr,quadrature,mesh_face,point)
end

# Value of a face-constant field at any point of its face (see face_constant_field).
struct FaceConstantFunction{T} <: Function
    value::T
end
(f::FaceConstantFunction)(x) = f.value

# A field that is constant on each d-face: data[mesh face] on the integration domain.
# Dependencies: (mesh-wide data, domain, domain face).
struct FaceConstantTerm <: AbstractTerm
    dependencies
end

dependencies(term::FaceConstantTerm) = term.dependencies
replace_dependencies(term::FaceConstantTerm,dependencies) = FaceConstantTerm(dependencies)

function prototype(term::FaceConstantTerm)
    data = prototype(first(dependencies(term)))
    FaceConstantFunction(zero(eltype(data)))
end

# Generic use of the field as a function (e.g. differentiated or composed).
function expression(term::FaceConstantTerm)
    (data,domain,face) = map(expression,dependencies(term))
    :(FaceConstantFunction($data[GT.faces($domain)[$face]]))
end

# The field evaluated at an integration point: the value of the integration face. It is
# indexed with the same mesh face expression as the geometry (integration_face_expr), so
# a kernel loads the face ID once, and it does not depend on the point, so it is computed
# once per face. Dependencies: (mesh-wide data, quadrature, domain face).
struct FaceValueTerm <: AbstractTerm
    dependencies
end

dependencies(term::FaceValueTerm) = term.dependencies
replace_dependencies(term::FaceValueTerm,dependencies) = FaceValueTerm(dependencies)
prototype(term::FaceValueTerm) = zero(eltype(prototype(first(dependencies(term)))))

function expression(term::FaceValueTerm)
    (data,quadrature,face) = map(expression,dependencies(term))
    :($data[$(integration_face_expr(quadrature,face))])
end

function optimize_CallTerm(callee::FaceConstantTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    FaceValueTerm((optimize(first(dependencies(callee))),quadrature,face))
end

function form_argument_quantity(space::AbstractSpace,arg,the_field=1)
    quantity() do opts
        space_domain = GT.domain(space)
        domain = GT.domain(opts)
        D = num_dims(space_domain)
        d = num_dims(domain)
        faces_around = GT.faces_around(domain)
        index = GT.index(opts)
        face = domain_face_index(index)
        field = field_index(index,arg)
        dof = dof_index(index,arg)

        f = leaf_term(GT.value; is_compile_constant=true)
        the_field_term = leaf_term(the_field; is_compile_constant=true)
        (space_term, domain_term, face_term, field_term, dof_term, face_around_term) = map(leaf_term, (space, domain, face, field, dof, face_around))
        to_leaf_term = x -> (x isa AbstractTerm) ? x : leaf_term(x)
        is_reference = is_reference_domain(space_domain)

        if D == d
            # the_face_around_term = leaf_term(nothing, is_compile_constant=true)
            the_face_around = 1
            the_face_around_term = leaf_term(the_face_around;is_compile_constant=true)
            # face_around_term = leaf_term(nothing)
            face_around_term = leaf_term(face_around_index(index,arg))
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,dof_term,the_face_around_term,face_around_term)
            FormArgumentTerm(dependencies, D, is_reference, :interior)
        elseif D==d+1 && faces_around !== nothing
            #NB this is not constant anymore
            #the_face_around_term = leaf_term(face_around, is_compile_constant=true)
            #face_around_term = leaf_term(face_around)
            the_face_around_term = RefTerm(leaf_term(GT.faces_around(domain)),leaf_term(face))
            face_around_term = the_face_around_term
            # face_around_term = leaf_term(face_around_index(index,arg))
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,dof_term,the_face_around_term,face_around_term)
            FormArgumentTerm(dependencies, D, is_reference, :boundary)
        else
            face_around_term = leaf_term(face_around_index(index,arg))
            the_face_around = :the_face_around
            the_face_around_term = leaf_term(the_face_around)
            n_faces_around = leaf_term(2;is_compile_constant=true) # Hard coded! But OK in practice.
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,dof_term,the_face_around_term,face_around_term)
            SkeletonTerm(FormArgumentTerm(dependencies, D, is_reference, :skeleton), n_faces_around,the_face_around)
        end
    end
end

struct FormArgumentTerm <: AbstractTerm
    dependencies
    D::Int
    is_reference::Bool
    integral_type::Symbol
    #d::Int
end

function prototype(term::FormArgumentTerm)
    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(prototype,dependencies(term))
    mesh_face = first(GT.faces(domain))
    rid = face_reference_id(space)[mesh_face]
    shape = first(shape_functions(reference_spaces(space)[rid]))
    if !is_reference_domain(GT.domain(space))
        mesh = GT.mesh(GT.domain(space))
        d = num_dims(GT.domain(space))
        geometry_rid = face_reference_id(mesh,d)[mesh_face]
        geometry_space = reference_spaces(mesh,Val(d))[geometry_rid]
        nodes = GT.face_nodes(mesh,d)[mesh_face]
        xi0 = zero(first(node_coordinates(geometry_space)))
        shape = physical_shape_function(shape,shape_functions(geometry_space),node_coordinates(mesh),nodes,xi0)
    end
    form_argument_function(f,shape,true)
end

function dependencies(term::FormArgumentTerm)
    term.dependencies
end

function replace_dependencies(term::FormArgumentTerm,dependencies)
    FormArgumentTerm(dependencies, term.D, term.is_reference, term.integral_type)
end

function replace_the_face_around(term::FormArgumentTerm,the_face_around)
    (f,space,domain,face,the_field,field,dof,_,face_around) = term.dependencies
    dependencies = (f,space,domain,face,the_field,field,dof,the_face_around,face_around)
    FormArgumentTerm(dependencies, term.D, term.is_reference, term.integral_type)
end

function expression(term::FormArgumentTerm)
    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(expression,term.dependencies)
    V = prototype(term.dependencies[2])
    mesh_expr = :(GT.mesh(GT.domain($space)))
    mesh_face = :(GT.faces($domain)[$face])
    shape = shape_function_expr(V,mesh_expr,space,mesh_face,dof)
    mask = :(($face_around == $the_face_around) & ($field == $the_field))
    :(form_argument_function($f,$shape,$mask))
end

#function optimize(term::CallTerm{<:FormArgumentTerm,<:Tuple{<:CoordinateTerm}})
#    coords = optimize(term.args[1])
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    TabulatedTerm(term.callee,quadrature,point)
#end

function optimize_CallTerm(callee::FormArgumentTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    TabulatedTerm(callee,quadrature,point)
end

for op in [:value,:(ForwardDiff.gradient),:(ForwardDiff.jacobian)]
    @eval begin
        function optimize_CallTerm_LeafTerm(
                ::typeof($op),callee::LeafTerm,v::FormArgumentTerm,coords::CoordinateTerm)
            (quadrature,face,point) = map(optimize,dependencies(coords))
            (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = dependencies(v)
            new_deps = (callee,space,domain,face,the_field,field,dof,the_face_around,face_around)
            v2 = replace_dependencies(v, new_deps)
            TabulatedTerm(v2,quadrature,point)
        end
    end
end

#function optimize(term::CallTerm{<:LeafTerm{typeof(ForwardDiff.gradient)}, <:Tuple{<:FormArgumentTerm, <:CoordinateTerm}})
#    v = optimize(term.args[1]) 
#    coords = optimize(term.args[2])
#    new_deps = (term.callee,space,domain,face,the_field,field,dof,the_face_around,face_around)
#    v2 = replace_dependencies(v, new_deps)
#    TabulatedTerm(v2,quadrature,point)
#end

function term(uh::DiscreteField,opts)
    space = GT.space(uh)
    space_domain = GT.domain(space)
    domain = GT.domain(opts)
    D = num_dims(space_domain)
    d = num_dims(domain)
    faces_around = GT.faces_around(domain)
    index = GT.index(opts)
    face = domain_face_index(index)
    f = value
    if D == d
        face_around = nothing
        dependencies = map(leaf_term,(f,uh,domain,face,face_around))
        DiscreteFieldTerm(dependencies)
    elseif D==d+1 && faces_around !== nothing
        dependencies = map(leaf_term,(f,uh,domain,face,))
        the_face_around_term = face_around_term(index,d,D)
        DiscreteFieldTerm((dependencies...,the_face_around_term))
    else
        face_around = :the_face_around
        n_faces_around = leaf_term(2) # Hard coded! But OK in practice.
        dependencies = map(leaf_term,(f,uh,domain,face,face_around))
        SkeletonTerm(DiscreteFieldTerm(dependencies),n_faces_around,face_around)
    end
end

struct DiscreteFieldTerm <: AbstractTerm
    dependencies
end

function dependencies(term::DiscreteFieldTerm)
    term.dependencies
end

function replace_dependencies(term::DiscreteFieldTerm,dependencies)
    DiscreteFieldTerm(dependencies)
end

function replace_the_face_around(term::DiscreteFieldTerm,the_face_around)
    (f,uh,domain,face,_) = term.dependencies
    dependencies = (f,uh,domain,face,the_face_around)
    DiscreteFieldTerm(dependencies)
end

function optimize_CallTerm(callee::DiscreteFieldTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    TabulatedTerm(callee,quadrature,point)
end

#function optimize(term::CallTerm{<:DiscreteFieldTerm,<:Tuple{<:CoordinateTerm}})
#    coords = term.args[1]
#    (quadrature,face,point) = dependencies(coords)
#    TabulatedTerm(term.callee,quadrature,point)
#end

for op in [:value,:(ForwardDiff.gradient),:(ForwardDiff.jacobian)]
    @eval begin
        function optimize_CallTerm_LeafTerm(
                ::typeof($op),callee::LeafTerm,v::DiscreteFieldTerm,coords::CoordinateTerm)
            (quadrature,face,point) = map(optimize,dependencies(coords))
            (f,uh,domain,face,face_around) = dependencies(v)
            new_deps = (callee,uh,domain,face,face_around)
            v2 = replace_dependencies(v, new_deps)
            TabulatedTerm(v2,quadrature,point)
        end
    end
end

#function optimize(term::CallTerm{<:LeafTerm{typeof(ForwardDiff.gradient)}, <:Tuple{<:DiscreteFieldTerm, <:CoordinateTerm}})
#    v = optimize(term.args[1]) 
#    coords = optimize(term.args[2])
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    (f,uh,domain,face,face_around) = dependencies(v)
#    new_deps = (term.callee,uh,domain,face,face_around)
#    v2 = replace_dependencies(v, new_deps)
#    TabulatedTerm(v2,quadrature,point)
#end

struct TabulatedTerm <: AbstractTerm
    parent::AbstractTerm
    quadrature::AbstractTerm
    point::AbstractTerm
end

function dependencies(term::TabulatedTerm)
    (term.parent,term.quadrature,term.point)
end

function replace_dependencies(term::TabulatedTerm,dependencies)
    parent, quadrature, point = dependencies
    TabulatedTerm(parent,quadrature, point)
end

function prototype(term::TabulatedTerm)
    prototype_TabulatedTerm(term.parent,prototype(term.quadrature),prototype(term.point))
end

function expression(term::TabulatedTerm)
    # Prototypes retain code generation metadata after parameterization and capture.
    expression_TabulatedTerm(term.parent,expression(term.quadrature),expression(term.point),prototype(term.quadrature))
end

function prototype_TabulatedTerm(parent::FormArgumentTerm,quadrature,point)
    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(prototype,dependencies(parent))
    prototype(form_argument_accessor(f,space,quadrature))
end

#function prototype(term::TabulatedTerm{<:FormArgumentTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(prototype,dependencies(parent))
#    prototype(form_argument_accessor(space,domain,1))
#end

function prototype_TabulatedTerm(parent::DiscreteFieldTerm,quadrature,point)
    (f,uh,domain,face,face_around) = map(prototype,dependencies(parent))
    prototype(discrete_field_accessor(f,uh,quadrature))
end

#function prototype(term::TabulatedTerm{<:DiscreteFieldTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,uh,domain,face,face_around) = map(prototype,dependencies(parent))
#    prototype(discrete_field_accessor(f,uh,quadrature))
#end

function expression_TabulatedTerm(parent::FormArgumentTerm,quadrature,point,Q)
    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = dependencies(parent)
    #= TODO: Re-enable lower-dimensional form argument tabulation.
    if parent.D != num_dims(GT.domain(Q))
        # Traces evaluate the basis and Jacobian of the selected incident cell.
        f_expr,space_expr,face_expr,field_id,field_expr,dof_expr,side,side_expr =
            map(expression,(f,space,face,the_field,field,dof,the_face_around,face_around))
        J = :(jacobian_accessor($quadrature, $(Val(parent.D)))($face_expr,$side)($point))
        return form_argument_accessor_term(f_expr,space_expr,quadrature,field_id,face_expr,
            side,point,J,dof_expr,field_expr,side_expr,parent.is_reference,parent.integral_type)
    end
    =#
    V = prototype(space)
    func = prototype(f)
    mesh = GT.mesh(GT.domain(Q))
    mesh_expr = integration_mesh_expr(quadrature)
    mesh_face = integration_face_expr(quadrature,expression(face))
    # Boundary/skeleton: the cell space traced on the selected side. The side is
    # built as for unit normals and DOFs (integration_side_expr), not from the
    # captured faces_around, so the kernel shares one side cell and Jacobian.
    location = parent.D == num_dims(GT.domain(Q)) ? FaceLocation(mesh_face) :
        FaceSideLocation(mesh_face,integration_side_expr(parent.D,GT.domain(Q),quadrature,
            expression(face),expression(the_face_around)))
    shape = shape_function_expr(func,mesh,V,Q,mesh_expr,expression(space),quadrature,
        location,point,expression(dof))
    mask = :(($(expression(face_around)) == $(expression(the_face_around))) &&
        ($(expression(field)) == $(expression(the_field))))
    :(ifelse($mask,$shape,zero($shape)))
end

#function expression(term::TabulatedTerm{<:FormArgumentTerm})
#    point = expression(term.point)
#    form_arg = term.parent
#    quadrature = expression(term.quadrature)
#    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(expression,form_arg.dependencies)
#    :(form_argument_accessor($f,$space,$quadrature,$the_field)($face,$the_face_around)($point)($dof,$field,$face_around))
#end

function expression_TabulatedTerm(parent::DiscreteFieldTerm,quadrature,point)
    form_arg = parent
    (f,uh,domain,face,face_around) = map(expression,form_arg.dependencies)
    # TODO: access it in another way, but maybe keep it later
    :(discrete_field_accessor($f,$uh,$quadrature)($face,$face_around)($point))
end

#function expression(term::TabulatedTerm{<:DiscreteFieldTerm})
#    point = expression(term.point)
#    form_arg = term.parent
#    quadrature = expression(term.quadrature)
#    (f,uh,domain,face,face_around) = map(expression,form_arg.dependencies)
#    :(discrete_field_accessor($f,$uh,$quadrature)($face,$face_around)($point))
#end

struct SkeletonTerm <: AbstractTerm
    parent::AbstractTerm
    n_faces_around::AbstractTerm
    the_face_around::Symbol # Gets reduced
end

function bindings(term::SkeletonTerm)
    (term.the_face_around,)
end

function dependencies(term::SkeletonTerm)
    (term.parent,term.n_faces_around)
end

function replace_dependencies(term::SkeletonTerm,dependencies)
    (parent,n_faces_around) = dependencies
    SkeletonTerm(parent,n_faces_around,term.the_face_around)
end

function expression(term::SkeletonTerm)
    # Not needed in practice.
    # In theory this is a tuple of length num faces arround (2)
    error()
end

function optimize_RefTerm(container::SkeletonTerm,index)
    the_face_around = index
    replace_the_face_around(container.parent,the_face_around)
end

#function optimize(term::RefTerm{<:SkeletonTerm})
#    the_face_around = term.index
#    replace_the_face_around(term.container.parent,the_face_around)
#end

function optimize_CallTerm_RefTerm(container::SkeletonTerm,callee,args...)
    callee = optimize(callee)
    term2 = CallTerm(callee,args)
    optimize(term2)
end

#function optimize(term::CallTerm{<:RefTerm{<:SkeletonTerm}})
#    callee = optimize(term.callee)
#    term2 = CallTerm(callee,term.args)
#    optimize(term2)
#end

function physical_map(mesh::AbstractMesh,vD)
    quantity() do opts
        D = val_parameter(vD)
        domain = GT.domain(opts)
        d = num_dims(domain)
        face = GT.domain_face_index(opts.index)
        @assert d == D
        f = GT.value
        dependencies = map(leaf_term,(f,mesh,vD,face))
        PhysicalMapTerm(dependencies)
    end
end

struct PhysicalMapTerm <: AbstractTerm
    dependencies
end

function dependencies(term::PhysicalMapTerm)
    term.dependencies
end

function replace_dependencies(term::PhysicalMapTerm,dependencies)
    PhysicalMapTerm(dependencies)
end

function optimize_CallTerm(callee::PhysicalMapTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    TabulatedTerm(callee,quadrature,point)
end

#function optimize(term::CallTerm{<:PhysicalMapTerm,<:Tuple{<:CoordinateTerm}})
#    coords = optimize(term.args[1])
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    TabulatedTerm(term.callee,quadrature,point)
#end

function optimize_CallTerm_LeafTerm(
    func,callee::LeafTerm,v::PhysicalMapTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    (f,mesh,vD,face) = dependencies(v)
    new_deps = (callee,mesh,vD,face)
    v2 = replace_dependencies(v, new_deps)
    TabulatedTerm(v2,quadrature,point)
end

#function optimize(term::CallTerm{<:LeafTerm{typeof(ForwardDiff.jacobian)}, <:Tuple{<:PhysicalMapTerm,<:CoordinateTerm}})
#    v = optimize(term.args[1]) 
#    coords = optimize(term.args[2])
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    (f,mesh,vD,face) = dependencies(v)
#    new_deps = (term.callee,mesh,vD,face)
#    v2 = replace_dependencies(v, new_deps)
#    TabulatedTerm(v2,quadrature,point)
#end

function prototype_TabulatedTerm(parent::PhysicalMapTerm,quadrature,point)
    (f,mesh,vD,face) = map(prototype,dependencies(parent))
    if f === value || f === ForwardDiff.jacobian
        return prototype(physical_map_accessor(f,quadrature,vD))
    end
    rid = first(face_reference_id(quadrature))
    xi = first(coordinates(reference_quadratures(quadrature)[rid]))
    reference_functions = shape_functions(reference_spaces(mesh,vD)[rid])
    mesh_face = first(faces(domain(quadrature)))
    nodes = GT.face_nodes(mesh,vD)[mesh_face]
    evaluate_physical_map(f,reference_functions,node_coordinates(mesh),nodes,xi)
end

#function prototype(term::TabulatedTerm{<:PhysicalMapTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,mesh,vD,face) = map(prototype,dependencies(parent))
#    prototype(physical_map_accessor(f,quadrature,vD))
#end

function expression_TabulatedTerm(parent::PhysicalMapTerm,quadrature,point,Q)
    (f,mesh,vD,face) = dependencies(parent)
    func = prototype(f)
    geometry = prototype(mesh)
    mesh_expr = expression(mesh)
    mesh_face = integration_face_expr(quadrature,expression(face))
    # This is just a wrapper to hide lambda functions if the function is not tabulated.
    physical_map_expr(func,geometry,Q,mesh_expr,quadrature,mesh_face,point;func_expr=expression(f))
end

#
#function expression(term::TabulatedTerm{<:PhysicalMapTerm})
#    point = expression(term.point)
#    phys_map = term.parent
#    quadrature = expression(term.quadrature)
#    (f,mesh,vD,face) = map(expression,phys_map.dependencies)
#    :(physical_map_accessor($f,$quadrature,$vD)($face)($point))
#end

#function reference_map(mesh::AbstractMesh,vd,vD)
#    quantity() do opts
#        d = val_parameter(vd)
#        D = val_parameter(vD)
#        domain = GT.domain(opts)
#        @assert  d == num_dims(domain)
#        @assert d != D
#        face = GT.domain_face_index(opts.index)
#        the_face_around = :the_face_around
#        f = GT.value
#        dependencies = map(leaf_term,(f,mesh,vd,vD,face,the_face_around))
#        parent = ReferenceMapTerm(dependencies)
#        n_faces_around = leaf_term(2;is_compile_constant=true)
#        SkeletonTerm(parent,n_faces_around,the_face_around)
#    end
#end
#
#struct ReferenceMapTerm{A} <: AbstractTerm
#    dependencies::A
#end
#
#function dependencies(term::ReferenceMapTerm)
#    term.dependencies
#end
#
#function replace_dependencies(term::ReferenceMapTerm,dependencies)
#    ReferenceMapTerm(dependencies)
#end
#
#function replace_the_face_around(term::ReferenceMapTerm,the_face_around)
#    (f,mesh,vd,vD,face,_) = term.dependencies
#    deps = (f,mesh,vd,vD,face,the_face_around)
#    replace_dependencies(term,deps)
#end
#
#function optimize(term::CallTerm{<:ReferenceMapTerm,<:Tuple{<:CoordinateTerm}})
#    coords = optimize(term.args[1])
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    TabulatedTerm(term.callee,quadrature,point)
#end
#
#function prototype(term::TabulatedTerm{<:ReferenceMapTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,mesh,vD,face) = map(prototype,dependencies(parent))
#    prototype(physical_map_accessor(f,quadrature,vD))
#end
#
#function expression(term::TabulatedTerm{<:ReferenceMapTerm})
#    point = expression(term.point)
#    phys_map = term.parent
#    quadrature = expression(term.quadrature)
#    (f,mesh,vD,face) = map(expression,phys_map.dependencies)
#    :(physical_map_accessor($f,$quadrature,$vD)($face)($point))
#end

function unit_normal(mesh::AbstractMesh,vd)
    quantity() do opts
        d = val_parameter(vd)
        D = num_dims(mesh)
        face = domain_face_index(opts.index)
        @assert d == num_dims(domain(opts))
        if GT.faces_around(domain(opts)) === nothing
            the_face_around = :the_face_around
            dependencies = map(leaf_term,(face,the_face_around))
            parent = UnitNormalTerm(dependencies)
            n_faces_around = leaf_term(2;is_compile_constant=true)
            SkeletonTerm(parent,n_faces_around,the_face_around)
        else
            the_face_around = nothing
            dependencies = map(leaf_term,(face,the_face_around))
            UnitNormalTerm(dependencies)
        end
    end
end

struct UnitNormalTerm <: AbstractTerm
    dependencies
end

function dependencies(term::UnitNormalTerm)
    term.dependencies
end

function replace_dependencies(term::UnitNormalTerm,deps)
    UnitNormalTerm(deps)
end

function replace_the_face_around(term::UnitNormalTerm,the_face_around)
    (face,_) = GT.dependencies(term)
    newdeps = (face,the_face_around)
    replace_dependencies(term,newdeps)
end

function optimize_CallTerm(callee::UnitNormalTerm,coords::CoordinateTerm)
    (quadrature,face,point) = map(optimize,dependencies(coords))
    TabulatedTerm(callee,quadrature,point)
end

#function optimize(term::CallTerm{<:UnitNormalTerm,<:Tuple{<:CoordinateTerm}})
#    coords = term.args[1]
#    (quadrature,face,point) = map(optimize,dependencies(coords))
#    TabulatedTerm(term.callee,quadrature,point)
#end

# Reference normals have num_dims(mesh) components, physical ones num_ambient_dims(mesh)
# (they differ on manifolds), with the coordinate element type.
function prototype_TabulatedTerm(parent::UnitNormalTerm,quadrature,point)
    domain = GT.domain(quadrature)
    mesh = GT.mesh(domain)
    n = is_reference_domain(domain) ? num_dims(mesh) : num_ambient_dims(mesh)
    zero(SVector{n,eltype(eltype(node_coordinates(mesh)))})
end

#function prototype(term::TabulatedTerm{<:UnitNormalTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    #(face,the_face_around) = map(prototype,dependencies(parent))
#    prototype(unit_normal_accessor(quadrature))
#end

function expression_TabulatedTerm(parent::UnitNormalTerm,quadrature,point)
    (face,the_face_around) = map(expression,dependencies(parent))
    :(unit_normal_accessor($quadrature)($face,$the_face_around)($point))
end

# Outward normal of the cell on the selected side, from plain integration data.
function expression_TabulatedTerm(parent::UnitNormalTerm,quadrature,point,Q)
    (face,the_face_around) = map(expression,dependencies(parent))
    domain = GT.domain(Q)
    mesh = GT.mesh(domain)
    num_dims(domain)+1 == num_dims(mesh) ||
        throw(ArgumentError("Unit normals are defined on (D-1)-faces"))
    # Boundary normals carry no side (a captured `nothing`): faces_around gives it.
    side = integration_side_expr(num_dims(mesh),domain,quadrature,face,the_face_around)
    mesh_expr = integration_mesh_expr(quadrature)
    mesh_face = integration_face_expr(quadrature,face)
    unit_normal_expr(mesh,Q,mesh_expr,quadrature,FaceSideLocation(mesh_face,side),point)
end

#function expression(term::TabulatedTerm{<:UnitNormalTerm})
#    parent = term.parent
#    quadrature = expression(term.quadrature)
#    point = expression(term.point)
#    (face,the_face_around) = map(expression,dependencies(parent))
#    :(unit_normal_accessor($quadrature)($face,$the_face_around)($point))
#end

function dual_basis_quantity(space::AbstractSpace)
    quantity() do opts
        domain_space = GT.domain(space)
        domain = GT.domain(opts)
        d = num_dims(domain)
        index = opts.index
        domain_face = leaf_term(domain_face_index(index))
        dof = leaf_term(dof_index(index,1))
        domain_face_to_face = call_term(map(leaf_term,(GT.faces,domain))...)
        face = RefTerm(domain_face_to_face,domain_face)
        @assert num_dims(domain_space) == d
        face_to_rid = call_term(map(leaf_term,(face_reference_id,space))...)
        rid = RefTerm(face_to_rid,face)
        rid_to_fe = call_term(map(leaf_term,(reference_spaces,space))...)
        fe = RefTerm(rid_to_fe,rid)
        dof_to_sigma = call_term(leaf_term(dual_basis),fe)
        sigma = RefTerm(dof_to_sigma,dof)
        sigma
    end
end

function face_quantity(data,mesh::AbstractMesh,vd;reference=Val(false))
    quantity() do opts
        d = val_parameter(vd)
        domain = GT.domain(opts)
        index = GT.index(opts)
        domain_face = leaf_term(domain_face_index(index))
        @assert num_dims(domain) == d
        domain_face_to_face = call_term(map(leaf_term,(GT.faces,domain))...)
        face = RefTerm(domain_face_to_face,domain_face)
        if val_parameter(reference)
            face_to_rid = call_term(map(leaf_term,face_reference_id,mesh,d)...)
            rid_to_value = leaf_term(data)
            rid = RefTerm(face_to_rid,face)
            value = RefTerm(rid_to_value,rid)
        else
            face_to_value = leaf_term(data)
            value = RefTerm(face_to_value,face)
        end
    end
end

function expression_TabulatedTerm(parent,quadrature,point,Q)
    expression_TabulatedTerm(parent,quadrature,point)
end

# TODO: work on ScalarAssemblyTerm, SampleTerm, FaceContributionTerm, ... after the matrix and vector assembly is done
# Later we need to review the testing for the older version
function generate_assemble_scalar(execution::SerialExecution,contribution::DomainContribution;parameters=())
    term_0 = write_assemble_scalar(contribution)
    term_1 = optimize(term_0)
    term_2 = parametrize(term_1,parameters...)
    term_3, captured_data = capture(term_2)
    expr_0 = expression(term_3)
    expr_1 = statements_expr(expr_0)
    f = evaluate(expr_1,captured_data,execution)
    f
end

function write_assemble_scalar(contribution::DomainContribution)
    quadrature = GT.quadrature(contribution)
    domain = GT.domain(quadrature)
    arity = Val(0)
    index = GT.index(arity)
    term = GT.term(contribution,index)
    quadrature_term = leaf_term(quadrature)
    init_arg = :init
    init = leaf_term(init_arg)
    ScalarAssemblyTerm(term,quadrature_term,init,init_arg,index)
end


function generate_assemble_vector(execution::AbstractAssemblyExecution,
        contribution::DomainContribution,space::AbstractSpace;
        parameters=(),optimize_options=nothing,allocation=nothing)
    only(generate_assemble_vectors(execution,(contribution,),space,(allocation,);
        parameters,optimize_options))
end

"""
    generate_assemble_vectors(execution, contributions, space, allocations; parameters, optimize_options)

Generate one assembly kernel per contribution, with a single fused initialization
shared by all of them (see `fuse_assembly_terms`). Returns a tuple with one
prepare function per contribution, in order.
"""
function generate_assemble_vectors(execution::AbstractAssemblyExecution,
        contributions,space::AbstractSpace,allocations;
        parameters=(),optimize_options=nothing)
    terms = map(contributions,allocations) do contribution,allocation
        optimize(write_assemble_vector(contribution,space;optimize_options,allocation))
    end
    fuse_assembly_terms(execution,terms,map(GT.domain,contributions),parameters;
        workspaces=assembly_uses_workers(execution))
end

function write_assemble_vector(contribution::DomainContribution,space::AbstractSpace;optimize_options=nothing,allocation=nothing)
    quadrature = GT.quadrature(contribution)
    domain = GT.domain(quadrature)
    arity = Val(1)
    index = GT.index(arity)
    term = GT.term(contribution,index)
    space_term = leaf_term(space)
    quadrature_term = leaf_term(quadrature)
    alloc_arg = :alloc
    alloc = leaf_term(alloc_arg;prototype=allocation === nothing ? alloc_arg : allocation)

    field_n_faces_around = [max_num_faces_around(GT.domain(field_space),domain) for field_space in fields(space)]

    VectorAssemblyTerm(term,space_term,quadrature_term,alloc,alloc_arg,index,field_n_faces_around,optimize_options)
end


function generate_assemble_matrix(execution::Union{SerialExecution,CPUThreadedExecution},
        contribution,trial_space,test_space,prototype;parameters,optimize_options)
    only(generate_assemble_matrices(execution,(contribution,),trial_space,test_space,(prototype,);
        parameters,optimize_options))
end

"""
    generate_assemble_matrices(execution, contributions, trial_space, test_space, prototypes; parameters, optimize_options)

Generate one assembly kernel per contribution, with a single fused initialization
shared by all of them (see `fuse_assembly_terms`). `prototypes` holds the
allocation argument of each contribution. Returns a tuple with one prepare
function per contribution, in order. The CUDA extension adds a method for
`CUDAExecution`.
"""
function generate_assemble_matrices(execution::Union{SerialExecution,CPUThreadedExecution},
        contributions,trial_space,test_space,prototypes;parameters=(),optimize_options=nothing)
    terms = map(contributions,prototypes) do contribution,prototype
        optimize(write_assemble_matrix(contribution,trial_space,test_space;
            optimize_options,allocation=prototype,workspace_backend=execution))
    end
    fuse_assembly_terms(execution,terms,map(GT.domain,contributions),parameters;
        workspaces=assembly_uses_workers(execution))
end

function generate_assemble_matrix_impl(contribution::DomainContribution,space_trial::AbstractSpace,space_test::AbstractSpace;
        parameters=(),optimize_options=nothing,allocation=nothing,workspaces=false,workspace_backend=nothing)
    term = optimize(write_assemble_matrix(contribution,space_trial,space_test;
        optimize_options,allocation,workspace_backend))
    execution = something(workspace_backend,SerialExecution())
    only(fuse_assembly_terms(execution,(term,),(GT.domain(contribution),),parameters;workspaces))
end


"""
    fuse_assembly_terms(execution, terms, domains, parameters; workspaces, lowering_backend=nothing)

Lower optimized assembly terms (one per integration domain) to kernels with one
fused initialization: the terms are captured jointly, each one is lowered by
`ast_initialization_code_motion`, and `ast_fuse_initializations` merges their
captured-data setup, so each integration array is built (and, on a device,
uploaded) once for all kernels. Kernels for empty domains are not generated.
Returns a tuple with the evaluated result of each term.
"""
function fuse_assembly_terms(execution,terms,domains,parameters;workspaces,lowering_backend=nothing)
    results = Any[empty_assembly_prepare(execution) for _ in terms]
    fused,values,active = fused_assembly_expression(terms,domains,parameters;workspaces,lowering_backend)
    isempty(active) && return Tuple(results)
    for (i,result) in zip(active,evaluate(fused,values,execution))
        results[i] = result
    end
    Tuple(results)
end

# The fused (unevaluated) expression, its captured values, and the indices of
# the terms with a nonempty domain, which are the entries of its result tuple.
# Empty domains are excluded here, so the kernels carry no empty-domain guard and
# their initialization (which reads the first face) only runs on nonempty domains.
# `lower_piece(i, piece)` post-processes the lowered piece of term `i` before
# fusion (the CUDA extension bakes its scatter widths there).
function fused_assembly_expression(terms,domains,parameters;workspaces=false,lowering_backend=nothing,
        lower_piece=(i,piece)->piece)
    active = findall(domain -> num_faces(domain) != 0,collect(domains))
    isempty(active) && return nothing,Any[],active
    parametrized = map(i -> parametrize(terms[i],parameters...),active)
    captured_terms,captured_values = capture_terms(parametrized)
    pieces = map(active,captured_terms) do i,captured
        expr = expression(captured)
        if workspaces
            expr = ast_element_range_assembly(expr,bindings(terms[i])[2])
        end
        piece = ast_initialization_code_motion(expr;workspaces,workspace_backend=lowering_backend)
        lower_piece(i,piece)
    end
    fused,values = ast_fuse_initializations(pieces,captured_values)
    fused,values,active
end

empty_assembly_kernel(args...) = nothing
empty_assembly_prepare(execution) = (parameters...) -> empty_assembly_kernel
empty_assembly_prepare(::CPUThreadedExecution) =
    (parameters...) -> PreparedElementAssembly(empty_assembly_kernel,previous -> ())

function write_assemble_matrix(contribution::DomainContribution,space_trial::AbstractSpace,space_test::AbstractSpace;
        optimize_options=nothing,allocation=nothing,workspace_backend=nothing)
    quadrature = GT.quadrature(contribution)
    domain = GT.domain(quadrature)
    arity = Val(2)
    index = GT.index(arity)
    term = GT.term(contribution,index)
    space_trial_term = leaf_term(space_trial)
    space_test_term = leaf_term(space_test)
    quadrature_term = leaf_term(quadrature)
    alloc_arg = :alloc
    alloc = leaf_term(alloc_arg;prototype=allocation === nothing ? alloc_arg : allocation)

    field_n_faces_around_trial = [max_num_faces_around(GT.domain(field_space),domain) for field_space in fields(space_trial)]
    field_n_faces_around_test = [max_num_faces_around(GT.domain(field_space),domain) for field_space in fields(space_test)]
    

    MatrixAssemblyTerm(term,space_trial_term,space_test_term,quadrature_term,alloc,alloc_arg,index,
        field_n_faces_around_trial,field_n_faces_around_test,optimize_options,workspace_backend)
end

#TODO: code generation
function generate_sample(f,quadrature::AbstractQuadrature;parameters=())
    term_0 = write_sample(f,quadrature)
    term_1 = optimize(term_0)
    term_2 = parametrize(term_1,parameters...)
    term_3, captured_data = capture(term_2)
    expr_0 = expression(term_3)
    expr_1 = statements_expr(expr_0)
    f = evaluate(expr_1,captured_data)
    f
end

function write_sample(f,quadrature::AbstractQuadrature)
    x = coordinate_quantity(quadrature)
    fx = f(x)
    domain = GT.domain(quadrature)
    arity = Val(0)
    index = GT.index(arity)
    opts = QuantityOptions(domain,index)
    term = GT.term(fx,opts)
    vals_arg = :vals
    vals = leaf_term(vals_arg)
    SampleTerm(term,index,vals,vals_arg)
end

struct SampleTerm <: AbstractTerm
    term::AbstractTerm
    index::Index{0}
    vals::AbstractTerm
    vals_arg::Symbol
end

function bindings(term::SampleTerm)
    index = term.index
    face = domain_face_index(index)
    point = point_index(index)
    (face,point,term.vals_arg)
end

function dependencies(term::SampleTerm)
    (;term,vals) = term
    (term,vals)
end

function replace_dependencies(term::SampleTerm,dependencies)
    (term2,vals) = dependencies
    (;index,vals_arg) = term
    SampleTerm(term2,index,vals,vals_arg)
end

function expression(term::SampleTerm)
    (term2,vals) = map(expression,dependencies(term))
    (face,point,vals_arg) = bindings(term)
    point_v = :($point -> $term2)
    face_point_v = :($face -> $point_v)
    :( $vals_arg ->  sample_loop!($vals,$face_point_v))
end

function sample_loop!(face_point_w,face_point_v)
    nfaces = length(face_point_w)
    for face in 1:nfaces
        point_v = face_point_v(face)
        point_w = face_point_w[face]
        npoints = length(point_w)
        for point in 1:npoints
            point_w[point] = point_v(point)
        end
    end
    face_point_w
end

function generate_assemble_face_contribution(execution::SerialExecution,contribution::DomainContribution;parameters=())
    term_0 = write_assemble_face_contribution(contribution)
    term_1 = optimize(term_0)
    term_2 = parametrize(term_1,parameters...)
    term_3, captured_data = capture(term_2)
    expr_0 = expression(term_3)
    expr_1 = statements_expr(expr_0)
    f = evaluate(expr_1,captured_data,execution)
    f
end

function write_assemble_face_contribution(contribution::DomainContribution)
    quadrature = GT.quadrature(contribution)
    domain = GT.domain(quadrature)
    arity = Val(0)
    index = GT.index(arity)
    term = GT.term(contribution,index)
    quadrature_term = leaf_term(quadrature)
    contribs_arg = :init
    contribs = leaf_term(contribs_arg)
    FaceContributionTerm(term,quadrature_term,contribs,contribs_arg,index)
end

# Like ScalarAssemblyTerm but we store intermediate face results into a vector contribs
struct FaceContributionTerm <: AbstractTerm
    term::AbstractTerm
    quadrature::AbstractTerm
    contribs::AbstractTerm
    contribs_arg::Symbol # gets reduced
    index::Index{0} # gets reduced
end

function bindings(term::FaceContributionTerm)
    index = term.index
    face = domain_face_index(index)
    point = point_index(index)
    (term.contribs_arg,face,point)
end

function dependencies(term::FaceContributionTerm)
    (;term,quadrature,contribs) = term
    (term,quadrature,contribs)
end

function replace_dependencies(term::FaceContributionTerm,dependencies)
    (term2,quadrature,contribs) = dependencies
    (;contribs_arg,index) = term
    FaceContributionTerm(term2,quadrature,contribs,contribs_arg,index)
end

function expression(term::FaceContributionTerm)
    (term2,quadrature,contribs) = map(expression,dependencies(term))
    (contribs_arg,face,point) = bindings(term)
    point_v = :($point -> $term2)
    face_point_v = :($face -> $point_v)
    body = :(face_contribution_loop!($contribs,$face_point_v,$quadrature))
    expr = :($contribs_arg->$body)
    expr
end

function face_contribution_loop!(contribs,face_point_v,quadrature)
    domain = GT.domain(quadrature)
    nfaces = num_faces(domain)
    face_npoints = num_points_accessor(quadrature)
    init = zero(eltype(contribs))
    for face in 1:nfaces
        point_v = face_point_v(face)
        npoints = face_npoints(face)
        z = init
        for point in 1:npoints
            z += point_v(point)
        end
        contribs[face] = z
    end
    contribs
end

struct ScalarAssemblyTerm <: AbstractTerm
    term::AbstractTerm
    quadrature::AbstractTerm
    init::AbstractTerm
    init_arg::Symbol
    index::Index{0}
end

struct VectorAssemblyTerm <: AbstractTerm
    term::AbstractTerm
    space::AbstractTerm
    quadrature::AbstractTerm
    alloc::AbstractTerm
    alloc_arg::Symbol
    index::Index{1}
    field_n_faces_around::Vector{Int}
    optimize_options
end

struct MatrixAssemblyTerm <: AbstractTerm
    term::AbstractTerm
    space_trial::AbstractTerm
    space_test::AbstractTerm
    quadrature::AbstractTerm
    alloc::AbstractTerm
    alloc_arg::Symbol # gets reduced
    index::Index{2} # gets reduced
    field_n_faces_around_trial::Vector{Int}
    field_n_faces_around_test::Vector{Int}
    optimize_options
    workspace_backend
end

function bindings(term::ScalarAssemblyTerm)
    index = term.index
    face = domain_face_index(index)
    point = point_index(index)
    (term.init_arg,face,point)
end

function dependencies(term::ScalarAssemblyTerm)
    (;term,quadrature,init) = term
    (term,quadrature,init)
end

function bindings(term::VectorAssemblyTerm)
    index = term.index
    face = domain_face_index(index)
    point = point_index(index)
    field = field_index(index,1)
    face_around = face_around_index(index,1)
    dof = dof_index(index,1)
    (term.alloc_arg,face,point,field,face_around,dof)
end

function dependencies(term::VectorAssemblyTerm)
    (;term,space,quadrature,alloc) = term
    (term,space,quadrature,alloc)
end

function bindings(term::MatrixAssemblyTerm)
    index = term.index
    face = domain_face_index(index)
    point = point_index(index)
    field_test, field_trial = field_index(index,1), field_index(index,2)
    face_around_test, face_around_trial = face_around_index(index,1), face_around_index(index,2)
    dof_test, dof_trial = dof_index(index,1), dof_index(index,2)
    (term.alloc_arg,face,point,field_trial,field_test,face_around_trial,face_around_test,dof_trial,dof_test)
end

function dependencies(term::MatrixAssemblyTerm)
    (;term,space_trial,space_test,quadrature,alloc) = term
    (term,space_trial,space_test,quadrature,alloc)
end


function replace_dependencies(term::ScalarAssemblyTerm,dependencies)
    (term2,quadrature,init) = dependencies
    (;init_arg,index) = term
    ScalarAssemblyTerm(term2,quadrature,init,init_arg,index)
end

function replace_dependencies(term::VectorAssemblyTerm,dependencies)
    (term2,space,quadrature,alloc) = dependencies
    (;alloc_arg,index,field_n_faces_around,optimize_options) = term
    VectorAssemblyTerm(term2,space,quadrature,alloc,alloc_arg,index,field_n_faces_around,optimize_options)
end


function replace_dependencies(term::MatrixAssemblyTerm,dependencies)
    (term2,space_trial,space_test,quadrature,alloc) = dependencies
    (;alloc_arg,index,field_n_faces_around_trial,field_n_faces_around_test,optimize_options,workspace_backend) = term
    MatrixAssemblyTerm(term2,space_trial,space_test,quadrature,alloc,alloc_arg,index,
        field_n_faces_around_trial,field_n_faces_around_test,optimize_options,workspace_backend)
end


function expression(term::ScalarAssemblyTerm)
    (term2,quadrature,init) = map(expression,dependencies(term))
    (init_arg,face,point) = bindings(term)
    point_v = :($point -> $term2)
    face_point_v = :($face -> $point_v)
    body = :(scalar_assembly_loop($face_point_v,$init,$quadrature))
    expr = :($init_arg->$body)
    expr
end

# We can specialize for particular cases if needed
function expression(term::VectorAssemblyTerm)
    (term2,space,quadrature,alloc) = map(expression,dependencies(term))
    # TODO: Pass the execution policy through the vector term and prepare Jacobian coordinates here.
    (alloc_arg,face,point,field,face_around,dof) = bindings(term)
    options = term.optimize_options
    # dof_v = :($dof -> $term2)
    # block_dof_v = :( ($field,$face_around) -> $dof_v)
    # point_block_dof_v = :($point -> $block_dof_v)
    # face_point_block_dof_v = :( $face -> $point_block_dof_v)
    # body = :(vector_assembly_loop!($face_point_block_dof_v,$alloc,$space,$quadrature))
    # expr = :($alloc_arg->$body)
    # expr

    loop_vars = (face, point, field, face_around, dof)
    # expr_L = topological_sort(term2, loop_vars)
    # body = generate_vector_assembly_loop_body(term.field_n_faces_around, expr_L, (space,quadrature,alloc), loop_vars)
    # expr = :($alloc_arg->$body)

    # expr_L_bitmap = topological_sort_bitmap(term2, loop_vars) 
    # body_bitmap = generate_vector_assembly_loop_body_bitmap(term.field_n_faces_around, expr_L_bitmap, (space, quadrature, alloc), loop_vars)
    # expr = :($alloc_arg -> $body_bitmap)

    # For uniform reference elements and quadrature rules, these are exact counts.
    npoints = max_num_points(prototype(term.quadrature))
    field_ndofs = map(max_num_reference_dofs,fields(prototype(term.space)))
    dofs = field_dofs_expr(prototype(term.space), GT.domain(prototype(term.quadrature)),
        space, quadrature, field, face, face_around)
    alloc_prototype = prototype(term.alloc)
    scalar_type = alloc_prototype isa Symbol ? nothing : eltype(alloc_prototype)
    body = generate_vector_assembly_template(term2, term.field_n_faces_around, (space, quadrature, alloc), loop_vars;
        npoints, field_ndofs, dofs, scalar_type)

    non_unroll_loop_vars = Set([point])
    body_optimized = ast_optimize_with_options(body, non_unroll_loop_vars, options)
    expr = :($alloc_arg->$body_optimized)

    expr
end


function expression(term::MatrixAssemblyTerm)
    (term2,space_trial,space_test,quadrature,alloc) = map(expression,dependencies(term))
    term2 = ast_prepare_jacobian_coordinates(term2,term.workspace_backend)
    (alloc_arg,face,point,field_trial,field_test,face_around_trial,face_around_test,dof_trial,dof_test) = bindings(term)
    options = term.optimize_options
    # V0: hand-written
    # dof_v = :(($dof_trial) -> ($dof_test) -> $term2)
    # block_dof_v = :( ($field_trial,$field_test,$face_around_trial,$face_around_test) -> $dof_v)
    # point_block_dof_v = :($point -> $block_dof_v)
    # face_point_block_dof_v = :( $face -> $point_block_dof_v)
    # body = :(matrix_assembly_loop!($face_point_block_dof_v,$alloc,$space_trial,$space_test,$quadrature))
    # expr = :($alloc_arg->$body)
    # expr
    loop_vars = (face, point, field_trial, field_test, face_around_trial, face_around_test, dof_trial, dof_test)

    # V1: normal hoisting
    # expr_L = topological_sort(term2, loop_vars) 
    # body = generate_matrix_assembly_loop_body(term.field_n_faces_around_trial, term.field_n_faces_around_test, expr_L, (space_trial, space_test, quadrature, alloc), loop_vars)
    # # display(body)
    # expr = :($alloc_arg->$body)

    # V2: bitmap tabulation
    # expr_L_bitmap = topological_sort_bitmap(term2, loop_vars) 
    # body_bitmap = generate_matrix_assembly_loop_body_bitmap(term.field_n_faces_around_trial, term.field_n_faces_around_test, expr_L_bitmap, (space_trial, space_test, quadrature, alloc), loop_vars)
    # expr = :($alloc_arg -> $body_bitmap)


    # display(body_bitmap)

    # V3: split
    # generate loops for term
    # For uniform reference elements and quadrature rules, these are exact counts.
    npoints = max_num_points(prototype(term.quadrature))
    field_ndofs_trial = map(max_num_reference_dofs,fields(prototype(term.space_trial)))
    field_ndofs_test = map(max_num_reference_dofs,fields(prototype(term.space_test)))
    alloc_prototype = prototype(term.alloc)
    scalar_type = alloc_prototype isa Symbol ? nothing : eltype(alloc_prototype)
    element_values = :(be[$face_around_test,$face_around_trial,$field_test,$field_trial])
    contribution = matrix_contribution_expr(alloc_prototype,element_values,
        (prototype(term.space_trial),prototype(term.space_test),prototype(term.quadrature)),
        (space_trial,space_test,quadrature,alloc),loop_vars)
    body = generate_matrix_assembly_template(term2, term.field_n_faces_around_trial, term.field_n_faces_around_test, (space_trial, space_test, quadrature, alloc), loop_vars;
        npoints, field_ndofs_trial, field_ndofs_test, scalar_type, contribution)
    # rewrite

    non_unroll_loop_vars = Set([point])
    body_optimized = ast_optimize_with_options(body, non_unroll_loop_vars, options)
    if alloc_prototype isa MatrixAllocation && is_element_csc_allocation(alloc_prototype.allocation)
        body_optimized = substitute_element_csc_contribution_bases(body_optimized,alloc_prototype)
    end
    # display(body_optimized)
    # Empty domains are excluded before lowering (fused_assembly_expression).
    expr = quote
        $alloc_arg -> begin
            $body_optimized
        end
    end
    expr
end

function matrix_contribution_expr(alloc_prototype,values,prototypes,dependencies,bindings)
    space_trial,space_test,quadrature,alloc = dependencies
    face,point,field_trial,field_test,side_trial,side_test,dof_trial,dof_test = bindings
    if alloc_prototype isa MatrixAllocation && is_element_csc_allocation(alloc_prototype.allocation)
        return :(GT.contribute_element!($alloc,$values,$field_test,$field_trial,
            $face,$side_test,$side_trial))
    end
    # Build coordinate dependencies only for methods that consume them. Unknown
    # allocation prototypes retain the original contribution/collector interface.
    trial_prototype,test_prototype,quadrature_prototype = prototypes
    integration_domain = GT.domain(quadrature_prototype)
    columns = field_dofs_expr(trial_prototype,integration_domain,
        space_trial,quadrature,field_trial,face,side_trial)
    rows = field_dofs_expr(test_prototype,integration_domain,
        space_test,quadrature,field_test,face,side_test)
    :(GT.contribute!($alloc,$values,$rows,$columns,$field_test,$field_trial))
end

function literal_element_csc_contribution_layout(alloc_prototype,field_i,field_j,side_i,side_j)
    alloc_prototype isa MatrixAllocation || return nothing
    is_element_csc_allocation(alloc_prototype.allocation) || return nothing
    all(x->x isa Integer,(field_i,field_j)) || return nothing
    alloc = alloc_prototype.allocation
    while alloc isa MonolithicAssemblyAllocation
        checkbounds(Bool,alloc.block_mask,field_i,field_j) || return nothing
        alloc.block_mask[field_i,field_j] || return (-1,0,0)
        alloc = alloc.allocation
    end
    cache = if alloc isa ElementCSCMatrixAllocation
        length(alloc.domain_caches) == 1 || return nothing
        only(alloc.domain_caches)
    elseif alloc isa ElementCSCDomainAllocation
        alloc.cache
    else
        return nothing
    end
    checkbounds(Bool,cache.block_offsets,field_i,field_j) || return nothing
    checkbounds(Bool,cache.block_sizes,4,field_i,field_j) || return nothing
    shape = ntuple(d->Int(cache.block_sizes[d,field_i,field_j]),Val(4))
    # An unfinished symbolic allocation has no shape metadata yet. Do not bake
    # its placeholder offset into a kernel that may later receive prepared data.
    all(d->d > 0,shape) || return nothing
    offset = cache.block_offsets[field_i,field_j]
    offset == -one(offset) && return (-1,shape[1],shape[2])
    all(x->x isa Integer,(side_i,side_j)) || return nothing
    1 <= side_i <= shape[3] && 1 <= side_j <= shape[4] || return nothing
    nentries = size(cache.positions,1)
    0 <= offset <= nentries || return nothing
    # Check that the packed block fits without overflowing a dimension product.
    remaining = nentries-Int(offset)
    for dimension in shape
        remaining = div(remaining,dimension)
    end
    remaining > 0 || return nothing
    base = element_csc_contribution_base(cache,field_i,field_j,side_i,side_j)
    (base,shape[1],shape[2])
end

function substitute_element_csc_contribution_bases(body,alloc_prototype=nothing)
    # Only scalar integers enter the expression. Reusing a specialized kernel
    # requires the prototype's field/side packing, even when allocation types match.
    function visit(node)
        node isa Expr || return node
        if node.head == :call && first(node.args) == :(GT.contribute_element!) && length(node.args) == 8
            _,alloc,values,field_i,field_j,element,side_i,side_j = node.args
            if all(x->x isa Integer,(field_i,field_j))
                layout = literal_element_csc_contribution_layout(alloc_prototype,field_i,field_j,side_i,side_j)
                if layout !== nothing
                    base,nrows,ncols = layout
                    base == -1 && return nothing
                    return :(GT.contribute_element_block!($alloc,$values,$element,$base,$nrows,$ncols))
                end
            end
        end
        # An unresolved active call keeps its seven arguments. A known-disabled
        # field pair can be removed even when the side IDs remain dynamic.
        args = map(visit,node.args)
        if node.head == :block
            args = [new for (old,new) in zip(node.args,args) if !(new === nothing && old !== nothing)]
        end
        Expr(node.head,args...)
    end
    visit(body)
end

function scalar_assembly_loop(face_point_v,init,quadrature)
    domain = GT.domain(quadrature)
    nfaces = num_faces(domain)
    face_npoints = num_points_accessor(quadrature)

    z = init
    for face in 1:nfaces
        point_v = face_point_v(face)
        npoints = face_npoints(face)
        for point in 1:npoints
            z += point_v(point)
        end
    end
    z
end


function alloc_zeros(symbol, args...)
    if args[1] === Any
        Array{args[1]}(undef, args[2:end])
    else
        zeros(args...)
    end
end

@inline function reuse_assembly_buffer(buffer,::typeof(alloc_zeros),name,::Type{T},dims::Integer...) where T
    eltype(buffer) === T && size(buffer) == dims ? buffer : alloc_zeros(name,T,dims...)
end

#for op in (:+,:-,:*,:/,:\,:^)
#    @eval begin
#        (Base.$op)(a::AbstractQuantity,b::AbstractQuantity) = call(Base.$op,a,b)
#        (Base.$op)(a::Number,b::AbstractQuantity) = call(Base.$op,GT.compile_constant_quantity(a),b)
#        (Base.$op)(a::AbstractQuantity,b::Number) = call(Base.$op,a,GT.compile_constant_quantity(b))
#    end
#end

# Operations

# Base

#for op in (:+,:-,:sqrt,:abs,:abs2,:real,:imag,:conj,:transpose,:adjoint,:*,:/,:\,:^,:getindex)
#    @eval begin
#        function get_symbol!(index,val::typeof(Base.$op),name="";prefix=gensym)
#            $( Expr(:quote,op) )
#        end
#    end
#end

for op in (:+,:-,:sqrt,:abs,:abs2,:real,:imag,:conj,:transpose,:adjoint)
  @eval begin
      (Base.$op)(a::AbstractQuantity) = call(Base.$op,a)
  end
end

function Base.getindex(a::AbstractQuantity,b::AbstractQuantity)
    quantity() do opts
        term_a = term(a,opts)
        term_b = term(b,opts)
        RefTerm(term_a,term_b)
    end
end

 function Base.getindex(a::AbstractQuantity,b::Integer)
    f = uniform_quantity(b;is_compile_constant=true)
    a[f]
 end

for op in (:+,:-,:*,:/,:\,:^)
  @eval begin
      (Base.$op)(a::AbstractQuantity,b::AbstractQuantity) = call(Base.$op,a,b)
      #(Base.$op)(a::Number,b::AbstractQuantity) = call(Base.$op,GT.uniform_quantity(a),b)
      #(Base.$op)(a::AbstractQuantity,b::Number) = call(Base.$op,a,GT.uniform_quantity(b))
  end
end

for op in (:*,:/,:\,:^)
    @eval begin
        (Base.$op)(a::Number,b::AbstractQuantity) = call(Base.$op,GT.uniform_quantity(a),b)
        (Base.$op)(a::AbstractQuantity,b::Number) = call(Base.$op,a,GT.uniform_quantity(b))
    end
end


# LinearAlgebra

for op in (:inv,:det,:norm,:tr)
  @eval begin
      #function get_symbol!(index,val::typeof(LinearAlgebra.$op),name="";prefix=gensym)
      #    $( Expr(:quote,op) )
      #end
    (LinearAlgebra.$op)(a::AbstractQuantity) = call(LinearAlgebra.$op,a)
  end
end

for op in (:dot,:cross)
  @eval begin
      #function get_symbol!(index,val::typeof(LinearAlgebra.$op),name="";prefix=gensym)
      #    $( Expr(:quote,op) )
      #end
      (LinearAlgebra.$op)(a::AbstractQuantity,b::AbstractQuantity) = call(LinearAlgebra.$op,a,b)
    #   (LinearAlgebra.$op)(a::Number,b::AbstractQuantity) = call(LinearAlgebra.$op,GT.uniform_quantity(a),b)
    #   (LinearAlgebra.$op)(a::AbstractQuantity,b::Number) = call(LinearAlgebra.$op,a,GT.uniform_quantity(b))
  end
end


for op in (:(ForwardDiff.gradient),:(ForwardDiff.jacobian),:(ForwardDiff.hessian))
    @eval begin
        ($op)(a::AbstractQuantity,b::AbstractQuantity) = call($op,a,b)
    end
end





# TODO: this is used in scalar and sample assembly. remove it and use code generation
function statements_expr(node)
    # @assert lambda_args_once(node) # keep hash_scope but make an error check. In some cases it will be a bug if we have a lambda function arg name more than once in the term
    root = :root
    scope_level = Dict{Symbol,Int}()
    scope_level[root] = 0
    hash_scope = Dict{UInt,Symbol}()
    scope_rank = Dict{Symbol,Int}()
    scope_rank[root] = 0
    hash_expr = Dict{UInt, Any}()
    scope_block = Dict(root=>Expr(:block))
    has_local_statements(node) = node isa Expr &&
        (node.head === :(=) || (node.head === :block && any(has_local_statements,node.args)))
    function visit(node, depth = 0) # if the terms here are immutable (no terms "appended" after construction) then we can assume there is no graph cycle
        hash = Base.hash(node)
        if haskey(hash_scope, hash)
            return [hash_scope[hash]]
        end
        is_global_reference = node isa Expr && node.head === :. && node.args[1] === :GT
        if node isa Symbol || node isa Number || node isa Function || node isa Nothing || node isa Val || is_global_reference
            scopes = [root]
            hash_expr[hash] = node
            hash_scope[hash] = root 
            return scopes
        elseif node isa Expr
            if  node.head === :call || node.head ===  :ref || node.head ===  :block
                
                # args = (node.head === :call) ? (node.callee, node.args...) : (node.array, node.index)
                args = filter(x->!(x isa LineNumberNode), node.args)
                scopes_nested = map(args) do arg
                    visit(arg, depth)
                end
                scopes = reduce(vcat,scopes_nested) |> unique
                scope = argmax(x->scope_level[x],scopes)
                hash_scope[hash] = scope
                rank = 1 + scope_rank[scope]
                scope_rank[scope] = rank

                args_var = map(args) do arg
                    arg_hash = Base.hash(arg)
                    hash_expr[arg_hash]
                end
                
                if node.head === :block && length(args_var) === 1
                    hash_expr[hash] = args_var[1]
                else
                    var = Symbol("var_$(scope)_$(rank)")
                    hash_expr[hash] = var
                    expr = Expr(node.head,args_var...)
                    assignment = :($var = $expr)
                    block = scope_block[scope]
                    push!(block.args, assignment)
                end
                return scopes
            elseif node.head === :(->)
                body = node.args[2]
                args = (node.args[1] isa Expr) ? node.args[1].args : (node.args[1], )
                # Generated geometry kernels have local assignments and loops.
                # Preserve their bodies and track only captures for hoisting.
                if has_local_statements(body)
                    locals = Set{Symbol}(args)
                    MacroTools.prewalk(body) do child
                        if child isa Expr && child.head === :(=) && child.args[1] isa Symbol
                            push!(locals,child.args[1])
                        end
                        child
                    end
                    scopes = [root]
                    MacroTools.prewalk(body) do child
                        if child isa Symbol && !(child in locals) && haskey(hash_scope,Base.hash(child))
                            push!(scopes,hash_scope[Base.hash(child)])
                        end
                        child
                    end
                    hash_scope[hash] = argmax(x->scope_level[x],scopes)
                    hash_expr[hash] = node
                    return unique(scopes)
                end
                block = Expr(:block)

                scope = (length(args) > 0) ? args[1] : gensym()
                scope_level[scope] = depth + 1
                scope_rank[scope] = 0                
                scope_block[scope] = block
    
                for arg in args 
                    arg_hash = Base.hash(arg)
                    hash_expr[arg_hash] = arg
                    hash_scope[arg_hash] = scope
                end
                
                scopes = visit(body, depth + 1)
                if length(block.args) == 0 # at least 1 statement
                    arg_hash = Base.hash(body)
                    arg_var = hash_expr[arg_hash]
                    push!(block.args, arg_var)
                    # push!(block.args, :($(gensym()) = $arg_var))
                end

                scopes = setdiff(scopes,[scope])
                scope = argmax(scope->scope_level[scope],scopes)
                hash_scope[hash] = scope
                rank = 1 + scope_rank[scope]
                scope_rank[scope] = rank
    
                var = Symbol("var_$(scope)_$(rank)")
                hash_expr[hash] = var
    
                expr = Expr(:(->), node.args[1], block) #  LambdaTerm(block, node.args, x -> prototype(node))
    
                assignment = :($var = $expr) #  StatementTerm(var_term, expr, prototype(node))
                block = scope_block[scope]
                push!(block.args, assignment)
                return scopes
            else
                @show node
                dump(node)
                @show typeof(node)
                error("A")
            end
        else
            @show node
            @show typeof(node)
            error("B")
        end


    end

    # The outer lambda binds captured data and owns all hoisted temporaries.
    capture_args,capture_body = node.args
    capture_symbols = capture_args isa Expr ? capture_args.args : (capture_args,)
    for capture_arg in capture_symbols
        capture_hash = Base.hash(capture_arg)
        hash_expr[capture_hash] = capture_arg
        hash_scope[capture_hash] = root
    end
    visit(capture_body)
    root_block = scope_block[root]
    push!(root_block.args,hash_expr[Base.hash(capture_body)])
    Expr(:(->),capture_args,root_block)
end




function ast_optimize_1(expr, non_unroll_loop_vars, options = nothing)
    # unroll -> flatten -> array_unroll -> tabulate -> topological_sort -> array_aliasing 
    # do not remove: unroll -> array_unroll,  remove_dead_code, flatten
    expr2 = ast_loop_unroll(expr, non_unroll_loop_vars) |> ast_constant_folding

    expr3 = ast_loop_unroll(expr2, non_unroll_loop_vars) |> ast_constant_folding
    var_count = 0

    expr4, var_count = ast_flatten(expr3, var_count)
    expr4

    expr5 = ast_array_unroll(expr4)

          
    expr6, var_count = ast_tabulate(expr5, var_count)
    
    # expr6

    expr7 = ast_remove_dead_code(expr6)

    if options === nothing || options.topological_sort == true
        expr8 = ast_topological_sort(expr7)
        expr8, var_count = ast_flatten(expr8, var_count)
        expr8 = ast_topological_sort(expr8)
    else
        expr8 = expr7
    end
    
    if options === nothing || options.array_aliasing == true
        expr9 = ast_array_aliasing(expr8) 
    else
        expr9 = expr8
    end

    expr9 = ast_remove_dead_code(expr9)

    expr9
end


function ast_optimize_2(expr, non_unroll_loop_vars, options = nothing)
    var_count = 0
    apply_cse = ( options === nothing || !haskey(options, :topological_sort) || (haskey(options, :topological_sort) &&  options.topological_sort == true) )
    licm_option = if options === nothing || !haskey(options, :licm) || (haskey(options, :licm) &&  options.licm == "binomial") 
        "binomial"
    elseif (haskey(options, :licm) &&  options.licm == "basic")
        "basic"
    else
        "none"
    end
    apply_array_cse = !( options === nothing || !haskey(options, :array_cse) || (haskey(options, :array_cse) &&  options.array_cse == false) )


    # preprocessing passes
    expr2_pre, var_count = ast_flatten(expr, var_count)

    expr2 = if apply_cse
        ast_topological_sort(expr2_pre)    
    else
        expr2_pre
    end

    # LICM pass
    expr3 = if licm_option == "binomial"
        expr3_temp, var_count = ast_tabulate(expr2, var_count)
        expr3_temp
    elseif licm_option == "basic"
        ast_normal_licm(expr2)
    else
        expr2
    end
    
    
    expr4 = ast_loop_unroll(expr3, non_unroll_loop_vars) |> ast_array_unroll |> ast_constant_folding

    expr5 = ast_loop_unroll(expr4, non_unroll_loop_vars) |> ast_array_unroll |> ast_constant_folding
    
    # remove dead code twice. this is important because we have ifelse statements flattened. Theoretically this is one pass, but practically works in 3 steps.
    expr6 = ast_remove_dead_code(expr5) |> ast_constant_folding |> ast_remove_dead_code 


    # The general CSE pass till the end: which includes a basic CSE and array-based reusing.
    expr7 = if apply_cse
        expr6 |> ast_topological_sort |> ast_array_aliasing
    else
        expr6
    end

    # expr8 = if options === nothing || (haskey(options, :array_aliasing) && options.array_aliasing == true)
    #     ast_array_aliasing(expr7)
    # else
    #     expr7
    # end

    expr8 = ast_remove_dead_code(expr7)

    expr9, var_count = ast_flatten(expr8, var_count) 

    expr10 = expr9 |> ast_constant_folding 
    expr10 = if apply_cse
        expr10_temp = ast_topological_sort(expr10)
        if apply_array_cse
            expr10_temp, var_count = ast_array_cse(expr10_temp, var_count)
            expr10_temp = ast_topological_sort(expr10_temp)
        end
        expr10_temp
    else
        expr10
    end

    expr10 = ast_remove_dead_code(expr10)

    expr10
end

# compare optimize with hoist only, but not tabulate
function ast_optimize_3(expr, non_unroll_loop_vars, options = nothing)
    # unroll -> flatten -> array_unroll -> tabulate -> topological_sort -> array_aliasing 
    # do not remove: unroll -> array_unroll,  remove_dead_code, flatten
    expr2 = ast_loop_unroll(expr, non_unroll_loop_vars) |> ast_constant_folding

    expr3 = ast_loop_unroll(expr2, non_unroll_loop_vars) |> ast_constant_folding
    var_count = 0

    expr4, var_count = ast_flatten(expr3, var_count)
    expr4

    expr5 = ast_array_unroll(expr4)

    expr6 = ast_normal_licm(expr5)
    
    # expr6

    expr7 = ast_remove_dead_code(expr6)

    if options === nothing || options.topological_sort == true
        expr8 = ast_topological_sort(expr7)
        expr8, var_count = ast_flatten(expr8, var_count)
        expr8 = ast_topological_sort(expr8)
    else
        expr8 = expr7
    end
    
    if options === nothing || options.array_aliasing == true
        expr9 = ast_array_aliasing(expr8) 
    else
        expr9 = expr8
    end

    expr9 = ast_remove_dead_code(expr9)

    expr9
end

# Include array CSE after tabulation and ordinary CSE.
function ast_optimize_4(expr, non_unroll_loop_vars, options = nothing)
    expr2 = ast_loop_unroll(expr, non_unroll_loop_vars) |> ast_constant_folding

    expr3 = ast_loop_unroll(expr2, non_unroll_loop_vars) |> ast_constant_folding
    var_count = 0

    expr4, var_count = ast_flatten(expr3, var_count)
    expr4

    expr5 = ast_array_unroll(expr4)

          
    tabulated_buffers = Dict{Any,Tuple}()
    expr6, var_count = ast_tabulate(expr5, var_count;tabulated_buffers)
    
    # expr6

    expr7 = ast_remove_dead_code(expr6)

    if options === nothing || options.topological_sort == true
        expr8 = ast_topological_sort(expr7)
        expr8, var_count = ast_flatten(expr8, var_count)
        expr8 = ast_topological_sort(expr8)
    else
        expr8 = expr7
    end
    
    if options === nothing || options.array_aliasing == true
        expr9 = ast_array_aliasing(expr8) 
    else
        expr9 = expr8
    end

    expr9 = ast_remove_dead_code(expr9)

    expr10, var_count = ast_array_cse(expr9, var_count;tabulated_buffers)
    
    expr10 |> GT.ast_topological_sort |> GT.ast_remove_dead_code
    
end

function ast_optimize_with_options(expr, non_unroll_loop_vars, options)
    order::Int = if options === nothing
        4
    else
        options.order
    end
    orders = [ast_optimize_1, ast_optimize_2, ast_optimize_3, ast_optimize_4]
    
    if order >= 1 && order <= length(orders)
        orders[order](expr, non_unroll_loop_vars, options)
    else
        expr
    end
end


# TODO: Rename template locals such as `domain` to avoid shadowing getter functions,
# then use consistent unqualified getter expressions in the compiler.
function generate_matrix_assembly_template(term, field_n_faces_around_trial, field_n_faces_around_test, dependencies, bindings;
    npoints, field_ndofs_trial, field_ndofs_test, contribution, scalar_type=nothing)
    # expr_L: a list of block in the order of (global, face, point, field_trial, field_test, face_around_trial, face_around_test, dof_trial, dof_test)
    # dependencies: (space_trial, space_test, quadrature, alloc)
    # bindings: (face, point, field_trial, field_test, face_around_trial, face_around_test, dof_trial, dof_test)
    (space_trial, space_test, quadrature, alloc) = dependencies
    (face, point, field_trial_symbol, field_test_symbol, face_around_trial_symbol, face_around_test_symbol, dof_trial, dof_test) = bindings # TODO: replace field_symbol and face_around_symbol
    # v = last_symbol(expr_L)

    nfields_trial = length(field_n_faces_around_trial)
    nfields_test = length(field_n_faces_around_test)

    max_face_around_trial = max(field_n_faces_around_trial...)
    max_face_around_test = max(field_n_faces_around_test...)

    field_n_faces_around_trial = :(($(field_n_faces_around_trial...), ))
    field_n_faces_around_test = :(($(field_n_faces_around_test...), ))
    field_ndofs_trial = :(($(field_ndofs_trial...), ))
    field_ndofs_test = :(($(field_ndofs_test...), ))

    domain_data_expr = :(domain_integration_data(GT.domain($quadrature)))
    scalar_type_expr = scalar_type === nothing ? :(eltype($alloc)) : scalar_type
    assignment = quote
        T = $scalar_type_expr
        z = zero(T)
        nfaces = length(domain_faces($domain_data_expr))

        be = alloc_zeros("be",Any, $max_face_around_test, $max_face_around_trial, $nfields_test, $nfields_trial)
        for $field_trial_symbol in 1:$nfields_trial 
            n_faces_around_trial_init = $field_n_faces_around_trial[$field_trial_symbol]
            for $field_test_symbol in 1:$nfields_test
                n_faces_around_test_init = $field_n_faces_around_test[$field_test_symbol]
                for $face_around_trial_symbol in 1:n_faces_around_trial_init
                    for $face_around_test_symbol in 1:n_faces_around_test_init
                        var_str_init = "be_for_$($field_test_symbol)_$($field_trial_symbol)_$($face_around_test_symbol)_$($face_around_trial_symbol)"
                        be[$face_around_test_symbol, $face_around_trial_symbol, $field_test_symbol, $field_trial_symbol] = 
                            alloc_zeros(var_str_init, T, $field_ndofs_test[$field_test_symbol], $field_ndofs_trial[$field_trial_symbol])
                    end
                end
            end
        end

        for $face = 1:nfaces
            for $field_trial_symbol in 1:$nfields_trial
                n_faces_around_trial_zero = $field_n_faces_around_trial[$field_trial_symbol]
                for $field_test_symbol in 1:$nfields_test
                    n_faces_around_test_zero = $field_n_faces_around_test[$field_test_symbol]
                    for $face_around_trial_symbol in 1:n_faces_around_trial_zero
                        for $face_around_test_symbol in 1:n_faces_around_test_zero
                            fill!(be[$face_around_test_symbol, $face_around_trial_symbol, $field_test_symbol, $field_trial_symbol], z)
                        end
                    end
                end
            end

            for $point in 1:$npoints
                for $field_trial_symbol in 1:$nfields_trial
                    n_faces_around_trial = $field_n_faces_around_trial[$field_trial_symbol]
                    for $field_test_symbol in 1:$nfields_test
                        n_faces_around_test = $field_n_faces_around_test[$field_test_symbol]
                        for $face_around_trial_symbol in 1:n_faces_around_trial
                            ndofs_trial = $field_ndofs_trial[$field_trial_symbol]
                            for $face_around_test_symbol in 1:n_faces_around_test
                                ndofs_test = $field_ndofs_test[$field_test_symbol]
                                for $dof_trial in 1:ndofs_trial
                                    for $dof_test in 1:ndofs_test
                                        v = $term
                                        be[$face_around_test_symbol, $face_around_trial_symbol, $field_test_symbol, $field_trial_symbol][$dof_test, $dof_trial] += v
                                    end
                                end
                            end
                        end
                    end
                end
            end

            for $field_trial_symbol in 1:$nfields_trial
                n_faces_around_trial_contribute = $field_n_faces_around_trial[$field_trial_symbol]
                for $field_test_symbol in 1:$nfields_test
                    n_faces_around_test_contribute = $field_n_faces_around_test[$field_test_symbol]
                    for $face_around_trial_symbol in 1:n_faces_around_trial_contribute
                        for $face_around_test_symbol in 1:n_faces_around_test_contribute
                            $contribution
                        end
                    end
                end
            end

        end
    end

    block = assignment
    ast_clean_up!(block)
    block
end



# TODO: Rename template locals such as `domain` to avoid shadowing getter functions,
# then use consistent unqualified getter expressions in the compiler.
function generate_vector_assembly_template(term, field_n_faces_around, dependencies, bindings;
    npoints, field_ndofs, dofs, scalar_type=nothing)
    # expr_L: a list of block in the order of (global, face, point, field_trial, field_test, face_around_trial, face_around_test, dof_trial, dof_test)
    # dependencies: (space_trial, space_test, quadrature, alloc)
    # bindings: (face, point, field_trial, field_test, face_around_trial, face_around_test, dof_trial, dof_test)
    (space, quadrature, alloc) = dependencies
    (face, point, field_symbol, face_around_symbol, dof) = bindings
    # v = last_symbol(expr_L)

    nfields = length(field_n_faces_around)

    max_face_around = max(field_n_faces_around...)

    field_n_faces_around = :(($(field_n_faces_around...), ))
    field_ndofs = :(($(field_ndofs...), ))

    domain_data_expr = :(domain_integration_data(GT.domain($quadrature)))
    scalar_type_expr = scalar_type === nothing ? :(eltype($alloc)) : scalar_type
    assignment = quote
        T = $scalar_type_expr
        z = zero(T)
        nfaces = length(domain_faces($domain_data_expr))

        be = alloc_zeros("be",Any, $max_face_around, $nfields)
        for $field_symbol in 1:$nfields
            n_faces_around_init = $field_n_faces_around[$field_symbol]
            for $face_around_symbol in 1:n_faces_around_init
                var_str_init = "be_for_$($field_symbol)_$($face_around_symbol)"
                be[$face_around_symbol, $field_symbol] = 
                    alloc_zeros(var_str_init, T, $field_ndofs[$field_symbol])
            end
        end

        for $face = 1:nfaces
            for $field_symbol in 1:$nfields
                n_faces_around_zero = $field_n_faces_around[$field_symbol]
                for $face_around_symbol in 1:n_faces_around_zero
                    fill!(be[$face_around_symbol, $field_symbol], z)
                end
            end

            for $point in 1:$npoints
                for $field_symbol in 1:$nfields
                    n_faces_around = $field_n_faces_around[$field_symbol]
                    for $face_around_symbol in 1:n_faces_around
                        ndofs = $field_ndofs[$field_symbol]
                        for $dof in 1:ndofs
                            v = $term
                            be[$face_around_symbol, $field_symbol][$dof] += v
                        end
                    end
                end
            end

            for $field_symbol in 1:$nfields
                n_faces_around_contribute = $field_n_faces_around[$field_symbol]
                for $face_around_symbol in 1:n_faces_around_contribute
                    GT.contribute!($alloc,be[$face_around_symbol, $field_symbol],
                                        $dofs,
                                        $field_symbol)
                end

            end

        end
    end

    block = assignment
    ast_clean_up!(block)
    block
end
