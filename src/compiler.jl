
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

# Fresh names in generated code. A code generation (generate_assembly and the other
# generate_* functions) numbers its names from 1, so the same generation gives the same
# expression and EVALUATED_EXPRS reuses its compiled code; gensym names differ on every call.
mutable struct CodegenNames
    count::Int
end

const CODEGEN_NAMES_KEY = :GalerkinToolkit_codegen_names

"""
    with_codegen_names(f)

Run the code generation `f()` with its own numbering of the names from [`codegen_name`](@ref),
starting at 1. Nested code generations number their names separately.
"""
with_codegen_names(f) = task_local_storage(f,CODEGEN_NAMES_KEY,CodegenNames(0))

# Outside a code generation (e.g. a pass called on its own), names are numbered process-wide:
# unique, but not repeatable.
const UNSCOPED_CODEGEN_NAMES = Threads.Atomic{Int}(0)

"""
    codegen_name(prefix) -> Symbol

A fresh name `prefix__n` for generated code, `n` counted in the current code generation
(see [`with_codegen_names`](@ref)), or `prefix__un` outside of one. No other GT names
contain a double underscore (e.g. `var_n`, `tensor_factor_n`, `captured_arg_n`).
"""
function codegen_name(prefix)
    names = get(task_local_storage(),CODEGEN_NAMES_KEY,nothing)
    if names === nothing
        Symbol(prefix,"__u",Threads.atomic_add!(UNSCOPED_CODEGEN_NAMES,1)+1)
    else
        names.count += 1
        Symbol(prefix,"__",names.count)
    end
end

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
    optimize_operator_call(callee,args...)
end

function optimize_operator_call(callee,args...)
    callee2 = optimize(callee)
    args2 = map(optimize,args)
    expanded = expand_tensor_call(callee2,args2)
    expanded === nothing ? CallTerm(callee2,args2) : expanded
end

struct RefTerm <: AbstractTerm
    container::AbstractTerm
    indices::Tuple # of AbstractTerm
end

RefTerm(container::AbstractTerm,indices::AbstractTerm...) = RefTerm(container,indices)

function optimize(term::RefTerm)
    optimize_RefTerm(term.container,term.indices...)
end

function optimize_RefTerm(container,indices...)
    container2 = optimize(container)
    indices2 = map(optimize,indices)
    expanded = expand_tensor_ref(container2,indices2)
    expanded === nothing ? RefTerm(container2,indices2) : expanded
end

function optimize_CallTerm(callee::RefTerm,args...)
    optimize_CallTerm_RefTerm(callee.container,callee,args...)
end

function optimize_CallTerm_RefTerm(container,callee,args...)
    callee2 = optimize(callee)
    args2 = map(optimize,args)
    CallTerm(callee2,args2)
end

# An operator on a side of a skeleton term (e.g. ∇(u[1],x)): select the side first, then
# optimize the call on the selected term. Other indexed terms (e.g. x[1]*v(x) or
# v(x)[1]*f(x)) are ordinary arguments.
function optimize_CallTerm_LeafTerm(value,callee::LeafTerm,u::RefTerm,x)
    u.container isa SkeletonTerm || return optimize_operator_call(callee,u,x)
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
    (term.container,term.indices...)
end

function replace_dependencies(term::RefTerm,dependencies)
    (container,indices...) = dependencies
    RefTerm(container,indices)
end

function expression(term::RefTerm)
    container = expression(term.container)
    indices = map(expression,term.indices)
    :($(container)[$(indices...)])
end

# Parametrizes all values in Leafs if they are in params. Parameters are recognized by their
# value, so two parameters must not have the same one (GT.parameter makes them distinct).
# TODO: Design gap: a plain number is no identity. With parameters=(2.0,), an update also replaces
# every other 2.0 of the form, e.g. in x->s*(2.0*u(x)*v(x)) with s=2.0, and ignores the parameter
# where the form computed with it before (2*s is the number 4.0): both give wrong values without
# an error. GT.parameter(2.0) avoids both. Decide whether plain numbers stay allowed as parameters.
function parametrize(term::AbstractTerm,params...)
    args = ntuple(i -> Symbol("param_$i"),length(params))
    value_arg = IdDict{Any,Symbol}()
    for (param,arg) in zip(params,args)
        haskey(value_arg,param) && throw(ArgumentError(
            "parameters $(value_arg[param]) and $arg have the same value and cannot be told " *
            "apart in the form: use λ = GT.parameter(value) for each of them, in the form and " *
            "in parameters=(λ,...)"))
        value_arg[param] = arg
    end
    body = parametrize!(value_arg,term)
    lambda_term(body,args...)
end

function parametrize!(value_arg,term::LeafTerm)
    # Compile constants are literals of the compiler (e.g. a field number), which can be equal
    # to a parameter; only a function can be both a compile constant and a parameter.
    is_literal = is_compile_constant(term) && !(term.value isa Function)
    if !is_literal && haskey(value_arg,term.value)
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

# Form arguments read only the shape functions of their space, tabulated or not; the DOF IDs come
# from the spaces of the assembly terms. So let the form arguments of equal spaces that were
# created separately use the first of these spaces: the kernels of all terms then share one table,
# and the passes share the values computed from it.
# TODO: Equal tables that are not shared yet:
# - a tensor-valued Lagrange space and the scalar space of the same order: the table of the scalar
#   factor (TensorScalarFactor) has the values of the scalar space;
# - a discrete field and a form argument of equal spaces that were created separately: a
#   DiscreteFieldTerm also reads the DOF IDs of its space, so its space cannot be replaced; the
#   space of the table would have to be a dependency of its own.
# Sharing by the content of the table (function, reference space, points) would cover all cases.
function share_form_argument_spaces(terms)
    spaces = Any[]
    function shared_space(space)
        i = findfirst(other -> have_equal_shape_functions(other,space),spaces)
        i === nothing || return spaces[i]
        push!(spaces,space)
        space
    end
    function visit(term)
        dependencies = map(visit,GT.dependencies(term))
        if term isa FormArgumentTerm
            space = shared_space(value(dependencies[2]))
            dependencies = Base.setindex(dependencies,leaf_term(space),2)
        end
        replace_dependencies(term,dependencies)
    end
    map(visit,terms)
end

# Same shape functions on the faces of one mesh. For Lagrange spaces, compare what their
# reference spaces are made from (reference_spaces); the DOF numbering can differ.
have_equal_shape_functions(a,b) = a === b
function have_equal_shape_functions(a::LagrangeMeshSpace,b::LagrangeMeshSpace)
    domain_a,domain_b = GT.domain(a),GT.domain(b)
    GT.mesh(domain_a) === GT.mesh(domain_b) && num_dims(domain_a) == num_dims(domain_b) &&
        is_reference_domain(domain_a) == is_reference_domain(domain_b) &&
        all(f -> f(a) == f(b),(order,space_type,major,tensor_size))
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
    arg_node = ntuple(i->Symbol("dof_$(i)_node"),arity)
    arg_component = ntuple(i->Symbol("dof_$(i)_component"),arity)
    Index(domain_face,point,arg_field,arg_face_around,arg_node,arg_component)
end

# All indices that get reduces in a form of arity N
# involving integrals,
# when using numerical integration to compute the integrals.
# The local DOF of a form argument is the pair (node, component), which the assembly
# templates loop over (field_dof_layouts): for fields that are not tensor-valued Lagrange
# fields, the node is the DOF and the component is 1. Code that needs the linear local DOF
# computes it from the pair (local_dof_expr).
struct Index{N} <: AbstractTerm
    domain_face_index::Symbol
    point_index::Symbol
    arg_field_index::NTuple{N,Symbol}
    arg_face_around_index::NTuple{N,Symbol}
    arg_node_index::NTuple{N,Symbol}
    arg_component_index::NTuple{N,Symbol}
end

domain_face_index(index::Index) = index.domain_face_index
point_index(index::Index) = index.point_index
field_index(index::Index,arg) = index.arg_field_index[arg]
face_around_index(index::Index,arg) = index.arg_face_around_index[arg]
node_index(index::Index,arg) = index.arg_node_index[arg]
component_index(index::Index,arg) = index.arg_component_index[arg]

# Local DOF layout of a tensor-valued Lagrange field as (C, nnodes) with C > 1 components:
# local DOF (node-1)*C + component (tensor_dof_layout). Nothing for other fields.
function field_tensor_layout(field)
    layout = tensor_dof_layout(field)
    layout === nothing && return nothing
    C,nnodes = layout
    C > 1 && C*nnodes == max_num_reference_dofs(field) ? layout : nothing
end

# Per field of a space: (C, nnodes), with (1, ndofs) for fields that are not tensor-valued
# Lagrange fields. The assembly templates loop over the nodes and the components of every
# field (C = 1: the node is the local DOF) and index the local element arrays, of
# dimensions (C, nnodes) per field (column-major: the linear index is the local DOF), with
# these loop variables only.
function field_dof_layouts(space)
    map(fields(space)) do field
        layout = field_tensor_layout(field)
        layout === nothing ? (1,max_num_reference_dofs(field)) : layout
    end
end

has_tensor_dofs(layouts) = any(layout -> first(layout) != 1,layouts)

# Whether one element block per component (vectors) or pair of components (matrices) of
# tensor-valued fields drops or shares a block (the layout rule of the assembly terms),
# decided on the integrand expression: with literal faces around, fields and components
# (constant folding), the integrand of a field (pair) is zero for some but not all of its
# component (pair)s, or equal for two of them. A field pair whose component pairs are all
# zero (e.g. a pressure-pressure pair) does not count. Lifted definitions (ast_lift_blocks)
# that depend on these indices are substituted first; the others are equal for all pairs.
# `arguments` has, for each form argument, the index symbols (face around, field, component),
# the field_dof_layouts and the number of faces around of each field.
# TODO: Decide the layout per field pair instead of for the whole form. E.g. in the Stokes
# form jac(v)⋅jac(u) - tr(jac(v))*p + q*tr(jac(u)) the velocity pair drops 6 of its 9
# component blocks, so the velocity-pressure pairs get 3 component blocks each although they
# save none. Whether this costs time needs a measurement (A100) first; the templates would
# need one layout per field pair.
function integrand_component_savings(integrand,arguments...)
    symbols = map(first,arguments)
    indices = Set{Symbol}(Iterators.flatten(symbols))
    definitions,value = integrand isa Expr && integrand.head === :block ?
        (integrand.args[1:end-1],integrand.args[end]) : ((),integrand)
    dependent = Dict{Symbol,Any}()
    mentions(x) = x isa Symbol ? (x in indices || haskey(dependent,x)) :
        x isa Expr && x.head !== :quote && any(mentions,x.args)
    for definition in definitions
        name,rhs = definition.args
        mentions(rhs) && (dependent[name] = ast_substitute_symbols(rhs,dependent))
    end
    value = ast_substitute_symbols(value,dependent)
    for fields in Iterators.product(map(((_,layouts,_),) -> eachindex(layouts),arguments)...)
        ncomponents = map(((_,layouts,_),field) -> first(layouts[field]),arguments,fields)
        prod(ncomponents) > 1 || continue
        n_faces_around = map(((_,_,n_faces),field) -> n_faces[field],arguments,fields)
        for faces_around in Iterators.product(map(n -> 1:n,n_faces_around)...)
            block_values = map(Iterators.product(map(C -> 1:C,ncomponents)...)) do components
                literals = Dict(Iterators.flatten(map((s,l) -> map(Pair,s,l),symbols,
                    map(tuple,faces_around,fields,components))))
                ast_constant_folding(ast_substitute_symbols(value,literals))
            end
            nonzero = filter(v -> !ast_is_zero(v),vec(block_values))
            isempty(nonzero) && continue
            (length(nonzero) < length(block_values) || !allunique(nonzero)) && return true
        end
    end
    false
end

# Whether the node loops of all tensor-valued fields are unrolled (ast_finalize_node_loops).
tensor_nodes_unrolled(layouts...) =
    all(layout -> first(layout) == 1 || last(layout) <= MAX_UNROLL_SIZE,Iterators.flatten(layouts))

# Linear local DOF of a node and a component of a field (field_dof_layouts): the node for
# fields with one component per node, (node-1)*C + component for tensor-valued Lagrange
# fields (tensor_dof_layout). For code that indexes by the linear local DOF, such as
# untabulated shape functions and the dual basis.
tensor_local_dof(node,component,C) = component + (node - 1)*C

function local_dof_expr(field,node,component)
    layout = field_tensor_layout(field)
    layout === nothing && return node
    # Arithmetic rather than a call, so constant folding resolves literal nodes.
    :($component + ($node - 1)*$(first(layout)))
end

function local_dof_term(field,node::AbstractTerm,component::AbstractTerm)
    layout = field_tensor_layout(field)
    layout === nothing && return node
    call_term(leaf_term(tensor_local_dof;is_compile_constant=true),node,component,
        leaf_term(first(layout);is_compile_constant=true))
end

# Statements of the assembly templates assigning the integrand to v: the definitions of
# an integrand with lifted definitions (ast_lift_blocks) come first.
function integrand_statements(term)
    term isa Expr && term.head === :block || return (:(v = $term),)
    (term.args[1:end-1]...,:(v = $(term.args[end])))
end

# Element arrays allocated with node and component dimensions (field_dof_layouts), seen as
# DOF-indexed matrices and vectors by the contributions (a reshape: the linear order is the
# DOF order).
element_matrix(a::AbstractMatrix) = a
element_matrix(a::AbstractArray{<:Any,4}) = reshape(a,size(a,1)*size(a,2),size(a,3)*size(a,4))
element_vector(a::AbstractVector) = a
element_vector(a::AbstractMatrix) = vec(a)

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
    # Compare the functions, not only their names: a user function can have the name of one of these (e.g. curl).
    is_defined_in(m) = isdefined(m,Symbol(callee)) && getfield(m,Symbol(callee)) === callee
    is_lambda = callee isa Function && !any(is_defined_in,(Base,GT,LinearAlgebra,ForwardDiff))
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

"""
    parameter(v)

Return `v` as a quantity for the parameters of a form. Without it, a number is recognized in
the form by its value: `parameters=(2.0,)` replaces every `2.0` of the form. Each call returns
a distinct parameter, also for equal values.

    λ,μ = GT.parameter(1.0),GT.parameter(1.0)
    a = (u,v) -> GT.∫(x -> λ*u(x)*v(x) + μ*(∇(u,x)⋅∇(v,x)), dΩ)
    A,cache = GT.assemble_matrix(a,Float64,V,V;parameters=(λ,μ),reuse=Val(true))
    GT.update_matrix!(A,cache;parameters=(GT.parameter(2.0),GT.parameter(3.0)))
"""
function parameter(v)
    ParameterQuantity(v,Threads.atomic_add!(PARAMETER_COUNT,1))
end

function parameter(v::DiscreteField)
    v
end

# The id distinguishes parameters with equal values (parametrize).
struct ParameterQuantity{A} <: AbstractQuantity
    value::A
    id::Int
end

const PARAMETER_COUNT = Threads.Atomic{Int}(0)

value(q::ParameterQuantity) = q.value

function term(q::ParameterQuantity,opts)
    t1 = leaf_term(q)
    t2 = call_term(leaf_term(GT.value;is_compile_constant=true),t1)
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
        # Node and component of the local DOF (Index).
        node_term = leaf_term(node_index(index,arg))
        component_term = leaf_term(component_index(index,arg))

        f = leaf_term(GT.value; is_compile_constant=true)
        the_field_term = leaf_term(the_field; is_compile_constant=true)
        (space_term, domain_term, face_term, field_term) = map(leaf_term, (space, domain, face, field))
        to_leaf_term = x -> (x isa AbstractTerm) ? x : leaf_term(x)
        is_reference = is_reference_domain(space_domain)
        check_field_integration_domain(space_domain,domain,the_field)

        if D == d
            # the_face_around_term = leaf_term(nothing, is_compile_constant=true)
            the_face_around = 1
            the_face_around_term = leaf_term(the_face_around;is_compile_constant=true)
            # face_around_term = leaf_term(nothing)
            face_around_term = leaf_term(face_around_index(index,arg))
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,the_face_around_term,face_around_term,node_term,component_term)
            FormArgumentTerm(dependencies, D, is_reference, :interior)
        elseif D==d+1 && faces_around !== nothing
            #NB this is not constant anymore
            #the_face_around_term = leaf_term(face_around, is_compile_constant=true)
            #face_around_term = leaf_term(face_around)
            the_face_around_term = RefTerm(leaf_term(GT.faces_around(domain)),leaf_term(face))
            face_around_term = the_face_around_term
            # face_around_term = leaf_term(face_around_index(index,arg))
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,the_face_around_term,face_around_term,node_term,component_term)
            FormArgumentTerm(dependencies, D, is_reference, :boundary)
        else
            face_around_term = leaf_term(face_around_index(index,arg))
            the_face_around = :the_face_around
            the_face_around_term = leaf_term(the_face_around)
            n_faces_around = leaf_term(2;is_compile_constant=true) # Hard coded! But OK in practice.
            dependencies = (f,space_term,domain_term,face_term,the_field_term,field_term,the_face_around_term,face_around_term,node_term,component_term)
            SkeletonTerm(FormArgumentTerm(dependencies, D, is_reference, :skeleton), n_faces_around,the_face_around)
        end
    end
end

# A field on lower-dimensional faces than the integration faces (e.g. a Lagrange
# multiplier on the boundary, in a volume integral) is not defined there: assembly treats
# it as inactive (max_num_faces_around), and an integrand that uses it is an error.
# `the_field`: field number of a form argument, or nothing for a discrete field.
function check_field_integration_domain(space_domain,integration_domain,the_field)
    D = num_dims(space_domain)
    d = num_dims(integration_domain)
    if max_num_faces_around(space_domain,integration_domain) == 0
        what = the_field === nothing ? "A discrete field" : "Field $the_field of a form argument"
        throw(ArgumentError("$what is defined on $D-dimensional faces and cannot be used in an integral over $d-dimensional faces (e.g. a Lagrange multiplier on the boundary in a volume integral)"))
    end
    nothing
end

# Dependencies: (f,space,domain,face,the_field,field,the_face_around,face_around,node,component).
struct FormArgumentTerm <: AbstractTerm
    dependencies
    D::Int
    is_reference::Bool
    integral_type::Symbol
    #d::Int
end

function prototype(term::FormArgumentTerm)
    (f,space,domain,face,the_field,field,the_face_around,face_around) = map(prototype,dependencies(term))
    # Any face of the dimension of the space gives the type.
    mesh_face = first(GT.faces(term.D == num_dims(domain) ? domain : GT.domain(space)))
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
    (f,space,domain,face,the_field,field,_,face_around,node,component) = term.dependencies
    dependencies = (f,space,domain,face,the_field,field,the_face_around,face_around,node,component)
    FormArgumentTerm(dependencies, term.D, term.is_reference, term.integral_type)
end

function expression(term::FormArgumentTerm)
    (f,space,domain,face,the_field,field,the_face_around,face_around,node,component) = map(expression,term.dependencies)
    V = prototype(term.dependencies[2])
    d = num_dims(prototype(term.dependencies[3]))
    mesh_expr = :(GT.mesh(GT.domain($space)))
    mesh_face = :(GT.faces($domain)[$face])
    # Boundary/skeleton: the shape functions of the cell on the selected side of the face.
    location = term.D == d ? FaceLocation(mesh_face) : FaceSideLocation(mesh_face,the_face_around)
    cell = location_cell_expr(mesh_expr,d,location)
    shape = shape_function_expr(V,mesh_expr,space,cell,local_dof_expr(V,node,component))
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
    tensor_lagrange_term(TabulatedTerm(callee,quadrature,point))
end

for op in [:value,:(ForwardDiff.gradient),:(ForwardDiff.jacobian)]
    @eval begin
        function optimize_CallTerm_LeafTerm(
                ::typeof($op),callee::LeafTerm,v::FormArgumentTerm,coords::CoordinateTerm)
            (quadrature,face,point) = map(optimize,dependencies(coords))
            (f,space,domain,face,the_field,field,the_face_around,face_around,node,component) = dependencies(v)
            new_deps = (callee,space,domain,face,the_field,field,the_face_around,face_around,node,component)
            v2 = replace_dependencies(v, new_deps)
            tensor_lagrange_term(TabulatedTerm(v2,quadrature,point))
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
    check_field_integration_domain(space_domain,domain,nothing)
    if D == d
        face_around = nothing
        dependencies = map(leaf_term,(f,uh,space,domain,face,face_around))
        DiscreteFieldTerm(dependencies)
    elseif D==d+1 && faces_around !== nothing
        # Boundary integral of a cell field: evaluate it on the cell around each face, as
        # form_argument_quantity does (faces_around(domain)[face]).
        dependencies = map(leaf_term,(f,uh,space,domain,face,))
        the_face_around_term = RefTerm(leaf_term(faces_around),leaf_term(face))
        DiscreteFieldTerm((dependencies...,the_face_around_term))
    else
        face_around = :the_face_around
        n_faces_around = leaf_term(2;is_compile_constant=true) # Hard coded! But OK in practice.
        dependencies = map(leaf_term,(f,uh,space,domain,face,face_around))
        SkeletonTerm(DiscreteFieldTerm(dependencies),n_faces_around,face_around)
    end
end

# Dependencies: (f, uh, space, domain, face, face_around). The space of uh is a dependency of
# its own: if uh is a parameter, only its values change in an update, so that the DOFs and
# tabulations stay part of the captured data (check_field_spaces).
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
    DiscreteFieldTerm((Base.front(term.dependencies)...,the_face_around))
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
            v2 = replace_dependencies(v,(callee,Base.tail(dependencies(v))...))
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

# The curl of a Nédélec function is tabulated: it only needs the curl of the reference shape
# functions and a map with one product per DOF (piola_expr), while the Jacobian needs two
# matrix products per DOF. Other spaces take the curl of the (tabulated) Jacobian.
for (T,position) in ((:FormArgumentTerm,2),(:DiscreteFieldTerm,3))
    @eval function optimize_CallTerm_LeafTerm(
            ::typeof(curl),callee::LeafTerm,v::$T,coords::CoordinateTerm)
        space = prototype(dependencies(v)[$position])
        if shape_function_map(space) isa CovariantPiolaMap
            (quadrature,face,point) = map(optimize,dependencies(coords))
            v2 = replace_dependencies(v,(callee,Base.tail(dependencies(v))...))
            return TabulatedTerm(v2,quadrature,point)
        end
        operator(f) = leaf_term(f;is_compile_constant=true)
        optimize(call_term(operator(curl_of_jacobian),call_term(operator(ForwardDiff.jacobian),v,coords)))
    end
end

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
    (f,space,domain,face,the_field,field,the_face_around,face_around) = map(prototype,dependencies(parent))
    if f isa TensorScalarFactor
        # The scalar factor s (value) or the gradient g of s (Jacobian) of the shape
        # function s e_c: an entry or a row of the value or Jacobian.
        tensor_f = f isa TensorScalarFactor{typeof(value)} ? value : ForwardDiff.jacobian
        P = prototype(form_argument_accessor(tensor_f,space,quadrature))
        return tensor_f === value ? first(P) : P[1,:]
    end
    f === curl && return curl_of_jacobian(prototype(form_argument_accessor(ForwardDiff.jacobian,space,quadrature)))
    prototype(form_argument_accessor(f,space,quadrature))
end

#function prototype(term::TabulatedTerm{<:FormArgumentTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(prototype,dependencies(parent))
#    prototype(form_argument_accessor(space,domain,1))
#end

function prototype_TabulatedTerm(parent::DiscreteFieldTerm,quadrature,point)
    (f,uh) = map(prototype,dependencies(parent))
    f === curl && return curl_of_jacobian(prototype(discrete_field_accessor(ForwardDiff.jacobian,uh,quadrature)))
    prototype(discrete_field_accessor(f,uh,quadrature))
end

#function prototype(term::TabulatedTerm{<:DiscreteFieldTerm})
#    parent = term.parent
#    quadrature = prototype(term.quadrature)
#    (f,uh,domain,face,face_around) = map(prototype,dependencies(parent))
#    prototype(discrete_field_accessor(f,uh,quadrature))
#end

function expression_TabulatedTerm(parent::FormArgumentTerm,quadrature,point,Q)
    (f,space,domain,face,the_field,field,the_face_around,face_around,node,component) = dependencies(parent)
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
    layout = field_tensor_layout(V)
    # Node and component loop variables of the templates (field_dof_layouts).
    node_expr,component_expr = expression(node),expression(component)
    if func isa TensorScalarFactor
        # Scalar factor of a TensorLagrangeTerm, which applies the masks.
        return shape_function_expr(func,mesh,V,Q,mesh_expr,expression(space),
            quadrature,location,point,node_expr)
    end
    shape = if layout !== nothing && is_tabulated_function(func)
        # Other tabulated functions of a tensor-valued Lagrange field: index the table by
        # the node and component loop variables.
        C,_ = layout
        shape_function_expr(tensor_dof_table(func,C),mesh,V,Q,mesh_expr,expression(space),
            quadrature,location,point,(component_expr,node_expr))
    else
        # One component per node (the node is the local DOF), or an untabulated function.
        shape_function_expr(func,mesh,V,Q,mesh_expr,expression(space),quadrature,
            location,point,local_dof_expr(V,node_expr,component_expr))
    end
    mask = :(($(expression(face_around)) == $(expression(the_face_around))) &
        ($(expression(field)) == $(expression(the_field))))
    :(ifelse($mask,$shape,zero($shape)))
end

# Value or Jacobian of a tensor-valued Lagrange form argument with shape functions
# s_node(x) e_c (has_lagrange_scalar_basis): the array whose entries are, for the
# component c of the DOF (Index), s at linear index c and zero elsewhere (value), or g[j]
# in row c and zero elsewhere (Jacobian, g the gradient of s), times the field and
# face-around masks of the form argument (tensor_lagrange_entries).
# Dependencies: (scalar, component, field, the_field, face_around, the_face_around), with
# scalar the tabulated s or g (TabulatedTerm of the form argument with TensorScalarFactor).
struct TensorLagrangeTerm <: AbstractTerm
    dependencies
    func::Any # value or ForwardDiff.jacobian
    size::Tuple # of the value or Jacobian, (C,D) with D = length(g) for the Jacobian
end

dependencies(term::TensorLagrangeTerm) = term.dependencies
replace_dependencies(term::TensorLagrangeTerm,dependencies) =
    TensorLagrangeTerm(dependencies,term.func,term.size)

function prototype(term::TensorLagrangeTerm)
    scalar = prototype(first(dependencies(term)))
    if term.func === value
        SArray{Tuple{term.size...}}(ntuple(i -> i == 1 ? scalar : zero(scalar),Val(prod(term.size))))
    else
        C,D = term.size
        SMatrix{C,D}(ntuple(k -> mod1(k,C) == 1 ? scalar[cld(k,C)] : zero(scalar[cld(k,C)]),Val(C*D)))
    end
end

# The dense value or Jacobian, for calls that expand_tensor_call does not expand: the
# entries ifelse(component == c, s, zero(s)) or ifelse(component == c, g[j], zero(g[j])),
# masked as a whole by the form argument's field and face-around mask (so that a false
# mask is a zero marker for constant folding). The scalar factor and the array are bound
# to names, lifted before the integrand by ast_lift_blocks.
function expression(term::TensorLagrangeTerm)
    (scalar,component,field,the_field,face_around,the_face_around) = map(expression,dependencies(term))
    factor,shape = codegen_name(:tensor_factor),codegen_name(:tensor_shape)
    entry(c,x) = :(ifelse($component == $c,$x,zero($x)))
    entries = if term.func === value
        [entry(c,factor) for c in 1:prod(term.size)]
    else
        C,D = term.size
        [entry(mod1(k,C),:($factor[$(cld(k,C))])) for k in 1:C*D]
    end
    T = typeof(prototype(term))
    mask = :(($face_around == $the_face_around) & ($field == $the_field))
    Expr(:block,:($factor = $scalar),:($shape = $T($(entries...))),:(ifelse($mask,$shape,zero($shape))))
end

# A tabulated value or Jacobian of a tensor-valued Lagrange form argument as a
# TensorLagrangeTerm; other tabulated terms unchanged.
function tensor_lagrange_term(term::TabulatedTerm)
    parent = term.parent
    deps = dependencies(parent)
    (f,space,domain,face,the_field,field,the_face_around,face_around,node,component) = deps
    func = prototype(f)
    V = prototype(space)
    (func === value || func === ForwardDiff.jacobian) || return term
    (field_tensor_layout(V) !== nothing && has_lagrange_scalar_basis(V)) || return term
    scalar_f = leaf_term(tensor_scalar_factor(func);is_compile_constant=true)
    scalar = TabulatedTerm(replace_dependencies(parent,(scalar_f,Base.tail(deps)...)),
        term.quadrature,term.point)
    # Not square if the number of components is not the number of dimensions.
    S = size(prototype_TabulatedTerm(parent,prototype(term.quadrature),nothing))
    TensorLagrangeTerm((scalar,component,field,the_field,face_around,the_face_around),func,S)
end

# Function f as the callee of a term, written as its name (e.g. :+), as the constant
# folding rules of the AST passes expect.
symbolic_operator(f) = leaf_term(Symbol(f);prototype=f,is_compile_constant=true)

# Expansion of calls on tensor-valued form arguments into entries (expand_tensor_call).
# A call whose arguments include a TensorLagrangeTerm, or an EntriesTerm from a previous
# expansion, is evaluated with the Julia function itself on static arrays of
# SymbolicEntry, symbolic scalars. The result is a scalar term or an EntriesTerm. Other
# arguments enter as symbolic scalars (numbers) or arrays of their entries (static
# arrays). A call that this evaluation does not support (e.g. a branch on a value) stays
# a call on the dense arrays.
#
# A SymbolicEntry is a sum of masked terms, sum(ifelse(mask, value, 0)), stored as
# groups mask => value. A mask is a vector of conditions (atoms) on the loop indices:
# the field and face-around mask of a form argument, or component == c for the DOF's
# component. The entries of a TensorLagrangeTerm are single groups. Products merge the
# masks and drop groups whose masks require two components of one DOF; sums add the
# values of equal masks. So the expansion of, e.g., the dot product of two Jacobians has
# one group per component instead of a masked product per entry, and constant folding
# selects the group of each component pair once the loops are unrolled.
const SymbolicGroups = Vector{Pair{Vector{Any},AbstractTerm}}

struct SymbolicEntry{T} <: Number
    groups::SymbolicGroups
    prototype::T
end

symbolic_value(term,p=prototype(term)) = SymbolicEntry(SymbolicGroups([Any[] => term]),p)

function symbolic_constant(x)
    iszero(x) && return SymbolicEntry(SymbolicGroups(),x)
    symbolic_value(leaf_term(x;is_compile_constant=true),x)
end

# Atoms are (key, condition term); keys identify equal conditions of different terms.
atom_key(atom) = first(atom)
same_mask(a,b) = map(atom_key,a) == map(atom_key,b)
sort_mask!(mask) = sort!(mask;by = atom -> string(atom_key(atom)))

function merge_masks(a,b)
    mask = copy(a)
    for atom in b
        key = atom_key(atom)
        any(x -> atom_key(x) == key,mask) && continue
        if first(key) === :component && any(x -> first(atom_key(x)) === :component &&
                atom_key(x)[2] == key[2] && atom_key(x)[3] != key[3],mask)
            return nothing # two components of one DOF
        end
        push!(mask,atom)
    end
    sort_mask!(mask)
end

function add_group!(groups,mask,value)
    for (i,(m,v)) in enumerate(groups)
        if same_mask(m,mask)
            groups[i] = m => call_term(symbolic_operator(+),v,value)
            return groups
        end
    end
    push!(groups,mask => value)
end

# The scalar term of a SymbolicEntry.
function symbolic_term(e::SymbolicEntry)
    op = symbolic_operator
    isempty(e.groups) && return leaf_term(zero(e.prototype);is_compile_constant=true)
    terms = map(e.groups) do (mask,v)
        isempty(mask) && return v
        condition = reduce((x,y) -> call_term(op(&),x,y),map(last,mask))
        call_term(op(ifelse),condition,v,call_term(op(zero),v))
    end
    reduce((x,y) -> call_term(op(+),x,y),terms)
end

function Base.:+(a::SymbolicEntry,b::SymbolicEntry)
    groups = copy(a.groups)
    foreach(((m,v),) -> add_group!(groups,m,v),b.groups)
    SymbolicEntry(groups,a.prototype+b.prototype)
end

# A unary function that maps zero to zero commutes with the masks of the groups,
# ifelse(mask, value, 0), so it applies to each group value.
function map_groups(f,a::SymbolicEntry)
    groups = SymbolicGroups([m => call_term(symbolic_operator(f),v) for (m,v) in a.groups])
    SymbolicEntry(groups,f(a.prototype))
end

Base.:-(a::SymbolicEntry) = map_groups(-,a)

Base.:-(a::SymbolicEntry,b::SymbolicEntry) = a + (-b)

function Base.:*(a::SymbolicEntry,b::SymbolicEntry)
    groups = SymbolicGroups()
    for (ma,va) in a.groups, (mb,vb) in b.groups
        mask = merge_masks(ma,mb)
        mask === nothing || add_group!(groups,mask,call_term(symbolic_operator(*),va,vb))
    end
    SymbolicEntry(groups,a.prototype*b.prototype)
end

function Base.:/(a::SymbolicEntry,b::SymbolicEntry)
    denominator = symbolic_term(b)
    groups = SymbolicGroups([m => call_term(symbolic_operator(/),v,denominator) for (m,v) in a.groups])
    SymbolicEntry(groups,a.prototype/b.prototype)
end

Base.:+(a::SymbolicEntry) = a
# Decided by the prototype (the value type): for real entries, conj and real are the
# identity and imag is zero; complex entries apply them to each group value. E.g. dot
# conjugates the entries of its first argument, which carry a complex coefficient.
Base.conj(a::SymbolicEntry) = a.prototype isa Real ? a : map_groups(conj,a)
Base.real(a::SymbolicEntry) = a.prototype isa Real ? a : map_groups(real,a)
Base.imag(a::SymbolicEntry) = a.prototype isa Real ? zero(a) : map_groups(imag,a)
Base.float(a::SymbolicEntry) = typeof(float(a.prototype)) === typeof(a.prototype) ? a : map_groups(float,a)
Base.muladd(a::SymbolicEntry,b::SymbolicEntry,c::SymbolicEntry) = a*b+c
Base.zero(a::SymbolicEntry) = SymbolicEntry(SymbolicGroups(),zero(a.prototype))
Base.zero(::Type{SymbolicEntry{T}}) where T = symbolic_constant(zero(T))
Base.one(::Type{SymbolicEntry{T}}) where T = symbolic_constant(one(T))
Base.convert(::Type{SymbolicEntry{T}},a::SymbolicEntry{T}) where T = a
Base.convert(::Type{SymbolicEntry{T}},a::SymbolicEntry) where T = SymbolicEntry(a.groups,convert(T,a.prototype))
Base.convert(::Type{SymbolicEntry{T}},x::Number) where T = symbolic_constant(convert(T,x))
Base.promote_rule(::Type{SymbolicEntry{T}},::Type{S}) where {T,S<:Number} = SymbolicEntry{promote_type(T,S)}
Base.promote_rule(::Type{SymbolicEntry{T}},::Type{SymbolicEntry{S}}) where {T,S} = SymbolicEntry{promote_type(T,S)}

# Comparisons and predicates of a SymbolicEntry depend on run-time values, except that an
# entry without groups is zero. Base's fallbacks would answer false (== is === on the
# struct, isfinite(x) = iszero(x - x), isnan(::Number) = false) and bake one branch of
# the traced function into the expansion. They throw instead, so that expand_tensor_call
# keeps the call on the dense arrays (evaluated at run time). isequal and isone go through ==.
struct SymbolicBranchError <: Exception
    f::Symbol
end
Base.showerror(io::IO,e::SymbolicBranchError) =
    print(io,"SymbolicBranchError: $(e.f) of a SymbolicEntry depends on run-time values")
Base.:(==)(::SymbolicEntry,::SymbolicEntry) = throw(SymbolicBranchError(:(==)))
Base.iszero(a::SymbolicEntry) = isempty(a.groups) || throw(SymbolicBranchError(:iszero))
Base.isnan(::SymbolicEntry) = throw(SymbolicBranchError(:isnan))
Base.isfinite(::SymbolicEntry) = throw(SymbolicBranchError(:isfinite))

# The entries of a TensorLagrangeTerm as SymbolicEntry with the shape of the value or
# Jacobian: the value entry c is s and the Jacobian entries (c,j) are g[j], masked by the
# form argument's field and face-around mask and component == c. With a vector of
# bindings, s or g is a name bound to the scalar factor (pushed to the vector), so that
# the factor appears once in the expanded expression (TensorBindingsTerm).
function tensor_lagrange_symbolic_entries(term::TensorLagrangeTerm,bindings=nothing)
    (scalar,component,field,the_field,face_around,the_face_around) = dependencies(term)
    if bindings !== nothing
        name = codegen_name(:tensor_factor)
        push!(bindings,name => scalar)
        scalar = leaf_term(name;prototype=prototype(scalar))
    end
    op = symbolic_operator
    literal(i) = leaf_term(i;is_compile_constant=true)
    eq(a,b) = call_term(op(==),a,b)
    form_key = (:form,map(expression,(face_around,the_face_around,field,the_field)))
    form_atom = (form_key,call_term(op(&),eq(face_around,the_face_around),eq(field,the_field)))
    component_atom(c) = ((:component,expression(component),c),eq(component,literal(c)))
    entry(c,x) = SymbolicEntry(SymbolicGroups([sort_mask!(Any[form_atom,component_atom(c)]) => x]),prototype(x))
    if term.func === value
        S = term.size
        SArray{Tuple{S...}}(ntuple(c -> entry(c,scalar),Val(prod(S))))
    else
        C,D = term.size
        SMatrix{C,D}(ntuple(k -> entry(mod1(k,C),RefTerm(scalar,literal(cld(k,C)))),Val(C*D)))
    end
end

# The same entries as scalar terms, ifelse(mask, s, zero(s)) and ifelse(mask, g[j], zero(g[j])).
tensor_lagrange_entries(term::TensorLagrangeTerm) = map(symbolic_term,tensor_lagrange_symbolic_entries(term))

# Definitions name = factor of the bindings of an expansion, before an expression.
function bindings_expression(names,factors,expr)
    isempty(names) && return expr
    Expr(:block,map((n,f) -> :($n = $(expression(f))),names,factors)...,expr)
end

# Scalar term from expand_tensor_call with the scalar factors of tensor-valued form
# arguments bound to names: begin name = factor; ...; body end. The assembly
# expressions lift the definitions before the integrand (ast_lift_blocks).
# Dependencies: (body, factors...).
struct TensorBindingsTerm <: AbstractTerm
    names::Tuple
    dependencies::Tuple
end

bindings(term::TensorBindingsTerm) = term.names
dependencies(term::TensorBindingsTerm) = term.dependencies
replace_dependencies(term::TensorBindingsTerm,dependencies) = TensorBindingsTerm(term.names,Tuple(dependencies))
prototype(term::TensorBindingsTerm) = prototype(first(term.dependencies))
expression(term::TensorBindingsTerm) =
    bindings_expression(term.names,Base.tail(term.dependencies),expression(first(term.dependencies)))

# Static array of scalar terms from expand_tensor_call, with the bindings of its scalar
# factors as in TensorBindingsTerm. Dependencies: (terms..., factors...).
struct EntriesTerm <: AbstractTerm
    entries::StaticArray # of SymbolicEntry
    names::Tuple
    dependencies::Tuple
end

function EntriesTerm(entries,bindings)
    terms = Tuple(map(symbolic_term,entries))
    EntriesTerm(entries,Tuple(map(first,bindings)),(terms...,map(last,bindings)...))
end

bindings(term::EntriesTerm) = term.names
dependencies(term::EntriesTerm) = term.dependencies
entry_terms(term::EntriesTerm) = term.dependencies[1:length(term.entries)]
binding_pairs(term::EntriesTerm) = map(Pair,term.names,term.dependencies[length(term.entries)+1:end])

# The new entries are the new entry terms as single unmasked groups: the old groups would
# refer to the old dependencies (capture! and parametrize! rename leaves here). The masks
# stay inside the entry terms (ifelse), so an expansion of the result is correct, but
# without the group structure (no merged masks or dropped component pairs).
function replace_dependencies(term::EntriesTerm,dependencies)
    n = length(term.entries)
    entries = map((e,t) -> symbolic_value(t,e.prototype),Tuple(term.entries),Tuple(dependencies[1:n]))
    EntriesTerm(similar_type(term.entries)(entries),term.names,Tuple(dependencies))
end

prototype(term::EntriesTerm) = map(e -> e.prototype,term.entries)

function expression(term::EntriesTerm)
    T = typeof(prototype(term))
    n = length(term.entries)
    bindings_expression(term.names,term.dependencies[n+1:end],
        :($T($(map(expression,entry_terms(term))...))))
end

# Argument of an expanded call: entries of tensor-valued form arguments and of previous
# expansions (their bindings added to `bindings`), symbolic scalars and arrays of
# symbolic entries otherwise, bound to names like the scalar factors; nothing if the
# argument is neither a number nor a static array.
function symbolic_argument(term,bindings)
    term isa TensorLagrangeTerm && return tensor_lagrange_symbolic_entries(term,bindings)
    if term isa EntriesTerm
        append!(bindings,binding_pairs(term))
        return term.entries
    end
    p = prototype(term)
    # TODO: Support UniformScaling (e.g. I in σ(u) = 2ε(u) + λ*tr(ε(u))*I or 2ν*ε(u) - p*I)
    # so these forms expand symbolically instead of falling back to dense SMatrix (the sum
    # stays a call, and the outer product sees σ(u) as an unmasked array). one(ε(u)) in
    # place of I already expands.
    (p isa Number || p isa StaticArray) || return nothing
    # Bound to a name, as the scalar factors, unless a leaf.
    if !(term isa LeafTerm)
        name = codegen_name(:tensor_factor)
        push!(bindings,name => term)
        term = leaf_term(name;prototype=p)
    end
    p isa Number && return symbolic_value(term,p)
    entry(i) = symbolic_value(RefTerm(term,leaf_term(i;is_compile_constant=true)),p[i])
    similar_type(p,SymbolicEntry{eltype(p)})(ntuple(entry,Val(length(p))))
end

# The scalar term of an entry, with the bindings of its scalar factors.
function symbolic_entry_term(entry,bindings)
    body = symbolic_term(entry)
    isempty(bindings) && return body
    TensorBindingsTerm(Tuple(map(first,bindings)),(body,map(last,bindings)...))
end

# An entry of a tensor-valued form argument or of a previous expansion, e.g. v(x)[1] or
# ∇(v,x)[1,2], as the masked scalar term of that entry; nothing for other containers and
# for indices that are not literals.
function expand_tensor_ref(container,indices)
    (container isa TensorLagrangeTerm || container isa EntriesTerm) || return nothing
    all(i -> i isa LeafTerm && is_compile_constant(i) && i.value isa Integer,indices) || return nothing
    bindings = Pair{Symbol,AbstractTerm}[]
    entries = symbolic_argument(container,bindings)
    symbolic_entry_term(entries[map(i -> i.value,indices)...],bindings)
end

function expand_tensor_call(callee,args)
    any(a -> a isa TensorLagrangeTerm || a isa EntriesTerm,args) || return nothing
    callee isa LeafTerm || return nothing
    bindings = Pair{Symbol,AbstractTerm}[]
    symbolic_args = map(a -> symbolic_argument(a,bindings),args)
    any(isnothing,symbolic_args) && return nothing
    result = try
        prototype(callee)(symbolic_args...)
    catch
        return nothing
    end
    if result isa SymbolicEntry
        symbolic_entry_term(result,bindings)
    elseif result isa StaticArray && eltype(result) <: SymbolicEntry
        EntriesTerm(result,bindings)
    else
        nothing
    end
end

#function expression(term::TabulatedTerm{<:FormArgumentTerm})
#    point = expression(term.point)
#    form_arg = term.parent
#    quadrature = expression(term.quadrature)
#    (f,space,domain,face,the_field,field,dof,the_face_around,face_around) = map(expression,form_arg.dependencies)
#    :(form_argument_accessor($f,$space,$quadrature,$the_field)($face,$the_face_around)($point)($dof,$field,$face_around))
#end

# A Lagrange, Raviart-Thomas or Nédélec field is lowered like a form argument: its coefficients at
# the DOFs of the cell are gathered once per element (field_dof_values does not depend on
# the point) and combined with the reference tabulation at each point. The location gives
# the cell, the table column and the Jacobian, so traces (boundary, skeleton) and fields on
# the integration faces (e.g. a boundary multiplier) take the same path. All of this is
# plain array reads, which can run in GPU kernels.
function expression_TabulatedTerm(parent::DiscreteFieldTerm,quadrature,point,Q)
    (f,uh,space,domain,face,face_around) = dependencies(parent)
    func,V,Q_domain = prototype(f),GT.space(prototype(uh)),GT.domain(Q)
    check_discrete_field(V,Q_domain)
    D,d = num_dims(GT.domain(V)),num_dims(Q_domain)
    mesh = GT.mesh(Q_domain)
    if !all(n -> allequal(face_reference_id(mesh,n)),(D,d))
        # There is no integration data for meshes with several types of cells or faces, so
        # forms cannot be assembled on them, but fields can be plotted (`sample`). This is
        # the only use of the accessors in generated code.
        is_piola_map(shape_function_map(V)) && throw(ArgumentError(
            "Raviart-Thomas and Nédélec fields require a mesh with one type of cells and faces"))
        return :(discrete_field_accessor($(expression(f)),$(expression(uh)),$quadrature)(
            $(expression(face)),$(expression(face_around)))($point))
    end
    mesh_expr = integration_mesh_expr(quadrature)
    mesh_face = integration_face_expr(quadrature,expression(face))
    location = D == d ? FaceLocation(mesh_face) : FaceSideLocation(mesh_face,
        integration_side_expr(D,Q_domain,quadrature,expression(face),expression(face_around)))
    uh_expr = expression(uh)
    V_expr = expression(space)
    layout = field_tensor_layout(V)
    is_tensor = layout !== nothing && has_lagrange_scalar_basis(V) && func !== ForwardDiff.gradient
    C,N = is_tensor ? layout : (1,max_num_reference_dofs(V))
    cell = location_cell_expr(mesh_expr,d,location)
    values = :(field_dof_values(face_dofs(DOFData($V_expr)),$cell,
        free_values($uh_expr),dirichlet_values($uh_expr),$(Val(C)),$(Val(N))))
    shape_map = is_physical_domain(GT.domain(V)) ? shape_function_map(V) : IdentityShapeMap()
    if shape_map isa ContravariantPiolaMap
        values = :(signed_dof_values($values,$(dof_signs_expr(V_expr)),$cell))
    end
    table_func = is_tensor ? :(tensor_scalar_factor($func)) : func
    table = :(reference_tabulator(space_integration_data($table_func,$V_expr,$quadrature)))
    s = :(field_point_value($values,$table,$(shape_table_point_expr(V,Q,mesh_expr,V_expr,location,point))))
    if is_tensor && func === value && length(tensor_size(V)) > 1
        s = :(tensor_from_components($s,$(Val(tensor_size(V))))) # e.g. a matrix-valued field
    end
    J = jacobian_expr(mesh,Q,mesh_expr,quadrature,location,point)
    is_piola_map(shape_map) && return piola_expr(shape_map,func,s,mesh,V,J)
    (is_reference_domain(GT.domain(V)) || func === value) && return s
    modif_expr(func,s,inverse_jacobian_expr(J,num_ambient_dims(mesh),D))
end

# The space gives the DOFs and tabulations of a field by mesh cell: its mesh can be another
# object than the integration mesh, but must have the same cells.
function check_discrete_field(V::AbstractSpace,Q_domain::AbstractDomain)
    V isa CartesianProductSpace && throw(ArgumentError(
        "a form uses the fields of a multi-field function (u,p = x), not the function itself"))
    mesh,D = GT.mesh(Q_domain),num_dims(GT.domain(V))
    !is_partitioned(mesh) && num_faces(GT.mesh(V),D) == num_faces(mesh,D) || throw(ArgumentError(
        "a discrete field must be defined on the mesh of the integration domain"))
    D-num_dims(Q_domain) in (0,1) || throw(ArgumentError(
        "a discrete field can be integrated on the faces of its domain and on their boundary"))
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
        dof = local_dof_term(space,leaf_term(node_index(index,1)),leaf_term(component_index(index,1)))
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
    with_codegen_names() do
        term_0 = write_assemble_scalar(contribution)
        term_1 = optimize(term_0)
        term_2 = parametrize(term_1,parameters...)
        term_3, captured_data = capture(term_2)
        expr_0 = expression(term_3)
        expr_1 = statements_expr(expr_0)
        evaluate(expr_1,captured_data,execution)
    end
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


"""
    generate_assembly(execution, forms; parameters)

Generate one assembly kernel per contribution of the given `AssemblyForm`s, with a single
fused initialization shared by all of them (see `fuse_assembly_terms`). Returns a tuple with
one entry per form: the tuple of the prepare functions of its contributions, in order. The
CUDA extension adds a method for `CUDAExecution`.
"""
function generate_assembly(execution::Union{SerialExecution,CPUThreadedExecution},forms;parameters=())
    prepares = with_codegen_names() do
        fuse_assembly_terms(execution,assembly_terms(forms),assembly_domains(forms),parameters;
            workspaces=assembly_uses_workers(execution))
    end
    split_by_form(prepares,forms)
end

# The optimized terms and the domains of all contributions of the forms, in one tuple each.
assembly_terms(forms) = tuple_vcat(map(form -> map((c,p) -> optimize(form.write(c,p)),
    form.contributions,form.prototypes),forms)...)
assembly_domains(forms) = tuple_vcat(map(form -> map(GT.domain,form.contributions),forms)...)
tuple_vcat(tuples...) = foldl((a,b) -> (a...,b...),tuples;init=())

# Undo the concatenation: one tuple per form.
split_by_form(results::Tuple,::Tuple{}) = ()
function split_by_form(results::Tuple,forms::Tuple)
    n = length(first(forms).contributions)
    (results[1:n],split_by_form(results[n+1:end],Base.tail(forms))...)
end

function write_assemble_vector(contribution::DomainContribution,space::AbstractSpace;
        optimize_options=nothing,allocation=nothing,workspace_backend=nothing)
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

    VectorAssemblyTerm(term,space_term,quadrature_term,alloc,alloc_arg,index,field_n_faces_around,
        optimize_options,workspace_backend)
end


function generate_assemble_matrix_impl(contribution::DomainContribution,space_trial::AbstractSpace,space_test::AbstractSpace;
        parameters=(),optimize_options=nothing,allocation=nothing,workspaces=false,workspace_backend=nothing)
    with_codegen_names() do
        term = optimize(write_assemble_matrix(contribution,space_trial,space_test;
            optimize_options,allocation,workspace_backend))
        execution = something(workspace_backend,SerialExecution())
        only(fuse_assembly_terms(execution,(term,),(GT.domain(contribution),),parameters;workspaces))
    end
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
    shared = share_form_argument_spaces([terms[i] for i in active])
    parametrized = map(term -> parametrize(term,parameters...),shared)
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
    (parameters...) -> PreparedElementAssembly(empty_assembly_kernel,() -> ())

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
    with_codegen_names() do
        term_0 = write_sample(f,quadrature)
        term_1 = optimize(term_0)
        term_2 = parametrize(term_1,parameters...)
        term_3, captured_data = capture(term_2)
        expr_0 = expression(term_3)
        expr_1 = statements_expr(expr_0)
        evaluate(expr_1,captured_data)
    end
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
    with_codegen_names() do
        term_0 = write_assemble_face_contribution(contribution)
        term_1 = optimize(term_0)
        term_2 = parametrize(term_1,parameters...)
        term_3, captured_data = capture(term_2)
        expr_0 = expression(term_3)
        expr_1 = statements_expr(expr_0)
        evaluate(expr_1,captured_data,execution)
    end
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
    workspace_backend::Any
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
    node = node_index(index,1)
    component = component_index(index,1)
    (term.alloc_arg,face,point,field,face_around,node,component)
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
    node_test, node_trial = node_index(index,1), node_index(index,2)
    component_test, component_trial = component_index(index,1), component_index(index,2)
    (term.alloc_arg,face,point,field_trial,field_test,face_around_trial,face_around_test,
        node_trial,node_test,component_trial,component_test)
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
    (;alloc_arg,index,field_n_faces_around,optimize_options,workspace_backend) = term
    VectorAssemblyTerm(term2,space,quadrature,alloc,alloc_arg,index,field_n_faces_around,
        optimize_options,workspace_backend)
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
    term2 = ast_lift_blocks(term2)
    term2 = ast_prepare_element_coordinates(term2,term.workspace_backend)
    (alloc_arg,face,point,field,face_around,node,component) = bindings(term)
    options = term.optimize_options
    # dof_v = :($dof -> $term2)
    # block_dof_v = :( ($field,$face_around) -> $dof_v)
    # point_block_dof_v = :($point -> $block_dof_v)
    # face_point_block_dof_v = :( $face -> $point_block_dof_v)
    # body = :(vector_assembly_loop!($face_point_block_dof_v,$alloc,$space,$quadrature))
    # expr = :($alloc_arg->$body)
    # expr

    loop_vars = (face, point, field, face_around, node, component)
    # expr_L = topological_sort(term2, loop_vars)
    # body = generate_vector_assembly_loop_body(term.field_n_faces_around, expr_L, (space,quadrature,alloc), loop_vars)
    # expr = :($alloc_arg->$body)

    # expr_L_bitmap = topological_sort_bitmap(term2, loop_vars) 
    # body_bitmap = generate_vector_assembly_loop_body_bitmap(term.field_n_faces_around, expr_L_bitmap, (space, quadrature, alloc), loop_vars)
    # expr = :($alloc_arg -> $body_bitmap)

    # For uniform reference elements and quadrature rules, these are exact counts.
    npoints = max_num_points(prototype(term.quadrature))
    alloc_prototype = prototype(term.alloc)
    scalar_type = alloc_prototype isa Symbol ? nothing : eltype(alloc_prototype)
    # An element vector is an element CSC block with one column if the allocation has
    # prepared positions; other allocations take the DOF IDs.
    has_positions = has_vector_positions(alloc_prototype)
    layouts = field_dof_layouts(prototype(term.space))
    # One block per component of tensor-valued fields when that drops or shares a block, as
    # for matrices (e.g. s*v[2], which contributes to one component only).
    component_blocks = has_positions && has_tensor_dofs(layouts) &&
        integrand_component_savings(term2,((face_around,field,component),layouts,term.field_n_faces_around))
    contribution = if component_blocks
        ncomponents = :(($(map(first,layouts)...),)[$field])
        values -> :(GT.contribute_element!($alloc,$values,$field,1,$face,$face_around,1,
            $component,1,$ncomponents,1))
    elseif has_positions
        values -> :(GT.contribute_element!($alloc,$values,$field,1,$face,$face_around,1))
    else
        dofs = field_dofs_expr(prototype(term.space), GT.domain(prototype(term.quadrature)),
            space, quadrature, field, face, face_around)
        values -> :(GT.contribute!($alloc,$values,$dofs,$field))
    end
    body = generate_vector_assembly_template(term2, term.field_n_faces_around, (space, quadrature, alloc), loop_vars;
        npoints, contribution, scalar_type, field_dof_layouts = layouts, component_blocks)

    non_unroll_loop_vars = Set([point,node])
    body_optimized = ast_optimize_with_options(body, non_unroll_loop_vars, options)
    if has_positions
        # Fields and components without contributions are neither accumulated nor scattered.
        body_optimized,_ = ast_reduce_element_blocks(body_optimized)
        body_optimized = substitute_element_csc_contribution_bases(body_optimized,alloc_prototype)
    end
    body_optimized = ast_finalize_node_loops(body_optimized,face,(point,))
    expr = :($alloc_arg->$body_optimized)

    expr
end


function expression(term::MatrixAssemblyTerm)
    (term2,space_trial,space_test,quadrature,alloc) = map(expression,dependencies(term))
    term2 = ast_lift_blocks(term2)
    term2 = ast_prepare_element_coordinates(term2,term.workspace_backend)
    (alloc_arg,face,point,field_trial,field_test,face_around_trial,face_around_test,
        node_trial,node_test,component_trial,component_test) = bindings(term)
    options = term.optimize_options
    # V0: hand-written
    # dof_v = :(($dof_trial) -> ($dof_test) -> $term2)
    # block_dof_v = :( ($field_trial,$field_test,$face_around_trial,$face_around_test) -> $dof_v)
    # point_block_dof_v = :($point -> $block_dof_v)
    # face_point_block_dof_v = :( $face -> $point_block_dof_v)
    # body = :(matrix_assembly_loop!($face_point_block_dof_v,$alloc,$space_trial,$space_test,$quadrature))
    # expr = :($alloc_arg->$body)
    # expr
    loop_vars = (face, point, field_trial, field_test, face_around_trial, face_around_test,
        node_trial, node_test, component_trial, component_test)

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
    alloc_prototype = prototype(term.alloc)
    scalar_type = alloc_prototype isa Symbol ? nothing : eltype(alloc_prototype)
    # Node and component loops (field_dof_layouts).
    layouts_trial = field_dof_layouts(prototype(term.space_trial))
    layouts_test = field_dof_layouts(prototype(term.space_test))
    tensor_dofs = has_tensor_dofs(layouts_trial) || has_tensor_dofs(layouts_test)
    is_element_csc = alloc_prototype isa MatrixAllocation && is_element_csc_allocation(alloc_prototype.allocation)
    non_unroll_loop_vars = Set([point,node_trial,node_test])
    function optimized_body(component_blocks)
        element_values = :(be[$face_around_test,$face_around_trial,$field_test,$field_trial])
        components = nothing
        if component_blocks
            element_values = :(be[$face_around_test,$face_around_trial,$field_test,$field_trial,$component_test,$component_trial])
            components = (component_test,component_trial,
                :(($(map(first,layouts_test)...),)[$field_test]),
                :(($(map(first,layouts_trial)...),)[$field_trial]))
        elseif tensor_dofs
            # Element matrices with component dimensions (generate_matrix_assembly_template).
            element_values = :(GT.element_matrix($element_values))
        end
        contribution = matrix_contribution_expr(alloc_prototype,element_values,
            (prototype(term.space_trial),prototype(term.space_test),prototype(term.quadrature)),
            (space_trial,space_test,quadrature,alloc),loop_vars;components)
        body = generate_matrix_assembly_template(term2, term.field_n_faces_around_trial, term.field_n_faces_around_test, (space_trial, space_test, quadrature, alloc), loop_vars;
            npoints, scalar_type, contribution, field_dof_layouts_trial = layouts_trial,
            field_dof_layouts_test = layouts_test, component_blocks)
        body_optimized = ast_optimize_with_options(body, non_unroll_loop_vars, options)
        is_element_csc || return body_optimized
        # Blocks without contributions (e.g. a pressure-pressure block, or, with component
        # blocks, the blocks of two different components of a vector Laplacian) are dropped;
        # blocks with the same contributions (the diagonal component blocks of a vector
        # Laplacian) are shared.
        body_optimized,_ = ast_reduce_element_blocks(body_optimized)
        substitute_element_csc_contribution_bases(body_optimized,alloc_prototype)
    end
    # Element CSC with tensor-valued fields: accumulate one block per pair of components
    # when that drops or shares a component block (integrand_component_savings, e.g. the
    # vector Laplacian), or when the node loops are unrolled (small blocks indexed by literal
    # nodes, which stay in registers). Otherwise (e.g. linear elasticity of Q2 fields, which
    # couples all components) the element matrix of a field pair stays one array: on the GPU,
    # one block per component pair is slower then. Decided before generating the loops, so
    # that the AST pipeline runs once.
    component_blocks = tensor_dofs && is_element_csc &&
        (tensor_nodes_unrolled(layouts_trial,layouts_test) ||
         integrand_component_savings(term2,
            ((face_around_test,field_test,component_test),layouts_test,term.field_n_faces_around_test),
            ((face_around_trial,field_trial,component_trial),layouts_trial,term.field_n_faces_around_trial)))
    body_optimized = ast_finalize_node_loops(optimized_body(component_blocks),face,(point,))
    # display(body_optimized)
    # Empty domains are excluded before lowering (fused_assembly_expression).
    expr = quote
        $alloc_arg -> begin
            $body_optimized
        end
    end
    expr
end

function matrix_contribution_expr(alloc_prototype,values,prototypes,dependencies,bindings;components=nothing)
    space_trial,space_test,quadrature,alloc = dependencies
    face,point,field_trial,field_test,side_trial,side_test = bindings
    if alloc_prototype isa MatrixAllocation && is_element_csc_allocation(alloc_prototype.allocation)
        components === nothing && return :(GT.contribute_element!($alloc,$values,$field_test,$field_trial,
            $face,$side_test,$side_trial))
        # Block of a (test, trial) pair of components (generate_matrix_assembly_template).
        component_test,component_trial,ncomponents_test,ncomponents_trial = components
        return :(GT.contribute_element!($alloc,$values,$field_test,$field_trial,
            $face,$side_test,$side_trial,$component_test,$component_trial,
            $ncomponents_test,$ncomponents_trial))
    end
    components === nothing || throw(ArgumentError("component blocks require element CSC assembly"))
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
    alloc_prototype isa AssemblyAllocation || return nothing
    is_element_csc_allocation(alloc_prototype.allocation) || has_vector_positions(alloc_prototype) || return nothing
    all(x->x isa Integer,(field_i,field_j)) || return nothing
    alloc = alloc_prototype.allocation
    while alloc isa MonolithicAssemblyAllocation
        checkbounds(Bool,alloc.block_mask,field_i,field_j) || return nothing
        alloc.block_mask[field_i,field_j] || return (-1,0,0)
        alloc = alloc.allocation
    end
    cache = if alloc isa Union{ElementCSCMatrixAllocation,DirectVectorAllocation}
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
        if node.head == :call && first(node.args) == :(GT.contribute_element!) && length(node.args) == 12
            # Component block (ci,cj) of a field pair, see matrix_contribution_expr.
            _,alloc,values,field_i,field_j,element,side_i,side_j,ci,cj,nci,ncj = node.args
            if all(x->x isa Integer,(field_i,field_j,ci,cj,nci,ncj))
                layout = literal_element_csc_contribution_layout(alloc_prototype,field_i,field_j,side_i,side_j)
                if layout !== nothing
                    base,nrows,ncols = layout
                    base == -1 && return nothing
                    nci == ncj == 1 && return :(GT.contribute_element_block!($alloc,$values,$element,$base,$nrows,$ncols))
                    # Packed entry of the DOFs ((i-1)nci+ci, (j-1)ncj+cj): strides nci and ncj*nrows.
                    block_base,(row_stride,col_stride) = component_block_layout(base,nrows,ci,cj,nci,ncj)
                    return :(GT.contribute_element_block!($alloc,$values,$element,$block_base,
                        $(div(nrows,nci)),$(div(ncols,ncj)),$row_stride,$col_stride))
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

# Storage of an element-independent table that is refilled at every parameter update
# (see ast_initialization_code_motion). It is allocated at the first refresh, since the
# element type can depend on the parameter types, which must not change afterwards.
table_storage() = Base.RefValue{Any}(nothing)

function stored_table(storage::Base.RefValue{Any},::Type{T},dims::Vararg{Integer,N}) where {T,N}
    storage[] === nothing && (storage[] = zeros(T,dims))
    storage[]::Array{T,N}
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

function Base.getindex(a::AbstractQuantity,b::AbstractQuantity,c::AbstractQuantity...)
    quantity() do opts
        RefTerm(term(a,opts),map(i->term(i,opts),(b,c...)))
    end
end

function Base.getindex(a::AbstractQuantity,b::Integer,c::Integer...)
    a[map(i->uniform_quantity(i;is_compile_constant=true),(b,c...))...]
end

# Values that operators combine with quantities as uniform quantities: numbers and static
# arrays of numbers (also transposed), e.g. 2*v(x), c⋅v(x) or c'*v(x) with an SVector c.
const PlainArray = StaticArray{<:Tuple,<:Number}
const PlainValue = Union{Number,PlainArray,Transpose{<:Number,<:PlainArray},Adjoint{<:Number,<:PlainArray}}

for op in (:+,:-,:*,:/,:\,:^)
  @eval begin
      (Base.$op)(a::AbstractQuantity,b::AbstractQuantity) = call(Base.$op,a,b)
      (Base.$op)(a::PlainValue,b::AbstractQuantity) = call(Base.$op,GT.uniform_quantity(a),b)
      (Base.$op)(a::AbstractQuantity,b::PlainValue) = call(Base.$op,a,GT.uniform_quantity(b))
  end
end

# E.g. max(β⋅n(x),0) or ifelse(β⋅n(x) > 0,u[1](x),u[2](x)) for upwind fluxes. Not ==, which
# must return a Bool for the objects to be used in collections.
for op in (:max,:min,:<,:<=,:>,:>=)
  @eval begin
      (Base.$op)(a::AbstractQuantity,b::AbstractQuantity) = call(Base.$op,a,b)
      (Base.$op)(a::Number,b::AbstractQuantity) = call(Base.$op,GT.uniform_quantity(a),b)
      (Base.$op)(a::AbstractQuantity,b::Number) = call(Base.$op,a,GT.uniform_quantity(b))
  end
end

function Base.ifelse(condition::AbstractQuantity,a,b)
    branch(x) = x isa AbstractQuantity ? x : uniform_quantity(x)
    call(ifelse,condition,branch(a),branch(b))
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
      (LinearAlgebra.$op)(a::PlainValue,b::AbstractQuantity) = call(LinearAlgebra.$op,GT.uniform_quantity(a),b)
      (LinearAlgebra.$op)(a::AbstractQuantity,b::PlainValue) = call(LinearAlgebra.$op,a,GT.uniform_quantity(b))
  end
end


curl(u::AbstractQuantity,x::AbstractQuantity) = call(curl,u,x)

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

                scope = (length(args) > 0) ? args[1] : codegen_name(:scope)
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
    
    expr11 = expr10 |> GT.ast_topological_sort |> GT.ast_remove_dead_code

    # Array CSE adds arrays and rewrites expressions, after which further arrays can be filled
    # with the same values: alias them too (e.g. 18 -> 12 arrays in the Q2 SIPG DG kernels).
    if options === nothing || options.array_aliasing == true
        expr11 = expr11 |> ast_array_aliasing |> ast_remove_dead_code |> GT.ast_topological_sort
    end
    expr11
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
    npoints, field_dof_layouts_trial, field_dof_layouts_test, contribution, scalar_type=nothing,
    component_blocks=false)
    # dependencies: (space_trial, space_test, quadrature, alloc)
    # bindings: (face, point, field_trial, field_test, face_around_trial, face_around_test,
    #   node_trial, node_test, component_trial, component_test)
    # The DOFs of every field are looped over as nodes and components (field_dof_layouts;
    # component loops innermost and unrolled, so a field with one component per node gets
    # the literal component 1). If a field of either space has several components, the
    # element matrix of a field pair is a (C_test, nnodes_test, C_trial, nnodes_trial) array
    # indexed by these loop variables (its column-major linear index is the one of the
    # (ndofs_test, ndofs_trial) matrix); otherwise it is the (nnodes_test, nnodes_trial)
    # matrix indexed by the node loop variables. (On the CPU, the leading dimensions of
    # size 1 would hide the unit stride of the node loops, which then do not vectorize.)
    (space_trial, space_test, quadrature, alloc) = dependencies
    (face, point, field_trial_symbol, field_test_symbol, face_around_trial_symbol, face_around_test_symbol,
        node_trial, node_test, component_trial, component_test) = bindings # TODO: replace field_symbol and face_around_symbol

    nfields_trial = length(field_n_faces_around_trial)
    nfields_test = length(field_n_faces_around_test)

    max_face_around_trial = max(field_n_faces_around_trial...)
    max_face_around_test = max(field_n_faces_around_test...)

    field_n_faces_around_trial = :(($(field_n_faces_around_trial...), ))
    field_n_faces_around_test = :(($(field_n_faces_around_test...), ))
    field_tuple(layouts,i) = :(($(map(layout -> layout[i],layouts)...), ))
    field_ncomponents_trial, field_nnodes_trial = map(i -> field_tuple(field_dof_layouts_trial,i),(1,2))
    field_ncomponents_test, field_nnodes_test = map(i -> field_tuple(field_dof_layouts_test,i),(1,2))

    # Element matrices be[face_around_test, face_around_trial, field_test, field_trial]
    # (allocation, zero fill and contribution statements, see component_blocks below).
    be_dims = (max_face_around_test, max_face_around_trial, nfields_test, nfields_trial)
    be_index = (face_around_test_symbol, face_around_trial_symbol, field_test_symbol, field_trial_symbol)
    component_dims = has_tensor_dofs(field_dof_layouts_trial) || has_tensor_dofs(field_dof_layouts_test)
    nnodes_dims = (:($field_nnodes_test[$field_test_symbol]), :($field_nnodes_trial[$field_trial_symbol]))
    alloc_dims, entry = if component_dims
        ((:($field_ncomponents_test[$field_test_symbol]), nnodes_dims[1],
            :($field_ncomponents_trial[$field_trial_symbol]), nnodes_dims[2]),
         (component_test, node_test, component_trial, node_trial))
    else
        (nnodes_dims, (node_test, node_trial))
    end
    init_alloc = :(be[$(be_index...)] = alloc_zeros(var_str_init, T, $(alloc_dims...)))
    zero_fill = :(fill!(be[$(be_index...)], z))
    accumulation = :(be[$(be_index...)][$(entry...)] += v)
    if component_blocks
        # Element CSC: one (nnodes_test, nnodes_trial) block per pair of components,
        # be[..., component_test, component_trial], contributed with strided slots
        # (the contribution receives the component loop variables). Blocks that receive
        # no or the same increments are dropped or shared afterwards.
        max_ncomponents(layouts) = maximum(first,layouts)
        be_dims = (be_dims..., max_ncomponents(field_dof_layouts_test), max_ncomponents(field_dof_layouts_trial))
        block_index = (be_index..., component_test, component_trial)
        component_loops(body) = :(for $component_trial in 1:$field_ncomponents_trial[$field_trial_symbol]
            for $component_test in 1:$field_ncomponents_test[$field_test_symbol]
                $body
            end
        end)
        init_alloc = component_loops(:(be[$(block_index...)] = alloc_zeros(var_str_init, T,
            $field_nnodes_test[$field_test_symbol], $field_nnodes_trial[$field_trial_symbol])))
        zero_fill = component_loops(:(fill!(be[$(block_index...)], z)))
        contribution = component_loops(contribution)
        accumulation = :(be[$(block_index...)][$node_test, $node_trial] += v)
    end
    point_loop = :(for $point in 1:$npoints
        for $field_trial_symbol in 1:$nfields_trial
            n_faces_around_trial = $field_n_faces_around_trial[$field_trial_symbol]
            for $field_test_symbol in 1:$nfields_test
                n_faces_around_test = $field_n_faces_around_test[$field_test_symbol]
                for $face_around_trial_symbol in 1:n_faces_around_trial
                    ncomponents_trial = $field_ncomponents_trial[$field_trial_symbol]
                    nnodes_trial = $field_nnodes_trial[$field_trial_symbol]
                    for $face_around_test_symbol in 1:n_faces_around_test
                        ncomponents_test = $field_ncomponents_test[$field_test_symbol]
                        nnodes_test = $field_nnodes_test[$field_test_symbol]
                        for $node_trial in 1:nnodes_trial
                            for $node_test in 1:nnodes_test
                                for $component_trial in 1:ncomponents_trial
                                    for $component_test in 1:ncomponents_test
                                        $(integrand_statements(term)...)
                                        $accumulation
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end)

    domain_data_expr = :(domain_integration_data(GT.domain($quadrature)))
    scalar_type_expr = scalar_type === nothing ? :(eltype($alloc)) : scalar_type
    assignment = quote
        T = $scalar_type_expr
        z = zero(T)
        nfaces = length(domain_faces($domain_data_expr))

        be = alloc_zeros("be",Any, $(be_dims...))
        for $field_trial_symbol in 1:$nfields_trial 
            n_faces_around_trial_init = $field_n_faces_around_trial[$field_trial_symbol]
            for $field_test_symbol in 1:$nfields_test
                n_faces_around_test_init = $field_n_faces_around_test[$field_test_symbol]
                for $face_around_trial_symbol in 1:n_faces_around_trial_init
                    for $face_around_test_symbol in 1:n_faces_around_test_init
                        var_str_init = "be_for_$($field_test_symbol)_$($field_trial_symbol)_$($face_around_test_symbol)_$($face_around_trial_symbol)"
                        $init_alloc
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
                            $zero_fill
                        end
                    end
                end
            end

            $point_loop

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
    npoints, field_dof_layouts, contribution, scalar_type=nothing, component_blocks=false)
    # dependencies: (space, quadrature, alloc)
    # contribution: the scatter call as a function of the element vector of a field and side
    # (and component, with component_blocks)
    # bindings: (face, point, field, face_around, node, component)
    # Node and component loops as in generate_matrix_assembly_template: the element vector of
    # a field is a (C, nnodes) array, whose column-major linear index is the local DOF, if a
    # field has several components, and the nnodes vector otherwise. With component_blocks,
    # there is one nnodes vector per component, contributed with strided positions.
    (space, quadrature, alloc) = dependencies
    (face, point, field_symbol, face_around_symbol, node, component) = bindings

    nfields = length(field_n_faces_around)

    max_face_around = max(field_n_faces_around...)

    field_n_faces_around = :(($(field_n_faces_around...), ))
    field_tuple(i) = :(($(map(layout -> layout[i],field_dof_layouts)...), ))
    field_ncomponents, field_nnodes = map(field_tuple,(1,2))
    be_dims = (max_face_around, nfields)
    be_index = (face_around_symbol, field_symbol)
    alloc_dims, entry = (:($field_nnodes[$field_symbol]),), (node,)
    if component_blocks
        be_dims = (be_dims..., maximum(first,field_dof_layouts))
        be_index = (be_index..., component)
    end
    element_values = :(be[$(be_index...)])
    if has_tensor_dofs(field_dof_layouts) && !component_blocks
        alloc_dims, entry = (:($field_ncomponents[$field_symbol]), alloc_dims...), (component, node)
        element_values = :(GT.element_vector($element_values))
    end
    block_loop(body) = component_blocks ?
        :(for $component in 1:$field_ncomponents[$field_symbol]
            $body
        end) : body
    point_loop = :(for $point in 1:$npoints
        for $field_symbol in 1:$nfields
            n_faces_around = $field_n_faces_around[$field_symbol]
            for $face_around_symbol in 1:n_faces_around
                ncomponents = $field_ncomponents[$field_symbol]
                nnodes = $field_nnodes[$field_symbol]
                for $node in 1:nnodes
                    for $component in 1:ncomponents
                        $(integrand_statements(term)...)
                        be[$(be_index...)][$(entry...)] += v
                    end
                end
            end
        end
    end)

    domain_data_expr = :(domain_integration_data(GT.domain($quadrature)))
    scalar_type_expr = scalar_type === nothing ? :(eltype($alloc)) : scalar_type
    assignment = quote
        T = $scalar_type_expr
        z = zero(T)
        nfaces = length(domain_faces($domain_data_expr))

        be = alloc_zeros("be",Any, $(be_dims...))
        for $field_symbol in 1:$nfields
            n_faces_around_init = $field_n_faces_around[$field_symbol]
            for $face_around_symbol in 1:n_faces_around_init
                var_str_init = "be_for_$($field_symbol)_$($face_around_symbol)"
                $(block_loop(:(be[$(be_index...)] = alloc_zeros(var_str_init, T, $(alloc_dims...)))))
            end
        end

        for $face = 1:nfaces
            for $field_symbol in 1:$nfields
                n_faces_around_zero = $field_n_faces_around[$field_symbol]
                for $face_around_symbol in 1:n_faces_around_zero
                    $(block_loop(:(fill!(be[$(be_index...)], z))))
                end
            end

            $point_loop

            for $field_symbol in 1:$nfields
                n_faces_around_contribute = $field_n_faces_around[$field_symbol]
                for $face_around_symbol in 1:n_faces_around_contribute
                    $(block_loop(contribution(element_values)))
                end

            end

        end
    end

    block = assignment
    ast_clean_up!(block)
    block
end
