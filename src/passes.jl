using LinearAlgebra

function ast_head(t)
    t
end

function ast_children(t)
    []
end

function ast_leaf_value(t)
    t
end

function ast_string(t)
    @assert ast_is_leaf(t)
    string(t)
end

function ast_children(t::Expr)
    t.args
end

function ast_dependencies(t)
    if ast_is_loop(t)
        ast_children(ast_loop_body(t))
    else
        ast_children(t)
    end
end

function ast_head(t::Expr)
    t.head
end

function ast_is_definition(t)
    false
end

function ast_is_definition(t::Expr)
    t.head === :(=)
end

function ast_is_incremental(t)
    false
end
function ast_is_incremental(t::Expr)
    t.head === :(+=)
end

function ast_is_call(t::Expr)
    t.head == :call
end

function ast_is_call(t)
    false
end

function ast_is_iterable(t)
    (t isa Expr) && ((t.head === :vect)  || (t.head === :tuple)) 
end

function ast_lhs(t::Expr)
    @assert ast_is_definition(t) || ast_is_incremental(t)
    t.args[1]
end

function ast_rhs(t::Expr)
    @assert ast_is_definition(t) || ast_is_incremental(t)
    t.args[2]
end

function ast_loop_signature_upperbound(t::Expr)
    if ast_is_loop(t)
        ast_children(ast_children(ast_loop_signature(t))[2])[3]
    elseif ast_is_definition(t)
        ast_children(ast_children(t)[2])[3]
    else
        error("arg error!")
    end
end

function ast_range(a, b)
    Expr(:call, :(:), a, b)
end

function ast_is_loop(t)
    false
end

function ast_is_loop(t::Expr)
    t.head === :for
end

function ast_loop_signature(t::Expr)
    t.args[1]
end

function ast_loop_index(t)
    a = ast_loop_signature(t)
    ast_lhs(a)
end

function ast_loop_body(t::Expr)
    t.args[2]
end

function ast_is_block(t)
    false
end

function ast_is_block(t::Expr)
    t.head === :block
end

const leaf_dot_lhs = Set([:GT, :GalerkinToolkit, :ForwardDiff])

ast_is_leaf(t) = true
function ast_is_leaf(t::Expr)
    isempty(t.args) && return true
    # ForwardDiff.gradient, GT.domain, ...
    t.head === :. && ast_is_leaf(t.args[1]) && (t.args[1] in leaf_dot_lhs) && (t.args[2] isa QuoteNode)
end

function ast_is_number(t)
    t isa Number
end

function ast_is_bool(t)
    t isa Bool
end

function ast_is_nothing(t)
    return t === nothing || t == :nothing
end


function ast_is_zero(t)
    return   ((t isa Number) && t == 0.0) || (ast_is_call(t) && ast_children(t)[1] == :zero)
end


function ast_is_index(t)
    return (!ast_is_leaf(t)) && ast_head(t) == :ref
end

function ast_is_alloc(t) # TODO: check whether it is really needed
    if t isa Expr && t.head === :call && length(t.args) >= 1
        callee = t.args[1]
        if callee === :zeros || callee === :alloc_zeros 
            return true
        end
    end
    return false
end

function ast_alloc(a, T, length...)
    a_str = string(a)
    :(alloc_zeros($a_str, $T, $(length...)))
end

function ast_typeof(t)
    :(typeof($t))
end

function ast_proto(t)
    :(zero($t))
end

function ast_is_typeof(t)
    return ast_is_call(t) && ast_children(t)[1] == :typeof
end

function ast_alloc_type(t)
    @assert ast_is_alloc(t)
    children = ast_children(t)
    callee = children[1]
    if callee === :zeros
        # TODO: assuming explicit data types. or otherwise we need to use Float64
        return children[2]
    else #if callee === :alloc_zeros
        return children[3]
    end
end

function ast_call(callee, args...)
    :($callee($(args...) ))
end

function ast_expr(head, args...)
    Expr(head, args...)
end

function ast_definition(lhs, rhs)
    Expr(:(=), lhs, rhs)
end

function ast_leaf(t)
    t
end

function ast_block(t=[])
    Expr(:block, t...)
end

function ast_for(range, body)
    Expr(:for, range, body)
end

function ast_index(a, indices...)
    Expr(:ref, a, indices...)
end

function ast_replace_children(t, args...)
    Expr(t.head, args...)
end

# Map over children into a Vector{Any} (no widening of the element type), and an expression that
# owns this vector (no splatting): the passes spend most of their time rebuilding expressions.
function ast_map(f::F, children::Vector{Any}) where F
    result = Vector{Any}(undef,length(children))
    for i in eachindex(children)
        result[i] = f(children[i])
    end
    result
end
function ast_expr_from(head::Symbol, children::Vector{Any})
    e = Expr(head)
    e.args = children
    e
end

function ast_block_append_statements!(block, stmts...)
    push!(block.args, stmts...)
    return block
end


function ast_accumulate_vars(ast)
    lhs_vars = Set()
    result = Set()

    function ast_accumulate_vars_impl!(node)
        if ast_is_leaf(node)
            return 
        elseif ast_is_definition(node) || ast_is_incremental(node)
            lhs = ast_lhs(node)
            if (lhs in lhs_vars) && ast_is_incremental(node)
                push!(result, lhs)
            else
                push!(lhs_vars, lhs)
            end
        else
            map(ast_accumulate_vars_impl!, ast_children(node))
        end
    end

    ast_accumulate_vars_impl!(ast)
    return result
end


function ast_scope_indices(ast)
    scope_indices = IdDict()
    function visit!(node,parent_indices)
        indices = parent_indices
        if ast_is_loop(node)
            index = ast_loop_index(node)
            indices = Any[parent_indices...,index]
            scope_indices[node] = indices
        end
        for child in ast_dependencies(node)
            visit!(child,indices)
        end
        return
    end
    indices = []
    scope_indices[ast] = indices
    visit!(ast,indices)
    scope_indices
end

function ast_lhs_scopes(ast)
    @assert ast_is_block(ast)
    lhs_scopes = IdDict()
    function visit!(node,parent_scopes)
        scopes = parent_scopes
        if ast_is_definition(node)
            lhs = ast_lhs(node)
            lhs_scopes[lhs] = scopes
        end
        if ast_is_loop(node)
            scopes = Any[parent_scopes...,node]
        end
        for child in ast_dependencies(node)
            visit!(child,scopes)
        end
        return
    end
    visit!(ast,[ast])
    lhs_scopes
end

function ast_lhs_rhs(ast)
    lhs_rhs = IdDict()
    function visit!(node)
        for child in ast_dependencies(node)
            visit!(child)
        end
        if ast_is_definition(node)
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            lhs_rhs[lhs] = rhs
        end
    end
    visit!(ast)
    lhs_rhs
end

"""
    ast_lhs_indices(ast)

"""
function ast_lhs_indices(ast)
    scope_indices = ast_scope_indices(ast)
    lhs_scopes = ast_lhs_scopes(ast)
    lhs_rhs = ast_lhs_rhs(ast)
    lhs_indices = IdDict()
    function visit!(node,scope)
        if haskey(lhs_indices,node)
            return lhs_indices[node]
        end
        if haskey(lhs_rhs,node)
            rhs = lhs_rhs[node]
            scope = lhs_scopes[node][end]
            children = ast_children(rhs)
            nested_indices = map(child->visit!(child,scope),ast_children(rhs))
            indices = unique(reduce(vcat,nested_indices;init=[]))
        else
            indices = scope_indices[scope]
            indices = intersect([node],indices)
        end
        return indices
    end
    for lhs in keys(lhs_rhs)
        scope = lhs_scopes[lhs][end]
        lhs_indices[lhs] = visit!(lhs,scope)
    end
    lhs_indices
end

"""
    ast_hoist!(ast)

Hoist loop invariant definitions in `ast`. The new AST is overwritten in `ast`.

Hypotheses:

- The root of the AST is a code block.
- The code block contains only for-loops, function calls, array indexing, definitions, and increments. No while loops, if statements, lambdas, etc.
- Functions that appear in a rhs of a definition are pure functions.
- RHSs contain a function call at most.
"""
function ast_hoist!(ast)
    lhs_scopes = ast_lhs_scopes(ast)
    scope_indices = ast_scope_indices(ast)
    lhs_indices = ast_lhs_indices(ast)
    node_done = IdDict()
    function visit!(node)
        if haskey(node_done,node)
            return
        end
        for child in ast_dependencies(node)
            visit!(child)
        end
        if ! ast_is_definition(node)
            return
        end
        lhs = ast_lhs(node)
        scopes = lhs_scopes[lhs]
        parent_scopes = scopes[1:end-1]
        current_scope = scopes[end]
        for (i,scope) in enumerate(parent_scopes)
            if issubset(lhs_indices[lhs],scope_indices[scope])
                current_children = ast_dependencies(current_scope)
                current_i = findfirst(child->child===node,current_children)
                deleteat!(current_children,current_i)
                children = ast_dependencies(scope)
                i = findfirst(child->child===scopes[i+1],children)
                insert!(children,i,node)
                node_done[node] = true
                break
            end
        end
        return
    end
    visit!(ast)
    ast
end

function ast_clean_up!(ast)
    function visit!(node)
        deps = ast_dependencies(node)
        filter!(child->!isa(child,Core.LineNumberNode),deps)
        deps = map(visit!,deps)
    end
    visit!(ast)
end



# TODO: reuse existing variables for prototypes before all loops (in our cases all statements outside the loops comes before the first loop). This can also be done with cse, a separate pass.
function ast_proto_block(ast, var_count = 0)
    # TODO: remove dead code, including mem allocs. (implemented in dce)
    block = ast_block()
    var_proto = Dict()

    # handle allocs in proto block 
    # We do not alloc arrays in prototype vars, but save the type of the array and use the type directly.
    # also we don't need a prototype for array updates and just reuse the array.
    array_proto = Dict() 
    loop_indices = Set()
    loop_var_proto = ast_leaf(1)

    function new_var_proto()
        var_count += 1
        name = Symbol("proto_$(var_count)")
        return ast_leaf(name)
    end

    function replace_loop_var(node)
        if ast_is_definition(node)
            lhs = new_var_proto()
            rhs = replace_loop_var(ast_rhs(node))
            var_proto[ast_lhs(node)] = lhs
            return ast_definition(lhs, rhs)
        elseif ast_is_leaf(node)
            if node in loop_indices
                return loop_var_proto
            elseif haskey(var_proto, node)
                return var_proto[node]
            else
                return node
            end
        elseif ast_is_index(node) && haskey(array_proto, ast_children(node)[1])
            return array_proto[ast_children(node)[1]]
        else
            new_children = map(replace_loop_var, ast_children(node))
            return ast_replace_children(node, new_children...)
        end

        
    end
    
    function ast_proto_block_impl(node)
        if ast_is_block(node)
            map(ast_proto_block_impl, ast_children(node))
        elseif ast_is_loop(node)
            loop_index = ast_loop_index(node)
            push!(loop_indices, loop_index)
            ast_proto_block_impl(ast_loop_body(node))
            pop!(loop_indices, loop_index)
        elseif ast_is_definition(node)
            if ast_is_index(ast_lhs(node)) # lhs is not a leaf
                # pass
            elseif ast_is_alloc(ast_rhs(node))
                type = ast_alloc_type(ast_rhs(node))
                proto = ast_proto(type)
                new_lhs = new_var_proto()
                array_proto[ast_lhs] = new_lhs
                new_stmt = ast_definition(new_lhs, proto)
                ast_block_append_statements!(block, new_stmt)
            else
                new_stmt = replace_loop_var(node)
                ast_block_append_statements!(block, new_stmt)
            end
        end
        
    end

    ast_proto_block_impl(ast)

    return block, var_proto, var_count
end



# a: define, b: use
function lca_deps(a::Int, b::Int)
    function low_bit(a::Int)
        a & (-a) # trick to get the lowest bit of an integer.
    end

    lca = 0
    if a == b
        lca = a
    else
        diff = a ⊻ b
        lca = (low_bit(diff) - 1) & a
    end
    result = a & ~(lca)
    return result # bitmap a - lca
end

function ast_is_partial_index(node)
    ast_is_index(node) || return false
    indices = ast_children(node)[2:end]
    literal(i) = ast_leaf_value(i) isa Integer
    any(literal,indices) && !all(literal,indices)
end

# A store, a rebinding, or an opaque statement using the whole array
# disqualifies the source. As in tabulation, assigned expressions are pure.
function ast_partial_load_info(ast)
    candidates,unstable = Set(),Set()
    indexed = Set()
    definitions = Dict()
    bindings = []
    projection(node) = ast_is_index(node) || (!ast_is_leaf(node) && ast_head(node) === :.)
    function visit(node,in_value=false)
        if ast_is_definition(node) || ast_is_incremental(node)
            lhs,rhs = ast_lhs(node),ast_rhs(node)
            if ast_is_definition(node) && ast_is_leaf(lhs)
                push!(bindings,(lhs,rhs))
                haskey(definitions,lhs) && push!(unstable,lhs)
                definitions[lhs] = haskey(definitions,lhs) ? nothing : rhs
            else
                root = lhs
                while projection(root)
                    root = first(ast_children(root))
                end
                push!(unstable,root)
                visit(lhs,true)
            end
            visit(rhs,true)
        elseif ast_is_index(node)
            base,indices... = ast_children(node)
            if ast_is_leaf(base)
                push!(indexed,base)
                ast_is_partial_index(node) && push!(candidates,base)
            else
                visit(base)
            end
            foreach(i -> visit(i,true),indices)
        elseif ast_is_leaf(node)
            in_value || push!(unstable,node)
        elseif ast_head(node) !== :quote
            foreach(child -> visit(child,in_value),ast_children(node))
        end
    end
    visit(ast)
    isempty(candidates) && return candidates,definitions

    # Array-valued bindings may wrap another array. A scalar load does
    # not itself alias the storage it was read from.
    while true
        previous_count = length(unstable) + length(indexed)
        for (name,rhs) in bindings
            ast_is_alloc(rhs) && continue
            inputs = ast_is_call(rhs) ? ast_children(rhs)[2:end] :
                projection(rhs) ? (first(ast_children(rhs)),) : (rhs,)
            (name in indexed || ast_is_leaf(rhs) ||
                (ast_is_call(rhs) && name in unstable && any(in(indexed),inputs))) || continue
            for input in inputs
                ast_leaf_value(input) isa Symbol && input !== :(:) || continue
                name in indexed && push!(indexed,input)
                (name in unstable || input in unstable) && push!(unstable,name,input)
            end
        end
        previous_count == length(unstable) + length(indexed) && break
    end
    setdiff!(candidates,unstable),definitions
end

ast_is_direct_source_load(node,sources) =
    ast_is_partial_index(node) && first(ast_children(node)) in sources

# Apply after flattening. tabulated_buffers can record fill indices for array CSE.
# TODO: Tables that do not depend on the element (only on reference data, captured
# values and parameters) should be built in the initialization; see the TODO above
# ast_initialization_code_motion.
function ast_tabulate(ast, var_count = 0, loop_var_maxlength = Dict();
        tabulated_buffers=nothing)
    var_dependencies = Dict() # bitset
    var_alloc_shape = Dict()
    loop_index_range = Dict()
    var_alloc_index = Dict() # loop vars indexing alloc arrays
    var_alloc_deps = Dict() # the same loops as a bitset, over all uses of the variable
    loop_index_depth = Dict()
    dependencies = []
    load_sources,definitions = ast_partial_load_info(ast)

    binomial_tree_blocks = [ast_block()]
    accumulate_vars = ast_accumulate_vars(ast)

    # 1 get prototype (prototype init code block & Dict original code var => prototype var )
    proto_block, var_proto, var_count = ast_proto_block(ast, var_count)


    function get_deps_impl!(node, deps_list)
        if ast_is_leaf(node)
            if haskey(var_dependencies, node)
                push!(deps_list, (node, var_dependencies[node]))
            end
        else
            for i in ast_children(node)
                get_deps_impl!(i, deps_list)
            end
        end
    end

    function get_deps(node)
        deps_list = []
        get_deps_impl!(node, deps_list)
        return deps_list
    end

    function reduce_deps(vardeps_list)
        deps_list = map(last, vardeps_list)
        reduce(|, deps_list, init=0)
    end


    # update the dependencies between loops, and also compute lca
    function update_alloc_info(var, use_deps, define_deps)
        if haskey(loop_index_depth, var)
            return # skip loop vars
        end
        # get lca. The array needs the loops that any of its uses does not share with
        # the definition: a use in the same point loop needs [dof], but a use in the
        # point loop inside the element loop needs [dof,point].
        lca_dependencies = lca_deps(define_deps, use_deps) | get(var_alloc_deps, var, 0)
        var_alloc_deps[var] = lca_dependencies


        # if is alloc, then update alloc shape and alloc index
        if lca_dependencies != 0
            max_depth = length(dependencies)
            alloc_deps = []
            alloc_shape = []

            for i in max_depth:-1:1
                if 2^(i-1) & lca_dependencies > 0
                    loop_idx = dependencies[i]
                    push!(alloc_deps, loop_idx)
                    push!(alloc_shape, loop_index_range[loop_idx])
                end
            end
            
            var_alloc_shape[var] = alloc_shape
            var_alloc_index[var] = alloc_deps
        end
    end


    function ast_tabulate_impl!(node, depth = 0)
        if ast_is_loop(node)
            loop_idx = ast_loop_index(node)
            loop_signature = ast_loop_signature(node)
            loop_range = ast_loop_signature_upperbound(loop_signature)
            if ast_is_number(loop_range)
                # pass 
            elseif haskey(loop_var_maxlength, loop_idx)
                # TODO: find the exact max dim size
                loop_range = loop_var_maxlength[loop_idx]
            elseif haskey(var_proto, loop_range)
                loop_range = var_proto[loop_range] # TODO: maybe incorrect.
            else
                # pass
            end
            
            loop_index_depth[loop_idx] = depth
            push!(dependencies, loop_idx)
            loop_index_range[loop_idx] = loop_range
           


            expr = ast_loop_signature_upperbound(loop_signature)
            children_deps = get_deps(expr)   
             var_dependencies[loop_idx] = 2^(depth) | reduce_deps(children_deps)        
            node_deps = (2^depth) - 1
            for (child_var, child_deps) in children_deps
                update_alloc_info(child_var, node_deps, child_deps)
            end

            # grow binomial tree 
            size_binomial_tree = length(binomial_tree_blocks)
            new_blocks = [ast_block() for _ in 1:size_binomial_tree]
            push!(binomial_tree_blocks, new_blocks...)

            ast_tabulate_impl!(ast_loop_body(node), depth + 1)
            
            # collapse binomial tree, remove the last dep and push the node into its parent as a loop
            for i in 1:size_binomial_tree
                tabulate_loop_body = binomial_tree_blocks[i + size_binomial_tree]
                if length(ast_children(tabulate_loop_body)) > 0
                    new_loop = ast_for(loop_signature, tabulate_loop_body)
                    ast_block_append_statements!(binomial_tree_blocks[i], new_loop)
                end
            end
            binomial_tree_blocks = binomial_tree_blocks[1:size_binomial_tree]
            pop!(dependencies)
            
        elseif ast_is_block(node) 
            map(x -> ast_tabulate_impl!(x, depth), ast_children(node))
        elseif ast_is_definition(node)
            children_deps = get_deps(ast_rhs(node))
            node_deps = if ast_lhs(node) in accumulate_vars || !ast_is_leaf(ast_lhs(node))
                (2^depth)-1
            else
                reduce_deps(children_deps)
            end
            for (child_var, child_deps) in children_deps
                update_alloc_info(child_var, node_deps, child_deps)
            end
            var_dependencies[ast_lhs(node)] = node_deps
            ast_block_append_statements!(binomial_tree_blocks[node_deps + 1], node)
        else # do not hoist. these are fill!, contribute!, +=, and init loop vars. push to the last binomial tree node #TODO: do we need to hoist the entire sum loop? is it possible?
            expr = ast_is_incremental(node) ? ast_rhs(node) : node
            children_deps = get_deps(expr)           
            node_deps = (2^depth) - 1
            for (child_var, child_deps) in children_deps
                update_alloc_info(child_var, node_deps, child_deps)
            end
            ast_block_append_statements!(binomial_tree_blocks[end], node)
        end
    end

    function ast_tabulate_alloc_block(var_shape, var_proto)
        block = ast_block()
        var_shape_sorted = sort(collect(var_shape), by=x -> string(first(x)))
        # zeros_ast = ast_leaf(:zeros)
        for (var, shape) in var_shape_sorted
            proto = var_proto[var] 
            proto_ast = ast_typeof(proto)
            # rhs_ast = ast_call(zeros_ast, proto_ast, shape...)
            rhs_ast = ast_alloc(var, proto_ast, shape...)
            stmt_ast = ast_definition(var, rhs_ast)
            ast_block_append_statements!(block, stmt_ast)
        end
        return block
    end

    function ast_tabulate_replace_tabulated_symbols(node)
        if ast_is_leaf(node)
            if haskey(forwarded_loads,node)
                ast_tabulate_replace_tabulated_symbols(forwarded_loads[node])
            elseif haskey(var_alloc_index, node)
                ast_index(node, var_alloc_index[node]...)
            else
                node
            end
        elseif ast_is_definition(node) && haskey(forwarded_loads,ast_lhs(node))
            ast_leaf(nothing)
        elseif !isempty(forwarded_loads) && ast_head(node) === :quote
            node
        else 
            new_children = map(ast_tabulate_replace_tabulated_symbols, ast_children(node))
            ast_replace_children(node, new_children...)
        end
    end
    
    # 2 tabulate the code, without mem alloc
    ast_tabulate_impl!(ast)
    tabulated_block = binomial_tree_blocks[1]

    # Keep the placement of each consumer. Replace the loads that would
    # otherwise need a new array between the producer and consumer loops.
    forwarded_loads = Dict()
    for (var,rhs) in definitions
        rhs !== nothing && haskey(var_alloc_index,var) && !(var in accumulate_vars) || continue
        if ast_is_direct_source_load(rhs,load_sources) &&
                all(i -> ast_is_number(i) || haskey(loop_index_depth,i),ast_children(rhs)[2:end])
            forwarded_loads[var] = rhs
            delete!(var_alloc_index,var)
            delete!(var_alloc_shape,var)
        elseif tabulated_buffers !== nothing
            tabulated_buffers[var] = Tuple(var_alloc_index[var])
        end
    end

    # 3 allocate memory for tabulated arrays
    alloc_block = ast_tabulate_alloc_block(var_alloc_shape, var_proto)
    
    # 4 replace the tabulated symbols
    loop = ast_tabulate_replace_tabulated_symbols(tabulated_block)

    result = proto_block

    ast_block_append_statements!(result, ast_children(alloc_block)...)
    @assert ast_is_block(loop)
    ast_block_append_statements!(result, ast_children(loop)...)


    # result, var_count = ast_flatten(result, var_count) # we may include non-3ac expressions with prototypes, so we need to flatten it again to ensure that the result expression is in 3ac-like format
    return result, var_count
end 

# struct LoopTree 
#     expr_split_by_loops::Vector
#     loop_signature
#     loop_order::Dict
#     children::Dict
#     explicit_inner_loop_signatures::Vector
# end

# function ast_tabulate_old(ast)
#     # TODO: remove empty loops
#     # TODO: variable aliasing. 
#     var_dependencies = Dict()
#     var_alloc_shape = Dict()
#     var_alloc_index = Dict() # loop vars indexing alloc arrays
#     loop_index_signature = Dict()
#     loop_index_depth = Dict()
    

#     dependency_tree = LoopTree([ast_block()], nothing, Dict(), Dict(), []) # this is a dynamic binomial tree. 
#     # children is a dict from loop signature to the loop body block
#     # loop order is the topo order of loop signatures

#     accumulate_vars = ast_accumulate_vars(ast)

#     function insert_stmt(dependencies, node)
#         pos = dependency_tree
#         for dep in dependencies
#             signature = loop_index_signature[dep]
#             if !haskey(pos.children, signature)
#                 pos.children[signature] = LoopTree([ast_block()], signature, Dict(), Dict(), [])
#             end
#             pos = pos.children[signature]
#         end
#         ast_block_append_statements!(pos.expr_split_by_loops[end], node)
#     end

#     function get_deps_impl!(node, deps_list)
#         if ast_is_leaf(node)
#             if haskey(var_dependencies, node)
#                 push!(deps_list, (node, var_dependencies[node]))
#             end
#         else
#             for i in ast_children(node)
#                 get_deps_impl!(i, deps_list)
#             end
#         end
#     end

#     function get_deps(node)
#         deps_list = []
#         get_deps_impl!(node, deps_list)
#         return deps_list
#     end

#     function reduce_deps(vardeps_list)
#         deps_list = map(last, vardeps_list)
#         if length(deps_list) == 0
#             return ()
#         end

#         dependencies = union(deps_list...)
#         dependencies_with_depth = [(loop_index_depth[dep], dep) for dep in dependencies]
#         sort!(dependencies_with_depth, by=first)
#         map(last, dependencies_with_depth)
#     end

#     # update the dependencies between loops, and also compute lca
#     function update_loop_order(var, use_deps, define_deps)
#         if haskey(loop_index_depth, var)
#             return # skip loop vars
#         end
#         lca_depth = 0
#         lca = dependency_tree
#         max_lca_depth = min(length(use_deps), length(define_deps))
#         while lca_depth < max_lca_depth && use_deps[lca_depth+1] == define_deps[lca_depth+1]
#             signature = loop_index_signature[use_deps[lca_depth+1]]
#             lca = lca.children[signature]
#             lca_depth += 1
#         end
#         if lca_depth < length(define_deps) # need to allocate a memory, insert loop order dependency
#             use_signature = loop_index_signature[use_deps[lca_depth+1]]
#             def_signature = loop_index_signature[define_deps[lca_depth+1]]
#             if !haskey(lca.loop_order, use_signature)
#                 lca.loop_order[use_signature] = Set()
#             end
#             push!(lca.loop_order[use_signature], def_signature)
#             alloc_deps = reverse(define_deps[lca_depth+1:end])
#             alloc_shape = map(x -> ast_loop_signature_upperbound(loop_index_signature[x]), alloc_deps) # TODO: find the exact maximum dim size
#             var_alloc_shape[var] = alloc_shape
#             var_alloc_index[var] = alloc_deps
#         end
#     end

#     function insert_explicit_signature_if_exists(dependencies, inner_loop_signature)
#         pos = dependency_tree
#         for i in dependencies
#             signature = loop_index_signature[i]
#             if !haskey(pos.children, signature)
#                 return
#             end
#             pos = pos.children[signature]
#         end
#         push!(pos.expr_split_by_loops, ast_block())
#         push!(pos.explicit_inner_loop_signatures, inner_loop_signature)
#     end

#     function ast_tabulate_impl(node, dependencies = [])
#         if ast_is_loop(node)
#             loop_idx = ast_loop_index(node)
#             loop_signature = ast_loop_signature(node)
#             loop_index_signature[loop_idx] = loop_signature
#             depth = length(dependencies)
#             loop_index_depth[loop_idx] = depth
#             new_dependencies = [dependencies..., loop_idx]
#             var_dependencies[loop_idx] = (loop_idx,)
            
#             ast_tabulate_impl(ast_loop_body(node), new_dependencies)
#             insert_explicit_signature_if_exists(dependencies, loop_signature)
#         elseif ast_is_block(node) 
#             map(x -> ast_tabulate_impl(x, dependencies), ast_children(node))
#         elseif ast_is_definition(node) && (ast_lhs(node) in accumulate_vars)
#             insert_stmt(dependencies, node)
#             var_dependencies[ast_lhs(node)] = dependencies
#         elseif ast_is_definition(node)
#             children_deps = get_deps(ast_rhs(node))
#             node_deps = reduce_deps(children_deps)
#             for (child_var, child_deps) in children_deps
#                 update_loop_order(child_var, node_deps, child_deps)
#             end
#             var_dependencies[ast_lhs(node)] = node_deps
#             insert_stmt(node_deps, node)
#         else # do not hoist. these are fill!, contribute!, +=, and init loop vars #TODO: do we need to hoist the entire sum loop? is it possible?
#             insert_stmt(dependencies, node)
#         end
#     end


#     # order:  block 1 -> inplicit loop 1 -> explicit loop 1 -> .... block n -> inplicit loop n -> explicit loop n -> block n + 1 -> other implicit loops
#     # order of implicit loops are obtained by topo sort. when we reconstruct an explicit loop, we also include implicit loops it depends on
#     # if a loop occurs before any assign statement or other loops, then it is treated as an implicit loop. With this strategy we do not generate empty loops
#     # an inner loop before any assign statement should not be a accumulation loop
#     # if a explicit loop signature appears twice, then loop fusion is applied and we just need to process the second loop
#     function reconstruct_loop(loop_node::LoopTree)
#         explicit_signatures = loop_node.explicit_inner_loop_signatures
#         loop_order = loop_node.loop_order
#         explicit_loop_count = Dict()
#         for i in explicit_signatures
#             if haskey(explicit_loop_count, i)
#                 explicit_loop_count[i] += 1
#             else
#                 explicit_loop_count[i] = 1
#             end
#         end

#         processed_loops = Set()
#         result_block = ast_block()

#         function reconstruct_dep_loops(signature, deps_only=false)
#             if signature in processed_loops
#                 return
#             end

#             if haskey(loop_order, signature)
#                 implicit_loop_signatures = loop_order[signature] |> collect
#                 implicit_loop_signatures_sorted = sort(implicit_loop_signatures, by=string)
#                 for s in implicit_loop_signatures_sorted
#                     reconstruct_dep_loops(s)
#                 end
#             end

#             if deps_only == false && haskey(loop_node.children, signature)
#                 loop = reconstruct_loop(loop_node.children[signature])
#                 ast_block_append_statements!(result_block, loop)
#                 push!(processed_loops, signature)
#             end
#         end


#         for i in 1:length(explicit_signatures)
#             # block i 
#             ast_block_append_statements!(result_block, ast_children(loop_node.expr_split_by_loops[i])...)
            
#             signature = explicit_signatures[i]
            
#             explicit_loop_count[signature] -= 1
#             if explicit_loop_count[signature] == 0
#                 # inplicit i 
#                 reconstruct_dep_loops(signature, true)

#                 # explicit i
#                 child = loop_node.children[signature]
#                 child_loop = reconstruct_loop(child)
#                 ast_block_append_statements!(result_block, child_loop) # append a loop
#                 push!(processed_loops, signature)
#             end
            
#         end
#         ast_block_append_statements!(result_block, ast_children(loop_node.expr_split_by_loops[end])...)

#         # other implicit loops
#         last_children = [k for (k, v) in loop_node.children]
#         for signature in last_children
#             reconstruct_dep_loops(signature)
#         end

#         result = if loop_node.loop_signature === nothing
#             result_block
#         else 
#             ast_for(loop_node.loop_signature, result_block)
#         end
#     end


#     function ast_tabulate_alloc_block(var_shape, var_proto)
#         block = ast_block()
#         var_shape_sorted = sort(collect(var_shape), by=x -> string(first(x)))
#         zeros_ast = ast_leaf(:zeros)
#         typeof_ast = ast_leaf(:typeof)
#         for (var, shape) in var_shape_sorted
#             proto = var_proto[var]
#             proto_ast = ast_call(typeof_ast, proto)
#             rhs_ast = ast_call(zeros_ast, proto_ast, shape...)
#             stmt_ast = ast_definition(var, rhs_ast)
#             ast_block_append_statements!(block, stmt_ast)
#         end
#         return block
#     end

#     function ast_tabulate_replace_tabulated_symbols!(loop_node::LoopTree)
#         for (k, child) in loop_node.children
#             ast_tabulate_replace_tabulated_symbols!(child)
#         end 

#         function replace_tabulated_symbols_expr(t)
#             if ast_is_leaf(t)
#                 if haskey(var_alloc_index, t)
#                     ast_index(t, var_alloc_index[t]...)
#                 else 
#                     t
#                 end
#             else
#                 new_children = map(replace_tabulated_symbols_expr, ast_children(t))
#                 ast_replace_children(t, new_children...)
#             end
#         end
#         for i in 1:length(loop_node.expr_split_by_loops)
#             block = loop_node.expr_split_by_loops[i]
#             new_block = replace_tabulated_symbols_expr(block)
#             loop_node.expr_split_by_loops[i] = new_block
#         end
#     end

#     @assert ast_is_block(ast)

#     # 1. tabulate without mem alloc
#     ast_tabulate_impl(ast)
    

#     # 2.a get prototype
#     proto_block, var_proto = ast_proto_block(ast)
#     display(proto_block)

#     # 2.b allocate memory for tabulated arrays
#     alloc_block = ast_tabulate_alloc_block(var_alloc_shape, var_proto)
#     display(alloc_block)
    
#     # TODO: 2.c replace the tabulated symbols
#     ast_tabulate_replace_tabulated_symbols!(dependency_tree)
    

#     # 3. reconstruct the loop
#     loop = reconstruct_loop(dependency_tree)
#     return loop
# end


# this should be after flatten, and we assume that all array indices are loop vars (is it true?). we do not look into the rhs expression
# (a[i] = f(i), b = f(j) -> b = a[j]) (a[i] = f(i), b[j] = f(j) -> b === a)
function ast_array_aliasing(ast)
    # key: callee & arg length 
    # val: a dict (array symbol -> dependencies)
    expr_array_indexing = Dict() # TODO: brute force matching. find an algorithm to optimize that, or show that it is not the bottleneck
    
    array_alias = Dict()

    loop_index_arrays = Dict()
    loop_indices = []


    function check_processed(t)
        children = ast_children(t)
        callee = (children[1], length(children))
        # fixed_args = [(i, child) for (i, child) in enumerate(children_rhs)]
        if !haskey(expr_array_indexing, callee)
            return nothing
        end
        
        array_indexing = expr_array_indexing[callee]

        for (array, (alloc_index_length, indexing)) in array_indexing

            new_indices = Array{Any}(missing, alloc_index_length)
            found = true
            for i in 1:length(children)
                if indexing[i][1] === nothing
                    if children[i] != indexing[i][2]
                        found = false
                        break
                    end
                else
                    idx = indexing[i][1]
                    if new_indices[idx] !== missing && new_indices[idx] != children[i]
                        found = false
                        break
                    end
                    new_indices[idx] = children[i]
                end
            end
            if found && all(x -> (x !== missing), new_indices)
                return ast_index(array, new_indices...)
            end
        end
        nothing
    end

    function ast_array_replace(node)
        if ast_is_definition(node) && ast_is_index(ast_lhs(node)) && haskey(array_alias, ast_children(ast_lhs(node))[1])
            nothing
        elseif ast_is_leaf(node)
            if haskey(array_alias, node)
                array_alias[node]
            else
                node
            end
        else
            new_children = map(ast_array_replace, ast_children(node))
            ast_replace_children(node, new_children...)
        end
    end

    
    function ast_array_aliasing_impl(node)
        if ast_is_block(node)
            children = map(ast_array_aliasing_impl, ast_children(node))
            ast_replace_children(node, children...)
        elseif ast_is_loop(node)
            signature = ast_loop_signature(node)
            loop_index = ast_loop_index(node)

            loop_index_arrays[loop_index] = []
            push!(loop_indices, loop_index)

            body = ast_array_aliasing_impl(ast_loop_body(node))
            
            for (array, callee) in loop_index_arrays[loop_index]
                delete!(expr_array_indexing[callee], array)
            end
            delete!(loop_index_arrays, loop_index)
            pop!(loop_indices)

            ast_for(signature, body)
        elseif ast_is_definition(node) && ast_is_index(ast_rhs(node)) && ast_is_index(ast_lhs(node))
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            if ast_children(lhs)[2:end] == ast_children(rhs)[2:end]
                rhs_array = ast_children(rhs)[1]
                if haskey(array_alias, rhs_array)
                    rhs_array = array_alias[rhs_array]
                end
                array_alias[ast_children(lhs)[1]] = rhs_array
            end
            ast_array_replace(node)
        elseif (ast_is_incremental(node) || ast_is_definition(node)) && ast_is_call(ast_rhs(node))
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            rhs_children = ast_children(rhs)
            callee = (rhs_children[1], length(rhs_children))
            
            # check whether that is processed 

            last_array = check_processed(rhs)

            if last_array !== nothing
                # if yes, have a new rhs (indexing an existing array, aliasing the array, or slicing with view(not sure whether that is needed))
                new_node = ast_replace_children(node, lhs, last_array)
                ast_array_replace(new_node)
            else # if not, update the function and args template (index positions)
                if ast_is_definition(node) && ast_is_index(lhs)
                    indices = ast_children(lhs)[2:end]
                    index_position = Dict(map(((i, v),) -> (v => i), enumerate(indices)))
                    array_symbol = ast_children(lhs)[1]
                    

                    rhs_indexing = map(rhs_children) do child
                        if haskey(index_position, child)
                            child_pos = index_position[child]
                            (child_pos, child)
                        else
                            (nothing, child)
                        end
                    end
                    
                    if length(loop_indices) > length(indices)
                        dealloc_symbol = loop_indices[end - length(indices)]
                        push!(loop_index_arrays[dealloc_symbol], (array_symbol, callee))
                    end
                    if !haskey(expr_array_indexing, callee)
                        expr_array_indexing[callee] = Dict()
                    end
                    expr_array_indexing[callee][array_symbol] = (length(indices), rhs_indexing)
                end
                ast_array_replace(node)
            end
        else
            ast_array_replace(node)
        end
    end

    expr = ast_array_aliasing_impl(ast)
end



# normal LICM, used for ablation test
function ast_normal_licm(a) # assuming that the input is a code block
    symbol_depth = Dict() # symbol -> largest depth of dependencies
    loopvar_depth = Dict() # loop var -> largest depth of dependencies

    function get_depth(ast)
        if ast_is_leaf(ast)
          if haskey(symbol_depth, ast)
            return  symbol_depth[ast]
          else
            return 0
          end
        else
            return max(map(get_depth, ast_children(ast))...)
        end
    end

    out = []
    push!(out, [])

    function normal_licm_impl!(ast)
        if ast_is_block(ast) # is a block (entry point)
            for stmt in ast_children(ast)
                normal_licm_impl!(stmt)
            end
        elseif ast_is_loop(ast)  # is a for loop (hoist)
            push!(out, [])
            loop_stmt_block = ast_loop_body(ast)
            signature = ast_loop_signature(ast)
            depth = length(loopvar_depth) + 1
            loopvar = ast_loop_index(ast)
            loopvar_depth[loopvar] = depth
            symbol_depth[loopvar] = depth

            for stmt in ast_children(loop_stmt_block) 
                normal_licm_impl!(stmt)
            end
            # create loop. if empty then remove the entire loop
            if length(out[end]) > 0
                push!(out[end-1], ast_for(signature, ast_block(out[end]) ))
            end
            pop!(out)
            delete!(loopvar_depth, loopvar)
        else # otherwise we do not optimize 
            # update dependencies for all assignments
            if ast_is_definition(ast) && ast_is_leaf(ast_children(ast)[1]) 
                lhs, rhs = ast_lhs(ast), ast_rhs(ast)
                depth = if ast_is_alloc(ast)
                    length(loopvar_depth)
                else
                    get_depth(rhs)
                end
                symbol_depth[lhs] = depth
                push!(out[depth+1], ast)
            else
                push!(out[end], ast)
            end
        end
    end
    normal_licm_impl!(a)
    ast_block(out[1])
end





# TODO: Extend scalar cache materialization to multiple dimensions. Existing
# multidimensional arrays can already be reused, but cache_scalar! currently
# materializes only the innermost loop dimension.
#
# The multi-dimensional pass should test the following extension:
# - Collect all active loop bindings in an expression summary as cache dimensions,
#   rather than selecting only the last loop. For example, f(i2,i4) inside four
#   nested loops needs a 2D cache indexed by (i2,i4), not a full 4D cache.
# - Register a virtual cache with its ordered placeholders, loop ranges, source
#   scalar and allocation/store insertion points. Emit a typed allocation and
#   producer stores only when a compatible consumer actually reuses the cache;
#   otherwise emit no cache. Infer the element type from the computed source value.
# - Match the expression template and indexed ranges, remapping consumer bindings
#   into the cache's dimension order. Use unique loop identities for fixed
#   dependencies, and expire the cache when any such dependency leaves scope.
# - Make reuse available only after the complete indexed fill. Permuted loads
#   must follow the placeholder-to-dimension mapping, without assuming algebraic
#   symmetry. The experiment covered full 2D/3D/4D caches, partial dependency sets,
#   multiple consumers and unused caches; these are useful future regression cases.
# a normal cse & dce is required for the prototype (so we don't need to enter the loops). We can do it outside the function
function ast_array_cse(ast, var_count = 0, loop_var_maxlength = Dict();
        tabulated_buffers=nothing)
    load_sources,definitions = ast_partial_load_info(ast)
    forward_copies = !isempty(load_sources)
    # Earlier reuses and aliases can expose a zero term after tabulation.
    if forward_copies
        ast = ast_constant_folding(ast)
        load_sources,definitions = ast_partial_load_info(ast)
    end
    loop_vars = [] # element: (var name, upperbound hash, upperbound)
    loopvar_info = Dict() # key:var name  value: (var index, upperbound hash)
    var_summary = Dict() 
    hash_var = Dict()

    new_array_alloc = Dict() # array symbol -> (shape, prototype)
    new_array_active = Dict() # array symbol -> boolean activate flag. TODO: this can be extended to the status of each depdendency for multi-dim cases.

    # array reuse matching
    name_arrayinfo = Dict() # name -> array info 
    hash_arrayinfo = Dict() # reuse hash -> array info
    # array info is a named tuple (;name, summary, index_placeholders, index_ranges, reuse_key, open_indices)
    # open_indices: position => loop variable of the indices whose filling loop has not ended.
    # Other entries along such an index are not written yet, so only that entry can be loaded.
    open_index_logs = [[]] # (open_indices, position) to remove at the end of each loop

    undo_logs = [[]] # TODO: use another flag for undo logs. now it uses nothing to label undo.
    delay_cache_scalar = [[]]
    array_scope_logs = [Set{Any}()] # tables expire with their innermost non-indexed dependency
    copy_loads = Dict()

    function direct_load(rhs)
        forward_copies || return nothing
        rhs = ast_is_leaf(rhs) ? get(definitions,rhs,rhs) : rhs
        ast_is_direct_source_load(rhs,load_sources) ? rhs : nothing
    end

    function register_copy!(lhs,rhs)
        tabulated_buffers === nothing && return false
        load = direct_load(rhs)
        ast_is_index(load) || return false
        array,indices... = ast_children(lhs)
        get(tabulated_buffers,array,nothing) == Tuple(indices) || return false
        allocation = get(definitions,array,nothing)
        ast_is_alloc(allocation) || return false
        all(i -> ast_is_number(i) || i in indices,ast_children(load)[2:end]) || return false
        copy_loads[array] = (indices,load,ast_alloc_type(allocation))
        true
    end

    function forward_copy_reads(node)
        isempty(copy_loads) && return node
        ast_is_leaf(node) && return node
        ast_head(node) === :quote && return node
        children = map(forward_copy_reads,ast_children(node))
        if ast_is_index(node) && haskey(copy_loads,first(children))
            indices,load,element_type = copy_loads[first(children)]
            if length(children) == length(indices)+1
                array,source_indices... = ast_children(load)
                from_copy = Dict(zip(indices,children[2:end]))
                read = ast_index(array,map(i -> get(from_copy,i,i),source_indices)...)
                # The original assignment converts to the scratch element type.
                return ast_call(ast_leaf(:convert),element_type,read)
            end
        end
        ast_replace_children(node,children...)
    end

    function subexpression_placeholder()
        -1
    end


    function remap_summary(array, indices)
        expr_hash, placeholders, bindings = array.summary
        placeholders = copy(placeholders)
        bindings = copy(bindings)

        replacements = Dict()
        for i in 1:length(indices) # assuming that the indices are correct and they are different. TODO: implement a deeper hashing by removing redundant placeholders in children.
            index_expr = indices[i]
            placeholder = array.index_placeholders[i]
            range = array.index_ranges[i]
            if !haskey(loopvar_info, index_expr)
                return nothing
            end
            new_range = loopvar_info[index_expr][2]
            if new_range != range
                return nothing
            end
            binding = (index_expr, new_range)
            bindings[placeholder] = binding
        end

        return (expr_hash, placeholders, bindings)
    end


    function summary_expr(node) # return hash, loopvar placeholders (ints) and bindings (tuples (loop var, upperbound hash))
        if ast_is_leaf(node)
            if haskey(var_summary, node)
                return var_summary[node]
            else # Not defined, use as constant symbol
                summary = (hash(node), [], [])
                var_summary[node] = summary
                return summary
            end
        else # expression hash: 
            #( template (head, placeholders...), 
            #  list of loopvar placeholders,
            #  children hash list, 
            #  children placeholder lists with merged placeholders)

            if ast_is_index(node)
                base = ast_children(node)[1]
                if ast_is_leaf(base) && haskey(name_arrayinfo, base)
                    summary0 = remap_summary(name_arrayinfo[base], ast_children(node)[2:end])
                    if summary0 !== nothing
                        return summary0
                    end
                end
            end

            head = ast_head(node)
            template_placeholders = []
            loopvar_placeholders = []
            hash_list = []
            children_placeholders_list = []
            binding_placeholder = Dict()
            push!(template_placeholders, head)
            for child in ast_children(node) # merge placeholder bindings
                child_summary = summary_expr(child)
                push!(hash_list, child_summary[1])

                placeholder = if haskey(loopvar_info, child) # is a loopvar
                    upperbound_hash = loopvar_info[child][2]
                    binding = (child, upperbound_hash)
                    if haskey(binding_placeholder, binding)
                        binding_placeholder[binding]
                    else
                        new_placeholder = length(binding_placeholder)
                        push!(loopvar_placeholders, new_placeholder)
                        binding_placeholder[binding] = new_placeholder
                        new_placeholder
                    end
                else
                    subexpression_placeholder() # defined as -1 as placeholders for non-leaf subexpressions.
                end
                
                child_placeholders = [] 
                for child_binding in child_summary[3] # remap placeholders by bindings
                    if haskey(binding_placeholder, child_binding) # reuse
                        push!(child_placeholders, binding_placeholder[child_binding])
                    else
                        new_placeholder = length(binding_placeholder)
                        push!(loopvar_placeholders, new_placeholder)
                        binding_placeholder[child_binding] = new_placeholder
                        push!(child_placeholders, new_placeholder)
                    end
                end
                
                push!(template_placeholders, placeholder)
                push!(children_placeholders_list, child_placeholders)

            end

            placeholder_binding = Dict(value => key for (key, value) in binding_placeholder)
            bindings = [placeholder_binding[p] for p in loopvar_placeholders]
            node_hash = hash((template_placeholders, loopvar_placeholders, hash_list, children_placeholders_list))

            summary =  (node_hash, loopvar_placeholders, bindings)
            # if ast_is_index(node) #TODO: handle array indexing
            #     error("not implemented")
            # end
            return summary
        end
    end

    function hash_expr(node)
        summary_expr(node)[1]
    end
    
    function summary_loop_range!(loop_var, loop_idx, upperbound)
        upperbound_hash, placeholders, bindings = summary_expr(upperbound)
        new_placeholder = length(placeholders)+1
        placeholders2 = [placeholders..., new_placeholder]
        bindings2 = [bindings..., loop_vars[loop_idx][1:2]]
        hash2 = hash(([new_placeholder], placeholders2, [upperbound_hash], [placeholders]))
        summary = (hash2, placeholders2, bindings2)
        var_summary[loop_var] = summary
        hash_var[hash2] = loop_var
        summary
    end

    
    function query_reuse_key(summary, mask) # TODO: optimize the performance with a trie-based searching.
        index_placeholders = Int[]
        index_ranges = []
        expr_hash, placeholders, bindings = summary
        for placeholder in 1:length(bindings)
            if (mask & (2^(placeholder-1))) != 0
                binding = bindings[placeholder]
                loop_var, upperbound_hash = binding # 

                push!(index_placeholders, placeholder)
                push!(index_ranges, upperbound_hash)
            end
        end
        return array_reuse_key(summary, index_placeholders, index_ranges)
    end



    function compatible_load_expr(array, summary)
        if (array.summary[1] != summary[1]) || length(array.summary[3]) != length(summary[3])
            return nothing
        end
        load_indices = Vector{Any}(undef,length(array.index_placeholders))
        array_placeholders_idx = Dict()
        for i in 1:length(array.index_placeholders)
            array_placeholders_idx[array.index_placeholders[i]] = i
        end

        for placeholder in 1:length(summary[3])
            if haskey(array_placeholders_idx, placeholder)
                range = array.index_ranges[array_placeholders_idx[placeholder]]
                binding = summary[3][placeholder]
                if binding[2] != range || !haskey(loopvar_info, binding[1])
                    return nothing
                end
                loop_var = binding[1]
                load_indices[array_placeholders_idx[placeholder]] = loop_var

            else
                if array.summary[3][placeholder][1] != summary[3][placeholder][1]
                    return nothing
                end
            end
        end
        all(((position,loop_var),) -> load_indices[position] == loop_var,array.open_indices) || return nothing

        return ast_index(array.name, load_indices...)
    end

    
    function find_array_reuse(summary)
        var_hash, placeholders, bindings = summary
        nbindings = length(bindings)
        result_load = nothing
        result_array = nothing

        for mask in 1:(2^nbindings)-1 # list all possible subset of loop var reuse
            key = query_reuse_key(summary, mask)
            if !haskey(hash_arrayinfo, key)
                continue
            end
            array = hash_arrayinfo[key]
            load = compatible_load_expr(array, summary)
            if load === nothing
                continue
            end
            result_load = load
            result_array = array
        end

        if result_load === nothing
            return nothing
        end
        array_name = result_array.name 
        
        if haskey(new_array_alloc, array_name)
            if !haskey(new_array_active, array_name) # check incomplete arrays
                return nothing
            end
            new_array_active[array_name] = true
        end
        return result_load
        
    end

    function rewrite_rhs(rhs)
        forwarded = forward_copy_reads(rhs)
        projected = ast_is_index(rhs) && ast_is_call(forwarded)
        rhs = forwarded
        summary = summary_expr(rhs)
        if projected || ast_is_leaf(rhs) || direct_load(rhs) !== nothing
            return rhs,summary,projected
        end
        load = find_array_reuse(summary) 
        if load === nothing
            return rhs, summary, false
        else
            return load, summary, true
        end
    end


    function placeholder_for_loop_id(summary, var, upperbound_hash)
        bindings = summary[3]
        for i in 1:length(bindings)
            var2, upperbound_hash2 = bindings[i]
            if var == var2 && upperbound_hash == upperbound_hash2
                return i
            end
        end
        return nothing
    end

    function index_placeholders_for_lhs(lhs, summary)
        placeholders = Int[]
        ranges = []
        for loopvar in ast_children(lhs)[2:end] # assuming that arrays are already unrolled
            if !haskey(loopvar_info, loopvar)
                return nothing
            end
            depth, upperbound_hash = loopvar_info[loopvar]
            placeholder = placeholder_for_loop_id(summary, loopvar, upperbound_hash)
            if placeholder === nothing
                return nothing
            end
            push!(placeholders, placeholder)
            push!(ranges, upperbound_hash)
        end
        return placeholders, ranges
    end

    function array_reuse_key(summary,
                         index_placeholders::Vector{Int},
                         index_ranges)
        roles = Any[]
        expr_hash, placeholders, bindings = summary
        for placeholder in 1:length(placeholders)
            position = findfirst(==(placeholder), index_placeholders)
            if position === nothing
                binding = bindings[placeholder]
                push!(roles, (:fixed, binding))
            else
                push!(roles, (:indexed, index_ranges[position]))
            end
        end
        return hash((:array_reuse, expr_hash, roles))
    end

    function register_array!(name::Symbol, summary,
                         index_placeholders::Vector{Int},
                         index_ranges)

        old = get(name_arrayinfo, name, nothing)
        if old !== nothing && get(hash_arrayinfo, old.reuse_key, nothing) === old
            delete!(hash_arrayinfo, old.reuse_key)
        end

        reuse_key = array_reuse_key(summary, index_placeholders, index_ranges)
        open_indices = Dict{Int,Any}()
        for (position,placeholder) in enumerate(index_placeholders)
            loop_var = summary[3][placeholder][1]
            open_indices[position] = loop_var
            push!(open_index_logs[loopvar_info[loop_var][1]+1],(open_indices,position))
        end
        array = (;name, summary, index_placeholders, index_ranges, reuse_key, open_indices)
        name_arrayinfo[name] = array
        hash_arrayinfo[reuse_key] = array
        fixed_depth = 0
        for placeholder in eachindex(summary[3])
            if !(placeholder in index_placeholders)
                dependency = summary[3][placeholder][1]
                if haskey(loopvar_info,dependency)
                    fixed_depth = max(fixed_depth,loopvar_info[dependency][1])
                end
            end
        end
        if fixed_depth > 0
            push!(array_scope_logs[fixed_depth+1],array)
        end
        return array
    end


    # A load at a loop index, e.g. of a table: storing the value in a new array saves nothing,
    # since a load of that array costs the same.
    is_loop_load(rhs) = ast_is_index(rhs) && any(i -> haskey(loopvar_info,i),ast_children(rhs)[2:end])

    function set_scalar!(var::Symbol, summary)
        old = get(var_summary, var, nothing)
        push!(undo_logs[end], (var, old))
        var_summary[var] = summary
        return
    end

    function cache_scalar!(lhs::Symbol, rhs, summary, result_block)
        if length(loop_vars) == 0
            return
        end

        # TODO: now select the last variable, which is sufficient to optimize most our test cases. 
        # Later we may extend it to multi-dimensional data reuse.
        loop_var, upperbound_hash, upperbound = loop_vars[end] 

        placeholder = placeholder_for_loop_id(summary, loop_var, upperbound_hash)
        if placeholder === nothing # TODO: check hoisting before this, or otherwise it cannot find the correct dependency.
            return
        end

        var_count += 1
        temp = ast_leaf(Symbol("cse_array_$var_count"))

        # delay the scalar cache at the end of the current loop. 
        # This is needed to eliminate false optimizations that reuse data while the array is not complete.
        # TODO: also support muli-dim cases. This is hard but required for more general cases (other than FEM) 
        # new_array_active[temp] = false
        new_array_alloc[temp] = ([(loop_var, upperbound)], lhs)
        push!(delay_cache_scalar[end], temp)
        cache_lhs = ast_index(temp, loop_var)
        cache_rhs = lhs
        cache_statement = ast_definition(cache_lhs, cache_rhs)
        push!(result_block, cache_statement)

        register_array!(temp, summary, Int[placeholder],
                        [upperbound_hash])
        return
    end

    function ast_array_cse_impl(node, result_block) # result block to append statements. we need to place additional statements to store intermediate results.
        if ast_is_block(node)
            for child in ast_children(node)
                ast_array_cse_impl(child, result_block)
            end
            # result = ast_replace_children(node, new_children...)
            # push!(result_block, result)
            # result
        elseif ast_is_loop(node)
            signature = forward_copy_reads(ast_loop_signature(node))
            loop_index = ast_loop_index(node)
            upperbound = ast_loop_signature_upperbound(signature)
            push!(loop_vars, (loop_index, hash_expr(upperbound), upperbound))
            loopvar_info[loop_index] = (length(loop_vars), hash_expr(upperbound))
            summary_loop_range!(loop_index, length(loop_vars), upperbound)
            push!(undo_logs, [])
            push!(delay_cache_scalar, [])
            push!(array_scope_logs, Set{Any}())
            push!(open_index_logs, [])
            body_block = []
            ast_array_cse_impl(ast_loop_body(node), body_block)
            new_body = ast_block(body_block)

            for array in array_scope_logs[end]
                if get(name_arrayinfo,array.name,nothing) === array
                    delete!(name_arrayinfo,array.name)
                end
                if get(hash_arrayinfo,array.reuse_key,nothing) === array
                    delete!(hash_arrayinfo,array.reuse_key)
                end
            end
            pop!(array_scope_logs)
            foreach(((open_indices,position),) -> delete!(open_indices,position),pop!(open_index_logs))

            delete!(loopvar_info, loop_index)
            pop!(loop_vars)
            for (var, old) in reverse(undo_logs[end])
                if old === nothing
                    delete!(var_summary, var)
                else
                    var_summary[var] = old
                end
            end
            for var in delay_cache_scalar[end]
                new_array_active[var] = false
            end
            pop!(undo_logs)
            pop!(delay_cache_scalar)
            result = ast_for(signature, new_body)
            push!(result_block, result)

        elseif ast_is_definition(node)
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            rhs2, summary, reused = rewrite_rhs(rhs)
            result = ast_replace_children(node, lhs, rhs2)
            push!(result_block, result)

            if ast_is_leaf(lhs)
                if !ast_is_alloc(rhs)
                    set_scalar!(lhs,summary)
                    if forward_copies && get(definitions,lhs,nothing) !== nothing
                        definitions[lhs] = rhs2
                    end
                    if !reused && direct_load(rhs2) === nothing && !is_loop_load(rhs2)
                        cache_scalar!(lhs,rhs2,summary,result_block)
                    end
                end
            elseif ast_is_index(lhs) && ast_is_leaf(ast_children(lhs)[1]) && !register_copy!(lhs,rhs2)
                indexed = index_placeholders_for_lhs(lhs, summary)
                if indexed !== nothing
                    placeholders, ranges = indexed
                    register_array!(ast_children(lhs)[1], summary, placeholders,
                                    ranges)
                end
            end

        elseif ast_is_incremental(node)
            # check whether the rhs can be reused. In most use cases it is not needed.
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            rhs2, summary, reused = rewrite_rhs(rhs)
            result = ast_replace_children(node, lhs, rhs2)
            push!(result_block, result)
        else
            push!(result_block,forward_copy_reads(node))
        end
    end

    t1 = []
    # step 1 find data reuse
    ast_array_cse_impl(ast, t1)

    reused_ast = ast_block(t1)

    # step 2: find prototype, place array allocation & remove unused arrays
    

    # find prototype: the allocation block, the var => proto map, and update var count
    proto_block, var_proto, var_count = ast_proto_block(reused_ast, var_count)

    t2 = []
    alloc_placed = false
    function alloc_and_cleanup(node, result_block)
        if ast_is_block(node)
            for child in ast_children(node)
                alloc_and_cleanup(child, result_block)
            end
        elseif ast_is_loop(node)
            signature = ast_loop_signature(node)
            body_block = []
            place_alloc = !alloc_placed
            alloc_placed = true

            if place_alloc
                # place all proto
                # TODO: replace proto of newly allocated arrays. We still need to check whether depth=1 is enough for the prototype update
                for stmt in ast_children(proto_block)
                    if ast_is_definition(stmt) && ast_is_index(ast_rhs(stmt))
                        lhs, rhs = ast_children(stmt)
                        a = ast_children(rhs)[1]
                        if haskey(new_array_active, a) && new_array_active[a]
                            _, protovar = new_array_alloc[a]
                            proto = var_proto[protovar]
                            new_stmt = ast_definition(lhs, proto)
                            push!(result_block, new_stmt)
                            continue
                        end
                    end
                    push!(result_block, stmt)
                end

                # place allocations
                for (array_name, is_active) in new_array_active
                    if is_active
                        dims, protovar = new_array_alloc[array_name]
                        proto = var_proto[protovar]
                        # TODO: find the correct loop length
                        dims2 = map(dims) do (loopvar, upperbound)
                            if ast_is_number(upperbound)
                                upperbound
                            elseif haskey(loop_var_maxlength, loopvar)
                                loop_var_maxlength[loopvar]
                            else
                                var_proto[upperbound] # TODO: maybe incorrect, but it is never used
                            end
                        end
                        type_proto = ast_typeof(proto)
                        alloc_call = ast_alloc(array_name, type_proto, dims2...)
                        alloc_statement = ast_definition(array_name, alloc_call)
                        push!(result_block, alloc_statement)
                    end
                end
            end

            alloc_and_cleanup(ast_loop_body(node), body_block)
            new_body = ast_block(body_block)
            result = ast_for(signature, new_body)
            push!(result_block, result)

        elseif ast_is_definition(node)
            # remove unused arrays
            lhs = ast_lhs(node)
            rhs = ast_rhs(node)
            if ast_is_index(lhs) && ast_is_leaf(ast_children(lhs)[1])
                var = ast_children(lhs)[1]
                if haskey(new_array_active, var) && new_array_active[var] == false # remove unused arrays
                    return
                end
            end
            push!(result_block, node)

        elseif ast_is_incremental(node)
            push!(result_block, node)
        else
            push!(result_block,node)
        end
    end

    alloc_and_cleanup(reused_ast, t2)
    reused_ast2 = ast_block(t2)

    # TODO: return ast and var count
    reused_ast2, var_count
end





# TODO: cannot handle alloc well. 
function ast_flatten(ast, var_count_init = 0)
    # TODO: split flatten and topo sort?
    # in a compiler workflow, we need to allocate new variables with incremental id
    # also, we need to make the result of a workflow deterministic. 
    # so we have a var count passed from the workflow
    var_count = var_count_init
    function new_var() # TODO: decouple
        var_count += 1
        name = Symbol("var_$(var_count)")
        return ast_leaf(name)
    end


    # TODO: type: -1 -> block statement (probably array ops), 0-> always generate symbol, 1-> generate after 1 step
    function ast_flatten_impl!(node, block, expr_var, genereate_var_mode = 0)
        if ast_is_leaf(node)
            if haskey(expr_var, node)
                return expr_var[node]
            else
                return node
            end
        elseif ast_is_block(node) 
            for i in ast_children(node)
                ast_flatten_impl!(i, block, expr_var, -1)
            end
            return nothing
        elseif ast_is_loop(node)
            args = ast_children(node)
            signature = args[1]
            upperbound = ast_flatten_impl!(ast_loop_signature_upperbound(signature), block, expr_var, 1)
            children = ast_children(signature)
            new_range = ast_replace_children(children[2], ast_children(children[2])[1:2]..., upperbound)
            new_signature = ast_replace_children(signature, children[1], new_range)
            
            expr = ast_for(new_signature, ast_flatten_impl_block(args[2]))
            # TODO: do we need to flatten loop ranges?
            ast_block_append_statements!(block, expr)
            return expr
        elseif ast_is_definition(node)
            lhs, rhs = ast_children(node)
            new_rhs = ast_flatten_impl!(rhs, block, expr_var, 1)
            # Keep leaf definitions: expr_var is local to a statement, so deleting
            # them would leave later statements and loop bodies with unbound names.
            # Alias elimination belongs to ast_constant_folding.
            expr = ast_replace_children(node, lhs, new_rhs)
            ast_block_append_statements!(block, expr)
            return lhs
        elseif ast_is_incremental(node) # statements, assuming that we do not need to optimize the lhs as everything will be indexed by the loop vars directly.
            # the rhs is a depth-1 expression, or otherwise flatten it
            lhs, rhs = ast_children(node)
            new_rhs = ast_flatten_impl!(rhs, block, expr_var)
            expr = ast_replace_children(node, lhs, new_rhs)
            ast_block_append_statements!(block, expr)
            return lhs
        else # function calls or indexing
            args = ast_map(ast_children(node)) do arg
                ast_flatten_impl!(arg, block, expr_var)
            end
            new_expr = ast_expr_from(ast_head(node), args)
            if genereate_var_mode > 0
                return new_expr
            elseif genereate_var_mode == -1
                ast_block_append_statements!(block, new_expr)
                return new_expr
            elseif haskey(expr_var, new_expr)
                return expr_var[new_expr]
            else
                symbol = new_var()
                expr_var[new_expr] = symbol
                expr = ast_definition(symbol, new_expr)
                ast_block_append_statements!(block, expr)
                return symbol
            end
        end
    end

    function ast_flatten_impl_block(node)
        block = ast_block()
        for i in ast_children(node)
            ast_flatten_impl!(i, block, Dict(), -1)
        end
        return block
    end
    # the input should be a block
    @assert ast_is_block(ast)
    global_block = ast_flatten_impl_block(ast)

    global_block, var_count
end



# TODO: also, apply the rule zero(typeof(a)) = a (if it is only used for array alloc), typeof(zero(a)) = a for prototyping in normal constant folding. This will make the code clean (but it has only a minor effect in the performance)
# assuming the blocks are all integers and masks are all integer comparisons (==)
function ast_constant_folding(ast)
    # TODO: add rule: a[?] += 0 => remove stmt 
    lhs_constants = Dict()
    # Unary functions that map zero to zero: f(zero(p)) folds to zero(f(p)), which keeps the
    # type of f's result (e.g. real of a complex zero is a real zero). real, imag, conj and
    # float wrap whole integrands, e.g. real(c * (∇v ⋅ ∇u)) with a complex coefficient.
    single_arg_functions = Set(map(ast_leaf, [+, :+, -, :-, LinearAlgebra.tr, :(LinearAlgebra.tr), sum, :sum,
        real, :real, imag, :imag, conj, :conj, float, :float])) # is there an abstract level to represent these leaf nodes?
    multiple_arg_functions_any = Set(map(ast_leaf, [*, :*, :⋅, :dot, ⋅, ]))
    zero_calls = Set(map(ast_leaf, [zero, :zero]))

    zero_vars = Dict()
    accumulate_vars = ast_accumulate_vars(ast)
    explicit_iterables = Dict()

    # Hash only leaves, unless an indexed entry is zero: hashing the subtrees of all nodes is slow.
    nonleaf_zero_vars = Ref(false)
    in_zero_vars(t) = (ast_is_leaf(t) || nonleaf_zero_vars[]) && haskey(zero_vars,t)
    function set_zero_var!(lhs,value)
        ast_is_leaf(lhs) || (nonleaf_zero_vars[] = true)
        zero_vars[lhs] = value
    end
    function is_zero(t)
        in_zero_vars(t) || ast_is_zero(t)
    end

    function get_zero_proto(t)
        if in_zero_vars(t)
            ast_children(zero_vars[t])[2]
        elseif ast_is_zero(t) && ast_is_call(t)
            ast_children(t)[2]
        else
            t
        end
    end

    function ast_constant_folding_impl(node, is_lhs=false)
        if ast_is_leaf(node)
            return is_lhs ? node : get(lhs_constants,node,node)
        else
            
            head = ast_head(node)
            args_0 = ast_children(node)
            args_1 = if ast_is_definition(node) || ast_is_incremental(node)
                (ast_constant_folding_impl(args_0[1], true), map(x -> ast_constant_folding_impl(x, false), args_0[2:end])...)
            else 
                ast_map(x -> ast_constant_folding_impl(x, false), args_0)
            end
            args = ast_is_block(args_1) ? filter(x -> x !== nothing, args_1) : args_1

            if ast_is_definition(node)  && !(ast_lhs(node) in accumulate_vars)
                if ast_is_call(args[2]) && (ast_children(args[2])[1] in zero_calls)
                    set_zero_var!(ast_lhs(node),args[2])
                elseif in_zero_vars(ast_rhs(node))
                    set_zero_var!(ast_lhs(node),zero_vars[ast_rhs(node)])
                else
                    delete!(zero_vars, ast_lhs(node))
                end
            end

            if ast_is_definition(node) && ast_is_iterable(args[2]) && ast_is_leaf(ast_lhs(node)) && !(ast_lhs(node) in accumulate_vars)
                explicit_iterables[ast_lhs(node)] = args[2]
            end

            if ast_is_definition(node) && ast_is_leaf(args[1]) && ast_is_leaf(args[2])
                lhs_constants[args[1]] = args[2]
                return nothing
            elseif ast_is_incremental(node) && is_zero(args[2])
                return nothing
            elseif ast_is_index(node) && !is_lhs && is_zero(args[1])
                # An entry of a zero array (e.g. a masked tensor) is zero.
                return ast_call(ast_leaf(:zero),ast_index(get_zero_proto(args[1]),args[2:end]...))
            elseif ast_is_index(node) && ast_is_number(args[2]) # assuming that the explicit array is 1d\
                index = ast_leaf_value(args[2])
                if (ast_is_iterable(args[1]))
                    return ast_children(args[1])[index]
                elseif haskey(explicit_iterables, args[1])
                    return ast_children(explicit_iterables[args[1]])[index]
                end
            elseif ast_is_call(node)
                if args[1] == ast_leaf(:(==))
                    lhs, rhs = args[2:3]
                    if (ast_is_number(lhs) && ast_is_number(rhs)) || (ast_is_nothing(lhs) && ast_is_nothing(rhs))
                        return lhs == rhs
                    elseif lhs == rhs # if the symbol is the same
                        return true
                    end
                elseif args[1] == ast_leaf(:ifelse) 
                    if args[2] == true
                        return args[3]
                    elseif args[2] == false
                        return args[4]
                    end
                elseif args[1] == ast_leaf(:&) && length(args) >= 3 && any(ast_is_bool,args[2:end])
                    # Masks of form arguments (written with &, not &&: no branch, and a call
                    # that the passes and terms handle like any other).
                    any(x -> x === false,args[2:end]) && return false
                    rest = filter(x -> x !== true,args[2:end])
                    isempty(rest) && return true
                    length(rest) == 1 && return rest[1]
                    return ast_call(args[1],rest...)
                elseif (args[1] == ast_leaf(:/) || args[1] == ast_leaf(/)) && length(args) == 3 && is_zero(args[2])
                    return ast_call(ast_leaf(:zero),ast_call(args[1],get_zero_proto(args[2]),args[3]))
                elseif length(args) == 2 && (args[1] in single_arg_functions) && is_zero(args[2])
                    return ast_call(ast_leaf(:zero),  ast_call(args[1], get_zero_proto(args[2]) ) )
                elseif length(args) > 2 && (args[1] in multiple_arg_functions_any) && any(is_zero, args[2:end])
                    new_args = map(args[2:end]) do arg
                        if is_zero(arg)
                            get_zero_proto(arg) 
                        else
                            arg
                        end
                    end
                    return ast_call(ast_leaf(:zero), ast_call(args[1], new_args...))
                elseif args[1] == ast_leaf(:+) || args[1] == ast_leaf(+) # a + b [+...], assume that all of them are of the same type
                    new_args = filter(x -> !is_zero(x), args[2:end])
                    if length(new_args) == 0
                        return args[2]
                    elseif length(new_args) == 1
                        return new_args[1]
                    else
                        return ast_call(args[1], new_args...)
                    end
                elseif args[1] == ast_leaf(:-) || args[1] == ast_leaf(-) # a - b
                    if length(args) == 2
                        return ast_call(ast_leaf(:-), args[2])
                    elseif args[2] == args[3]
                        return ast_call(ast_leaf(:zero), ast_call(ast_leaf(:-), get_zero_proto(args[2]), get_zero_proto(args[3])) )
                    elseif is_zero(args[2])
                        if is_zero(args[3])
                            return ast_call(ast_leaf(:zero), ast_call(ast_leaf(:-), get_zero_proto(args[2]), get_zero_proto(args[3])) )
                        else
                            return ast_call(ast_leaf(:-), args[3])
                        end
                    elseif is_zero(args[3])
                        return args[2]
                    end
                end
            end
            return args isa Vector{Any} ? ast_expr_from(head, args) : ast_expr(head, args...)
        end
    
    end
    # fold +, -, *, sum, dot, tr or other linearalg operations
    # multiple arg functions = 0 with any arg = 0: dot, *
    # multiple args special case: +, -,
    # single arg: +, -, tr, sum
    ast_constant_folding_impl(ast, false)
end

# loop unroll
# lambdas to loops
# constant folding 
# flatten 
# tabulate 
# dead code elimination
# hoist
# topo sort 


# TODO: This limit per loop is the same for all backends and forms. Choose it with a cost model or
# auto-tuning, e.g. on the GPU the longer inner loops of 3D Q3 profit from unrolling, but those of
# 3D Q2 elasticity or load vectors do not.
const MAX_UNROLL_SIZE = 10

# A unique name for the copy of a variable for these literal indices, e.g. be_1_2__7.
unrolled_name(variable,literals) = ast_leaf(codegen_name(join((ast_string(variable),literals...),"_")))

# Used twice: at the start of the pipelines for the loops over fields, faces around and components, which selects the terms
# of each of them (masks) in ast_constant_folding, and with `element` as one of the last passes for the node loops, which stay
# loops in all passes in between (ast_finalize_node_loops).
# Unroll the loops with a literal number of at most MAX_UNROLL_SIZE iterations, except those with an index in `keep`.
# With `element`, only loops inside the loop over `element`, from the innermost loops on: a loop around a loop that
# stays is not unrolled. An unrolled loop is one block (ast_flatten shares temporaries within it). Each iteration
# defines its own variables, which must not carry values between iterations of a loop that stays (accumulations are
# written with +=).
function ast_loop_unroll(ast,keep = ();element = nothing)
    function is_short(loop)
        n = ast_loop_signature_upperbound(loop)
        ast_is_number(n) && ast_leaf_value(n) <= MAX_UNROLL_SIZE && !(ast_loop_index(loop) in keep)
    end
    contains_only_short_loops(node) = ast_is_leaf(node) ||
        (!ast_is_loop(node) || is_short(node)) && all(contains_only_short_loops,ast_children(node))
    # The literals of unrolled loop indices and the current names of the variables defined in unrolled loops.
    values = Dict{Any,Any}()
    iterations = Int[] # of the enclosing unrolled loops
    function visit(node,in_element)
        if ast_is_leaf(node)
            get(values,node,node)
        elseif ast_head(node) === :quote
            node
        elseif ast_is_block(node)
            ast_block(ast_map(child -> visit(child,in_element),ast_children(node)))
        elseif ast_is_loop(node)
            index,body = ast_loop_index(node),ast_loop_body(node)
            if is_short(node) && (element === nothing || in_element && contains_only_short_loops(body))
                block = ast_block()
                push!(iterations,0)
                for i in 1:ast_leaf_value(ast_loop_signature_upperbound(node))
                    iterations[end] = i
                    values[index] = ast_leaf(i)
                    ast_block_append_statements!(block,ast_children(visit(body,in_element))...)
                end
                pop!(iterations)
                delete!(values,index)
                block
            else
                range = visit(ast_rhs(ast_loop_signature(node)),in_element)
                ast_for(ast_definition(index,range),visit(body,in_element || index == element))
            end
        elseif !isempty(iterations) && ast_is_definition(node) && ast_is_leaf(ast_lhs(node))
            rhs = visit(ast_rhs(node),in_element)
            name = unrolled_name(ast_lhs(node),iterations)
            values[ast_lhs(node)] = name
            ast_definition(name,rhs)
        else
            ast_expr_from(ast_head(node),ast_map(child -> visit(child,in_element),ast_children(node)))
        end
    end
    visit(ast,false)
end

# Replace a local array by scalars, which stay in registers, or by smaller arrays:
# - One scalar per entry if every read of an entry follows a write with the same indices (literals, or indices of
#   enclosing loops) in the same loop body or in one around it. If all writes of an entry are in one loop body, each
#   of them defines a new scalar, so that later passes see variables that are defined once.
# - Otherwise, one array per value of the dimensions in which all accesses have literal indices: a[i,2] -> a_2[i].
# Arrays that are used as a whole or defined more than once stay. Reads before the allocation
# do not count: they are prototypes of ast_tabulate (proto = a[1]), which are dead once their arrays are scalars.
function ast_array_unroll(ast)
    is_allocation(node) = ast_is_definition(node) && ast_is_leaf(ast_lhs(node)) &&
        ast_is_call(ast_rhs(node)) && ast_is_alloc(ast_rhs(node))
    definitions = Dict{Any,Vector{Any}}() # variable => its definitions and increments
    function collect_definitions!(node)
        ast_is_leaf(node) && return
        (ast_is_definition(node) || ast_is_incremental(node)) && ast_is_leaf(ast_lhs(node)) &&
            push!(get!(Vector{Any},definitions,ast_lhs(node)),node)
        foreach(collect_definitions!,ast_children(node))
    end
    collect_definitions!(ast)
    is_defined_once(variable) = length(definitions[variable]) == 1
    arrays = Set(variable for (variable,nodes) in definitions if is_defined_once(variable) && is_allocation(only(nodes)))
    is_entry(node) = ast_is_index(node) && ast_children(node)[1] in arrays

    # Accesses in the order of execution. A read before a write leaves the array in `arrays`, but not in `scalar`.
    scalar = copy(arrays)
    entries = Dict{Any,Vector{Any}}() # array => index vectors of its accesses
    bodies = [0]; nbodies = Ref(0) # enclosing loop bodies
    writes = Dict{Any,Vector{Int}}() # entry => loop bodies of its writes
    increments = Set{Any}() # incremented entries
    allocated = Set{Any}() # arrays with an allocation before the current statement
    function access!(node)
        array,indices... = ast_children(node)
        push!(get!(Vector{Any},entries,array),indices)
        foreach(read!,indices)
    end
    function read!(node)
        if ast_is_leaf(node)
            delete!(arrays,node)
        elseif is_entry(node)
            array = ast_children(node)[1]
            array in allocated && !any(in(bodies),get(writes,node,())) && delete!(scalar,array)
            access!(node)
        elseif ast_is_loop(node)
            read!(ast_loop_signature_upperbound(node))
            push!(bodies,nbodies[] += 1); read!(ast_loop_body(node)); pop!(bodies)
        elseif is_allocation(node) && ast_lhs(node) in arrays
            foreach(read!,ast_children(ast_rhs(node))[2:end])
            push!(allocated,ast_lhs(node))
        elseif ast_is_definition(node) || ast_is_incremental(node)
            lhs = ast_lhs(node)
            read!(ast_rhs(node))
            if is_entry(lhs)
                if ast_is_incremental(node)
                    read!(lhs); push!(increments,lhs)
                else
                    access!(lhs); push!(get!(Vector{Int},writes,lhs),last(bodies))
                end
            elseif !ast_is_leaf(lhs)
                read!(lhs)
            end
        elseif ast_head(node) !== :quote
            foreach(read!,ast_children(node))
        end
        nothing
    end
    read!(ast)
    intersect!(scalar,arrays)
    literal_dims = Dict{Any,BitVector}()
    for array in setdiff(arrays,scalar)
        haskey(entries,array) || continue
        dims = [all(indices -> ast_is_number(indices[d]),entries[array]) for d in eachindex(first(entries[array]))]
        any(dims) && !all(dims) && (literal_dims[array] = dims)
    end
    (isempty(scalar) && isempty(literal_dims)) && return ast

    names = Dict{Any,Any}() # entry => current scalar, or (array, literal indices) => smaller array
    copies = Dict{Any,Any}() # variable defined as a copy of a scalar => scalar
    scalar_name(entry) = unrolled_name(ast_children(entry)[1],filter(ast_is_number,ast_children(entry)[2:end]))
    # Does the current scalar of the entry keep its value?
    is_constant(entry) = !(entry in increments) && allequal(writes[entry])
    function smaller_array(array,indices)
        literals = indices[literal_dims[array]]
        get!(() -> unrolled_name(array,literals),names,(array,literals))
    end
    function rewrite(node)
        if ast_is_leaf(node)
            get(copies,node,node)
        elseif ast_head(node) === :quote
            node
        elseif is_entry(node) && ast_children(node)[1] in scalar
            get!(() -> scalar_name(node),names,node)
        elseif is_entry(node) && haskey(literal_dims,ast_children(node)[1])
            array,indices... = ast_children(node)
            rest = map(rewrite,indices[.!literal_dims[array]])
            ast_index(smaller_array(array,indices),rest...)
        elseif ast_is_block(node)
            block = ast_block()
            for child in ast_children(node)
                array = is_allocation(child) ? ast_lhs(child) : nothing
                if array in scalar || array in arrays && !haskey(entries,array)
                    continue
                elseif haskey(literal_dims,array)
                    dims = literal_dims[array]
                    call = ast_children(ast_rhs(child)); n = length(call)-length(dims) # the shape comes last
                    shape = map(rewrite,call[n+1:end][.!dims])
                    for indices in unique(indices -> indices[dims],entries[array])
                        ast_block_append_statements!(block,ast_definition(smaller_array(array,indices),
                            ast_replace_children(ast_rhs(child),call[1:n]...,shape...)))
                    end
                elseif ast_is_definition(child) && is_entry(ast_lhs(child)) && ast_children(ast_lhs(child))[1] in scalar
                    entry,rhs = ast_lhs(child),rewrite(ast_rhs(child))
                    allequal(writes[entry]) && delete!(names,entry) # a new scalar
                    ast_block_append_statements!(block,ast_definition(rewrite(entry),rhs))
                elseif ast_is_definition(child) && ast_is_leaf(ast_lhs(child)) && is_entry(ast_rhs(child)) &&
                        ast_children(ast_rhs(child))[1] in scalar && is_constant(ast_rhs(child)) && is_defined_once(ast_lhs(child))
                    copies[ast_lhs(child)] = rewrite(ast_rhs(child))
                else
                    ast_block_append_statements!(block,rewrite(child))
                end
            end
            block
        else
            ast_expr_from(ast_head(node),ast_map(rewrite,ast_children(node)))
        end
    end
    rewrite(ast)
end


# TODO: loop fusion, check whether this is useful and check correctness
# function ast_loop_fusion(ast)
#     function ast_loop_fusion_impl(node)
#         if ast_is_block(node)
#             children = ast_children(node)
#             signature_count = Dict()
#             signature_block = Dict()
#             for child in children
#                 if ast_is_loop(child)
#                     signature = ast_loop_signature(child)
#                     signature_count[signature] =  get!(signature_count, signature, 0) + 1
#                 end
#             end
#             children = map(children) do child
#                 if ast_is_loop(child)
#                     signature = ast_loop_signature(child)
#                     signature_count[signature] -= 1
#                     if !haskey(signature_block, signature)
#                         signature_block[signature] = ast_block()
#                     end
#                     block = signature_block[signature]
#                     ast_block_append_statements!(block, ast_children(ast_loop_body(child)))
#                     if signature_count[signature] == 0
#                         ast_for(sigature, signature_block[signature])
#                     else
#                         nothing
#                     end
#                 else
#                     child
#                 end
#             end 
#             children = filter(x -> x !== nothing, children)
#             children = map(ast_loop_fusion_impl, children)
#             ast_block(children)
#         elseif ast_is_loop(node)
#             signature = ast_loop_signature(node)
#             body = ast_loop_fusion_impl(ast_loop_body(node))
#             ast_for(signature, body)
#         else
#             node
#         end
    
#     end

#     ast_loop_fusion_impl(ast)
# end

# remove dead code
function ast_remove_dead_code(ast)
    # 1. nothing 
    # 2. define/alloc but not used
    # 3. else?

    used_vars = Dict()
    removed_statements = Set(map(ast_leaf, [nothing, :nothing]))

    function ast_remove_dead_code_impl(node)
        if ast_is_leaf(node)
            used_vars[node] = true
            return node
        elseif ast_is_definition(node) 
            lhs = ast_lhs(node)
            if ast_is_index(lhs)
                map(ast_remove_dead_code_impl, ast_children(lhs)[2:end])
                lhs = ast_children(lhs)[1]
            end
            if haskey(used_vars, lhs) && used_vars[lhs] == true
                if ast_is_leaf(ast_lhs(node))
                    used_vars[lhs] = false
                end
                ast_remove_dead_code_impl(ast_rhs(node))
                return node
            else
                return nothing
            end
        elseif ast_is_loop(node)
            ast_remove_dead_code_impl(ast_loop_signature_upperbound(node))
            signature = ast_loop_signature(node)
            body = ast_remove_dead_code_impl(ast_loop_body(node))
            if ast_is_leaf(body) # empty block
                return nothing
            else
                return ast_for(signature, body)
            end
        elseif ast_is_block(node)
            children = reverse(ast_children(node))
            new_children = reverse(map(ast_remove_dead_code_impl, children))
            new_children_filtered = filter(x -> !(x in removed_statements), new_children)
            return ast_block(new_children_filtered)
        else
            children = map(ast_remove_dead_code_impl, ast_children(node))
            return node
        end
    end

    ast_remove_dead_code_impl(ast)
end


# topological sort. input ast is already flattened# 
function ast_topological_sort(ast)
    # TODO: do we need to alias arrays?
    alloc_funcs = Set(map(ast_leaf, [:alloc_zeros, :zeros])) # TODO: decouple
    expr_var = Dict()
    var_depth = [Set()]
    accumulate_vars = ast_accumulate_vars(ast)
    function ast_topological_sort_impl(node, depth = 1)
        if haskey(expr_var, node)
            return expr_var[node]
        elseif ast_is_leaf(node)
            return node
        elseif ast_is_loop(node)
            push!(var_depth, Set())
            signature = ast_loop_signature(node)
            signature_children = map(x -> ast_topological_sort_impl(x, depth), ast_children(signature))
            new_signature = ast_replace_children(signature, signature_children...)
            body = ast_topological_sort_impl(ast_loop_body(node), depth + 1)
            
            for i in var_depth[end]
                delete!(expr_var, i)
            end
            pop!(var_depth)
            return ast_for(new_signature, body)
        else
            if ast_is_definition(node)
                child = ast_children(node)[2]
                new_child = ast_topological_sort_impl(child, depth)
                new_child = haskey(expr_var, new_child) ? expr_var[new_child] : new_child
                new_children = (ast_children(node)[1], new_child)
            else
                new_children = map(ast_children(node)) do child
                    new_child = ast_topological_sort_impl(child, depth)
                    haskey(expr_var, new_child) ? expr_var[new_child] : new_child
                end 
            end
            
            new_children_filtered = ast_is_block(node) ? filter(x -> x !== nothing, new_children) : new_children
            
            new_node = ast_replace_children(node, new_children_filtered...)
            if ast_is_definition(new_node) && ast_is_leaf(ast_lhs(new_node)) && !(ast_lhs(new_node) in accumulate_vars)
                lhs = ast_lhs(new_node)
                rhs = ast_rhs(new_node)
                if ast_is_leaf(rhs)                     
                    if ast_is_call(ast_rhs(node)) && (ast_children(ast_rhs(node))[1] in alloc_funcs)
                        return new_node
                    else
                        expr_var[lhs] = rhs
                        push!(var_depth[depth], lhs)
                        return nothing
                    end
                else
                    if !(ast_is_call(ast_rhs(node)) && (ast_children(ast_rhs(node))[1] in alloc_funcs))
                        expr_var[rhs] = lhs
                        push!(var_depth[depth], rhs)
                    end
                    return new_node
                end
            end
            new_node 
        end
    end
    
    ast_topological_sort_impl(ast)
end



# TODO: is it possible to add information in comments?
# pass orders 1:   loop unroll  -> loop fusion -> lambdas to loops -> constant folding -> flatten -> tabulate -> topo sort (with array aliasing) -> cleanup
# pass orders 2:   lambdas to loops -> flatten -> topo sort -> loop unroll  -> loop fusion -> constant folding ->  tabulate -> loop fusion -> cleanup
# constant folding -> flatten, because we need to fold zero operations like (zero(T1) + a = a)



# GT.something should be treated as a leaf node + (we still have inlined functions but not symbols, but that is from the user input)
# Deactivate tabulation in shape function accessory adding an optional argument. (Not related with compiler passes) +
# array aliasing.  (a[i] = f(i), b = f(j) -> b = a[j]) +
# auto unroll detection +
# array unroll: treat this as an expression (we cannot do this. a[i, j] = f(i, j) -> b = a[i, j], b = f(i, j). we need to identify constant array indexing)

# TODO: other aliasing optimizations (a[i] = f(i), b[j] = f(j) -> b === a) (a[i] = f1(i) / f2, b = f1(j) / f2 -> b = a[j])


# =============================================================================
# End of existing code. AI-generated compiler passes follow.
# =============================================================================

# Select the coordinate gathering policy before optimizing the assembly loops.
ast_prepare_element_coordinates(ast,workspace_backend) = ast

ast_prepare_element_coordinates(ast,::Union{SerialExecution,CPUThreadedExecution}) =
    ast_gather_element_coordinates(ast,Val(false))

# Expose coordinate gathering as a cell dependency shared across quadrature points, by the
# Jacobians and the physical points.
function ast_gather_element_coordinates(ast,unroll_nodes)
    function visit(node)
        ast_is_leaf(node) && return node
        ast_head(node) === :quote && return node
        children = map(visit,ast_children(node))
        if ast_is_call(node) && length(children) == 5 &&
                ast_leaf_value(first(children)) isa JacobianSumCallable
            sum, nodes, coordinates, gradients, point = children
            gathered = ast_call(ast_leaf(gather_element_coordinates),nodes,coordinates)
            jacobian = GatheredJacobianSumCallable(ast_leaf_value(sum),unroll_nodes)
            return ast_call(ast_leaf(jacobian),gathered,gradients,point)
        elseif ast_is_call(node) && length(children) == 5 &&
                ast_leaf_value(first(children)) === :physical_point_value
            _, coordinates, nodes, values, point = children
            gathered = ast_call(ast_leaf(gather_element_coordinates),nodes,coordinates)
            return ast_call(ast_leaf(gathered_point_value),gathered,values,point)
        end
        ast_replace_children(node,children...)
    end
    visit(ast)
end

"""
    ast_element_range_assembly(ast, element)

Add a worker argument to an assembly kernel, select its domain-local element
range, and use atomic contributions to its global allocation. The input has
three nested lambdas for captured data, parameters, and the allocation.

Traversal and construction use the existing AST interfaces.
"""
function ast_element_range_assembly(ast,element)
    function wrapper_lambda(node)
        statements = Any[]
        function collect_statements(node)
            if ast_is_block(node)
                foreach(collect_statements,ast_children(node))
            elseif !(ast_leaf_value(node) isa LineNumberNode)
                push!(statements,node)
            end
        end
        collect_statements(node)
        only(statements)
    end
    same_reference(a,b) = isequal(ast_leaf_value(a),ast_leaf_value(b))
    captured_args,captured_body = ast_children(ast)
    parameters = wrapper_lambda(captured_body)
    parameter_args,parameter_body = ast_children(parameters)
    kernel = wrapper_lambda(parameter_body)
    allocation_arg,body = ast_children(kernel)
    worker = ast_leaf(codegen_name(:worker))
    range_callee = ast_leaf(:(GT.assembly_element_range))
    atomic_calls = map(((:(GT.contribute!),:(GT.contribute_atomic!)),
        (:(GT.contribute_element!),:(GT.contribute_element_atomic!)),
        (:(GT.contribute_element_block!),:(GT.contribute_element_block_atomic!)))) do (callee,atomic)
        ast_leaf(callee) => ast_leaf(atomic)
    end
    function visit(node)
        ast_is_leaf(node) && return node
        if ast_is_loop(node)
            signature = ast_loop_signature(node)
            if ast_is_definition(signature) &&
                    ast_leaf_value(ast_lhs(signature)) === ast_leaf_value(element)
                range = ast_call(range_callee,worker)
                signature = ast_replace_children(signature,ast_lhs(signature),range)
                return ast_replace_children(node,signature,visit(ast_loop_body(node)))
            end
        elseif ast_is_call(node)
            children = ast_children(node)
            if length(children) > 1 && same_reference(children[2],allocation_arg)
                for (callee,atomic) in atomic_calls
                    if same_reference(first(children),callee)
                        return ast_replace_children(node,atomic,map(visit,children[2:end])...)
                    end
                end
            end
        end
        ast_replace_children(node,map(visit,ast_children(node))...)
    end
    kernel_args = ast_expr(:tuple,allocation_arg,worker)
    ranged = ast_replace_children(kernel,kernel_args,visit(body))
    ast_replace_children(ast,captured_args,
        ast_replace_children(parameters,parameter_args,ranged))
end

# TODO: Place element-independent tabulated tables into the initialization. ast_tabulate
# builds tables such as the mass integrand c*φ_i(x_q)*φ_j(x_q) in a [dof, dof, point]
# buffer, filled by a loop before the element loop. This pass moves only straight-line
# definitions, so the fill loop stays in the kernel: the CPU rebuilds the table at every
# re-assembly, and on CUDA every thread builds its own copy in local memory (160 KB per
# thread at Q2; at Q3, 2 MB exceeds the stack limit and the launch fails). Fill loops that
# read only captured data (or parameters) should move to the setup (or refresh) scope, so
# the table is built once and every kernel/thread reads one shared read-only array
# (uploaded once on CUDA like the reference tables; too large for constant memory).
"""
    ast_initialization_code_motion(ast)

Move straight-line initialization from an assembly kernel into its captured-data
or parameter wrapper. The input consists of three nested lambdas: captured data,
parameters, and the assembly argument. Captured data stay fixed; parameter-based
initialization is refreshed whenever the parameter wrapper is called.

Assigned expressions are pure by contract, except for template mutators. Effect
statements and mutable-content reads remain in the kernel. Scratch allocations
may be retained because their users overwrite them or explicitly clear them;
existing guards and resets are preserved, and no resets are added.
"""
function ast_initialization_code_motion(ast; workspaces=false, workspace_backend=nothing)
    descriptor_functions = (typeof, eltype, length, size, ndims, axes)
    buffer_functions = (alloc_zeros, zeros)
    mutating_functions = (fill!, copyto!, setindex!, mul!, reset!, contribute!)

    is_name(node) = ast_is_leaf(node) && ast_leaf_value(node) isa Symbol
    is_form(node,head) = !is_name(node) && ast_head(node) === head
    is_update(node) = ast_is_incremental(node) || is_form(node,:(-=))
    update_lhs(node) = ast_is_incremental(node) ? ast_lhs(node) : first(ast_children(node))
    update_rhs(node) = ast_is_incremental(node) ? ast_rhs(node) : last(ast_children(node))

    function block_statements(node)
        local statements = Any[]
        function visit(node)
            if ast_is_block(node)
                foreach(visit,ast_children(node))
            elseif !(ast_leaf_value(node) isa LineNumberNode)
                push!(statements,node)
            end
        end
        visit(node)
        statements
    end

    function wrapper_lambda(node)
        local statements = block_statements(node)
        if length(statements) != 1 || !is_form(only(statements),:(->))
            throw(ArgumentError("Expected captured-argument, parameter, and assembly lambdas"))
        end
        only(statements)
    end

    function argument_names(node)
        is_name(node) && return Symbol[ast_leaf_value(node)]
        if is_form(node,:tuple)
            return reduce(vcat,map(argument_names,ast_children(node));init=Symbol[])
        elseif is_form(node,:(::)) || is_form(node,:...)
            return argument_names(first(ast_children(node)))
        end
        Symbol[]
    end

    # Julia constant lookup is kept local; traversal and rewriting use AST APIs.
    function constant_value(node,bound,aliases)
        local value, children, property, mod, name
        value = ast_leaf_value(node)
        if is_name(node)
            haskey(aliases,value) && return aliases[value]
            if !(value in bound) && isdefined(GT,value) && isconst(GT,value)
                return getfield(GT,value)
            end
        elseif value isa GlobalRef
            isconst(value.mod,value.name) && return getfield(value.mod,value.name)
        elseif value isa QuoteNode
            return value.value
        elseif is_form(node,:.)
            children = ast_children(node)
            property = ast_leaf_value(children[2])
            if property isa QuoteNode
                mod = constant_value(first(children),bound,aliases)
                name = property.value
                if mod isa Module && isdefined(mod,name) && isconst(mod,name)
                    return getfield(mod,name)
                end
            end
        elseif ast_is_leaf(node)
            return value
        end
        nothing
    end

    function array_root(node)
        is_name(node) && return ast_leaf_value(node)
        if ast_is_index(node) || is_form(node,:.)
            return array_root(first(ast_children(node)))
        end
        nothing
    end

    captured = wrapper_lambda(ast)
    parameters = wrapper_lambda(last(ast_children(captured)))
    kernel = wrapper_lambda(last(ast_children(parameters)))
    captured_names = argument_names(first(ast_children(captured)))
    parameter_names = argument_names(first(ast_children(parameters)))
    allocation_names = argument_names(first(ast_children(kernel)))
    kernel_body = last(ast_children(kernel))
    statements = block_statements(kernel_body)
    # Rebuild from the original block when available, preserving its AST type.
    make_block(statements) = ast_is_block(kernel_body) ?
        ast_replace_children(kernel_body,statements...) : ast_block(statements)

    definitions = Dict{Symbol,Int}()
    mutated = Set{Symbol}()
    direct_aliases = Pair{Symbol,Symbol}[]
    assignments = Pair{Symbol,Any}[]
    calls = Tuple{Any,Bool}[]
    function collect_bindings(node;value_context=false)
        local children, lhs, rhs, name, root, arg
        ast_is_leaf(node) && return
        is_form(node,:(->)) && return
        children = ast_children(node)
        if ast_is_definition(node) || is_update(node)
            lhs = ast_is_definition(node) ? ast_lhs(node) : update_lhs(node)
            rhs = ast_is_definition(node) ? ast_rhs(node) : update_rhs(node)
            if is_name(lhs)
                name = ast_leaf_value(lhs)
                definitions[name] = get(definitions,name,0)+1
                if ast_is_definition(node)
                    push!(assignments,name=>rhs)
                    is_name(rhs) && push!(direct_aliases,name=>ast_leaf_value(rhs))
                end
            else
                root = array_root(lhs)
                root === nothing || push!(mutated,root)
            end
            collect_bindings(rhs;value_context=true)
            return
        elseif ast_is_call(node)
            push!(calls,(node,value_context))
            for arg in children
                collect_bindings(arg;value_context=true)
            end
            return
        elseif is_form(node,:if) || is_form(node,:while)
            collect_bindings(first(children);value_context=true)
            foreach(collect_bindings,children[2:end])
            return
        elseif is_form(node,:return) || ast_is_index(node) ||
               ast_head(node) in (:tuple,:curly,:string,:.,:parameters,:kw)
            for arg in children
                collect_bindings(arg;value_context=true)
            end
            return
        end
        foreach(collect_bindings,children)
    end
    foreach(collect_bindings,statements)

    bound = Set(vcat(captured_names,parameter_names,allocation_names,collect(keys(definitions))))
    # Recognize mutators even when a preceding pass assigned their callee.
    effect_aliases = Dict{Symbol,Any}()
    for (name,rhs) in assignments
        get(definitions,name,0) == 1 || continue
        constant = constant_value(rhs,bound,effect_aliases)
        constant === nothing || (effect_aliases[name] = constant)
    end
    for (call,value_context) in calls
        children = ast_children(call)
        callee = constant_value(first(children),bound,effect_aliases)
        known_mutator = callee in mutating_functions
        if known_mutator || !value_context
            # Template mutators write their first argument. Other effect
            # statements conservatively mark every argument as mutable.
            targets = known_mutator ? children[2:min(2,length(children))] : children[2:end]
            for target in targets
                root = array_root(target)
                root === nothing || push!(mutated,root)
            end
        end
    end
    changed = true
    while changed
        changed = false
        for (alias_name,source_name) in direct_aliases
            if (alias_name in mutated || source_name in mutated) && !(alias_name in mutated && source_name in mutated)
                push!(mutated,alias_name,source_name)
                changed = true
            end
        end
    end

    scopes = Dict{Symbol,Int}(name=>0 for name in captured_names)
    merge!(scopes,Dict(name=>1 for name in parameter_names),Dict(name=>2 for name in allocation_names))
    aliases = Dict{Symbol,Any}()
    buffers = Set{Symbol}()
    # Buffers bound directly to an allocation, and the tables among them: buffers
    # filled once by an initialization loop and only read afterwards.
    allocated_buffers = Set{Symbol}()
    tables = Set{Symbol}()
    resolve(node) = constant_value(node,bound,aliases)
    function has_mutable_contents(node)
        if is_name(node)
            name = ast_leaf_value(node)
            return (name in mutated || name in buffers) && !(name in tables)
        end
        any(has_mutable_contents,ast_children(node))
    end
    function scope(node)
        local name, children, callee, level, arg, dependency, safe, base
        if is_name(node)
            name = ast_leaf_value(node)
            return get(scopes,name,name in bound || resolve(node) === nothing ? 2 : 0),true
        elseif ast_is_call(node)
            children = ast_children(node)
            callee = resolve(first(children))
            callee in mutating_functions && return 2,false
            level = 0
            for arg in children
                dependency,safe = scope(arg)
                safe || return 2,false
                level = max(level,dependency)
            end
            if !(callee in descriptor_functions) && any(has_mutable_contents,children[2:end])
                level = 2
            end
            return level,true
        elseif is_form(node,:.)
            base = first(ast_children(node))
            dependency,safe = scope(base)
            return has_mutable_contents(base) ? (2,safe) : (dependency,safe)
        elseif ast_is_index(node) || ast_head(node) in (:tuple,:curly,:string)
            children = ast_children(node)
            level = 0
            for arg in children
                dependency,safe = scope(arg)
                safe || return 2,false
                level = max(level,dependency)
            end
            ast_is_index(node) && has_mutable_contents(first(children)) && (level = 2)
            return level,true
        elseif ast_is_leaf(node)
            return 0,true
        end
        2,false
    end
    function buffer_allocation(node)
        local callee
        ast_is_call(node) || return false
        callee = first(ast_children(node))
        if ast_is_alloc(node) && is_name(callee) && !(ast_leaf_value(callee) in bound)
            return true
        end
        # Function aliases and qualified allocation calls use constant lookup.
        resolve(callee) in buffer_functions
    end

    function mentions(node,names)
        is_name(node) && return ast_leaf_value(node) in names
        is_form(node,:quote) && return false
        any(child -> mentions(child,names),ast_children(node))
    end
    # Whether `names` appear only as arrays whose entries are read.
    function reads_only(node,names)
        local lhs, children
        is_name(node) && return !(ast_leaf_value(node) in names)
        is_form(node,:quote) && return true
        if ast_is_definition(node) || is_update(node)
            lhs = ast_is_definition(node) ? ast_lhs(node) : update_lhs(node)
            if ast_is_index(lhs)
                mentions(first(ast_children(lhs)),names) && return false
                all(i -> reads_only(i,names),ast_children(lhs)[2:end]) || return false
            else
                reads_only(lhs,names) || return false
            end
            return reads_only(ast_is_definition(node) ? ast_rhs(node) : update_rhs(node),names)
        end
        children = ast_children(node)
        if ast_is_index(node) && is_name(first(children))
            return all(i -> reads_only(i,names),children[2:end])
        end
        all(child -> reads_only(child,names),children)
    end
    # Element-independent tables (built by ast_tabulate before the element loop).
    # A loop is moved to the initialization when it writes only entries of
    # buffers allocated there (its tables), reads only initialization values, its
    # own locals and tables, and the tables are not used before it and only read
    # after it. Returns the tables and the scope (0 captured data, 1 parameters),
    # or nothing.
    function table_fill(loop,previous,following)
        local written = Set{Symbol}()
        local supported = true
        function collect_writes(node)
            local lhs
            if ast_is_loop(node)
                collect_writes(ast_loop_body(node))
            elseif ast_is_block(node)
                foreach(collect_writes,ast_children(node))
            elseif ast_is_definition(node) || is_update(node)
                lhs = ast_is_definition(node) ? ast_lhs(node) : update_lhs(node)
                if ast_is_index(lhs) && is_name(first(ast_children(lhs)))
                    push!(written,ast_leaf_value(first(ast_children(lhs))))
                elseif !is_name(lhs)
                    supported = false
                end
            elseif !(ast_is_leaf(node) && !is_name(node))
                # Effect calls and other control flow stay in the kernel.
                supported = false
            end
        end
        collect_writes(loop)
        supported && !isempty(written) || return nothing
        all(name -> name in allocated_buffers && get(scopes,name,2) < 2,written) || return nothing
        any(statement -> mentions(statement,written),previous) && return nothing
        all(statement -> reads_only(statement,written),following) || return nothing
        level = maximum(name -> scopes[name],written)
        new_tables = setdiff(written,tables)
        union!(tables,new_tables)
        function visit(node)
            local signature, lhs, rhs, dependency, safe, name
            if ast_is_loop(node)
                signature = ast_loop_signature(node)
                ast_is_definition(signature) && is_name(ast_lhs(signature)) || return false
                dependency,safe = scope(ast_rhs(signature))
                safe || return false
                level = max(level,dependency)
                scopes[ast_leaf_value(ast_lhs(signature))] = dependency
                return visit(ast_loop_body(node))
            elseif ast_is_block(node)
                return all(visit,ast_children(node))
            elseif ast_is_definition(node) || is_update(node)
                lhs = ast_is_definition(node) ? ast_lhs(node) : update_lhs(node)
                rhs = ast_is_definition(node) ? ast_rhs(node) : update_rhs(node)
                dependency,safe = scope(rhs)
                safe || return false
                if is_name(lhs)
                    name = ast_leaf_value(lhs)
                    ast_is_definition(node) || (dependency = max(dependency,get(scopes,name,2)))
                    scopes[name] = dependency
                else
                    for index in ast_children(lhs)[2:end]
                        level_index,safe = scope(index)
                        safe || return false
                        dependency = max(dependency,level_index)
                    end
                end
                level = max(level,dependency)
                return true
            end
            true
        end
        if !visit(loop) || max(level,guard_scope) > 1
            setdiff!(tables,new_tables)
            return nothing
        end
        written,max(level,guard_scope)
    end

    # Keep the empty-domain protection around initialization as well as execution.
    guard = nothing
    guard_node = nothing
    guard_scope = 0
    if !isempty(statements) && is_form(first(statements),:if)
        candidate = first(statements)
        children = ast_children(candidate)
        branch = block_statements(children[2])
        if length(children) == 2 && length(branch) == 1 && is_form(only(branch),:return)
            guard_scope,guard_safe = scope(first(children))
            guard_safe && guard_scope < 2 || return ast
            guard = first(children)
            guard_node = candidate
            popfirst!(statements)
        end
    end

    setup = Any[]
    refresh = Any[]
    execution = Any[]
    workspace_buffers = Set{Symbol}()
    for (i,statement) in enumerate(statements)
        if ast_is_loop(statement)
            table_loop = table_fill(statement,execution,statements[i+1:end])
            if table_loop !== nothing
                filled,fill_scope = table_loop
                push!(fill_scope == 0 ? setup : refresh,statement)
                # One table for all workers: not part of the private workspace.
                setdiff!(workspace_buffers,filled)
                continue
            end
        end
        if !(ast_is_definition(statement) && is_name(ast_lhs(statement)))
            if ast_is_call(statement) || ast_is_definition(statement) || is_update(statement)
                push!(execution,statement)
                continue
            else
                append!(execution,statements[i:end])
                break
            end
        end
        binding = ast_leaf_value(ast_lhs(statement))
        value_expr = ast_rhs(statement)
        is_buffer = buffer_allocation(value_expr)
        statement_scope,movable = scope(value_expr)
        if !movable
            scopes[binding] = 2
            push!(execution,statement)
            # Unsupported control flow prevents motion of the remaining code.
            ast_is_call(value_expr) && continue
            append!(execution,statements[i+1:end])
            break
        end
        statement_scope = max(statement_scope,guard_scope)
        get(definitions,binding,0) == 1 || (statement_scope = 2)
        if binding in mutated && !is_buffer && !is_name(value_expr)
            statement_scope = 2
        end
        scopes[binding] = statement_scope
        if statement_scope < 2
            push!(statement_scope == 0 ? setup : refresh,statement)
            workspaces && is_buffer && push!(workspace_buffers,binding)
            constant = resolve(value_expr)
            constant === nothing || (aliases[binding] = constant)
            if is_buffer || (is_name(value_expr) && ast_leaf_value(value_expr) in buffers)
                push!(buffers,binding)
            end
            is_buffer && push!(allocated_buffers,binding)
        else
            push!(execution,statement)
        end
    end
    # A table refreshed with the parameters keeps its storage between updates.
    for (i,statement) in enumerate(refresh)
        ast_is_definition(statement) && is_name(ast_lhs(statement)) || continue
        ast_leaf_value(ast_lhs(statement)) in tables || continue
        # alloc_zeros(name, T, dims...) or zeros(T, dims...)
        args = ast_children(ast_rhs(statement))
        type_and_dims = args[(ast_leaf_value(first(args)) === :alloc_zeros ? 3 : 2):end]
        storage = ast_leaf(codegen_name(:table_storage))
        push!(setup,ast_definition(storage,ast_call(:(GT.table_storage))))
        refresh[i] = ast_definition(ast_lhs(statement),
            ast_call(:(GT.stored_table),storage,type_and_dims...))
    end

    kernel_args = first(ast_children(kernel))
    parameter_args = first(ast_children(parameters))
    if workspaces
        if workspace_backend !== nothing
            return ast_assembly_workspaces(workspace_backend,captured,parameters,kernel,
                setup,refresh,execution,workspace_buffers,scopes,guard,guard_node,guard_scope)
        end
        return ast_assembly_workspaces(captured,parameters,kernel,setup,refresh,execution,
            workspace_buffers,scopes,guard,guard_node,guard_scope)
    end
    moved_kernel = ast_replace_children(kernel,kernel_args,make_block(execution))
    push!(refresh,moved_kernel)
    noop_kernel = ast_replace_children(kernel,kernel_args,make_block(Any[ast_leaf(nothing)]))
    parameter_body = guard !== nothing && guard_scope == 1 ?
        ast_replace_children(guard_node,guard,noop_kernel,make_block(refresh)) : make_block(refresh)
    moved_parameters = ast_replace_children(parameters,parameter_args,parameter_body)
    push!(setup,moved_parameters)
    captured_body = guard !== nothing && guard_scope == 0 ?
        ast_replace_children(guard_node,guard,ast_replace_children(parameters,parameter_args,noop_kernel),make_block(setup)) : make_block(setup)
    ast_replace_children(captured,first(ast_children(captured)),captured_body)
end

"""
Split marked assembly buffers from shared initialization. Called after ordinary
initialization placement; `alloc_zeros`/recognized `zeros` sites are the private
buffer contract. No captured-data graph is copied.
Factories depending only on captured initialization are defined once there;
parameter-dependent workspace initialization retains its parameter scope.
"""
function ast_assembly_workspaces(captured,parameters,kernel,setup,refresh,execution,
        buffer_names,scopes,guard,guard_node,guard_scope)
    private_names = Set{Symbol}()
    private_setup = Any[]
    function uses_private(node)
        node isa Symbol && return node in private_names
        node isa Expr || return false
        node.head === :quote && return false
        any(uses_private,node.args)
    end
    function split_initialization(statements)
        shared = Any[]
        for statement in statements
            binding = statement isa Expr && statement.head === :(=) &&
                first(statement.args) isa Symbol ? first(statement.args) : nothing
            rhs = binding === nothing ? statement : last(statement.args)
            if binding in buffer_names || uses_private(rhs)
                push!(private_setup,statement)
                binding === nothing || push!(private_names,binding)
            else
                push!(shared,statement)
            end
        end
        shared
    end
    shared_setup = split_initialization(setup)
    shared_refresh = split_initialization(refresh)
    workspace = codegen_name(:workspace)
    kernel_setup = Any[]
    buffers = Symbol[]
    for statement in private_setup
        if statement isa Expr && statement.head === :(=) && first(statement.args) in buffer_names
            binding = first(statement.args)
            push!(buffers,binding)
            push!(kernel_setup,:($binding = $workspace[$(length(buffers))]))
        else
            push!(kernel_setup,statement)
        end
    end
    factory = Expr(:(->),Expr(:tuple),Expr(:block,private_setup...,:(($(buffers...),))))
    fixed_factory = all(private_setup) do statement
        ast_is_definition(statement) && get(scopes,ast_leaf_value(ast_lhs(statement)),2) == 0
    end
    if fixed_factory
        factory_name = ast_leaf(codegen_name(:workspace_factory))
        push!(shared_setup,ast_definition(factory_name,factory))
        factory = factory_name
    end
    old_args = first(ast_children(kernel))
    args = old_args isa Symbol ? Any[old_args] : old_args.args
    new_args = Expr(:tuple,first(args),workspace,args[2:end]...)
    worker_kernel = Expr(:(->),new_args,Expr(:block,kernel_setup...,execution...))
    prepared = :(GT.PreparedElementAssembly($worker_kernel,$factory))
    noop_kernel = Expr(:(->),new_args,:(nothing))
    noop = :(GT.PreparedElementAssembly($noop_kernel, () -> ()))
    parameter_args = first(ast_children(parameters))
    parameter_body = Expr(:block,shared_refresh...,prepared)
    if guard !== nothing && guard_scope == 1
        parameter_body = Expr(:if,guard,noop,parameter_body)
    end
    moved_parameters = ast_replace_children(parameters,parameter_args,parameter_body)
    captured_body = Expr(:block,shared_setup...,moved_parameters)
    if guard !== nothing && guard_scope == 0
        captured_body = Expr(:if,guard,ast_replace_children(parameters,parameter_args,noop),captured_body)
    end
    ast_replace_children(captured,first(ast_children(captured)),captured_body)
end


"""
    ast_fuse_initializations(pieces, captured_values) -> (expr, values)

Fuse the captured-data initialization of several lowered assembly kernels.
Each piece is a lambda `(captured_args...) -> begin setup...; final end`,
produced by `ast_initialization_code_motion` from a kernel without a leading
guard (`fused_assembly_expression` excludes empty domains before lowering), and
all pieces take the same captured arguments (see `capture_terms`). The result is
one lambda `(captured_args..., extra_args...) -> begin setup...; (final_1, ...) end`
and the values to call it with.

Setup bindings are renamed per piece. Calls to pure navigation getters
(`fused_navigation_getters()`) on known values are evaluated here and replaced
by captured arguments, so equal objects reached through different paths (for
example the mesh of two quadratures) get one name. Then equal pure definitions
are merged (common subexpression elimination), which keeps one copy of each
integration array for all kernels. Buffer allocations and closures are never
merged. Kernels, parameter refresh, and per-kernel scratch stay separate.
"""
function ast_fuse_initializations(pieces,captured_values)
    is_name(node) = node isa Symbol
    is_form(node,head) = node isa Expr && node.head === head
    function block_statements(node)
        statements = Any[]
        function visit(node)
            if is_form(node,:block)
                foreach(visit,node.args)
            elseif !(node isa LineNumberNode)
                push!(statements,node)
            end
        end
        visit(node)
        statements
    end
    function argument_names(node)
        is_name(node) && return Symbol[node]
        is_form(node,:tuple) && return reduce(vcat,map(argument_names,node.args);init=Symbol[])
        Symbol[]
    end
    function substitute(node,map)
        if node isa Symbol
            return get(map,node,node)
        elseif node isa Expr
            node.head === :quote && return node
            return Expr(node.head,(substitute(arg,map) for arg in node.args)...)
        end
        node
    end
    contains_lambda(node) = node isa Expr && (node.head === :(->) || any(contains_lambda,node.args))
    resolve(node) = ast_resolve_function(node)
    is_buffer(rhs) = rhs isa Expr && rhs.head === :call && resolve(first(rhs.args)) in fused_buffer_functions()
    is_literal(arg) = !(arg isa Symbol || arg isa Expr || arg isa QuoteNode || arg isa LineNumberNode)

    args = argument_names(first(first(pieces).args))
    @assert all(piece -> argument_names(first(piece.args)) == args,pieces)
    @assert length(args) == length(captured_values)
    known = Dict{Symbol,Any}(zip(args,captured_values))
    value_names = IdDict{Any,Symbol}()
    for (name,value) in zip(args,captured_values)
        haskey(value_names,value) || (value_names[value] = name)
    end
    extra_args,extra_values = Symbol[],Any[]
    function captured_name(value)
        get!(value_names,value) do
            name = Symbol("captured_arg_",length(args)+length(extra_args)+1)
            push!(extra_args,name)
            push!(extra_values,value)
            known[name] = value
            name
        end
    end

    fused = Any[]
    definitions = Dict{Any,Symbol}()
    finals = Any[]
    for (i,piece) in enumerate(pieces)
        statements = block_statements(last(piece.args))
        final = pop!(statements)
        renames = Dict{Symbol,Any}()
        for statement in statements
            if is_form(statement,:(=)) && is_name(first(statement.args))
                name = first(statement.args)
                renames[name] = Symbol(name,"_k",i)
            end
        end
        aliases = Dict{Symbol,Any}()
        for statement in statements
            statement = substitute(substitute(statement,renames),aliases)
            if !(is_form(statement,:(=)) && is_name(first(statement.args)))
                push!(fused,statement)
                continue
            end
            binding,rhs = statement.args
            if is_form(rhs,:call) && resolve(first(rhs.args)) in fused_navigation_getters() &&
                    all(arg -> (arg isa Symbol && haskey(known,arg)) || is_literal(arg),rhs.args[2:end])
                f = resolve(first(rhs.args))
                values = (arg isa Symbol ? known[arg] : arg for arg in rhs.args[2:end])
                aliases[binding] = captured_name(f(values...))
                continue
            end
            if is_name(rhs) && haskey(known,rhs)
                aliases[binding] = rhs
                continue
            end
            if !is_buffer(rhs) && !contains_lambda(rhs)
                existing = get(definitions,rhs,nothing)
                if existing !== nothing
                    aliases[binding] = existing
                    continue
                end
                definitions[rhs] = binding
            end
            push!(fused,statement)
        end
        push!(finals,substitute(substitute(final,renames),aliases))
    end
    signature = Expr(:tuple,args...,extra_args...)
    body = Expr(:block,fused...,Expr(:tuple,finals...))
    Expr(:(->),signature,body), Any[captured_values...,extra_values...]
end

# Pure, cheap getters evaluated during fusion to canonicalize shared objects.
fused_navigation_getters() = (domain, mesh, field, topology)
# Calls creating private (mutable) buffers; never merged between kernels.
fused_buffer_functions() = (alloc_zeros, zeros, table_storage)

function ast_resolve_function(node)
    if node isa Symbol
        return isdefined(GalerkinToolkit,node) ? getfield(GalerkinToolkit,node) : nothing
    elseif node isa GlobalRef
        return isdefined(node.mod,node.name) ? getfield(node.mod,node.name) : nothing
    elseif node isa Expr && node.head === :. && length(node.args) == 2 && node.args[2] isa QuoteNode
        mod = ast_resolve_function(node.args[1])
        mod = mod === nothing && node.args[1] in (:GT,:GalerkinToolkit) ? GalerkinToolkit : mod
        mod isa Module || return nothing
        name = node.args[2].value
        return isdefined(mod,name) ? getfield(mod,name) : nothing
    elseif node isa Function
        return node
    end
    nothing
end


# Element blocks of the assembly templates: arrays allocated with alloc_zeros and contributed
# with GT.contribute_element!, directly or through a view m = GT.element_matrix(block) or
# GT.element_vector(block). For dense vectors and element CSC matrices, whose sparsity
# pattern does not depend on the contributions:
# - blocks that no statement increments hold zeros only (e.g. the pressure-pressure block
#   of a Stokes form) and are dropped: not allocated, cleared or contributed;
# - blocks incremented by the same statements (same loops, indices and values, e.g. the
#   diagonal component blocks of a vector Laplacian) are merged into the first of them,
#   which is then contributed in place of each. Equal value symbols mean equal values
#   because the optimized body defines each symbol once and shares common subexpressions
#   (ast_optimize). Only blocks allocated once, with the same element type and dimensions,
#   cleared with the same values and contributed without a view are merged.
# Blocks with any other use stay unchanged. Returns the new AST and the number of blocks
# dropped or merged.
function ast_reduce_element_blocks(ast)
    contribute_callee = ast_leaf(:(GT.contribute_element!))
    view_callees = (ast_leaf(:(GT.element_matrix)),ast_leaf(:(GT.element_vector)))
    fill_callees = (ast_leaf(:fill!),ast_leaf(fill!))
    is_call_to(node,callees) = ast_is_call(node) && ast_children(node)[1] in callees
    allocated = Set()
    views = Dict() # view => block
    function find_definitions(node)
        ast_is_leaf(node) && return
        if ast_is_definition(node) && ast_is_leaf(ast_lhs(node))
            rhs = ast_rhs(node)
            if ast_is_alloc(rhs)
                push!(allocated,ast_lhs(node))
            elseif is_call_to(rhs,view_callees) && length(ast_children(rhs)) == 2 &&
                    ast_is_leaf(ast_children(rhs)[2])
                views[ast_lhs(node)] = ast_children(rhs)[2]
            end
        end
        foreach(find_definitions,ast_children(node))
    end
    find_definitions(ast)
    filter!(p -> p.second in allocated,views)
    block_of(t) = !ast_is_leaf(t) ? nothing : t in allocated ? t : get(views,t,nothing)
    is_definition(node) = ast_is_definition(node) && block_of(ast_lhs(node)) !== nothing
    is_fill(node) = is_call_to(node,fill_callees) && length(ast_children(node)) == 3 &&
        block_of(ast_children(node)[2]) !== nothing
    is_contribution(node) = is_call_to(node,(contribute_callee,)) && length(ast_children(node)) >= 3 &&
        block_of(ast_children(node)[3]) !== nothing
    is_increment(node) = ast_is_incremental(node) && ast_is_index(ast_lhs(node)) &&
        block_of(ast_children(ast_lhs(node))[1]) !== nothing
    contributed = Any[] # in order of appearance
    direct = Set() # contributed without a view
    increments = Dict() # block => [(enclosing loops, indices, value)]
    nallocations = Dict()
    allocations = Dict() # block => (element type, dimensions...)
    fills = Dict() # block => [values]
    viewed, other = Set(), Set()
    loop_path = Any[]
    function scan(node)
        if ast_is_leaf(node)
            block = block_of(node)
            block === nothing || push!(other,block)
            return
        end
        children = ast_children(node)
        if is_definition(node)
            lhs,rhs = ast_lhs(node),ast_rhs(node)
            if lhs in allocated && ast_is_alloc(rhs)
                nallocations[lhs] = get(nallocations,lhs,0) + 1
                # alloc_zeros(name, T, dims...) or zeros(T, dims...): the buffer name differs per block.
                args = ast_children(rhs)
                allocations[lhs] = args[(ast_leaf_value(args[1]) === :alloc_zeros ? 3 : 2):end]
            elseif haskey(views,lhs) && is_call_to(rhs,view_callees)
                push!(viewed,views[lhs]) # uses of the view count for its block
            else
                push!(other,block_of(lhs))
                scan(rhs)
            end
        elseif is_contribution(node)
            block = block_of(children[3])
            block in contributed || push!(contributed,block)
            children[3] in allocated && push!(direct,block)
            foreach(scan,children[[1;2;4:end]])
        elseif is_fill(node)
            push!(get!(() -> Any[],fills,block_of(children[2])),children[3])
            scan(children[3])
        elseif is_increment(node)
            array,indices... = ast_children(ast_lhs(node))
            push!(get!(() -> Any[],increments,block_of(array)),(copy(loop_path),indices,ast_rhs(node)))
            foreach(scan,indices)
            scan(ast_rhs(node))
        elseif ast_is_loop(node)
            push!(loop_path,objectid(node))
            foreach(scan,children)
            pop!(loop_path)
        else
            foreach(scan,children)
        end
    end
    scan(ast)
    dropped = Set(block for block in contributed if !haskey(increments,block) && !(block in other))
    replacement = Dict() # merged block => block contributed in its place
    representative = Dict() # increments => block
    for block in contributed
        mergeable = block in direct && !(block in viewed) && !(block in other) &&
            get(nallocations,block,0) == 1 && haskey(increments,block)
        mergeable || continue
        signature = (allocations[block],get(fills,block,()),increments[block])
        if haskey(representative,signature)
            replacement[block] = representative[signature]
        else
            representative[signature] = block
        end
    end
    nreduced = length(dropped) + length(replacement)
    nreduced == 0 && return ast,0
    removed(t) = (block = block_of(t)) !== nothing && (block in dropped || haskey(replacement,block))
    function rewrite(node)
        ast_is_leaf(node) && return node
        children = ast_children(node)
        if (is_definition(node) && removed(ast_lhs(node))) || (is_fill(node) && removed(children[2])) ||
                (is_increment(node) && removed(ast_children(ast_lhs(node))[1]))
            return nothing # allocation, view, clearing or increment
        elseif is_contribution(node)
            block = block_of(children[3])
            block in dropped && return nothing
            if haskey(replacement,block)
                new_children = collect(children)
                new_children[3] = replacement[block]
                return ast_replace_children(node,new_children...)
            end
        end
        new_children = map(rewrite,children)
        if ast_is_block(node)
            new_children = filter(x -> x !== nothing,new_children)
        end
        ast_replace_children(node,new_children...)
    end
    rewrite(ast),nreduced
end

# The expression with the symbols that are keys of `values` replaced by their values.
function ast_substitute_symbols(ast,values::AbstractDict)
    ast isa Symbol && return get(values,ast,ast)
    ast isa Expr || return ast
    ast.head === :quote && return ast
    Expr(ast.head,map(x -> ast_substitute_symbols(x,values),ast.args)...)
end

# Definitions nested in an expression (blocks of TensorBindingsTerm and EntriesTerm)
# lifted before it: returns a block of the definitions, in order (a definition before its
# uses) and renamed tensor_factor_1, tensor_factor_2, ... (deterministic names), followed
# by the expression without blocks; the expression itself if it has no blocks. The
# definitions are pure and their names unique.
function ast_lift_blocks(ast)
    definitions = Any[]
    names = Dict{Symbol,Symbol}()
    function visit(node)
        if node isa Symbol
            return get(names,node,node)
        end
        node isa Expr || return node
        node.head === :quote && return node
        if node.head === :block
            statements = filter(x -> !(x isa LineNumberNode),node.args)
            for statement in statements[1:end-1]
                @assert ast_is_definition(statement)
                lhs,rhs = statement.args
                rhs = visit(rhs)
                # Numbered by definition, not by distinct name: a name bound twice would
                # otherwise give the next definition the same number.
                names[lhs] = Symbol("tensor_factor_",length(definitions)+1)
                push!(definitions,Expr(:(=),names[lhs],rhs))
            end
            return visit(statements[end])
        end
        Expr(node.head,map(visit,node.args)...)
    end
    value = visit(ast)
    isempty(definitions) ? value : Expr(:block,definitions...,value)
end
# End of AI-generated compiler passes.

# Last passes on the optimized body of an assembly kernel, on the loops inside the loop over
# `element`: fuse the node loops, unroll the short ones, and keep their arrays in scalars.
# `keep`: indices of loops that are not unrolled (the quadrature points).
function ast_finalize_node_loops(ast,element,keep)
    ast_loop_unroll(ast_fuse_loops(ast),keep;element) |> ast_array_unroll |> ast_remove_dead_code
end

# Fuse consecutive loops with the same index and length if the second one reads an array that the
# first one fills, so that ast_array_unroll can remove the array. E.g. the node loops of two
# fields with the same shape functions, where ast_array_cse stores the common values of the first
# loop for the second one. Other loops stay separate: e.g. fusing the loops of the element blocks
# of a skeleton integral saves no array and prevents their vectorization on the CPU.
# Two loops can be fused if every variable that one of them writes and the other one uses is an
# array that both access only at the loop index, in the same dimension: then each iteration of
# the second loop depends only on the same iteration of the first one. Definitions of scalars
# between the loops move before the fused loop.
function ast_fuse_loops(ast)
    # written, used: variable => index tuples of its accesses, nothing for a use as a whole
    function add_uses!(used,node)
        if ast_is_leaf(node)
            push!(get!(Set{Any},used,node),nothing)
        elseif ast_is_index(node) && ast_is_leaf(ast_children(node)[1])
            array,indices... = ast_children(node)
            push!(get!(Set{Any},used,array),Tuple(indices))
            foreach(i -> add_uses!(used,i),indices)
        elseif ast_head(node) !== :quote
            foreach(child -> add_uses!(used,child),ast_children(node))
        end
    end
    function add_statement!(written,used,node)
        if ast_is_block(node)
            foreach(child -> add_statement!(written,used,child),ast_children(node))
        elseif ast_is_loop(node)
            add_uses!(used,ast_loop_signature_upperbound(node))
            add_statement!(written,used,ast_loop_body(node))
        elseif ast_is_definition(node) || ast_is_incremental(node)
            lhs = ast_lhs(node)
            variable,entry = ast_is_index(lhs) ? (ast_children(lhs)[1],Tuple(ast_children(lhs)[2:end])) : (lhs,nothing)
            push!(get!(Set{Any},written,variable),entry)
            add_uses!(used,lhs)
            add_uses!(used,ast_rhs(node))
        else # e.g. a call, which can write its arguments
            add_uses!(written,node)
            add_uses!(used,node)
        end
    end
    function accesses(statements)
        written,used = Dict{Any,Set{Any}}(),Dict{Any,Set{Any}}()
        foreach(node -> add_statement!(written,used,node),statements)
        written,used
    end
    function is_fusible(a,b)
        index,length_a = ast_loop_index(a),ast_loop_signature_upperbound(a)
        index == ast_loop_index(b) && ast_is_number(length_a) &&
            length_a == ast_loop_signature_upperbound(b) || return false
        (written_a,used_a),(written_b,used_b) = accesses((ast_loop_body(a),)),accesses((ast_loop_body(b),))
        any(variable -> haskey(used_b,variable) && !haskey(written_b,variable),keys(written_a)) || return false
        for (written,used) in ((written_a,used_b),(written_b,used_a)), variable in keys(written)
            variable != index && haskey(used,variable) || continue
            entries = union(used_a[variable],used_b[variable])
            nothing in entries && return false
            any(d -> all(i -> d <= length(i) && i[d] == index,entries),eachindex(first(entries))) || return false
        end
        true
    end
    is_scalar_definition(node) = ast_is_definition(node) && ast_is_leaf(ast_lhs(node))
    # Can the statements after a loop move before it?
    function is_movable(statements,loop)
        isempty(statements) && return true
        all(is_scalar_definition,statements) || return false
        written,_ = accesses((ast_loop_body(loop),))
        _,used = accesses(statements)
        !any(variable -> haskey(written,variable),keys(used))
    end
    function visit(node)
        (ast_is_leaf(node) || ast_head(node) === :quote) && return node
        ast_is_block(node) || return ast_replace_children(node,map(visit,ast_children(node))...)
        statements = Any[]
        for child in ast_children(node)
            k = ast_is_loop(child) ? findlast(ast_is_loop,statements) : nothing
            if k !== nothing && is_fusible(statements[k],child) && is_movable(statements[k+1:end],statements[k])
                first_loop = popat!(statements,k)
                body = ast_block(vcat(collect(ast_children(ast_loop_body(first_loop))),
                    collect(ast_children(ast_loop_body(child)))))
                push!(statements,ast_for(ast_loop_signature(first_loop),body))
            else
                push!(statements,child)
            end
        end
        ast_block(map(visit,statements))
    end
    visit(ast)
end
