module PassesTests
# TODO: We can also improve this in a new work 
# we can place the array cse into licm: 
# weak LICM keeping arrays
# -> array cse supporting multi-dim arrays (hashing with placeholders for loop var)
# -> partial scalar replacement using the LCA to find out the minimum dimension needed for each array
# for the placeholders we need to sort them in the DFS order in the AST. It is like creating a function creating new dummy variables.
# 

import GalerkinToolkit as GT
using Test
# using LinearAlgebra
# import ForwardDiff
# import PartitionedSolvers as PS

NORMAL_PASS_COUNTS = Dict()
function count_normal_pass_call(expr, id)
    NORMAL_PASS_COUNTS[id] = get(NORMAL_PASS_COUNTS, id, 0) + 1
    return expr
end
# ast = quote
#     local s2 = 0
#     for i in 1:10
#         for j in 1:20
#             for k in 1:30
#                 a2 = i * j
#                 b2 = i * 2
#                 c2 = j * 3
#                 d2 = i * k
#                 s2 += (a2 + b2) * (c2 + d2)
#             end
#         end
#     end
#     display(s2)
# end


original_expr = quote
        local s = 0
        for i in 1:10
            for j in 1:20
                for k in 1:30
                    a3 = count_normal_pass_call(i * j, 1)
                    b3 = count_normal_pass_call(i * 2, 2)
                    c3 = count_normal_pass_call(j * 3, 3)
                    d3 = count_normal_pass_call(i * k, 4)
                    s += (a3 + b3) * (c3 + d3)
                end
            end
        end
        s
    end

optimized_expr = GT.ast_normal_licm(original_expr)
s1 = eval(original_expr)
origin_counts = NORMAL_PASS_COUNTS
NORMAL_PASS_COUNTS = Dict()
s2 = eval(optimized_expr)
optimized_counts = NORMAL_PASS_COUNTS
@test s1 == s2
@test optimized_counts == Dict(1 => 200, 2 => 10, 3=>200, 4 =>6000)



# 61041750
# eval(ast)
# ast2 = GT.normal_licm(ast)
# eval(ast)
# eval(ast2)

function array_cse_contains(node, expected)
    isequal(node,expected) || (node isa Expr && any(child -> array_cse_contains(child,expected),node.args))
end

@testset "Forward loads into separate tabulation scopes" begin
    f = (i,j) -> Float64(i+j)
    g = (value,i,j,k) -> value*(i+j+k)
    original = Base.remove_linenums!(quote
        result = zeros(2,3)
        for k in 1:2
            for i in 1:3
                load = a[1,i,2]
                factor = $f(i,1)
                product = load * factor
                other = $g(load,i,1,k)
                result[k,i] = product + other
            end
        end
        result
    end)
    buffers = Dict()
    tabulated,_ = GT.ast_tabulate(original;tabulated_buffers=buffers)
    tabulated = GT.ast_remove_dead_code(tabulated)
    @test haskey(buffers,:product)
    @test !haskey(buffers,:load)
    prepare,assemble = filter(GT.ast_is_loop,GT.ast_children(tabulated))
    @test GT.ast_loop_index(prepare) == :i
    @test GT.ast_loop_index(assemble) == :k
    @test array_cse_contains(prepare,:(a[1,i,2]))
    @test array_cse_contains(assemble,:(a[1,i,2]))
    a = PermutedDimsArray(reshape(collect(1.0:12.0),2,2,3),(1,3,2))
    evaluate = code -> Base.invokelatest(Core.eval(GT,:((a) -> $code)),a)
    @test evaluate(tabulated) == evaluate(original)
end

@testset "Tabulated arrays cover all uses of a value" begin
    # `phi` has a use in the table of products, in the same point loop (one point is
    # enough), and one in the element loop (all points are needed), in either order.
    f = (i,point) -> Float64(i+10point)
    table = :(products = phi*psi)
    element = :(scaled = weight*phi)
    for uses in ((element,table),(table,element))
        original = Base.remove_linenums!(quote
            result = zeros(2,2,2)
            for face in 1:2
                for point in 1:3
                    weight = $f(face,point)
                    for j in 1:2
                        psi = $f(j,point)
                        for i in 1:2
                            phi = $f(i,point)
                            $(first(uses))
                            $(last(uses))
                            result[i,j,face] += scaled + products
                        end
                    end
                end
            end
            result
        end)
        buffers = Dict()
        tabulated,_ = GT.ast_tabulate(original;tabulated_buffers=buffers)
        @test buffers[:phi] == (:i,:point)
        @test buffers[:products] == (:i,:j,:point)
        evaluate = code -> Base.invokelatest(Core.eval(GT,:(() -> $code)))
        @test evaluate(tabulated) == evaluate(original)
    end
end

@testset "Forward tabulated copies exposed by array CSE" begin
    original = Base.remove_linenums!(quote
        cache = alloc_zeros("cache",Float64,3)
        result = zeros(3)
        for i in 1:3
            load = a[1,i]
            masked = ifelse(false,2.0,zero(Float64))
            cache[i] = load + masked
        end
        for j in 1:3
            value = cache[j]
            result[j] = sizeof(value)
        end
        result
    end)
    forwarded,_ = GT.ast_array_cse(original;tabulated_buffers=Dict(:cache=>(:i,)))
    forwarded = GT.ast_remove_dead_code(forwarded)
    @test array_cse_contains(forwarded,:(convert(Float64,a[1,j])))
    @test !array_cse_contains(forwarded,:cache)
    a = reshape(Float32.(1:6),2,3)
    evaluate = code -> Base.invokelatest(Core.eval(GT,:((a) -> $code)),a)
    @test evaluate(forwarded) == evaluate(original)
end

@testset "Partial indexing requires a read-only source" begin
    sources,_ = GT.ast_partial_load_info(quote
        value = source[1,i]
        rolled_value = rolled[i,j]
        original = modified[1,i]
        modified[1,i] = original + 1
        escaped_value = escaped[1,i]
        consume(escaped)
        alias = other
        aliased_value = alias[1,i]
        other[1,i] = 2
        wrapper = view(backing,:,:)
        wrapped_value = wrapper[1,i]
        backing[1,i] = 3
        field = data.array
        field_value = field[1,i]
        data.array[1,i] = 4
        rebinding = original_backing
        nested_alias = view(rebinding,:,:)
        nested_alias[1,i] = 5
        rebinding = different_backing
        original_value = original_backing[1,i]
        readonly_wrapper = view(readonly_backing,:,:)
        readonly_value = readonly_wrapper[1,i]
    end)
    @test sources == Set([:source,:readonly_wrapper])
end

@testset "Array aliasing with fully indexed fills" begin
    original = Base.remove_linenums!(quote
        cache = zeros(Float64,8)
        result = 2.0
        for i in 1:8
            cache[i] = sin(i)
        end
        for j in 1:8
            result += sin(j)
        end
        result
    end)
    optimized = GT.ast_array_aliasing(original)
    evaluate = code -> Base.invokelatest(Core.eval(GT,:(() -> $code)))
    @test array_cse_contains(optimized, :(result += cache[j]))
    @test evaluate(optimized) == evaluate(original)
end

function check_array_cse(expr)
    original = Base.remove_linenums!(deepcopy(expr))
    optimized,_ = GT.ast_array_cse(original)
    evaluate = code -> Base.invokelatest(Core.eval(GT,:(() -> $code)))
    expected = evaluate(original)
    @test evaluate(optimized) == expected
    cleaned = GT.ast_remove_dead_code(GT.ast_topological_sort(optimized))
    @test evaluate(cleaned) == expected
    optimized
end

@testset "Array CSE dependency lifetimes" begin
    # A completed fill may be reused while its fixed quadrature index is in scope.
    valid = check_array_cse(quote
        cache = zeros(Float64,27)
        result = zeros(Float64,27)
        for q in 1:2
            for i in 1:27
                cache[i] = atan(i,q)
            end
            for j in 1:27
                value = atan(j,q)
                result[j] += value
            end
        end
        result
    end)
    @test array_cse_contains(valid,:(value = cache[j]))

    # Reusing the name q in a later loop must not revive the previous table.
    expired = check_array_cse(quote
        cache = zeros(Float64,27)
        result = zeros(Float64,27)
        for q in 1:2
            for i in 1:27
                cache[i] = atan(i,q)
            end
        end
        for q in 1:2
            for j in 1:27
                value = atan(j,q)
                result[j] += value
            end
        end
        result
    end)
    @test array_cse_contains(expired,:(value = atan(j,q)))

    # The same lifetime rule applies to scalar caches introduced by this pass.
    check_array_cse(quote
        result = zeros(Float64,27)
        for q in 1:2
            for i in 1:27
                first_value = atan(i,q)
                result[i] += first_value
            end
        end
        for q in 1:2
            for j in 1:27
                second_value = atan(j,q)
                result[j] += second_value
            end
        end
        result
    end)

    # Tables indexed by every dependency remain valid after their filling loops.
    complete = check_array_cse(quote
        cache = zeros(Float64,27)
        result = zeros(Float64,27)
        for i in 1:27
            cache[i] = sin(i)
        end
        for j in 1:27
            value = sin(j)
            result[j] = value
        end
        result
    end)
    @test array_cse_contains(complete,:(value = cache[j]))
end

@testset "Array CSE does not copy table loads" begin
    table,b = reshape(collect(1.0:10.0),5,2),collect(1.0:5.0)
    evaluate(code) = Base.invokelatest(Core.eval(GT,:((table,b) -> $code)),table,b) # GT.alloc_zeros
    count_allocations(node) = GT.ast_is_alloc(node) + (node isa Expr ? sum(count_allocations,node.args;init=0) : 0)
    # The value of the first loop over i is used again in the second one. A table load is
    # repeated; a computed value and a component of a computed vector are stored in new arrays.
    for (first_values,second_values,is_stored) in (
            ((:(p = table[i,point]),),(:(q = table[i,point]),),false),
            ((:(p = b[i]*point),),(:(q = b[i]*point),),true),
            ((:(v = SVector(b[i],b[i]*point)),:(p = v[2])),(:(w = SVector(b[i],b[i]*point)),:(q = w[2])),true))
        original = Base.remove_linenums!(quote
            x = zeros(Float64,5,3)
            y = zeros(Float64,5)
            for point in 1:2
                for j in 1:3
                    for i in 1:5
                        $(first_values...)
                        x[i,j] += p*j
                    end
                end
                for i in 1:5
                    $(second_values...)
                    y[i] += q
                end
            end
            (x,y)
        end)
        optimized,_ = GT.ast_array_cse(original)
        @test evaluate(optimized) == evaluate(original)
        @test (count_allocations(optimized) > count_allocations(original)) == is_stored
    end
end

@testset "Array CSE dimension order" begin
    for (ni,nj) in ((27,27),(13,17))
        optimized = check_array_cse(quote
            cache = zeros(Float64,$nj,$ni)
            result = zeros(Float64,$ni,$nj)
            for i in 1:$ni
                for j in 1:$nj
                    cache[j,i] = atan(i,j)
                end
            end
            for p in 1:$ni
                for q in 1:$nj
                    value = atan(p,q)
                    result[p,q] = value
                end
            end
            result
        end)
        @test array_cse_contains(optimized,:(value = cache[q,p]))
    end
end

# alloc_zeros = GT.alloc_zeros

# expr = quote
#     N = 20
#     Ni = 10
#     v2 = alloc_zeros("v2", Float64, N)
#     v = 0.0
#     for i in 1:Ni
#         v1 = f(i)
#         for k in 1:N
#             v2[k] = g(v1, s[k])
#         end
#         for j in 1:N
#             v3 = g(v1, s[j])
#             for k in 1:N
#                 v += v3 * v2[k]
#             end
#         end
#     end
# end

# expr = quote
#     N = 20
#     Ni = 10
#     v4 = alloc_zeros("v4", Float64, N)
#     v = 0.0
#     for i in 1:Ni
#         v1 = f1(i)
#         for k in 1:N
#             v2 = v1(s[k])
#             v3 = f3(v2)
#             v4[k] = f4(v3, v2)
#         end
#         for j in 1:N
#             v5 = v1(s[j])
#             v6 = f3(v5)
#             for k in 1:N
#                 v += v6 * v4[k]
#             end
#         end
#     end
# end

# expr = quote
#     N = 30
#     n1 = 10
#     n2 = 20
#     same_range_cache = alloc_zeros("same_range_cache", Float64, n1)
#     v = 0.0
#     for i in 1:n1
#         same_range_cache[i] = g(1.0, s[i])
#     end
#     for i in 1:n2
#         v += h(i)
#     end
#     for i in 1:n1
#         v += g(1.0, s[i])
#     end
# end


# expr = quote
#     N = 30
#     n1 = 10
#     n2 = 20
#     different_range_cache = alloc_zeros("different_range_cache", Float64, n2)
#     v = 0.0
#     for i in 1:n1
#         v += h(i)
#     end
#     for i in 1:n2
#         different_range_cache[i] = g(1.0, s[i])
#     end
#     for i in 1:n1
#         v += g(1.0, s[i])
#     end
# end
# expr = MacroTools.striplines(expr)
# new_expr, _ = GT.ast_array_cse(expr)
# new_expr = (new_expr) |> GT.ast_topological_sort |> GT.ast_remove_dead_code
# new_expr



@testset "Constant folding of masked entries" begin
    fold(ex) = GT.ast_constant_folding(Base.remove_linenums!(ex))
    # Field and component masks of tensor_lagrange_entries with literal loop indices.
    @test fold(:(ifelse((1 == 1) & (1 == 1) & (1 == 2), g[1], zero(g[1])))) == :(zero(g[1]))
    @test fold(:(ifelse((1 == 1) & (2 == 2) & (3 == 3), g[1], zero(g[1])))) == :(g[1])
    # A runtime face-around mask remains.
    @test fold(:(ifelse((s == t[f]) & (1 == 1) & (2 == 2), g[1], zero(g[1])))) ==
        :(ifelse(s == t[f], g[1], zero(g[1])))
    @test fold(:((s == t[f]) & (1 == 2))) == false
    # Zero numerators and entries of zero arrays.
    @test fold(:(zero(a) / 2)) == :(zero(a / 2))
    @test fold(:(zero(a)[2])) == :(zero(a[2]))
    @test fold(:(x / zero(a))) == :(x / zero(a))
    # Unary functions that map zero to zero keep the type of their result.
    @test fold(:(real(c * zero(a)))) == :(zero(real(c * a)))
    @test fold(:(imag(zero(a)))) == :(zero(imag(a)))
    @test fold(:(conj(zero(a)))) == :(zero(conj(a)))
    @test fold(:(float(zero(a)))) == :(zero(float(a)))
    @test fold(:(real(a))) == :(real(a))
end

@testset "Lifted definitions" begin
    # A name bound twice (bindings of one expansion used twice) gets a new number per
    # definition, so that the next definition does not reuse it.
    ex = Base.remove_linenums!(:(begin
        t = f(x)
        t = f(x)
        s = g(x)
        t + s
    end))
    lifted = GT.ast_lift_blocks(ex)
    @test lifted == Base.remove_linenums!(:(begin
        tensor_factor_1 = f(x)
        tensor_factor_2 = f(x)
        tensor_factor_3 = g(x)
        tensor_factor_2 + tensor_factor_3
    end))
end

@testset "Element blocks merge only with equal allocations" begin
    # The same increments in blocks of different dimensions or element types: only the
    # blocks allocated alike are merged.
    ast = Base.remove_linenums!(quote
        b1 = alloc_zeros(s1,Float64,2,2)
        b2 = alloc_zeros(s2,Float64,3,3)
        b3 = alloc_zeros(s3,Float64,2,2)
        b4 = alloc_zeros(s4,ComplexF64,2,2)
        for e in 1:n
            fill!(b1,0.0); fill!(b2,0.0); fill!(b3,0.0); fill!(b4,0.0)
            b1[1,1] += v; b2[1,1] += v; b3[1,1] += v; b4[1,1] += v
            GT.contribute_element!(alloc,b1,1,1,e)
            GT.contribute_element!(alloc,b2,1,2,e)
            GT.contribute_element!(alloc,b3,2,1,e)
            GT.contribute_element!(alloc,b4,2,2,e)
        end
    end)
    reduced,n = GT.ast_reduce_element_blocks(ast)
    @test n == 1
    contributed = Symbol[]
    collect_blocks(node) = node isa Expr && (node.head === :call &&
        node.args[1] == :(GT.contribute_element!) ? push!(contributed,node.args[3]) :
        foreach(collect_blocks,node.args))
    collect_blocks(reduced)
    @test contributed == [:b1,:b2,:b1,:b4]
end

end # module


# =============================================================================
# End of existing tests. AI-generated initialization code motion tests follow.
# =============================================================================

module InitializationCodeMotionTests

using Test
import GalerkinToolkit as GT

@testset "Assembly preparation lifetimes" begin
    fixed_calls = Ref(0)
    refresh_calls = Ref(0)
    prepare = values -> (fixed_calls[] += 1; 2 .* values)
    refresh = (parameter,values) -> (refresh_calls[] += 1; values .* parameter[])
    expr = :((values,) -> ((parameter,) -> (alloc -> begin
        make_fixed = $prepare
        fixed = make_fixed(values)
        dynamic = ($refresh)(parameter,first((fixed,)))
        T = Float64
        buffer = alloc_zeros("buffer",T,2)
        scratch = alloc_zeros("scratch",eltype(dynamic),2)
        fill!(buffer,zero(T))
        for i in 1:2
            scratch[i] = dynamic[i]
            buffer[i] += scratch[i]
        end
        copyto!(alloc,buffer)
        nothing
    end)))
    staged = GT.ast_initialization_code_motion(expr)
    params = GT.evaluate(staged,([1.0,2.0],))
    @test fixed_calls[] == 1
    @test refresh_calls[] == 0
    parameter = Ref(3.0)
    kernel = Base.invokelatest(params,parameter)
    @test refresh_calls[] == 1
    output = zeros(2)
    Base.invokelatest(kernel,output)
    @test output == [6,12]
    output .= -1
    Base.invokelatest(kernel,output)
    @test output == [6,12]
    @test fixed_calls[] == 1
    @test refresh_calls[] == 1

    parameter[] = 4
    updated = Base.invokelatest(params,parameter)
    @test refresh_calls[] == 2
    @test getfield(updated,:buffer) === getfield(kernel,:buffer)
    Base.invokelatest(updated,output)
    @test output == [8,16]

    other_params = GT.evaluate(staged,([3.0,5.0],))
    other = Base.invokelatest(other_params,parameter)
    @test fixed_calls[] == 2
    @test getfield(other,:buffer) !== getfield(kernel,:buffer)
    Base.invokelatest(other,output)
    @test output == [24,40]
    Base.invokelatest(kernel,output)
    @test output == [6,12]
end

@testset "Explicit buffer resets and mutable reads" begin
    expr = :(() -> (() -> (output -> begin
        buffer = zeros(Float64,1)
        alias = buffer
        fill!(alias,0.0)
        before = sum(alias)
        buffer[1] += 1
        output[1] = before+buffer[1]
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(expr),())
    kernel = Base.invokelatest(params)
    buffer = getfield(kernel,:buffer)
    output = zeros(1)
    for _ in 1:3
        Base.invokelatest(kernel,output)
        @test output == [1]
        @test getfield(kernel,:buffer) === buffer
    end

    reads = :((input,) -> (() -> (output -> begin
        alias = input
        total = sum(alias)
        for i in 1:1
            alias[i] += 1
        end
        output[1] = total
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(reads),([1.0],))
    kernel = Base.invokelatest(params)
    Base.invokelatest(kernel,output)
    @test output == [1]
    Base.invokelatest(kernel,output)
    @test output == [2]

    calls = Ref(0)
    unknown = () -> (calls[] += 1)
    preparation_calls = Ref(0)
    prepare = input -> (preparation_calls[] += 1; input .+ 10)
    effect = :((input,) -> (() -> (output -> begin
        ($unknown)()
        fixed = ($prepare)(input)
        output[1] = first(fixed)
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(effect),([3.0],))
    @test calls[] == 0
    @test preparation_calls[] == 1
    kernel = Base.invokelatest(params)
    Base.invokelatest(kernel,output)
    Base.invokelatest(kernel,output)
    @test calls[] == 2
    @test preparation_calls[] == 1
    @test output == [13]

    # Calls used as statements can mutate their arguments without a ! suffix.
    change = input -> (input[1] += 1; nothing)
    mutation = :((input,) -> (() -> (output -> begin
        before = sum(input)
        ($change)(input)
        after = sum(input)
        output[1] = before+after
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(mutation),([1.0],))
    kernel = Base.invokelatest(params)
    Base.invokelatest(kernel,output)
    @test output == [3]
    Base.invokelatest(kernel,output)
    @test output == [5]

    # A compiler pass may assign a template mutator's returned value.
    assigned_effect = :((input,) -> (() -> (output -> begin
        update = setindex!
        before = sum(input)
        changed = update(input,4.0,1)
        after = sum(changed)
        output[1] = before+after
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(assigned_effect),([1.0],))
    kernel = Base.invokelatest(params)
    Base.invokelatest(kernel,output)
    @test output == [5]
    Base.invokelatest(kernel,output)
    @test output == [8]

    copies = Ref(0)
    fresh_copy = input -> (copies[] += 1; copy(input))
    fresh = :((input,) -> (() -> (output -> begin
        values = ($fresh_copy)(input)
        values[1] += 1
        output[1] = values[1]
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(fresh),([1.0],))
    @test copies[] == 0
    kernel = Base.invokelatest(params)
    Base.invokelatest(kernel,output)
    @test output == [2]
    Base.invokelatest(kernel,output)
    @test output == [2]
    @test copies[] == 2
end

@testset "Intermediate buffers are overwritten without implicit resets" begin
    expr = :((input,) -> ((scale,) -> (output -> begin
        buffer = alloc_zeros("scratch",Float64,3)
        for i in 1:2
            buffer[i] = input[i]*scale
        end
        copyto!(output,1,buffer,1,2)
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(expr),([1.0,2.0],))
    kernel = Base.invokelatest(params,2.0)
    buffer = getfield(kernel,:buffer)
    fill!(buffer,NaN)
    buffer[3] = 17
    output = zeros(2)
    Base.invokelatest(kernel,output)
    @test output == [2,4]
    @test buffer[3] == 17
    buffer[1] = NaN
    buffer[2] = NaN
    updated = Base.invokelatest(params,3.0)
    @test getfield(updated,:buffer) === buffer
    Base.invokelatest(updated,output)
    @test output == [3,6]
    @test buffer[3] == 17
end

@testset "Element-independent tables are filled in the initialization" begin
    fixed_calls,refresh_calls = Ref(0),Ref(0)
    fixed = x -> (fixed_calls[] += 1; 2x)
    dynamic = (x,s) -> (refresh_calls[] += 1; x*s)
    expr = :((input,) -> ((scale,) -> (output -> begin
        T = Float64
        table = alloc_zeros("table",T,2,3)
        row = alloc_zeros("row",T,3)
        scaled = alloc_zeros("scaled",typeof(scale),3)
        for j in 1:3
            row[j] = ($fixed)(input[j])
            for i in 1:2
                table[i,j] = row[j]*i
            end
        end
        for j in 1:3
            scaled[j] = ($dynamic)(input[j],scale)
        end
        for k in 1:3
            output[k] = table[2,k]+scaled[k]
        end
        nothing
    end)))
    staged = GT.ast_initialization_code_motion(expr)
    params = GT.evaluate(staged,([1.0,2.0,3.0],))
    @test fixed_calls[] == 3
    @test refresh_calls[] == 0
    kernel = Base.invokelatest(params,2.0)
    @test refresh_calls[] == 3
    output = zeros(3)
    for _ in 1:2
        Base.invokelatest(kernel,output)
        @test output == [6,12,18]
    end
    @test (fixed_calls[],refresh_calls[]) == (3,3)
    # The parameter table keeps its storage; its type is fixed by the first refresh.
    updated = Base.invokelatest(params,3.0)
    @test refresh_calls[] == 6
    @test getfield(updated,:table) === getfield(kernel,:table)
    @test getfield(updated,:scaled) === getfield(kernel,:scaled)
    Base.invokelatest(updated,output)
    @test output == [7,14,21]
    @test_throws TypeError Base.invokelatest(params,1.0f0)
    @test fixed_calls[] == 3

    # Loops that read element data, or whose arrays are used otherwise later on,
    # stay in the kernel.
    kept_calls = Ref(0)
    kept = x -> (kept_calls[] += 1; x)
    for body in (
            :(for j in 1:2; buffer[j] = ($kept)(output[j]); end),
            :(for j in 1:2; buffer[j] = ($kept)(input[j]); end; buffer[1] = 0.0),
            :(for j in 1:2; buffer[j] = ($kept)(input[j]); end; fill!(buffer,1.0)))
        expr = :((input,) -> (() -> (output -> begin
            buffer = alloc_zeros("buffer",Float64,2)
            $body
            output[1] = buffer[2]
        end)))
        kept_calls[] = 0
        kernel = Base.invokelatest(GT.evaluate(GT.ast_initialization_code_motion(expr),([1.0,2.0],)))
        @test kept_calls[] == 0
        Base.invokelatest(kernel,[3.0,4.0])
        @test kept_calls[] == 2
    end
end

@testset "Assembly initialization guards" begin
    calls = Ref(0)
    prepare = input -> (calls[] += 1; [first(input)])
    expr = :((input,) -> (() -> (output -> begin
        if length(input) == 0
            return
        end
        sample = ($prepare)(input)
        output[1] = first(sample)
    end)))
    staged = GT.ast_initialization_code_motion(expr)
    params = GT.evaluate(staged,(Float64[],))
    kernel = Base.invokelatest(params)
    output = [7.0]
    Base.invokelatest(kernel,output)
    @test calls[] == 0
    @test output == [7]
    params = GT.evaluate(staged,([3.0],))
    @test calls[] == 1
    Base.invokelatest(Base.invokelatest(params),output)
    @test output == [3]

    dynamic_guard = :((input,) -> ((parameter,) -> (output -> begin
        if length(parameter) == 0
            return
        end
        sample = ($prepare)(input)
        output[1] = first(sample)+first(parameter)
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(dynamic_guard),([4.0],))
    @test calls[] == 1
    kernel = Base.invokelatest(params,Float64[])
    Base.invokelatest(kernel,output)
    @test calls[] == 1
    @test output == [3]
    kernel = Base.invokelatest(params,[2.0])
    @test calls[] == 2
    Base.invokelatest(kernel,output)
    @test output == [6]
end

@testset "Custom assigned calls are pure expressions" begin
    calls = Ref(0)
    prepare = input -> (calls[] += 1; input .+ 1)
    expr = :((config,input) -> ((operation,) -> (output -> begin
        fixed = config.prepare(input)
        updated = operation(fixed)
        copyto!(output,updated)
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(expr),((;prepare),[1.0,2.0]))
    @test calls[] == 1
    output = zeros(2)
    kernel = Base.invokelatest(params,input -> 2 .* input)
    Base.invokelatest(kernel,output)
    @test output == [4,6]
    kernel = Base.invokelatest(params,input -> 3 .* input)
    Base.invokelatest(kernel,output)
    @test output == [6,9]
    @test calls[] == 1
end

@testset "Element range assembly" begin
    original = :((input,other) -> begin
        (scale,) -> begin
            alloc -> begin
                for face in 1:length(input)
                    for point in 1:2
                        input[face] += scale*point
                    end
                    GT.contribute!(alloc,input[face],input[face],1)
                    GT.contribute_element!(alloc,input[face],1,1,face,2,1)
                    GT.contribute_element_block!(alloc,input[face],face,0,2,2)
                    GT.contribute!(other,input[face],input[face],1)
                    contribute!(alloc,input[face],input[face],1)
                end
            end
        end
    end)
    expected_kernel = :((alloc,worker) -> begin
        for face in GT.assembly_element_range(worker)
            for point in 1:2
                input[face] += scale*point
            end
            GT.contribute_atomic!(alloc,input[face],input[face],1)
            GT.contribute_element_atomic!(alloc,input[face],1,1,face,2,1)
            GT.contribute_element_block_atomic!(alloc,input[face],face,0,2,2)
            GT.contribute!(other,input[face],input[face],1)
            contribute!(alloc,input[face],input[face],1)
        end
    end)
    expected = Expr(:(->),Expr(:tuple,:input,:other),
        Expr(:(->),Expr(:tuple,:scale),expected_kernel))
    function normalize_worker(expr)
        parameters = last(expr.args)
        kernel = last(parameters.args)
        worker = last(first(kernel.args).args)
        visit(node) = node === worker ? :worker :
            node isa Expr ? Expr(node.head,map(visit,node.args)...) : node
        Base.remove_linenums!(visit(expr))
    end
    original_copy = deepcopy(original)
    ranged = GT.ast_element_range_assembly(original,:face)
    @test isequal(normalize_worker(ranged),Base.remove_linenums!(deepcopy(expected)))
    @test isequal(original,original_copy)
end

@testset "Allocation names may be shadowed by parameters" begin
    calls = Ref(0)
    make_values = () -> (calls[] += 1; [1.0])
    expr = :(() -> ((zeros,) -> (output -> begin
        scratch = zeros()
        scratch[1] += 1
        output[1] = scratch[1]
    end)))
    params = GT.evaluate(GT.ast_initialization_code_motion(expr),())
    kernel = Base.invokelatest(params,make_values)
    @test calls[] == 0
    output = zeros(1)
    Base.invokelatest(kernel,output)
    @test output == [2]
    Base.invokelatest(kernel,output)
    @test output == [2]
    @test calls[] == 2
end

end # module InitializationCodeMotionTests

# End of AI-generated initialization code motion tests.

module FlattenDefinitionTests

using Test
import GalerkinToolkit as GT

@testset "Flatten preserves definitions across statements and loops" begin
    evaluate = code -> Base.invokelatest(Core.eval(@__MODULE__,:(() -> $code)))
    for scalar_type in (Float32,Float64), type_expr in (nameof(scalar_type),scalar_type)
        original = Base.remove_linenums!(quote
            T = $type_expr
            N = 3
            result = zeros(T,N)
            for i in 1:N
                S = T
                value = S(i)
                for j in 1:2
                    result[i] += value
                end
            end
            return result
        end)
        flattened,_ = GT.ast_flatten(original)
        @test evaluate(flattened) == evaluate(original)
        @test eltype(evaluate(flattened)) === scalar_type
    end

    # Copy assignments must keep their value when their source is reassigned.
    original = Base.remove_linenums!(quote
        source = 2
        saved = source
        source = 5
        result = zeros(Int,2)
        result[1] = saved
        result[2] = source
        return result
    end)
    flattened,_ = GT.ast_flatten(original)
    @test evaluate(flattened) == evaluate(original) == [2,5]
end

end # module FlattenDefinitionTests

module PartialArrayUnrollTests

using Test
import GalerkinToolkit as GT

@testset "Loop unrolling honors explicit exclusions" begin
    original = Base.remove_linenums!(quote
        for q in 1:2
            values[q] = q
        end
    end)
    optimized = GT.ast_loop_unroll(original, Set([:q]))
    @test any(node -> GT.ast_is_loop(node) && GT.ast_loop_index(node) == :q,
        GT.ast_children(optimized))
end

@testset "Partial array unrolling preserves dimension order" begin
    evaluate = code -> Base.invokelatest(Core.eval(@__MODULE__,:(() -> $code)))
    for (nj,nk) in ((1,3),(2,3))
        original = Base.remove_linenums!(quote
            n = 11
            cache = zeros(Float64,n,$nj,$nk)
            total = 0.0
            for j in 1:$nj
                for k in 1:$nk
                    for i in 1:n
                        cache[i,j,k] = 100i+10j+k
                    end
                end
            end
            for j in 1:$nj
                for k in 1:$nk
                    for i in 1:n
                        total += cache[i,j,k]
                    end
                end
            end
            return total
        end)
        optimized = GT.ast_array_unroll(GT.ast_loop_unroll(original))
        @test evaluate(optimized) == evaluate(original)
    end
end

end # module PartialArrayUnrollTests

module NodeLoopTests

using Test
import GalerkinToolkit as GT

evaluate(code) = Base.invokelatest(Core.eval(@__MODULE__,:(() -> $code)))
count_nodes(f,node) = f(node) + (node isa Expr ? sum(child -> count_nodes(f,child),node.args;init=0) : 0)
count_loops(node) = count_nodes(GT.ast_is_loop,node)
count_allocations(node) = count_nodes(GT.ast_is_alloc,node)

# Two loops over 1:n (literal) with the given bodies, and statements between them.
two_loops(first_body,second_body;between=:(c = 2.0),n=12) = Base.remove_linenums!(quote
    a = zeros(Float64,$n)
    b = collect(1.0:$n)
    x = zeros(Float64,$n)
    y = zeros(Float64,$n)
    for i in 1:$n
        $first_body
    end
    $between
    for i in 1:$n
        $second_body
    end
    (x,y)
end)

@testset "Loop fusion" begin
    fill_array = quote
        a[i] = 3.0*b[i]
        x[i] += a[i]
    end
    for (code,nloops) in (
            (two_loops(fill_array,:(y[i] += c*a[i])), 1),
            (two_loops(fill_array,:(y[i] = a[i] + c);between=:(c = b[2])), 1),
            (two_loops(fill_array,:(y[i] = b[i] + c)), 2), # possible, but saves no array
            (two_loops(fill_array,:(y[i] += c*a[13-i])), 2), # reads another iteration
            (two_loops(fill_array,:(y[i] += c*sum(a))), 2), # reads the whole array
            (two_loops(fill_array,:(b[13-i] = c*a[i])), 2), # writes what the first loop reads
            (two_loops(:(fill!(a,b[i])),:(y[i] += c*a[i])), 2), # a call writes the array
            (two_loops(fill_array,:(y[i] = c*a[i]);between=:(c = a[2])), 2), # c depends on the first loop
            (two_loops(fill_array,:(y[i] += c*a[i]);between=:(a[1] = c = 2.0)), 2))
        fused = GT.ast_fuse_loops(code)
        @test count_loops(fused) == nloops
        @test evaluate(fused) == evaluate(code)
    end
    # Loops of different length, and both levels of a nest.
    code = Base.remove_linenums!(quote
        a = zeros(Float64,3,4)
        x = zeros(Float64,3,4)
        for j in 1:4
            for i in 1:3
                a[i,j] = i+10j
            end
        end
        for j in 1:4
            d = 2j
            for i in 1:3
                x[i,j] = d*a[i,j]
            end
            for i in 1:2
                x[i,j] += a[i,j]
            end
        end
        x
    end)
    fused = GT.ast_fuse_loops(code)
    @test count_loops(fused) == 3
    @test evaluate(fused) == evaluate(code)
end

@testset "Unrolling of the node loops" begin
    n,m = GT.MAX_UNROLL_SIZE,GT.MAX_UNROLL_SIZE+1
    code = Base.remove_linenums!(quote
        nelements = 2
        table = zeros(Float64,$n)
        total = 0.0
        for i in 1:$n
            table[i] = i
        end
        for element in 1:nelements
            for point in 1:2
                for j in 1:$n
                    s = table[j]*point
                    for i in 1:2
                        t = s+i
                        total += element*t
                    end
                end
                for j in 1:2
                    for i in 1:$m
                        total += i*j
                    end
                end
            end
        end
        total
    end)
    unrolled = GT.ast_loop_unroll(code,(:point,);element=:element)
    # Left: the table, element, point, and the short loop with the long loop inside.
    @test count_loops(unrolled) == 5
    @test count_nodes(node -> GT.ast_is_incremental(node),unrolled) == 2n+1
    @test evaluate(unrolled) == evaluate(code)
    @test count_loops(GT.ast_loop_unroll(code,();element=:element)) == 5 # point contains a long loop
end

@testset "Arrays of the node loops as scalars" begin
    finalize = code -> GT.ast_finalize_node_loops(code,:element,(:point,))
    form(body,n) = Base.remove_linenums!(quote
        nelements = 2
        total = 0.0
        other = 0.0
        a = zeros(Float64,$n)
        for element in 1:nelements
            for point in 1:3
                $body
            end
        end
        (total,other)
    end)
    for n in (3,20) # unrolled or not
        # Written and read in the same iteration (after fusion).
        code = form(:(begin
            for i in 1:$n
                a[i] = i*point
                total += a[i]
            end
            for i in 1:$n
                v = a[i]
                other += element*v
            end
        end),n)
        final = finalize(code)
        @test count_allocations(final) == 0
        @test evaluate(final) == evaluate(code)
        # Read before it is written: the values of the previous point.
        code = form(:(for i in 1:$n
            total += a[i]
            a[i] = i*point
        end),n)
        replaced = GT.ast_array_unroll(GT.ast_loop_unroll(code,(:point,);element=:element))
        @test count_allocations(replaced) == 1
        @test evaluate(replaced) == evaluate(code)
        # Used as a whole.
        code = form(:(begin
            for i in 1:$n
                a[i] = i*point
            end
            total += sum(a)
        end),n)
        final = finalize(code)
        @test count_allocations(final) == 1
        @test evaluate(final) == evaluate(code)
        # An entry written twice: v keeps the first value.
        code = form(:(for i in 1:$n
            a[i] = i*point
            v = a[i]
            a[i] = 100.0
            total += v+a[i]
        end),n)
        final = finalize(code)
        @test count_allocations(final) == 0
        @test evaluate(final) == evaluate(code)
    end
end

end # module NodeLoopTests
