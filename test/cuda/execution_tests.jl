module CUDAAssemblyExecutionTests

using Test, CUDA, LinearAlgebra, SparseArrays, StaticArrays
import ForwardDiff
import GalerkinToolkit as GT

const Ext = Base.get_extension(GT,:GalerkinToolkitCUDAExt)
const CuSparseCSC = Ext.CuSparseMatrixCSC
const assembly_method = (;matrix=GT.element_csc_assembly())
CUDA.allowscalar(false)

@testset "Generated CUDA CG matrix assembly" begin
    @test GT.CUDAExecution().threads == 128
    @test GT.CUDAExecution().opt_level == 3
    @test GT.CUDAExecution().fastmath
    @test_throws ArgumentError GT.CUDAExecution(threads=0)
    @test_throws ArgumentError GT.CUDAExecution(opt_level=-1)
    @test_throws ArgumentError GT.CUDAExecution(opt_level=4)
    for (dim,simplexify) in ((1,false),(2,false),(2,true),(3,false),(3,true)), k in 1:3
        mesh = GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2dim),ntuple(_->2,dim);simplexify)
        mesh = GT.replace_node_coordinates(mesh,
            [SVector{dim}(ntuple(i->1.2x[i]+0.1(sum(x)-x[i]),dim)) for x in GT.node_coordinates(mesh)])
        omega = GT.interior(mesh)
        V = GT.lagrange_space(omega,k)
        measure = GT.measure(omega,2k)
        a = (u,v)->GT.∫(x->dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure)
        expected = GT.assemble_matrix(a,Float64,V,V;assembly_method)
        A,cache = GT.assemble_matrix(a,Float64,V,V;
            execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
        @test A isa CuSparseCSC
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
        values = nonzeros(A)
        runner = only(cache.loops)
        data = runner.data
        @test isbitstype(typeof(CUDA.cudaconvert(data)))
        @test GT.element_csc_matrix_storage(cache.alloc.allocation).nzval === values
        for _ in 1:2
            @test GT.update_matrix!(A,cache;parameters=()) === A
            @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
            @test runner.data === data
            @test nonzeros(A) === values
        end
    end
end

@testset "Generated CUDA complex matrix assembly" begin
    # At order 3 the form has no mass term: with it, the generated kernel keeps an
    # n_dofs x n_dofs x n_points table per thread, which does not fit (real types too; the
    # real CG tests above use the gradient term alone at every order).
    for (simplexify,k) in ((true,1),(true,2),(true,3),(false,3)), T in (ComplexF32,ComplexF64)
        mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify)
        omega = GT.interior(mesh)
        V = GT.lagrange_space(omega,k)
        measure = GT.measure(omega,2k)
        a = k <= 2 ?
            (u,v)->GT.∫(x->(2-1im)*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x))+
                (0.5+3im)*u(x)*v(x),measure) :
            (u,v)->GT.∫(x->(2-1im)*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure)
        expected = GT.assemble_matrix(a,ComplexF64,V,V;assembly_method)
        A,cache = GT.assemble_matrix(a,T,V,V;execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
        @test A isa CuSparseCSC{T}
        rtol = T === ComplexF32 ? 1e-5 : 2e-11
        @test SparseMatrixCSC(A) ≈ expected rtol=rtol
        @test GT.update_matrix!(A,cache;parameters=()) === A
        @test SparseMatrixCSC(A) ≈ expected rtol=rtol
    end
end

# Dual parameters give the matrix and its derivatives: d/dκ (κK + cM) = K, d/dc = M.
# Order 1: with the mass term, the per-thread [dof,dof,point] table of order 2 hexahedra
# (27^3 duals, 472 KiB) does not fit (see the complex test above).
@testset "Generated CUDA matrix derivatives with dual numbers" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,1)
    measure = GT.measure(omega,2)
    gradient = ForwardDiff.gradient
    K = GT.assemble_matrix((u,v)->GT.∫(x->dot(gradient(u,x),gradient(v,x)),measure),Float64,V,V)
    M = GT.assemble_matrix((u,v)->GT.∫(x->u(x)*v(x),measure),Float64,V,V)
    D = ForwardDiff.Dual{Nothing,Float64,2}
    κ,c = D(2.0,ForwardDiff.Partials((1.0,0.0))),D(0.5,ForwardDiff.Partials((0.0,1.0)))
    a = (u,v)->GT.∫(x->κ*dot(gradient(u,x),gradient(v,x))+c*u(x)*v(x),measure)
    A,cache = GT.assemble_matrix(a,D,V,V;parameters=(κ,c),execution=GT.CUDAExecution(),
        assembly_method,reuse=Val(true))
    B = SparseMatrixCSC(A)
    @test ForwardDiff.value.(B) ≈ 2K+0.5M rtol=2e-11
    @test ForwardDiff.partials.(B,1) ≈ K rtol=2e-11
    @test ForwardDiff.partials.(B,2) ≈ M rtol=2e-11
    GT.update_matrix!(A,cache;parameters=(D(3.0,ForwardDiff.Partials((1.0,0.0))),c))
    B = SparseMatrixCSC(A)
    @test ForwardDiff.value.(B) ≈ 3K+0.5M rtol=2e-11
    @test ForwardDiff.partials.(B,1) ≈ K rtol=2e-11
end

# A user style for a supported type, as a user would write it (see atomic_tests.jl).
struct SplitComplexAdd <: GT.AtomicAddStyle end
Base.@propagate_inbounds function GT.atomic_add!(::SplitComplexAdd,a,i,v)
    parts = reinterpret(real(eltype(a)),a)
    GT.Atomix.@atomic :monotonic parts[2i-1] += real(v)
    GT.Atomix.@atomic :monotonic parts[2i] += imag(v)
    nothing
end

function custom_style_assembly(a,::Type{T},V,expected,rtol) where T
    A,cache = GT.assemble_matrix(a,T,V,V;execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
    @test SparseMatrixCSC(A) ≈ expected rtol=rtol
    GT.update_matrix!(A,cache)
    @test SparseMatrixCSC(A) ≈ expected rtol=rtol
end

# The generated kernel scatters with a style given to a supported type; the override is
# global, so it is removed again. Order 1: the mass term's per-thread table of order 2
# hexahedra does not fit on GPUs with less memory (315 KiB per thread for ComplexF32).
@testset "Generated CUDA assembly with a custom atomic style" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,1)
    measure = GT.measure(omega,2)
    a = (u,v)->GT.∫(x->(2-1im)*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x))+
        (0.5+3im)*u(x)*v(x),measure)
    expected = GT.assemble_matrix(a,ComplexF64,V,V;assembly_method)
    for (T,S,rtol) in ((ComplexF32,GT.CASAtomicAdd,1e-5),(ComplexF64,SplitComplexAdd,2e-11))
        @eval GT.atomic_add_style(::Type{$T}) = $S()
        try
            Base.invokelatest(custom_style_assembly,a,T,V,expected,rtol)
        finally
            Base.delete_method(which(GT.atomic_add_style,(Type{T},)))
        end
    end
end

# An atomic_add! method for the element type (the general way): device code, the real and
# imaginary parts as two Atomix additions. Removed again at the end.
function direct_overload_assembly(a,V,expected)
    A = GT.assemble_matrix(a,ComplexF64,V,V;execution=GT.CUDAExecution(),assembly_method)
    @test SparseMatrixCSC(A) ≈ expected rtol=2e-11
end

# Without an atomic addition for the element type, the generated kernel does not compile.
function failed_assembly(a,V)
    try
        GT.assemble_matrix(a,ComplexF32,V,V;execution=GT.CUDAExecution(),assembly_method)
        nothing
    catch e
        e
    end
end

@testset "Generated CUDA assembly with an atomic_add! method of the element type" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,1)
    measure = GT.measure(omega,2)
    a = (u,v)->GT.∫(x->(2-1im)*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x))+
        (0.5+3im)*u(x)*v(x),measure)
    expected = GT.assemble_matrix(a,ComplexF64,V,V;assembly_method)
    @eval Base.@propagate_inbounds function GT.atomic_add!(a::AbstractArray{ComplexF64},i,v)
        parts = reinterpret(Float64,a)
        GT.Atomix.@atomic :monotonic parts[2i-1] += real(v)
        GT.Atomix.@atomic :monotonic parts[2i] += imag(v)
        nothing
    end
    try
        Base.invokelatest(direct_overload_assembly,a,V,expected)
    finally
        Base.delete_method(which(GT.atomic_add!,(AbstractArray{ComplexF64},Any,Any)))
    end
    @eval GT.atomic_add_style(::Type{ComplexF32}) = GT.NoAtomicAdd()
    try
        err = Base.invokelatest(failed_assembly,a,V)
        @test err !== nothing
        @test occursin("atomic_add!",sprint(showerror,err))
    finally
        Base.delete_method(which(GT.atomic_add_style,(Type{ComplexF32},)))
    end
end

# Generated names are numbered per code generation, so a repeated assembly reuses the
# compiled host code (GT.EVALUATED_EXPRS) and with it the compiled kernel.
@testset "Repeated CUDA code generation reuses compiled code" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,1)
    Vv = GT.lagrange_space(omega,1;tensor_size=Val((3,)))
    measure = GT.measure(omega,2)
    a_scalar = (u,v)->GT.∫(x->dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure)
    a_vector = (u,v)->GT.∫(x->dot(ForwardDiff.jacobian(u,x),ForwardDiff.jacobian(v,x)),measure)
    for (a,U) in ((a_scalar,V),(a_vector,Vv))
        expected = GT.assemble_matrix(a,Float64,U,U;assembly_method)
        A = GT.assemble_matrix(a,Float64,U,U;execution=GT.CUDAExecution(),assembly_method)
        n = length(GT.EVALUATED_EXPRS)
        B = GT.assemble_matrix(a,Float64,U,U;execution=GT.CUDAExecution(),assembly_method)
        @test length(GT.EVALUATED_EXPRS) == n
        @test SparseMatrixCSC(B) ≈ expected rtol=2e-11 atol=1e-12
    end
end

@testset "Generated CUDA parameters, overlapping subsets and constrained DOFs" begin
    for k in (1,2),dirichlet in (false,true)
        mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
        omega = GT.interior(mesh)
        GT.group_faces(mesh,3)["CUDA generated subset"] = Int32[27,2]
        subset = GT.interior(mesh;group_names=["CUDA generated subset"])
        V = dirichlet ? GT.lagrange_space(omega,k;dirichlet_boundary=GT.boundary(mesh)) :
            GT.lagrange_space(omega,k)
        full_measure,subset_measure = GT.measure(omega,2k),GT.measure(subset,2k)
        scale = 1.25
        a = (u,v)->GT.∫(x->scale*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),full_measure)+
                  GT.∫(x->scale*u(x)*v(x),subset_measure)
        expected = GT.assemble_matrix(a,Float64,V,V;parameters=(scale,),
            reuse=Val(false),assembly_method)
        execution = GT.CUDAExecution(threads=64)
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution,assembly_method,parameters=(scale,),reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
        @test length(cache.loops) == 2
        @test cache.execution === execution
        output = nonzeros(A)
        inputs = map(r->r.data,cache.loops)
        for factor in (3.0,0.0,1.0)
            @test GT.update_matrix!(A,cache;parameters=(factor,)) === A
            @test SparseMatrixCSC(A) ≈ (factor/scale)*expected rtol=2e-11 atol=1e-12
            @test all(r.data === data for (r,data) in zip(cache.loops,inputs))
            @test nonzeros(A) === output
        end
        before = Array(nonzeros(A))
        @test_throws ArgumentError GT.update_matrix!(A,cache;parameters=([2.0],))
        @test_throws ArgumentError GT.update_matrix!(A,cache;parameters=())
        @test_throws ArgumentError GT.update_matrix!(A,cache;parameters=(2.0,3.0))
        @test Array(nonzeros(A)) == before
        other = copy(A)
        @test GT.update_matrix!(other,cache;parameters=(2.0,)) === other
        @test SparseMatrixCSC(other) ≈ (2/scale)*expected rtol=2e-11 atol=1e-12
        @test nonzeros(other) !== nonzeros(A)
    end
end

@testset "Generated CUDA mass matrix, storage errors and empty domain" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,1)
    measure = GT.measure(omega,2)
    a = (u,v)->GT.∫(x->u(x)*v(x),measure)
    for (T,opt_level) in ((Float32,2),(Float64,3))
        fastmath = T === Float64
        execution = GT.CUDAExecution(;opt_level,fastmath)
        options = Ext.CUDAAssemblyCompilerOptions(execution.opt_level,execution.fastmath)
        config = Ext.CUDACompilerBackend.compiler_config(CUDA.device();name=options)
        @test config.opt_level == opt_level
        @test config.always_inline && config.target.fastmath == fastmath
        expected = GT.assemble_matrix(a,T,V,V;execution=GT.SerialExecution(;fastmath))
        A,cache = GT.assemble_matrix(a,T,V,V;execution,assembly_method,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected
        @test only(cache.loops).execution === execution
        @test GT.update_matrix!(A,cache) === A
        @test SparseMatrixCSC(A) ≈ expected
    end
    execution = GT.CUDAExecution()
    @test_throws ArgumentError GT.assemble_matrix(a,Float64,V,V;
        execution=GT.CUDAExecution(threads=10_000),assembly_method)
    @test_throws ArgumentError GT.assemble_matrix(a,Float64,V,V;execution,
        assembly_method=(;matrix=GT.coo_assembly()))
    GT.group_faces(mesh,3)["CUDA generated empty"] = Int32[]
    empty_domain = GT.interior(mesh;group_names=["CUDA generated empty"])
    empty_measure = GT.measure(empty_domain,2)
    empty_form = (u,v)->GT.∫(x->u(x)*v(x),empty_measure)
    A,cache = GT.assemble_matrix(empty_form,Float64,V,V;execution,assembly_method,reuse=Val(true))
    @test nnz(A) == 0
    @test only(cache.loops).nelements == 0
    @test GT.update_matrix!(A,cache) === A
end

@testset "Generated CUDA element-independent tables" begin
    # u*v tabulates the products of the shape functions per point, [dof,dof,point]: one
    # table in device memory for all threads (2 MiB at Q3, which per thread did not launch).
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
    omega = GT.interior(mesh)
    one_field = GT.analytical_field(x -> 1.0,omega)
    for k in (1,2,3)
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k)
        n = (k+1)^3
        expected = GT.assemble_matrix((u,v)->GT.∫(x->one_field(x)*u(x)*v(x),measure),Float64,V,V)
        A,cache = GT.assemble_matrix((u,v)->GT.∫(x->u(x)*v(x),measure),Float64,V,V;
            execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected
        runner = only(cache.loops)
        @test runner.refresh === nothing
        k >= 2 && @test count(x -> x isa CuArray && length(x) == n^2*n,runner.data) == 1
        @test GT.update_matrix!(A,cache) === A
        @test SparseMatrixCSC(A) ≈ expected

        # With a parameter, the table is filled on the host and copied at every launch.
        scale = 1.25
        A,cache = GT.assemble_matrix((u,v)->GT.∫(x->scale*u(x)*v(x),measure),Float64,V,V;
            execution=GT.CUDAExecution(),assembly_method,parameters=(scale,),reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ scale*expected
        runner = only(cache.loops)
        @test runner.refresh !== nothing
        tables = runner.tables[]
        @test all(x -> x isa CuArray,tables)
        for factor in (3.0,0.5)
            @test GT.update_matrix!(A,cache;parameters=(factor,)) === A
            @test SparseMatrixCSC(A) ≈ factor*expected
            @test runner.tables[] === tables
        end
    end
end

@testset "Generated CUDA convection-reaction matrix" begin
    # The shape function values of v are used in the element loop (convection) and in the
    # element-independent table (reaction). The reference is assembled term by term.
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
    omega = GT.interior(mesh)
    velocity = GT.uniform_quantity(SVector(1.0,2.0,3.0))
    s = 1.25
    convection = (u,v,x)->dot(ForwardDiff.gradient(u,x),velocity)*v(x)
    for k in (1,2,3)
        measure = GT.measure(omega,2k)
        V = GT.lagrange_space(omega,k)
        C = GT.assemble_matrix((u,v)->GT.∫(x->convection(u,v,x),measure),Float64,V,V)
        M = GT.assemble_matrix((u,v)->GT.∫(x->u(x)*v(x),measure),Float64,V,V)
        A,cache = GT.assemble_matrix((u,v)->GT.∫(x->convection(u,v,x)+s*u(x)*v(x),measure),
            Float64,V,V;execution=GT.CUDAExecution(),assembly_method,parameters=(s,),reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ C+s*M rtol=2e-11
        @test GT.update_matrix!(A,cache;parameters=(2.5,)) === A
        @test SparseMatrixCSC(A) ≈ C+2.5*M rtol=2e-11
    end
end

@testset "Generated CUDA coordinates and rectangular CG matrix" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
    mesh = GT.replace_node_coordinates(mesh,
        [SVector(x[1]+0.15x[1]*x[2],x[2]+0.1x[1]*x[3],x[3]+0.05x[2]*x[3])
            for x in GT.node_coordinates(mesh)])
    omega = GT.interior(mesh)
    U,V = GT.lagrange_space(omega,2),GT.lagrange_space(omega,1)
    measure = GT.measure(omega,4)
    diffusion = x->1+x[1]^2
    a = (u,v)->GT.∫(x->GT.call(diffusion,x)*dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x))+
        u(x)*v(x),measure)
    integral = a(GT.form_argument_quantity(U,2),GT.form_argument_quantity(V,1))
    Q = GT.quadrature(only(GT.contributions(integral)))
    coordinates = GT.coordinate_accessor(Q)
    weights = GT.weight_accessor(Q)
    npoints = GT.num_points_accessor(Q)
    trial_dofs, test_dofs = GT.dofs_accessor(U,omega), GT.dofs_accessor(V,omega)
    trial_gradients = GT.shape_function_accessor(ForwardDiff.gradient,U,Q)
    test_gradients = GT.shape_function_accessor(ForwardDiff.gradient,V,Q)
    trial_values = GT.shape_function_accessor(GT.value,U,Q)
    test_values = GT.shape_function_accessor(GT.value,V,Q)
    expected = zeros(GT.num_free_dofs(V),GT.num_free_dofs(U))
    for face in 1:GT.num_faces(omega)
        rows, cols = test_dofs(face,1), trial_dofs(face,1)
        for q in 1:npoints(face)
            scale = diffusion(coordinates(face)(q))
            w = weights(face)(q)
            grad_u, grad_v = trial_gradients(face,1)(q), test_gradients(face,1)(q)
            u, v = trial_values(face,1)(q), test_values(face,1)(q)
            for j in eachindex(cols), i in eachindex(rows)
                expected[rows[i],cols[j]] += w*(scale*dot(grad_u(j),grad_v(i)) + u(j)*v(i))
            end
        end
    end
    cpu = GT.assemble_matrix(a,Float64,U,V;assembly_method)
    @test Matrix(cpu) ≈ expected rtol=2e-11 atol=1e-12
    for (trial,test,reference) in ((U,V,expected),(V,U,transpose(expected)))
        A,cache = GT.assemble_matrix(a,Float64,trial,test;execution=GT.CUDAExecution(),
            assembly_method,reuse=Val(true))
        @test size(A) == size(reference)
        @test size(A,1) != size(A,2)
        @test Matrix(SparseMatrixCSC(A)) ≈ reference rtol=2e-11 atol=1e-12
        @test GT.update_matrix!(A,cache) === A
        @test Matrix(SparseMatrixCSC(A)) ≈ reference rtol=2e-11 atol=1e-12
    end
end

@testset "Fused CUDA initialization uploads shared data once" begin
    mesh = GT.cartesian_mesh((0,1,0,1,0,1),(3,3,3);simplexify=false)
    omega = GT.interior(mesh)
    V = GT.lagrange_space(omega,2)
    measure4,measure2 = GT.measure(omega,4),GT.measure(omega,2)
    a = (u,v)->GT.∫(x->dot(ForwardDiff.gradient(u,x),ForwardDiff.gradient(v,x)),measure4)+
        GT.∫(x->u(x)*v(x),measure2)
    expected = GT.assemble_matrix(a,Float64,V,V)
    A,cache = GT.assemble_matrix(a,Float64,V,V;execution=GT.CUDAExecution(),reuse=Val(true))
    @test length(cache.loops) == 2
    @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
    device_arrays(T) = [x for loop in cache.loops for x in loop.data if x isa T]
    coordinates = device_arrays(CuVector{SVector{3,Float64}})
    nodes = device_arrays(CuVector{SVector{8,Int32}})
    @test length(coordinates) == 2 && coordinates[1] === coordinates[2]
    @test length(nodes) == 2 && nodes[1] === nodes[2]
    # Entry-major position tables: a warp's position loads (one element per thread) coalesce.
    positions = [GT.element_csc_single_domain_cache(GT.element_csc_matrix_storage(loop.argument.allocation)).positions
        for loop in cache.loops]
    @test all(p -> p isa Transpose,positions)
    GT.update_matrix!(A,cache;parameters=())
    @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
end

function ieee_sqrt_kernel!(y,x)
    i = (blockIdx().x-1)*blockDim().x + threadIdx().x
    if i <= length(x)
        @inbounds y[i] = GT.ieee_sqrt(x[i])
    end
    nothing
end

@testset "Correctly rounded geometric square root under CUDA fast math" begin
    for T in (Float64,Float32)
        x = T.(exp.(range(-40.0,40.0;length=4099)))
        y = CUDA.zeros(T,length(x))
        @cuda fastmath=true threads=256 blocks=cld(length(x),256) ieee_sqrt_kernel!(y,CuArray(x))
        @test Array(y) == sqrt.(x)
    end
end

@testset "Generated CUDA DG boundary and skeleton assembly" begin
    ∇ = ForwardDiff.gradient
    for k in (1,2)
        mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
        mesh = GT.replace_node_coordinates(mesh,map(x->x+0.05*sin(π*x[1])*sin(π*x[2])*ones(typeof(x)),
            GT.node_coordinates(mesh)))
        D = GT.num_dims(mesh)
        Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
        GT.group_interior_faces!(mesh;group_name="__INTERIOR_FACES__")
        Λ = GT.skeleton(mesh;group_names=["__INTERIOR_FACES__"])
        dΩ,dΓ,dΛ = GT.measure(Ω,2k),GT.measure(Γ,2k),GT.measure(Λ,2k)
        n_Γ,n_Λ = GT.unit_normal(mesh,D-1),GT.unit_normal(mesh,D-1)
        h_Γ,h_Λ = GT.face_diameter_field(Γ),GT.face_diameter_field(Λ)
        γ = 4.0*k*(k+1)
        V = GT.lagrange_space(Ω,k;continuous=Val(false))
        mean(f,u,x) = 0.5*(f(u[1],x)+f(u[2],x))
        jump(u,n,x) = u[2](x)*n[2](x) + u[1](x)*n[1](x)
        a = (u,v) -> GT.∫(x->∇(u,x)⋅∇(v,x),dΩ) +
            GT.∫(x -> (γ/h_Γ(x))*v(x)*u(x)-v(x)*n_Γ(x)⋅∇(u,x)-n_Γ(x)⋅∇(v,x)*u(x),dΓ) +
            GT.∫(x -> (γ/h_Λ(x))*jump(v,n_Λ,x)⋅jump(u,n_Λ,x)-jump(v,n_Λ,x)⋅mean(∇,u,x)-mean(∇,v,x)⋅jump(u,n_Λ,x),dΛ)
        expected = GT.assemble_matrix(a,Float64,V,V)
        # With and without fast math the device kernels reproduce the CPU result:
        # the square roots of face measures and normals stay correctly rounded
        # (approximated, they differ by about 5e-7 relative on these curved faces).
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution=GT.CUDAExecution(fastmath=false),reuse=Val(true))
        @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-11
        A,cache = GT.assemble_matrix(a,Float64,V,V;execution=GT.CUDAExecution(),reuse=Val(true))
        @test length(cache.loops) == 3
        @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-11
        GT.update_matrix!(A,cache;parameters=())
        @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-11
        # The node coordinates are uploaded once for all three kernels.
        nnodes = length(GT.node_coordinates(mesh))
        coordinates = [x for loop in cache.loops for x in loop.data
            if x isa CuVector{SVector{3,Float64}} && length(x) == nnodes]
        @test length(coordinates) == 3
        @test length(unique(objectid,coordinates)) == 1
    end
end

@testset "Generated CUDA normals on a surface in 3D" begin
    # 2-cells with 3D coordinates: edge normals come from the pseudoinverse of the cell
    # Jacobian and stay correctly rounded under the default fast math (ieee_norm).
    surface = GT.cartesian_mesh((0,1,0,1),(3,2);simplexify=false)
    surface = GT.replace_node_coordinates(surface,map(GT.node_coordinates(surface)) do x
        SVector(x[1],x[2],0.3*x[1]*x[2]+0.2*x[1]^2)
    end)
    c = GT.uniform_quantity(SVector(1.0,2.0,3.0))
    n = GT.unit_normal(surface,1)
    dΓ = GT.measure(GT.boundary(surface),2)
    GT.group_interior_faces!(surface;group_name="__INTERIOR_FACES__")
    dΛ = GT.measure(GT.skeleton(surface;group_names=["__INTERIOR_FACES__"]),2)
    V = GT.lagrange_space(GT.interior(surface),1;continuous=Val(false))
    jump(u,x) = u[2](x)*n[2](x) + u[1](x)*n[1](x)
    a = (u,v) -> GT.∫(x->(c⋅n(x))*u(x)*v(x),dΓ) + GT.∫(x->jump(v,x)⋅jump(u,x),dΛ)
    expected = GT.assemble_matrix(a,Float64,V,V)
    A,cache = GT.assemble_matrix(a,Float64,V,V;execution=GT.CUDAExecution(),reuse=Val(true))
    @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-11
    GT.update_matrix!(A,cache;parameters=())
    @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-11
end

# Multi-field (Taylor-Hood Stokes) up to the largest element blocks this one-thread-per-element
# version launches; hexahedral Q3-Q2 needs ~390 KiB of thread-local memory and is tested on
# the CPU (test/stokes_tests.jl).
@noinline cuda_noop_kernel() = nothing
@testset "Generated CUDA multi-field (Stokes) assembly" begin
    function stokes(D,simplexify,k;dirichlet)
        mesh = GT.cartesian_mesh(D == 2 ? (0,1,0,1) : (0,1,0,1,0,1),ntuple(_->2,D);simplexify)
        Ω = GT.interior(mesh)
        dΩ = GT.measure(Ω,2k)
        V = dirichlet ? GT.lagrange_space(Ω,k;tensor_size=Val((D,)),dirichlet_boundary=GT.boundary(mesh)) :
            GT.lagrange_space(Ω,k;tensor_size=Val((D,)))
        # Pressure pinned at the corner (1,...,1), as in the FEniCSx reference.
        corner = GT.domain(mesh,0;group_names=["0-face-$(2^D)"])
        Q = dirichlet ? GT.lagrange_space(Ω,k-1;dirichlet_boundary=corner) : GT.lagrange_space(Ω,k-1)
        ∇ = ForwardDiff.jacobian
        div(u,x) = tr(∇(u,x))
        a = ((u,p),(v,q)) -> GT.∫(x->∇(v,x)⋅∇(u,x)-div(v,x)*p(x)+q(x)*div(u,x),dΩ)
        a,V × Q
    end
    for (D,simplexify,k,dirichlet,fastmath) in ((3,false,2,false,true),(3,false,2,true,true),
            (3,true,3,false,false),(2,false,3,true,true))
        a,X = stokes(D,simplexify,k;dirichlet)
        expected = GT.assemble_matrix(a,Float64,X,X)
        A,cache = GT.assemble_matrix(a,Float64,X,X;execution=GT.CUDAExecution(;fastmath),reuse=Val(true))
        host = SparseMatrixCSC(A)
        @test host.colptr == expected.colptr && host.rowval == expected.rowval
        @test host ≈ expected rtol=1e-11 atol=1e-12
        fill!(nonzeros(A),NaN)
        @test GT.update_matrix!(A,cache;parameters=()) === A
        @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-12
    end
    # Rectangular: the momentum rows [A Bᵀ] (trial V×Q, test V), a block of the square matrix.
    a,X = stokes(3,false,2;dirichlet=false)
    V = GT.field(X,1)
    measure = GT.measure(GT.domain(V),4)
    ∇ = ForwardDiff.jacobian
    a_rows = ((u,p),v) -> GT.∫(x->∇(v,x)⋅∇(u,x)-tr(∇(v,x))*p(x),measure)
    full = GT.assemble_matrix(a,Float64,X,X)
    nV = GT.num_free_dofs(V)
    rows = GT.assemble_matrix(a_rows,Float64,X,V;execution=GT.CUDAExecution())
    @test size(rows) == (nV,size(full,2))
    @test SparseMatrixCSC(rows) ≈ full[1:nV,:] rtol=1e-11 atol=1e-12
    # Launch failures, classified by the frame size and its reservation for all resident
    # threads (73728: an A4000, 48 multiprocessors x 1536 threads, 16 GiB).
    KiB,GiB = 1024,2^30
    reason(error,per_thread) =
        Ext.cuda_launch_failure_reason(error,per_thread,73728;total=16GiB,free=8GiB)
    oom = CUDA.OutOfGPUMemoryError()
    invalid = CUDA.CuError(CUDA.ERROR_INVALID_VALUE)
    @test reason(invalid,600KiB) === :per_thread  # above the 512 KiB limit
    @test reason(invalid,100KiB) === :other
    @test reason(oom,315KiB) === :device_memory   # 22.1 GiB > 16 GiB (Q2 hexahedra, mass term)
    @test reason(oom,150KiB) === :free_memory     # 10.5 GiB: fits the device, not the free memory
    @test reason(oom,64KiB) === :other            # 4.5 GiB fits the free memory
    @test reason(oom,0) === :other
    @test reason(ErrorException("other"),600KiB) === :other
    for r in (:per_thread,:device_memory,:free_memory)
        error = Ext.cuda_local_memory_error(r,315KiB,73728;total=16GiB,free=8GiB)
        @test error isa ArgumentError
        @test occursin("thread-local memory",error.msg) && occursin("CPUThreadedExecution",error.msg)
    end
    @test occursin("22.1 GiB",Ext.cuda_local_memory_error(:device_memory,315KiB,73728;total=16GiB,free=8GiB).msg)
    kernel = @cuda launch=false cuda_noop_kernel()
    @test Ext.cuda_launch_failure_reason(kernel,CUDA.OutOfGPUMemoryError()) === :other
end

# Dirichlet conditions by a Lagrange multiplier on the boundary (test/multiplier_tests.jl):
# the multiplier field lives on the boundary faces, is inactive in the volume and skeleton
# kernels and couples to the traces of V in the boundary kernel.
@testset "Generated CUDA boundary multiplier assembly" begin
    ∇ = ForwardDiff.gradient
    mean(f,u,x) = 0.5*(f(u[1],x)+f(u[2],x))
    jump(u,n,x) = u[2](x)*n[2](x) + u[1](x)*n[1](x)
    for (method,k,qdegree,qcontinuous) in ((:dg,1,0,false),(:dg,2,1,false),(:cg,2,2,true))
        mesh = GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=false)
        D = GT.num_dims(mesh)
        Ω,Γ = GT.interior(mesh),GT.boundary(mesh)
        dΩ,dΓ = GT.measure(Ω,2k),GT.measure(Γ,2k)
        X = GT.lagrange_space(Ω,k;continuous=Val(method === :cg)) ×
            GT.lagrange_space(Γ,qdegree;continuous=Val(qcontinuous))
        a_ΩΓ = ((u,p),(v,q)) -> GT.∫(x->∇(v,x)⋅∇(u,x),dΩ) + GT.∫(x->v(x)*p(x)+q(x)*u(x),dΓ)
        a = if method === :dg
            GT.group_interior_faces!(mesh;group_name="__INTERIOR_FACES__")
            Λ = GT.skeleton(mesh;group_names=["__INTERIOR_FACES__"])
            dΛ,n_Λ,h_Λ = GT.measure(Λ,2k),GT.unit_normal(mesh,D-1),GT.face_diameter_field(Λ)
            γ = 4.0*k*(k+1)
            ((u,p),(v,q)) -> a_ΩΓ((u,p),(v,q)) +
                GT.∫(x->(γ/h_Λ(x))*jump(v,n_Λ,x)⋅jump(u,n_Λ,x)-jump(v,n_Λ,x)⋅mean(∇,u,x)-mean(∇,v,x)⋅jump(u,n_Λ,x),dΛ)
        else
            a_ΩΓ
        end
        expected = GT.assemble_matrix(a,Float64,X,X)
        A,cache = GT.assemble_matrix(a,Float64,X,X;execution=GT.CUDAExecution(),reuse=Val(true))
        host = SparseMatrixCSC(A)
        @test host.colptr == expected.colptr && host.rowval == expected.rowval
        @test host ≈ expected rtol=1e-11 atol=1e-12
        fill!(nonzeros(A),NaN)
        @test GT.update_matrix!(A,cache;parameters=()) === A
        @test SparseMatrixCSC(A) ≈ expected rtol=1e-11 atol=1e-12
    end
end

@testset "Generated CUDA matrix assembly with discrete-field coefficients" begin
    ∇ = ForwardDiff.gradient
    distort(mesh,dim) = GT.replace_node_coordinates(mesh,
        [SVector{dim}(ntuple(i->x[i]+0.08*sin(2x[mod1(i+1,dim)])+0.05*x[i]*x[mod1(i+1,dim)],dim))
         for x in GT.node_coordinates(mesh)])
    g = x -> 1 + x[1]^2 - x[1]*x[end]/2 + 3sin(3x[end])/10
    form(uh,dμ) = (u,v)->GT.∫(x->uh(x)*u(x)*v(x) + dot(∇(uh,x),∇(u,x))*v(x) +
        uh(x)^2*dot(∇(u,x),∇(v,x)),dμ)
    # The field is captured by the form; its arrays become device inputs of the kernel.
    for (dim,simplexify,kf,k) in ((2,false,2,1),(3,true,1,1),(3,true,2,2),(3,false,2,1))
        mesh = distort(GT.cartesian_mesh(ntuple(i->isodd(i) ? 0 : 1,2dim),ntuple(_->2,dim);simplexify),dim)
        ncells = GT.num_faces(mesh,dim)
        GT.group_faces(mesh,dim)["CUDA field subset"] = Int32[1,ncells]
        Ω = GT.interior(mesh)
        Ωs = GT.interior(mesh;group_names=["CUDA field subset"])
        uh = GT.interpolate(GT.analytical_field(g,Ω),
            GT.lagrange_space(Ω,kf;dirichlet_boundary=GT.boundary(mesh)))
        @test GT.num_dirichlet_dofs(GT.space(uh)) > 0
        V = GT.lagrange_space(Ω,k)
        for dμ in (GT.measure(Ω,2kf+k),GT.measure(Ωs,2kf+k))
            a = form(uh,dμ)
            expected = GT.assemble_matrix(a,Float64,V,V;assembly_method)
            A,cache = GT.assemble_matrix(a,Float64,V,V;
                execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
            @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
            runner = only(cache.loops)
            @test isbitstype(typeof(CUDA.cudaconvert(runner.data)))
            @test GT.update_matrix!(A,cache;parameters=()) === A
            @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
        end
    end
    # Field values held on the device are read by reference: changing them in place
    # changes the next update_matrix!.
    mesh = distort(GT.cartesian_mesh((0,1,0,1,0,1),(2,2,2);simplexify=true),3)
    Ω = GT.interior(mesh)
    Pf = GT.lagrange_space(Ω,2;dirichlet_boundary=GT.boundary(mesh))
    V = GT.lagrange_space(Ω,1)
    dμ = GT.measure(Ω,5)
    host = GT.interpolate(GT.analytical_field(g,Ω),Pf)
    free,diri = CuArray(GT.free_values(host)),CuArray(GT.dirichlet_values(host))
    uh = GT.discrete_field(Pf,free,diri)
    @test GT.tabulated_lagrange_discrete_field(GT.value,uh,GT.leaf_term(nothing),Ω)
    A,cache = GT.assemble_matrix(form(uh,dμ),Float64,V,V;
        execution=GT.CUDAExecution(),assembly_method,reuse=Val(true))
    @test SparseMatrixCSC(A) ≈ GT.assemble_matrix(form(host,dμ),Float64,V,V;assembly_method) rtol=2e-11 atol=1e-12
    for scale in (2.0,-0.5)
        new_free,new_diri = scale*GT.free_values(host),(1+scale)*GT.dirichlet_values(host)
        copyto!(free,new_free)
        copyto!(diri,new_diri)
        expected = GT.assemble_matrix(form(GT.discrete_field(Pf,new_free,new_diri),dμ),Float64,V,V;
            assembly_method)
        @test GT.update_matrix!(A,cache;parameters=()) === A
        @test SparseMatrixCSC(A) ≈ expected rtol=2e-11 atol=1e-12
    end
end

end # module
