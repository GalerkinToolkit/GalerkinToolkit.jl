# CUDA assembly and prepared-data correctness checks

Run these commands from the repository root on a machine with a functional CUDA
GPU:

```sh
julia --project=test/cuda test/cuda/instantiate.jl
julia --project=test/cuda test/cuda/runtests.jl
```

The setup script develops this checkout into the dedicated CUDA test environment
and installs its dependencies. The test script uses the environment selected by
Julia's `--project` argument. It can also be invoked with absolute paths from a
different working directory. Select a GPU with `CUDA_VISIBLE_DEVICES` if needed.
Add CUDSS to the environment to test the default solver with it as well.

These checks cover single-field CG matrix storage: adaptation, both lookup
layouts, parallel atomic scatter, reset, sparse output, and reordered volume
subsets. Scalar indexing of device arrays is disabled. Missing GPU hardware fails
the suite. The ordinary CPU suite does not load CUDA.

Select `GT.CUDAExecution(threads=128)` and element CSC storage to compile the
variational form for one GPU.

```julia
using CUDA, ForwardDiff, LinearAlgebra
import GalerkinToolkit as GT
Ω = GT.interior(mesh)
k = 2
V = GT.lagrange_space(Ω, k)
dΩ = GT.measure(Ω, 2k)
a = (u,v) -> GT.∫(x -> dot(ForwardDiff.gradient(u,x), ForwardDiff.gradient(v,x)), dΩ)
A, cache = GT.assemble_matrix(a, Float64, V, V;
    execution=GT.CUDAExecution(), reuse=Val(true))
GT.update_matrix!(A, cache; parameters=())
```

The generator uses the same form optimization and worker-range lowering as CPU
assembly. It prepares geometry and reference data on the host, uploads numeric
inputs for each contribution during setup, and constructs statically sized
scratch within each GPU thread. The GPU parent allocation is uploaded once in
element-major layout. All domain arguments share its numerical values.

On update, supply the same number of parameters as during preparation. Scalars,
discrete fields and explicitly adapted GPU arrays and structures are supported. The backend
checks parameter compatibility before resetting the matrix. Scratch dimensions
are determined during preparation. Prepared inputs are a snapshot. Rebuild the cache
after changing CPU-side geometry, spaces, quadrature, or table contents. Matrix
values and prepared arrays remain in the cache across updates. Reset, contribution
launches, and compression/copies use the current task's CUDA stream, with one
stream synchronization at the public assembly/update boundary. CPU worker-local
allocation and its workspace factory are unchanged.

Forms can use discrete fields as coefficients, for example
`a = (u,v) -> GT.∫(x -> uh(x)*u(x)*v(x), dΩ)`, when the field's space is a
Lagrange, Raviart-Thomas or Nédélec space, on all or a part of the cells or on the integration faces (e.g. a
boundary multiplier), and the mesh has one type of cells and faces. The fields of a
product space (`uh,ph = xh`) can be used in the same way, and so can the traces of
fields on boundaries and skeletons. The coefficients are gathered once per element
from the cell DOFs and the free and Dirichlet values, and combined with the reference
tabulation at each point. A field is zero outside the domain of its space.

A field whose values change between updates, such as the current solution of a nonlinear
problem, is a parameter:

```julia
residual(uh) = v -> GT.∫(x -> uh(x)^2*v(x), dΩ)
b, cache = GT.assemble_vector(residual(uh), Float64, V;
    execution=GT.CUDAExecution(), parameters=(uh,), reuse=Val(true))
GT.update_vector!(b, cache; parameters=(wh,)) # wh is uh or another field on the same space
```

Host values are copied to device buffers of the cache once per update; `CuArray` values
are read in place, without a copy. The element type of the values and their location (host
or device) must not change between updates. A field of a product space is given as a whole
(`parameters=(xh,)` for a form that uses `uh,ph = xh`). The space must be the same object
in every update, on all backends. A field that is only captured in the form's closure is
part of the prepared inputs: host values are copied once, at preparation, so later
in-place changes to them are not seen by an update, while `CuArray` values are read by
reference.

`GT.assemble_matrix_and_vector(a, l, T, U, V; execution, reuse=Val(true))` generates the
kernels of both forms together: the integration data of the spaces and measures that both
use is stored once on the device, and `GT.update_matrix_and_vector!` copies the parameters
once. `GT.update_matrix!(A, cache.matrix_cache)` and `GT.update_vector!(b, cache.vector_cache)`
update only one of them. `PartitionedSolvers_nonlinear_problem` uses this cache. Its
matrix, residual and solution vector are device arrays, and the free values of the field are
taken from the solution vector on the device. Therefore, a solver does not change the free
values of a `uh` stored on the host: call `GT.solution_field!(uh, solver)` or
`GT.solution_field(uh, solver)` afterwards. The Dirichlet values of `uh` are read in every
evaluation.

The default solvers of PartitionedSolvers use a sparse LU, which does not support device
matrices. `GT.default_solver(problem)` selects a solver by the storage of the matrix, for
linear and nonlinear problems:

```julia
problem = GT.PartitionedSolvers_nonlinear_problem(uh, residual, jacobian; execution=GT.CUDAExecution())
solver = PS.solve(GT.default_solver(problem))
GT.solution_field!(uh, solver)
```

For device matrices, it uses a direct solver on the device, which also supports
nonsymmetric and saddle-point systems:

- With `using CUDSS`: the LU factorization of cuDSS. The package CUDSS.jl is an optional
  dependency (`Pkg.add("CUDSS")`, version 1, which needs CUDA.jl 6). If Julia uses a local
  CUDA toolkit without cuDSS, set `JULIA_CUDSS_LIBRARY_PATH` to the folder of `libcudss.so`.
  An environment made before this extension was added needs `Pkg.resolve()` once.
- Otherwise: the sparse QR factorization of cuSOLVER, a part of CUDA.jl. It is only
  practical for small systems, in particular in 3D: with tens of thousands of unknowns, it
  takes seconds.

Load CUDSS before the call of `GT.default_solver`. The analysis of the sparsity pattern is
done once, and later updates of the matrix reuse it. The factorization or the solve throws a
`SingularException` for singular matrices, but rounding errors can hide them, as for the
solvers on the host.

For larger systems, use a solver that supports CUDA matrices for `PS.matrix(problem)` and
`PS.rhs(problem)`. `PS.cg` with `Pl=GT.jacobi_preconditioner(problem)` runs on the device,
for symmetric positive definite matrices. As the `solver` of `PS.newton_raphson`, it needs a
start vector set to zero (`fill!(PS.solution(problem),0)`): Newton's method passes an
uninitialized one.

Raviart-Thomas spaces are supported for shape functions and fields (values and Jacobians,
with the contravariant Piola map and the facet signs) if the cells have the dimension of
the ambient space. Captured values can also be views of vectors.

Nédélec spaces on linear simplices are supported for shape functions and fields on cells,
boundaries and skeletons (values, curls and Jacobians, with the covariant Piola map and one
table per orientation of the cells). Write the curl as `GT.curl(v,x)`: the curl of
`ForwardDiff.jacobian(v,x)` is the same, but much slower to evaluate.

Form arguments support `v(x)`, `ForwardDiff.gradient(v,x)`, `ForwardDiff.jacobian(v,x)` and
`GT.curl(v,x)` in GPU kernels. User-defined operators on them, `GT.call((v,x) -> ..., v, x)`, and second
derivatives evaluate the shape functions themselves, which works on the CPU only.

See `execution_tests.jl` for generated Poisson and mass-matrix checks. The suite
covers CG orders 1–3 on tensor-product and simplex meshes, overlapping domains,
parameter updates, and output reuse. The rectangular variable-coefficient case
uses an independent quadrature reference. Complex matrices (`ComplexF32`, `ComplexF64`)
and matrix derivatives with `ForwardDiff.Dual` parameters are checked against CPU
assembly. `atomic_tests.jl` checks `GT.atomic_add!` in kernels for each strategy
(native, fieldwise, compare-and-swap, user styles) and the generated instructions.

Prepared mesh, space, domain, and DOF data can also be transferred directly:

```julia
using Adapt, CUDA, ForwardDiff
import GalerkinToolkit as GT
prepared = (
    GT.mesh_integration_data(mesh, Q),
    GT.space_integration_data(ForwardDiff.gradient, V, Q),
    GT.domain_integration_data(GT.domain(Q)),
    GT.DOFData(V),
)
device_prepared = adapt(CuArray, prepared)
host_prepared = adapt(Array, device_prepared)
```

Adaptation preserves element-major storage, array dimensions, scalar/index types,
and packed static vectors. It performs no permutation or scalar-type conversion.
Reference tabulations and weights use ordinary device arrays; they are not placed
in CUDA constant memory. Preparing the arrays and tabulating basis functions still
happens on the CPU. The tests read all prepared buffers in parallel GPU kernels
and check reordered domain-to-cell/node/DOF addressing for scalar CG spaces of
orders 1–3 in dimensions 1–3. Generated matrix assembly covers single- and
multi-field forms on volume, boundary and skeleton domains, including fields on the
boundary faces only (Lagrange multipliers, inactive on the volume). Generated vector
assembly is tested for scalar CG load vectors on volume domains, with constant,
parameter and analytical coefficients. One thread assembles one element and keeps its element
matrices in thread-local memory, which the driver reserves for every resident
thread. Large element blocks therefore do not launch: Stokes Q2–Q1 on hexahedra
(about 70 KiB per thread) runs, Q3–Q2 (about 390 KiB) raises an `ArgumentError`
and is tested on the CPU.

Poisson numeric checks also evaluate coordinates, Jacobians, determinant/adjugate
inverses, physical quadrature weights, and inverse-transpose basis gradients on
the GPU. They compare against existing CPU accessors on sheared and non-affine
cells, with reversed orientation and selected domains. Quadrature accessors use
domain-local IDs; prepared geometry uses global mesh IDs after domain lookup.

Constant-memory placement needs a per-table storage choice: the Float64 gradient
table for a cubic hexahedron has 64 DOFs and 64 quadrature points, occupying
96 KiB, beyond CUDA's 64 KiB constant-memory capacity. Smaller tables may benefit
when threads in a warp read the same entry. `CUDA.Const` marks a device array
read-only; it does not move that array into constant memory. See the
[CUDA.jl device-array API](https://cuda.juliagpu.org/stable/api/kernel/) and
[NVIDIA's constant-memory guidance](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/#constant-memory).

Layout and placement are independent:

```julia
using Adapt, CUDA
import GalerkinToolkit as GT
device = adapt(CuArray, GT.to_layout(host, GT.EntryMajorLayout()))
argument = GT.element_csc_domain(device, 1)
A = GT.compress(device)
```

The entry-major table has physical storage `[element, local_entry]` and retains
logical indexing `[local_entry, element]` through a `Transpose` wrapper. Select
domain arguments after upload so that they share the parent's values buffer.
Adaptation preserves floating-point and integer element types.

The internal atomic contribution primitive accepts only numeric buffers and
prepared indices and returns `nothing`:

```julia
GT.contribute_element_csc_block_atomic!(nzval, positions, values, element, base, (nrows, ncols))
```

Its caller must skip disabled blocks (`base == -1`). All contribution methods
return `nothing`. Both paths are inlined for device code; GPU kernels can call
the buffer-only primitive directly. The tests exercise both paths, including
constrained entries and padded rectangular blocks. Timing and compiler
experiments are kept outside this correctness suite.
