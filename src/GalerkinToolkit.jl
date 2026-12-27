module GalerkinToolkit
const GT = GalerkinToolkit

using FastGaussQuadrature
using StaticArrays
using LinearAlgebra
import LinearAlgebra
import ForwardDiff
import Atomix
import Adapt
using Gmsh
import PartitionedArrays as PA
using PartitionedArrays
using BlockArrays
using FillArrays
using Combinatorics
using SparseArrays
using Metis
using AutoHashEquals: @auto_hash_equals
import MacroTools
import PartitionedSolvers as PS
import PartitionedSolvers: update
import AutoHashEquals
import AbstractTrees

import ForwardDiff: gradient, jacobian

include("helpers.jl")
include("abstract_types.jl")
include("domain.jl")
include("mesh.jl")
include("cartesian_mesh.jl")
include("gmsh.jl")
include("topology.jl")
include("field.jl")
include("space.jl")
include("quadrature.jl")
include("accessors.jl")
include("atomics.jl")
include("assembly.jl")
include("problems.jl")
include("passes.jl")
include("compiler_data.jl")
include("compiler.jl")
include("nedelec.jl")
include("visualization.jl")
include("precompile.jl")

end # module
