# TODO: check topologies
# TODO: reuse data for multiple kernels, including boundary/skeleon and integration over the same domain but different element types
# TODO: can we fix some tpyes to reduce compilation time?
# TODO: choose layouts per kernel, including private/shared-memory staging.
struct MeshIntegrationData{L,A,B,C,D}
    layout::L # ElementMajorLayout or EntryMajorLayout
    node_coordinates::A # element-major: Vector{SVector}, indexed by node_coordinates[node]
                        # entry-major: Matrix, indexed by node_coordinates[node, d]
    face_nodes::B # element-major: Vector{SVector}, indexed by face_nodes[face][node]
                  # entry-major: Matrix, indexed by face_nodes[face, node]
    reference_gradients::C # Matrix{SVector}, indexed by reference_gradients[node, point]
                           # Shared reference data keep their existing layout.
                           # TODO: if simplex: only store 1 quadrature point
    reference_weights::D # Vector{Float64}   indexed by  reference_weights[point]
end

node_coordinates(a::MeshIntegrationData) = a.node_coordinates
face_nodes(a::MeshIntegrationData) = a.face_nodes
reference_gradients(a::MeshIntegrationData) = a.reference_gradients
reference_weights(a::MeshIntegrationData) = a.reference_weights

# Generated code does not use MeshIntegrationData. It requests the minimal
# bundles below, each keyed only by the objects that determine its contents:
#   mesh_coordinate_data(mesh)          global node coordinates, all dimensions
#   mesh_face_node_data(mesh, Val(d))   packed face -> node table of dimension d
#   reference_geometry_data(mesh, Q)    reference gradients and weights of a rule
# Kernels sharing a mesh call the same constructors with the same arguments, so
# fusing their initialization (common subexpression elimination) keeps a single
# copy of each array, and unused bundles are never built.

# Global node coordinates of a mesh, shared by every dimension and domain.
struct MeshCoordinateData{L,A}
    layout::L # ElementMajorLayout or EntryMajorLayout
    node_coordinates::A # element-major: the mesh's Vector{SVector}, aliased, [node]
                        # entry-major: Matrix, indexed by node_coordinates[node, d]
end

mesh_coordinate_data(mesh::AbstractMesh) =
    MeshCoordinateData(ElementMajorLayout(), GT.node_coordinates(mesh))

node_coordinates(a::MeshCoordinateData) = a.node_coordinates

# Face -> node connectivity of one dimension, with a uniform static node count.
struct MeshFaceNodeData{L,B}
    layout::L # ElementMajorLayout or EntryMajorLayout
    face_nodes::B # element-major: Vector{SVector{N,Ti}}, indexed by face_nodes[face][node]
                  # entry-major: Matrix, indexed by face_nodes[face, node]
end

function mesh_face_node_data(mesh::AbstractMesh, ::Val{d}) where d
    face_nodes = GT.face_nodes(mesh, d)
    # NOTE: The runtime node count makes the result type uninferred here.
    # Cached assembly performs this packing once during setup; the resulting
    # Vector{SVector{N,Ti}} is concrete and captured by the specialized kernel,
    # keeping this uncertainty out of the assembly loops.
    nnodes = isempty(face_nodes) ? 0 : length(first(face_nodes))
    @assert all(nodes -> length(nodes) == nnodes, face_nodes)
    MeshFaceNodeData(ElementMajorLayout(), SVector{nnodes}.(face_nodes))
end

face_nodes(a::MeshFaceNodeData) = a.face_nodes

# Reference geometry of one integration rule: geometry shape gradients and weights.
struct ReferenceGeometryData{C,D}
    reference_gradients::C # Matrix{SVector}, indexed by reference_gradients[node, point]
    reference_weights::D   # Vector, indexed by reference_weights[point]
end

function reference_geometry_data(mesh::AbstractMesh, Q::AbstractQuadrature)
    d = num_dims(GT.domain(Q))
    reference_ids = face_reference_id(mesh)
    rid = reference_ids[d+1][1] # assuming that there is only 1 element type in the mesh or the selected subset.
    @assert all(x -> x == rid, reference_ids[d+1])
    # TODO: if simplex: only store 1 quadrature point
    ref_quadrature = reference_quadratures(Q)[rid]
    point_to_x = coordinates(ref_quadrature)
    refface = reference_spaces(mesh, Val(d))[rid]
    gradients = collect(permutedims(tabulator(refface)(ForwardDiff.gradient,point_to_x), (2, 1)))
    ReferenceGeometryData(gradients, weights(ref_quadrature))
end

reference_gradients(a::ReferenceGeometryData) = a.reference_gradients
reference_weights(a::ReferenceGeometryData) = a.reference_weights

# Boundary and skeleton integrals evaluate cell data on the d-faces of D-cells,
# d+1 == D, assuming a single reference cell type. A trace id combines the local
# face of the d-face in the cell and the permutation of its nodes:
# trace = lface + nlfaces*(perm-1). Trace tables store every trace consecutively
# for each quadrature point column, so they are indexed like the cell tables,
# [dof, flat point] with flat point = point + npoints*(trace-1) (see table_point_expr).

# Incident cells of each mesh d-face, per side.
struct MeshFaceSideData{A,B,C}
    cells::A  # Matrix{Ti}, [side, mesh d-face] -> incident D-cell (0 if none)
    lfaces::B # Matrix{Ti}, [side, mesh d-face] -> local face id in that cell
    traces::C # Matrix{Ti}, [side, mesh d-face] -> trace id
end

function mesh_face_side_data(mesh::AbstractMesh, ::Val{d}, ::Val{D}) where {d,D}
    topo = topology(mesh)
    face_cells, face_lfaces = face_incidence_ext(topo, d, D)
    cell_lface_perm = face_permutation_ids(topo, D, d)
    nlfaces = num_reference_traces(mesh, Val(d), Val(D))[1]
    Ti = eltype(face_cells.data)
    nfaces = length(face_cells)
    cells, lfaces, traces = zeros(Ti, 2, nfaces), zeros(Ti, 2, nfaces), zeros(Ti, 2, nfaces)
    for face in 1:nfaces
        face_to_cells, face_to_lfaces = face_cells[face], face_lfaces[face]
        length(face_to_cells) <= 2 ||
            throw(ArgumentError("A $d-face has more than two incident $D-faces"))
        for side in eachindex(face_to_cells)
            cell, lface = face_to_cells[side], face_to_lfaces[side]
            perm = cell_lface_perm[cell][lface]
            cells[side, face] = cell
            lfaces[side, face] = lface
            traces[side, face] = lface + nlfaces*(perm-1)
        end
    end
    MeshFaceSideData(cells, lfaces, traces)
end

face_side_cells(a::MeshFaceSideData) = a.cells
face_side_lfaces(a::MeshFaceSideData) = a.lfaces
face_side_traces(a::MeshFaceSideData) = a.traces

function single_reference_id(face_to_rid)
    isempty(face_to_rid) && return 1
    rid = first(face_to_rid)
    all(==(rid), face_to_rid) || throw(ArgumentError(
        "Integration data assume a single reference element per dimension"))
    rid
end

# Local d-face -> node-permutation -> map from reference d-face to reference D-cell.
# This is the map used by the legacy trace accessors (shape_function_accessor_reference_skeleton).
function reference_trace_maps(mesh::AbstractMesh, ::Val{d}, ::Val{D}) where {d,D}
    drid = single_reference_id(face_reference_id(mesh, d))
    Drid = single_reference_id(face_reference_id(mesh, D))
    reference_map(reference_spaces(mesh, Val(d))[drid], reference_spaces(mesh, Val(D))[Drid])
end

# (number of local faces, number of node permutations) of the reference cell.
function num_reference_traces(mesh::AbstractMesh, vd::Val, vD::Val)
    maps = reference_trace_maps(mesh, vd, vD)
    length(maps), maximum(length, maps; init=0)
end

# Trace table of a D-dimensional space on the d-faces of its cells: the points
# of the d-dimensional quadrature mapped into each local face with each node
# permutation, [dof, point + npoints*(trace-1)].
function trace_tabulation(f, V::AbstractSpace, Q::AbstractQuadrature)
    dom = GT.domain(Q)
    mesh = GT.mesh(dom)
    d = num_dims(dom)
    D = num_dims(GT.domain(V))
    maps = reference_trace_maps(mesh, Val(d), Val(D))
    nlfaces, nperms = length(maps), maximum(length, maps; init=0)
    drid = single_reference_id(face_reference_id(mesh, d))
    points = coordinates(reference_quadratures(Q)[drid])
    npoints = length(points)
    reffe = reference_spaces(V)[single_reference_id(face_reference_id(V))]
    first_table = tabulate_shape_functions(f, reffe, map(first(first(maps)), points))
    table = similar(first_table, size(first_table, 1), npoints*nlfaces*nperms)
    fill!(table, zero(eltype(table)))
    for lface in 1:nlfaces, perm in eachindex(maps[lface])
        trace = lface + nlfaces*(perm-1)
        table[:, (1:npoints) .+ npoints*(trace-1)] =
            tabulate_shape_functions(f, reffe, map(maps[lface][perm], points))
    end
    table
end

# Outward unit normals of the local faces of the reference cell.
struct ReferenceNormalData{A}
    reference_normals::A # Vector{SVector{D}}, [local face]
end

function reference_normal_data(mesh::AbstractMesh, ::Val{D}) where D
    Drid = single_reference_id(face_reference_id(mesh, D))
    refcell = reference_spaces(mesh, Val(D))[Drid]
    ReferenceNormalData(collect(GT.normals(GT.mesh(GT.domain(refcell)))))
end

reference_normals(a::ReferenceNormalData) = a.reference_normals

# Square root of the generated geometry (face measures and unit normals). It stays
# correctly rounded under `fastmath`: CUDA.jl's fast math lowers FP64 `sqrt` to
# `rcp.approx(rsqrt.approx(x))` (about 1e-6 relative), so the CUDA extension maps
# this function to `sqrt.rn` on the device. On the CPU it is `Base.sqrt`.
@inline ieee_sqrt(x) = Base.sqrt(x)
@inline ieee_norm(v) = ieee_sqrt(v⋅v)

# A zero vector stays zero, as in map_unit_normal.
@inline function unit_vector(v)
    m = ieee_norm(v)
    m < eps(typeof(m)) ? zero(v) : v/m
end

# Combined bundle of the bundles above, kept for direct (non-generated) use.
function mesh_integration_data(mesh::AbstractMesh, Q::AbstractQuadrature)
    d = num_dims(GT.domain(Q))
    geometry = reference_geometry_data(mesh, Q)
    MeshIntegrationData(ElementMajorLayout(),
        node_coordinates(mesh_coordinate_data(mesh)),
        face_nodes(mesh_face_node_data(mesh, Val(d))),
        reference_gradients(geometry), reference_weights(geometry))
end


# Domain-local integration face -> mesh face ID, shared without copying.
struct DomainIntegrationData{F}
    domain_faces::F # Integer vector returned by GT.faces(domain), typically Vector{Ti}.
                    # [domain_face] -> global mesh face ID; aliases the domain's array.
end

domain_integration_data(domain) = DomainIntegrationData(GT.faces(domain))
domain_faces(data::DomainIntegrationData) = data.domain_faces


# check whether it is possible to load the layout and type to the GPU, although these are only used for construction and type inference
struct SpaceIntegrationData{F,A}
    # layout::L # ElementMajorLayout or EntryMajorLayout
    tabulate_function::F # tabulated functions over the reference element. maybe not needed
    # type::Type{T} # element type of the CPU tabulation, including its static shape
    reference_tabulator::A # layout: Matrix{T}   indexed by reference_gradients[dof, point] 
end


reference_tabulator(a::SpaceIntegrationData) = a.reference_tabulator

# Tabulation of `f` applied to the shape functions of V at the points of Q. If Q
# integrates over the cells of V, the table is [dof, point] (cell_tabulation). If Q
# integrates over the (D-1)-faces of V's D-cells (boundary and skeleton integrals),
# it is the trace table [dof, point + npoints*(trace-1)] (trace_tabulation).
function space_integration_data(f, V::AbstractSpace, Q::AbstractQuadrature)
    d = num_dims(GT.domain(Q))
    D = num_dims(GT.domain(V))
    # The table snapshots parameters captured by f; rebuild it when they change.
    d == D && return SpaceIntegrationData(f, cell_tabulation(f, V, Q))
    d+1 == D && return SpaceIntegrationData(f, trace_tabulation(f, V, Q))
    throw(ArgumentError("Cannot tabulate a $D-dimensional space at $d-dimensional quadrature points"))
end

function cell_tabulation(f, V::AbstractSpace, Q::AbstractQuadrature)
    dom = GT.domain(Q)
    mesh = GT.mesh(dom)
    d = num_dims(dom)
    reference_ids = face_reference_id(mesh)
    rid = reference_ids[d+1][1] # assuming that there is only 1 element type in the mesh or the selected subset.
    @assert all(x -> x == rid, reference_ids[d+1])
    point_to_x = coordinates(reference_quadratures(Q)[rid])
    tabulate_shape_functions(f, reference_spaces(V)[rid], point_to_x)
end

"""
    curl(u,x)

Return the curl of the vector-valued function `u` at the point `x`: a vector in 3D, and the number `∂₁u₂-∂₂u₁` in 2D.

In a form, `u` is a form argument or a field. The result is the curl of `ForwardDiff.jacobian(u,x)`, but for Nédélec
spaces it is evaluated without the Jacobian, which is considerably faster.

# Level

Basic
"""
curl(u,x) = curl_of_jacobian(ForwardDiff.jacobian(u,x))

curl_of_jacobian(J::StaticMatrix{2,2}) = J[2,1]-J[1,2]
curl_of_jacobian(J::StaticMatrix{3,3}) = SVector(J[3,2]-J[2,3],J[1,3]-J[3,1],J[2,1]-J[1,2])

is_tabulated_function(f) = f === value || f === ForwardDiff.gradient || f === ForwardDiff.jacobian || f === curl

# Table of `f` for a tensor-valued Lagrange space arranged as [component, node, point]
# (C components; `point` as in space_integration_data). Same values as the [dof, point]
# table of `f`, a reshape (local DOF (node-1)*C + component, see tensor_dof_layout).
# Assembly loops index it with their component and node loop variables
# (field_dof_layouts) instead of a DOF computed from them.
struct TensorDofTable{F,C} end

tensor_dof_table(f,C) = TensorDofTable{typeof(f),C}()
table_function(::TensorDofTable{F}) where F = F.instance
is_tabulated_function(::TensorDofTable) = true
modif_expr(t::TensorDofTable, v_expr, invJ_expr) = modif_expr(table_function(t), v_expr, invJ_expr)

function space_integration_data(t::TensorDofTable{F,C}, V::AbstractSpace, Q::AbstractQuadrature) where {F,C}
    table = reference_tabulator(space_integration_data(table_function(t), V, Q))
    SpaceIntegrationData(t, reshape(table, C, div(size(table,1), C), size(table,2)))
end

# Tabulation of the scalar factor s_node of the shape functions s_node(x) e_c of a tensor-valued
# Lagrange space (has_lagrange_scalar_basis): the values s_node(x) for `value`, the gradients
# ∇s_node(x) for `ForwardDiff.jacobian`. Table [node, point].
struct TensorScalarFactor{F} end

tensor_scalar_factor(f) = TensorScalarFactor{typeof(f)}()
scalar_factor_operator(::TensorScalarFactor{typeof(value)}) = value
scalar_factor_operator(::TensorScalarFactor{typeof(ForwardDiff.jacobian)}) = ForwardDiff.gradient
is_tabulated_function(::TensorScalarFactor) = true
# The physical gradient of the scalar factor is mapped like a gradient, J⁻ᵀ∇̂s.
modif_expr(func::TensorScalarFactor, v_expr, invJ_expr) =
    modif_expr(scalar_factor_operator(func), v_expr, invJ_expr)

function tabulate_shape_functions(f::TensorScalarFactor, reffe, points)
    scalar = lagrange_scalar_shape_functions(reffe)
    op = scalar_factor_operator(f)
    [op(s, x) for s in scalar, x in points]
end

function tabulate_shape_functions(f, reffe, points)
    if is_tabulated_function(f)
        collect(permutedims(tabulator(reffe)(f, points), (2, 1)))
    else
        # General operators need the complete shape, after the basis change.
        # In particular, nonlinear operators cannot be applied to the primal
        # basis before multiplying by the basis transformation matrix.
        [f(s, x) for s in shape_functions(reffe), x in points]
    end
end


# DOFData preserves the global DOFs per face, as a table with one column per face.
# TODO: review dofs_expr for boundary and skeleton. Now the global dof accessing for interior is clear.
struct DOFData{A}
    face_dofs::A # CPU: Matrix{Ti}, with integer DOF IDs Ti and one contiguous column per cell.
                 # [local_dof,mesh_cell] -> global DOF ID within this field's space.
                 # Positive IDs index free DOFs; negative IDs encode Dirichlet DOFs; 0 pads
                 # the columns of faces with fewer DOFs (spaces on a subset of the faces).
                 # With uniform counts, shares the space's packed face_dofs.data buffer
                 # without copying DOF IDs.
end

function DOFData(space::AbstractSpace)
    dofs = face_dofs(space)
    nfaces = length(dofs)
    ptrs = dofs.ptrs
    ndofs = nfaces == 0 ? 0 : maximum(face->Int(ptrs[face+1]-ptrs[face]),1:nfaces)
    # Every face has the maximum count: share the packed buffer without copying.
    length(dofs.data) == ndofs*nfaces && return DOFData(reshape(dofs.data,ndofs,nfaces))
    # Spaces on a subset of their mesh faces (e.g. a Lagrange multiplier on the boundary
    # faces) have empty DOF lists on the other faces: pad with DOF 0 (skip_dof skips it).
    padded = zeros(eltype(dofs.data),ndofs,nfaces)
    for face in 1:nfaces
        dofs_face = dofs[face]
        padded[1:length(dofs_face),face] = dofs_face
    end
    DOFData(padded)
end
face_dofs(data::DOFData) = data.face_dofs

# Adapt prepared arrays without repacking or changing their layout. In particular,
# element-major vectors/matrices of StaticArrays keep their isbits element types.
# Reference tabulations are transferred as arrays, independently of their size.
Adapt.@adapt_structure MeshIntegrationData
Adapt.@adapt_structure MeshCoordinateData
Adapt.@adapt_structure MeshFaceNodeData
Adapt.@adapt_structure ReferenceGeometryData
Adapt.@adapt_structure MeshFaceSideData
Adapt.@adapt_structure ReferenceNormalData
Adapt.@adapt_structure DomainIntegrationData
Adapt.@adapt_structure SpaceIntegrationData
Adapt.@adapt_structure DOFData

# Signs of the shape functions of a space, [local_dof,mesh_cell] (Raviart-Thomas spaces).
struct DOFSignData{A}
    dof_signs::A
end

DOFSignData(space::AbstractSpace) = DOFSignData(dof_signs(space))
dof_signs(data::DOFSignData) = data.dof_signs
Adapt.@adapt_structure DOFSignData

dof_signs_expr(V_expr) = :(dof_signs(DOFSignData($V_expr)))

# Map from the reference to the physical shape functions of a space.
struct IdentityShapeMap end      # s(x) = ŝ(x̂), e.g. Lagrange spaces
struct ContravariantPiolaMap end # s(x) = ±J/|det(J)| ŝ(x̂), Raviart-Thomas spaces (see dof_signs)
struct CovariantPiolaMap end     # s(x) = J⁻ᵀ ŝ(x̂), Nédélec spaces (see nedelec.jl)

shape_function_map(space::AbstractSpace) = IdentityShapeMap()
shape_function_map(space::RaviartThomasMeshSpace) = ContravariantPiolaMap()
is_piola_map(shape_map) = !(shape_map isa IdentityShapeMap)

# DOFs of the cell of `space` at mesh face `face_expr`: the face itself for interior
# integrals, the cell on side `face_around_expr` for boundary and skeleton integrals.
# The side cell is read with the same expression as in the geometry (jacobian_expr,
# with the side from integration_side_expr), so a kernel loads it once.
function dofs_expr(space, integration_domain, space_expr, mesh_expr, face_expr, face_around_expr)
    D = num_dims(space)
    d = num_dims(integration_domain)
    cell_expr = if d == D
        face_expr
    elseif d+1 == D
        :(face_side_cells($(face_side_data_expr(mesh_expr, d)))[$face_around_expr, $face_expr])
    elseif D < d
        # Inactive field (no sides, see max_num_faces_around): never evaluated.
        return :nothing
    else
        throw(ArgumentError("DOFs of $D-cells on $d-faces are only supported for d == D or d+1 == D"))
    end
    :(view(face_dofs(DOFData($space_expr)),:,$cell_expr))
end

function field_dofs_expr(space, integration_domain, space_expr, quadrature_expr, field_expr, face_expr, face_around_expr)
    mesh_expr = integration_mesh_expr(quadrature_expr)
    mesh_face_expr = integration_face_expr(quadrature_expr,face_expr)
    expressions = ntuple(num_fields(space)) do field
        field_space = GT.field(space,field)
        side_expr = integration_side_expr(field_space,integration_domain,quadrature_expr,face_expr,face_around_expr)
        dofs_expr(field_space, integration_domain, :(GT.field($space_expr,$field)),
            mesh_expr, mesh_face_expr, side_expr)
    end
    :(($(expressions...),)[$field_expr])
end

# Side of the D-cell around the integration face `face_expr` (domain-local) whose
# data are evaluated: the domain's faces_around for boundary integrals, `side_expr`
# otherwise. Form arguments, unit normals and DOFs all take the side from here, so
# their expressions are equal and a kernel loads the side and the cell once.
integration_side_expr(space, args...) = integration_side_expr(num_dims(space), args...)

function integration_side_expr(D::Integer, integration_domain, quadrature_expr, face_expr, side_expr)
    d = num_dims(integration_domain)
    if d+1 == D && faces_around(integration_domain) !== nothing
        return :(GT.faces_around(GT.domain($quadrature_expr))[$face_expr])
    end
    side_expr
end

# View packed StaticArrays as scalars without copying. Flatten all static
# dimensions into one component axis, including single-component/empty arrays.
function integration_scalar_view(values::AbstractArray{T}) where {T<:StaticArray}
    reshape(reinterpret(eltype(T), vec(values)), length(T), size(values)...)
end

integration_entry_major_layout(values::AbstractArray) = permutedims(values, (2, 1))

function integration_entry_major_layout(values::AbstractArray{T}) where {T<:StaticArray}
    scalars = integration_scalar_view(values)
    permutedims(scalars, reverse(ntuple(identity, ndims(scalars))))
end

function integration_element_major_layout(values::AbstractArray, ::Type{T}) where {T}
    permutedims(values, (2, 1))
end

function integration_element_major_layout(values::AbstractArray, ::Type{T}) where {T<:StaticArray}
    # Allocate the final packed buffer and permute directly into its scalar view.
    # Reinterpreting an intermediate permutation would leave a wrapper instead
    # of the plain arrays expected by the element-major layout.
    result = Array{T}(undef, reverse(Base.front(size(values))))
    permutedims!(integration_scalar_view(result), values,
        reverse(ntuple(identity, ndims(values))))
    result
end

# function to_layout(data::SpaceIntegrationData, layout)
#     if isa(layout, EntryMajorLayout) && isa(data.layout, ElementMajorLayout)
#         reference_tabulator = integration_entry_major_layout(data.reference_tabulator)
#     elseif isa(layout, ElementMajorLayout) && isa(data.layout, EntryMajorLayout)
#         reference_tabulator = integration_element_major_layout(data.reference_tabulator, data.type)
#     else
#         return data
#     end
#     SpaceIntegrationData(layout, data.tabulate_function, data.type, reference_tabulator)
# end

function to_layout(data::MeshIntegrationData, layout)
    if isa(layout, EntryMajorLayout) && isa(data.layout, ElementMajorLayout)
        node_coordinates = integration_entry_major_layout(data.node_coordinates)
        face_nodes = integration_entry_major_layout(data.face_nodes)
        # reference_gradients = integration_entry_major_layout(data.reference_gradients)
    elseif isa(layout, ElementMajorLayout) && isa(data.layout, EntryMajorLayout)
        # We assume that the mesh data are always vectors (dimension >= 2)
        coordinates_type = SVector{size(data.node_coordinates, 2), eltype(data.node_coordinates)}
        nodes_type = SVector{size(data.face_nodes, 2), eltype(data.face_nodes)}
        node_coordinates = integration_element_major_layout(data.node_coordinates, coordinates_type)
        face_nodes = integration_element_major_layout(data.face_nodes, nodes_type)
        # gradients_type = SVector{size(data.reference_gradients, 3), eltype(data.reference_gradients)}
        # reference_gradients = integration_element_major_layout(data.reference_gradients, gradients_type)
    else
        return data
    end
    # Weights already have the same contiguous layout on both sides, and all threads may load the same reference data point at a time.
    MeshIntegrationData(layout, node_coordinates, face_nodes, data.reference_gradients, data.reference_weights)
end


# TODO: expressions to be moved into compiler.jl when it is stable
# TODO: test the expressions against existing accessors

# TODO: remove this when we can evaluate code in GT. This is only used for external debugs
function _GT_debug_eval(expr)
    eval(expr)
end

# Di,Dj: 2 jacobian matrix dims; z: zero scalar value of the matrix;
# nlnodes: number of local nodes; lnode_to_node: local node to global node
# node_to_x: global node to coordinate; lnode_s: tabulated gradient



function jacobian_sum_body_expr(Di, Dj, z, nlnodes; is_simplex=false, gathered=false, unroll_nodes=false) # TODO: implement for simplex elements
    # copied from another file. maybe we want to change it later to have a faster jacobian computation
    result = Expr(:block)
    symbols = []
    for j in 1:Dj
        for i in 1:Di 
            v = Symbol("j$i$j")
            push!(symbols, v)
            push!(result.args, :($v=$z))
        end
    end
    
    body = []
    if gathered
        push!(body, :(x = coordinates[lnode]))
    else
        push!(body, :(node = lnode_to_node[lnode]))
        push!(body, :(x = node_to_x[node]))
    end
    push!(body, :(s = lnode_s[lnode, point]))
    for i in 1:Di
        for j in 1:Dj
            v = Symbol("j$i$j")
            push!(body, :($v += x[$i] * s[$j]))
        end
    end

    loop = quote
        for lnode in 1:$nlnodes
            $(body...)
        end
    end

    if unroll_nodes
        loop = with_codegen_names(() -> ast_loop_unroll(loop))
    end
    push!(result.args, loop)
    push!(result.args, :(SMatrix{$Di, $Dj}($(symbols...))) )
    result
end

function jacobian_sum_function_expr(Di, Dj, z, nlnodes; is_simplex=false)
    result = jacobian_sum_body_expr(Di, Dj, z, nlnodes; is_simplex)
    :((lnode_to_node, node_to_x, lnode_s, point) -> begin
        $result
    end
    )
end

# All geometry metadata are static; the callable captures no integration data.
struct JacobianSumCallable{Di,Dj,Z,N,Simplex} <: Function end

@inline @generated function (::JacobianSumCallable{Di,Dj,Z,N,Simplex})(
        lnode_to_node,node_to_x,lnode_s,point) where {Di,Dj,Z,N,Simplex}
    jacobian_sum_body_expr(Di,Dj,Z,N;is_simplex=Simplex)
end

@inline function gather_element_coordinates(nodes::SVector{N},coordinates) where N
    SVector(ntuple(i -> (@inbounds coordinates[nodes[i]]),Val(N)))
end

struct GatheredJacobianSumCallable{Sum,Unroll} <: Function end

GatheredJacobianSumCallable(::Sum,::Val{Unroll}) where {Sum<:JacobianSumCallable,Unroll} =
    GatheredJacobianSumCallable{Sum,Unroll}()

@inline @generated function (::GatheredJacobianSumCallable{JacobianSumCallable{Di,Dj,Z,N,Simplex},Unroll})(
        coordinates::SVector{N},lnode_s,point) where {Di,Dj,Z,N,Simplex,Unroll}
    jacobian_sum_body_expr(Di,Dj,Z,N;is_simplex=Simplex,gathered=true,unroll_nodes=Unroll)
end

# Expressions requesting the minimal integration bundles (see compiler_data.jl).
node_coordinates_expr(mesh_expr) = :(node_coordinates(mesh_coordinate_data($mesh_expr)))
face_nodes_expr(mesh_expr, d) = :(face_nodes(mesh_face_node_data($mesh_expr, $(Val(d)))))
reference_geometry_expr(mesh_expr, Q_expr) = :(reference_geometry_data($mesh_expr, $Q_expr))

# Where the expression helpers evaluate cell data, relative to the integration face
# (the fields are expressions). The helpers dispatch on it, so one name
# (jacobian_expr, shape_function_expr, ...) serves interior, boundary and skeleton
# integrals. A bare face expression stands for FaceLocation(face).
abstract type IntegrationLocation end

# The integration face itself: a cell of an interior integral, or a boundary or
# skeleton face for its own measure.
struct FaceLocation{F} <: IntegrationLocation
    face::F # mesh face ID of the integration face
end

# The D-cell on side `side` of the integration (D-1)-face `face`, for boundary and
# skeleton integrals. Its data are traced on the face (see trace_tabulation).
struct FaceSideLocation{F,S} <: IntegrationLocation
    face::F # mesh face ID of the integration (D-1)-face
    side::S # 1 or 2: index of the incident cell, as in mesh_face_side_data
end

# Side data of the integration d-faces (d = num_dims of the integration domain).
face_side_data_expr(mesh_expr, d::Integer) = :(mesh_face_side_data($mesh_expr, $(Val(d)), $(Val(d+1))))

# Column of a reference table at quadrature point `q_expr`: the point for cell
# tables, point + npoints*(trace-1) for trace tables.
table_point_expr(Q, mesh_expr, location::FaceLocation, q_expr) = q_expr

function table_point_expr(Q, mesh_expr, location::FaceSideLocation, q_expr)
    npoints = max_num_points(Q)
    trace_expr = :(face_side_traces($(face_side_data_expr(mesh_expr, num_dims(GT.domain(Q)))))[$(location.side), $(location.face)])
    :($q_expr + $npoints * ($trace_expr - 1))
end

# Number of columns of the reference tables of a D-dimensional space for the rule Q (cell or trace tables).
function num_table_columns(Q::AbstractQuadrature, D)
    d = num_dims(GT.domain(Q))
    d == D ? max_num_points(Q) : max_num_points(Q)*prod(num_reference_traces(GT.mesh(GT.domain(Q)), Val(d), Val(D)))
end

# The same for the reference table of the shape functions of V. A space whose reference shape
# functions depend on the orientation of the cell has one block of columns per orientation.
shape_table_point_expr(V, Q, mesh_expr, V_expr, location, q_expr) =
    table_point_expr(Q, mesh_expr, location, q_expr)

function coordinate_expr(Q, mesh_expr, Q_expr, f_expr, q_expr)
    d = num_dims(GT.domain(Q))
    node_to_x_expr = node_coordinates_expr(mesh_expr)
    lnode_to_node_expr = :($(face_nodes_expr(mesh_expr, d))[$f_expr])
    space_expr = :(mesh_space($mesh_expr, Val($d)))
    space_data_expr = :(space_integration_data(value, $space_expr, $Q_expr))
    lnode_s_expr = :(reference_tabulator($space_data_expr))

    :(physical_point_value($node_to_x_expr, $lnode_to_node_expr, $lnode_s_expr, $q_expr))
end



jacobian_expr(mesh, Q, mesh_expr, Q_expr, f_expr, q_expr) =
    jacobian_expr(mesh, Q, mesh_expr, Q_expr, FaceLocation(f_expr), q_expr)

# Jacobian of the integration d-face at its quadrature point `q_expr`.
function jacobian_expr(mesh, Q, mesh_expr, Q_expr, location::FaceLocation, q_expr)
    # mesh, quadrature rule (FaceQuadrature), 4 symbols for mesh, quadrature, face (the element) id, quadrature point id
    d = num_dims(GT.domain(Q))
    lnode_to_node_expr = :($(face_nodes_expr(mesh_expr, d))[$(location.face)])
    node_to_x_expr = node_coordinates_expr(mesh_expr)
    lnode_s_expr = :(reference_gradients($(reference_geometry_expr(mesh_expr, Q_expr))))

    z = zero(eltype(GT.node_coordinates(mesh)))
    z_element = zero(eltype(z))
    Di = length(z)
    Dj = num_dims(GT.domain(Q))
    nlnodes = length(first(GT.face_nodes(mesh,Dj)))
    sum_function = JacobianSumCallable{Di,Dj,z_element,nlnodes,false}()
    :(($sum_function)($lnode_to_node_expr, $node_to_x_expr, $lnode_s_expr, $q_expr))
end

# Jacobian of the D-cell on the given side of the integration d-face, D = d+1, at
# the face quadrature point `q_expr`. Same data as the legacy
# physical_map_accessor(ForwardDiff.jacobian, measure, Val(D)) on faces.
function jacobian_expr(mesh, Q, mesh_expr, Q_expr, location::FaceSideLocation, q_expr)
    D = num_dims(GT.domain(Q)) + 1
    cell_expr = :(face_side_cells($(face_side_data_expr(mesh_expr, num_dims(GT.domain(Q)))))[$(location.side), $(location.face)])
    lnode_to_node_expr = :($(face_nodes_expr(mesh_expr, D))[$cell_expr])
    node_to_x_expr = node_coordinates_expr(mesh_expr)
    geometry_space_expr = :(mesh_space($mesh_expr, $(Val(D))))
    lnode_s_expr = :(reference_tabulator(space_integration_data($(ForwardDiff.gradient), $geometry_space_expr, $Q_expr)))
    point_expr = table_point_expr(Q, mesh_expr, location, q_expr)
    z = zero(eltype(GT.node_coordinates(mesh)))
    nlnodes = length(first(GT.face_nodes(mesh, D)))
    sum_function = JacobianSumCallable{length(z),D,zero(eltype(z)),nlnodes,false}()
    :(($sum_function)($lnode_to_node_expr, $node_to_x_expr, $lnode_s_expr, $point_expr))
end

function physical_map_expr(func, mesh, Q, mesh_expr, Q_expr, f_expr, q_expr; func_expr=func)
    if func === value
        return coordinate_expr(Q, mesh_expr, Q_expr, f_expr, q_expr)
    elseif func === ForwardDiff.jacobian
        return jacobian_expr(mesh, Q, mesh_expr, Q_expr, f_expr, q_expr)
    end

    d = num_dims(GT.domain(Q))
    rid = first(face_reference_id(Q))
    functions_expr = :(shape_functions(reference_spaces($mesh_expr, Val($d))[$rid]))
    xi_expr = :(coordinates(reference_quadratures($Q_expr)[$rid])[$q_expr])
    node_x_expr = node_coordinates_expr(mesh_expr)
    nodes_expr = :($(face_nodes_expr(mesh_expr, d))[$f_expr])
    :(evaluate_physical_map($func_expr, $functions_expr, $node_x_expr, $nodes_expr, $xi_expr))
end


function change_of_measure_expr(J, Di, Dj)
    if Di == Dj
        return :(abs(det($J)))
    elseif Di == 3 && Dj == 2
        return :(ieee_norm(cross($J[:,1], $J[:,2]))) # Note: Julia col-major
    else
        return :(ieee_sqrt(det(transpose($J)*$J)))
    end
    # potential optimization for 4x3, but we don't implement this.  
    # elseif M == 4 && N == 3
    #     # Cauchy-Binet: the squared volume is the sum of squared 3x3
    #     # minors. Reuse the six 2x2 minors of the first two columns.
    #     a12 = J[1,1]*J[2,2] - J[2,1]*J[1,2]
    #     a13 = J[1,1]*J[3,2] - J[3,1]*J[1,2]
    #     a14 = J[1,1]*J[4,2] - J[4,1]*J[1,2]
    #     a23 = J[2,1]*J[3,2] - J[3,1]*J[2,2]
    #     a24 = J[2,1]*J[4,2] - J[4,1]*J[2,2]
    #     a34 = J[3,1]*J[4,2] - J[4,1]*J[3,2]
    #     minors = SVector(
    #         J[1,3]*a23 - J[2,3]*a13 + J[3,3]*a12,
    #         J[1,3]*a24 - J[2,3]*a14 + J[4,3]*a12,
    #         J[1,3]*a34 - J[3,3]*a14 + J[4,3]*a13,
    #         J[2,3]*a34 - J[3,3]*a24 + J[4,3]*a23)
    #     return norm(minors)
    # end
end

function weight_expr(mesh, Q, mesh_expr, Q_expr, f_expr, q_expr) # mesh, quadrature rule (FaceQuadrature), face (the element) id, quadrature point id
    rw_expr = :(reference_weights($(reference_geometry_expr(mesh_expr, Q_expr)))[$q_expr])

    dom = GT.domain(Q)
    if is_reference_domain(dom)
        return rw_expr
    end

    J_expr = jacobian_expr(mesh, Q, mesh_expr, Q_expr, f_expr, q_expr)
    z = zero(eltype(GT.node_coordinates(mesh)))
    d = num_dims(dom)
    Di = length(z)
    Dj = d

    change_of_measure = change_of_measure_expr(J_expr, Di, Dj)

    :($change_of_measure * $rw_expr)
end


@inline function adjugate(J::StaticMatrix{1,1,T}) where {T}
    SMatrix{1,1,T}(one(T))
end

@inline function adjugate(J::StaticMatrix{2,2,T}) where {T}
    SMatrix{2,2,T}(J[2,2], -J[2,1], -J[1,2], J[1,1])
end

@inline function adjugate(J::StaticMatrix{3,3,T}) where {T}
    c11 = J[2,2]*J[3,3] - J[2,3]*J[3,2]
    c12 = J[2,3]*J[3,1] - J[2,1]*J[3,3]
    c13 = J[2,1]*J[3,2] - J[2,2]*J[3,1]
    c21 = J[1,3]*J[3,2] - J[1,2]*J[3,3]
    c22 = J[1,1]*J[3,3] - J[1,3]*J[3,1]
    c23 = J[1,2]*J[3,1] - J[1,1]*J[3,2]
    c31 = J[1,2]*J[2,3] - J[1,3]*J[2,2]
    c32 = J[1,3]*J[2,1] - J[1,1]*J[2,3]
    c33 = J[1,1]*J[2,2] - J[1,2]*J[2,1]
    SMatrix{3,3,T}(c11, c12, c13, c21, c22, c23, c31, c32, c33)
end

@inline function adjugate(J::StaticMatrix{N,N,T}) where {N,T}
    indices = SVector{N}(1:N)
    entries = ntuple(Val(N*N)) do k
        i = mod1(k, N)
        j = cld(k, N)
        rows = StaticArrays.deleteat(indices, j)
        cols = StaticArrays.deleteat(indices, i)
        cofactor = det(J[rows, cols])
        isodd(i + j) ? -cofactor : cofactor
    end
    SMatrix{N,N,T}(entries)
end

# For real full-column-rank geometry Jacobians, J^+ = (J^T J)^(-1) J^T.
# Here J^+ denotes the Moore-Penrose pseudoinverse and J^T the transpose.
# These explicit formulas assume full rank and do not truncate singular values.
@inline function jacobian_pinv(J::StaticMatrix{2,1,T}) where T
    # Curve: J = a, s = a^T a, and J^+ = a^T * (1/s).
    a1 = J[1,1]
    a2 = J[2,1]
    r = inv(a1*a1 + a2*a2)
    SMatrix{1,2}(a1*r, a2*r)
end

@inline function jacobian_pinv(J::StaticMatrix{3,1,T}) where T
    # Curve: J = a, s = a^T a, and J^+ = a^T * (1/s).
    a1 = J[1,1]
    a2 = J[2,1]
    a3 = J[3,1]
    r = inv(a1*a1 + a2*a2 + a3*a3)
    SMatrix{1,3}(a1*r, a2*r, a3*r)
end

@inline function jacobian_pinv(J::StaticMatrix{3,2,T}) where T
    # Surface: J = [a b], n = a x b, s = n^T n = det(J^T J), q = n * (1/s).
    # J^+ has rows (b x q)^T and (q x a)^T; x denotes the cross product.
    # Scaling the shared normal first costs 24 multiplies, 11 adds/subtracts,
    # and one division in total. The integration measure is sqrt(s).
    a1 = J[1,1]
    a2 = J[2,1]
    a3 = J[3,1]
    b1 = J[1,2]
    b2 = J[2,2]
    b3 = J[3,2]
    n1 = a2*b3 - a3*b2
    n2 = a3*b1 - a1*b3
    n3 = a1*b2 - a2*b1
    r = inv(n1*n1 + n2*n2 + n3*n3)
    q1 = n1*r
    q2 = n2*r
    q3 = n3*r
    u1 = b2*q3 - b3*q2
    u2 = b3*q1 - b1*q3
    u3 = b1*q2 - b2*q1
    v1 = q2*a3 - q3*a2
    v2 = q3*a1 - q1*a3
    v3 = q1*a2 - q2*a1
    SMatrix{2,3}(u1, v1, u2, v2, u3, v3)
end

@inline jacobian_pinv(J) = pinv(J)

# Inverse (square) or pseudoinverse of a Di x Dj geometry Jacobian. The square
# expression is shared syntactically by gradients and normals, so CSE reuses it.
function inverse_jacobian_expr(J_expr, Di, Dj)
    Di == Dj ? :(adjugate($J_expr) * inv(det($J_expr))) : :(jacobian_pinv($J_expr))
end

# Outward unit normal of the D-cell on the given side of the integration
# (D-1)-face. On a reference domain it is the reference normal of the cell's local
# face (as unit_normal_accessor_reference). On a physical domain the reference normal
# is mapped with the inverse Jacobian, or its pseudoinverse on manifolds (Di > D), as
# the legacy map_unit_normal(J, n_ref), and normalized with ieee_norm.
function unit_normal_expr(mesh, Q, mesh_expr, Q_expr, location::FaceSideLocation, q_expr)
    D = num_dims(GT.domain(Q)) + 1
    lface_expr = :(face_side_lfaces($(face_side_data_expr(mesh_expr, num_dims(GT.domain(Q)))))[$(location.side), $(location.face)])
    n_expr = :(reference_normals(reference_normal_data($mesh_expr, $(Val(D))))[$lface_expr])
    is_reference_domain(GT.domain(Q)) && return n_expr
    J_expr = jacobian_expr(mesh, Q, mesh_expr, Q_expr, location, q_expr)
    Di = num_ambient_dims(mesh)
    :(unit_vector(transpose($(inverse_jacobian_expr(J_expr, Di, D))) * $n_expr))
end

# TODO: unroll modif, determinant, transpose, adjugate ... later
function modif_expr(func::typeof(ForwardDiff.gradient), v_expr, invJ_expr)
    :(transpose($invJ_expr) * $v_expr)
end

function modif_expr(func::typeof(ForwardDiff.jacobian), v_expr, invJ_expr)
    :($v_expr*$invJ_expr)
end

function modif_expr(func::typeof(value), v_expr, invJ_expr)
    v_expr
end

# TODO: physical map and shape function expression for untabulated functions are generated by AI.
# This is not efficient, and maybe not needed later. We do not check it in our benchmarks.
# We need to check whether the reference function arrays are available on GPUs.
function physical_map_value(xi, reference_functions, node_x, nodes)
    x = node_x[nodes[1]] * reference_functions[1](xi)
    for lnode in 2:length(nodes)
        x += node_x[nodes[lnode]] * reference_functions[lnode](xi)
    end
    x
end

function evaluate_physical_map(func, reference_functions, node_x, nodes, xi)
    phi = q -> physical_map_value(q, reference_functions, node_x, nodes)
    func(phi, xi)
end

# TODO: check if it is efficient, or if it is really needed for an efficient code with tabulation
function physical_point_value(node_x, nodes, reference_values, point)
    x = node_x[nodes[1]] * reference_values[1,point]
    for lnode in 2:length(nodes)
        x += node_x[nodes[lnode]] * reference_values[lnode,point]
    end
    x
end

# The same from gathered coordinates, with literal node indices as the unrolled Jacobian.
@inline @generated function gathered_point_value(coordinates::SVector{N},reference_values,point) where N
    terms = map(lnode -> :(coordinates[$lnode]*reference_values[$lnode,point]),1:N)
    :(@inbounds $(foldl((a,b) -> :($a+$b),terms)))
end

function physical_shape_function(s_ref, geometry_functions, node_x, nodes, xi0)
    function phi(xi)
        physical_map_value(xi, geometry_functions, node_x, nodes)
    end
    inverse_phi = inv_map(phi, xi0)
    x -> s_ref(inverse_phi(x))
end

# The same for a Raviart-Thomas space: with the contravariant Piola map and the sign of the
# DOF (see dof_signs).
function piola_shape_function(s_ref, geometry_functions, node_x, nodes, xi0, sign)
    phi(xi) = physical_map_value(xi, geometry_functions, node_x, nodes)
    inverse_phi = inv_map(phi, xi0)
    function shape(x)
        xi = inverse_phi(x)
        J = ForwardDiff.jacobian(phi, xi)
        (sign/abs(det(J)))*(J*s_ref(xi))
    end
end

function evaluate_physical_shape(func, s_ref, geometry_functions, node_x,
        nodes, reference_values, point, xi0)
    s_phys = physical_shape_function(s_ref, geometry_functions, node_x, nodes, xi0)
    x_q = physical_point_value(node_x, nodes, reference_values, point)
    func(s_phys, x_q)
end

function form_argument_function(func, shape, mask)
    function argument(x)
        v = func(shape,x)
        ifelse(mask,v,zero(v))
    end
end

# Untabulated shape, returned as a function of reference or physical coordinates.
# As in the tabulated overload, f_expr is a global mesh face ID, of the dimension of V.
function shape_function_expr(V, mesh_expr, V_expr, f_expr, i_expr)
    rid_expr = :(face_reference_id($V_expr)[$f_expr])
    shape_expr = reference_shape_function_expr(V, V_expr, rid_expr, f_expr, i_expr)
    is_reference_domain(GT.domain(V)) && return shape_expr

    d = num_dims(GT.domain(V))
    geometry_rid_expr = :(face_reference_id($mesh_expr, $d)[$f_expr])
    geometry_space_expr = :(reference_spaces($mesh_expr, Val($d))[$geometry_rid_expr])
    functions_expr = :(shape_functions($geometry_space_expr))
    node_x_expr = :(node_coordinates($mesh_expr))
    nodes_expr = :(face_nodes($mesh_expr, $d)[$f_expr])
    xi0_expr = :(zero(first(node_coordinates($geometry_space_expr))))
    shape_map = shape_function_map(V)
    if shape_map isa ContravariantPiolaMap
        sign_expr = :($(dof_signs_expr(V_expr))[$i_expr, $f_expr])
        return :(piola_shape_function($shape_expr, $functions_expr, $node_x_expr, $nodes_expr, $xi0_expr, $sign_expr))
    elseif shape_map isa CovariantPiolaMap
        return :(physical_covariant_shape_function($shape_expr, $functions_expr, $node_x_expr, $nodes_expr, $xi0_expr))
    end
    :(physical_shape_function($shape_expr, $functions_expr, $node_x_expr, $nodes_expr, $xi0_expr))
end

# Reference shape function `i_expr` of V on the mesh face `f_expr`, of reference id `rid_expr`.
reference_shape_function_expr(V, V_expr, rid_expr, f_expr, i_expr) =
    :(shape_functions(reference_spaces($V_expr)[$rid_expr])[$i_expr])

shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr, f_expr, q_expr, i_expr) =
    shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr, FaceLocation(f_expr), q_expr, i_expr)

# Tabulated `func` (value, gradient, jacobian, ...) of shape function `i_expr` of V at
# quadrature point `q_expr`. FaceLocation: V lives on the integration faces (interior
# integrals). FaceSideLocation: V lives on the D-cells around the integration
# (D-1)-faces and is traced on the given side (boundary and skeleton integrals).
# Face IDs are mesh face IDs, following the convention in jacobian_expr.
function shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr,
        location::IntegrationLocation, q_expr, i_expr)
    point_expr = shape_table_point_expr(V, Q, mesh_expr, V_expr, location, q_expr)
    space_data_expr = :(space_integration_data($func, $V_expr, $Q_expr))
    # A tuple of indices for tables with several shape dimensions (TensorDofTable).
    i_exprs = i_expr isa Tuple ? i_expr : (i_expr,)
    v_expr = :(reference_tabulator($space_data_expr)[$(i_exprs...), $point_expr])
    shape_map = shape_function_map(V)
    if is_piola_map(shape_map) && is_physical_domain(GT.domain(V))
        if shape_map isa ContravariantPiolaMap
            cell_expr = location_cell_expr(mesh_expr, num_dims(GT.domain(Q)), location)
            v_expr = :($(dof_signs_expr(V_expr))[$i_expr, $cell_expr] * $v_expr)
        end
        return piola_expr(shape_map, func, v_expr, mesh, V, jacobian_expr(mesh, Q, mesh_expr, Q_expr, location, q_expr))
    end
    if is_reference_domain(GT.domain(V)) || func === value ||
            (func isa TensorDofTable && table_function(func) === value) ||
            func isa TensorScalarFactor{typeof(value)}
        return v_expr
    end
    if !is_tabulated_function(func)
        return untabulated_shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr, location, q_expr, i_expr)
    end
    J_expr = jacobian_expr(mesh, Q, mesh_expr, Q_expr, location, q_expr)
    # TODO: (can we process external functions on GPUs?)
    invJ_expr = inverse_jacobian_expr(J_expr, num_ambient_dims(mesh), num_dims(GT.domain(V)))
    modif_expr(func, v_expr, invJ_expr)
end

# Contravariant Piola map of a tabulated value or reference Jacobian of a Raviart-Thomas
# space (see dof_signs). J/|det(J)| does not depend on the DOF.
function piola_expr(::ContravariantPiolaMap, func, v_expr, mesh, V, J_expr)
    Di, D = num_ambient_dims(mesh), num_dims(GT.domain(V))
    Di == D || throw(ArgumentError("Raviart-Thomas spaces require cells of the ambient dimension"))
    map_expr = :($J_expr * inv($(change_of_measure_expr(J_expr, Di, D))))
    func === value && return :($map_expr * $v_expr)
    func === ForwardDiff.jacobian && return :($map_expr * $v_expr * $(inverse_jacobian_expr(J_expr, Di, D)))
    throw(ArgumentError("Raviart-Thomas spaces support the value and the Jacobian of shape functions"))
end

# Covariant Piola map of a tabulated value or reference Jacobian of a Nédélec space. The
# mapped Jacobian is exact on affine cells, the only ones that these spaces accept.
function piola_expr(::CovariantPiolaMap, func, v_expr, mesh, V, J_expr)
    invJ_expr = inverse_jacobian_expr(J_expr, num_ambient_dims(mesh), num_dims(GT.domain(V)))
    func === value && return :(transpose($invJ_expr) * $v_expr)
    func === ForwardDiff.jacobian && return :(transpose($invJ_expr) * $v_expr * $invJ_expr)
    # curl s = J/det(J) curl ŝ in 3D and curl ŝ/det(J) in 2D, with the sign of det(J).
    if func === curl
        r_expr = :(inv(det($J_expr)))
        return num_dims(GT.domain(V)) == 3 ? :(($J_expr * $r_expr) * $v_expr) : :($r_expr * $v_expr)
    end
    throw(ArgumentError("Nédélec spaces support the value, the Jacobian (ForwardDiff.jacobian) and the curl (GT.curl) of shape functions"))
end

function untabulated_shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr,
        location::FaceLocation, q_expr, i_expr)
    num_ambient_dims(mesh) == num_dims(GT.domain(V)) ||
        throw(ArgumentError("General physical shape evaluation requires full-dimensional geometry."))
    # TODO: optimize affine geometry, Phi_e(xi) = A_e * xi + b_e, using
    # s_e(x) = s_ref(A_e^(-1) * (x - b_e)). In particular,
    # grad_x = A_e^(-T) * grad_xi and H_x = A_e^(-T) * H_xi * A_e^(-1).
    # General physical evaluation on curved geometry is not implemented.
    d = num_dims(GT.domain(V))
    rid = first(face_reference_id(Q))
    xi0 = zero(eltype(coordinates(reference_quadratures(Q)[rid])))
    # Callable reference shapes are not stored in the current integration data.
    shape_expr = :(shape_functions(reference_spaces($V_expr)[$rid])[$i_expr])
    geometry_functions_expr = :(shape_functions(reference_spaces($mesh_expr, Val($d))[$rid]))
    node_x_expr = node_coordinates_expr(mesh_expr)
    nodes_expr = :($(face_nodes_expr(mesh_expr, d))[$(location.face)])
    geometry_space_expr = :(mesh_space($mesh_expr, Val($d)))
    geometry_data_expr = :(space_integration_data(value, $geometry_space_expr, $Q_expr))
    geometry_values_expr = :(reference_tabulator($geometry_data_expr))
    :(evaluate_physical_shape($func, $shape_expr, $geometry_functions_expr,
        $node_x_expr, $nodes_expr, $geometry_values_expr, $q_expr, $xi0))
end

function untabulated_shape_function_expr(func, mesh, V, Q, mesh_expr, V_expr, Q_expr,
        location::FaceSideLocation, q_expr, i_expr)
    throw(ArgumentError("Physical traces support value, gradient, and jacobian shape functions"))
end

# Mesh face ID of the cell (or face) that a location refers to.
location_cell_expr(mesh_expr, d, location::FaceLocation) = location.face
location_cell_expr(mesh_expr, d, location::FaceSideLocation) =
    :(face_side_cells($(face_side_data_expr(mesh_expr, d)))[$(location.side), $(location.face)])

# Coefficients of a discrete field at the N nodes of a cell: numbers, or SVectors of the C
# components of a tensor-valued Lagrange field, whose DOFs are ordered (node-1)*C + component.
# Positive DOF IDs index free values, negative ones Dirichlet values, and 0 pads faces
# without DOFs (see DOFData), where the field is zero.
@inline function field_dof_values(face_dofs, cell, free_values, dirichlet_values, ::Val{C}, ::Val{N}) where {C,N}
    # Integers are converted to floating point first: promote_type(Int64,Float32) is Float32.
    T = promote_type(float(eltype(free_values)),float(eltype(dirichlet_values)))
    @inline function dof_value(i)
        @inbounds dof = face_dofs[i,cell]
        @inbounds dof > 0 ? T(free_values[dof]) : dof < 0 ? T(dirichlet_values[-dof]) : zero(T)
    end
    C == 1 ? SVector(ntuple(dof_value,Val(N))) :
        SVector(ntuple(node -> SVector(ntuple(c -> dof_value((node-1)*C+c),Val(C))),Val(N)))
end

# Coefficients times the signs of the shape functions of the cell.
@inline signed_dof_values(values::SVector{N},signs,cell) where N =
    SVector(ntuple(i -> (@inbounds values[i]*signs[i,cell]),Val(N)))

# The free and Dirichlet values of a discrete field that is a parameter of a device kernel,
# which has the space of the field in its captured data.
struct FieldValues{A,B}
    free_values::A
    dirichlet_values::B
end

free_values(a::FieldValues) = a.free_values
dirichlet_values(a::FieldValues) = a.dirichlet_values
Adapt.@adapt_structure FieldValues

@inline tensor_from_components(s,::Val{S}) where S = SArray{Tuple{S...}}(Tuple(s))

# Value or reference derivative at a point: the sum over the nodes of the coefficients
# times the tabulated scalar shape functions or their gradients.
@inline field_term(u::Number,s) = u*s
@inline field_term(u::StaticVector,s::Number) = u*s
@inline field_term(u::StaticVector,g::StaticVector) = u*transpose(g)

@inline @generated function field_point_value(values::SVector{N},table,point) where N
    terms = map(node -> :(field_term(values[$node],table[$node,point])),1:N)
    :(@inbounds $(foldl((a,b) -> :($a+$b),terms)))
end
