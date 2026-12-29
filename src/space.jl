

#domain(space::AbstractSpace,field) = domain(space)
mesh(a::AbstractSpace) = GT.mesh(GT.domain(a))
num_dims(a::AbstractSpace) = num_dims(domain(a))
num_free_dofs(a::AbstractSpace) = length(free_dofs(a))
num_dirichlet_dofs(a::AbstractSpace) = length(dirichlet_dofs(a))
num_dofs(a::AbstractSpace) = num_free_dofs(a) + num_dirichlet_dofs(a)

function max_num_reference_dofs(space::AbstractSpace,field)
    rid_to_reffe = reference_spaces(GT.field(space,field))
    ns = map(num_dofs,rid_to_reffe)
    maximum(ns)
end

function max_num_reference_dofs(space::AbstractSpace)
    nfields = num_fields(space)
    ns = Vector{Int}(undef,nfields)
    map!(field->max_num_reference_dofs(space,field),ns,1:nfields)
    maximum(ns)
end

#function free_dofs(a::AbstractSpace,field)
#    @assert field == 1
#    free_dofs(a)
#end

function free_dofs(V::AbstractSpace)
    if workspace(V) !== nothing
        return workspace(V).free_dofs
    end
    state = generate_workspace(V)
    state.free_dofs
end

#function dirichlet_dofs(a::AbstractSpace,field)
#    @assert field == 1
#    dirichlet_dofs(a)
#end

function dirichlet_dofs(V::AbstractSpace)
    if workspace(V) !== nothing
        return workspace(V).dirichlet_dofs
    end
    state = generate_workspace(V)
    state.dirichlet_dofs
end

workspace(space::AbstractSpace) = nothing

"""
    is_periodic(space)

Return `true` if the DOFs of `space` are identified across the periodic boundaries of its mesh, as set by the
`periodic` keyword of [`lagrange_space`](@ref) and [`nedelec_space`](@ref).

# Level

Advanced
"""
is_periodic(space::AbstractSpace) = false

function generate_workspace(space::AbstractSpace)
    state = generate_dof_ids(space)
    face_dofs = state.Dface_to_dofs
    free_dofs = state.free_dofs
    dirichlet_dofs = state.dirichlet_dofs
    dirichlet_dof_location = state.dirichlet_dof_location
    SpaceWorkspace(face_dofs,free_dofs,dirichlet_dofs,dirichlet_dof_location)
end

struct SpaceWorkspace{A,B,C,D} <: AbstractType
    face_dofs::A
    free_dofs::B
    dirichlet_dofs::C
    dirichlet_dof_location::D
end

function setup_space(space::AbstractSpace)
    if GT.workspace(space) !== nothing
        return space
    end
    workspace = generate_workspace(space)
    replace_workspace(space,workspace)
end

function face_dofs(space::AbstractSpace)
    if workspace(space) !== nothing
        return workspace(space).face_dofs
    end
    state = generate_workspace(space)
    state.face_dofs
end

function free_dof_local_indices(space::AbstractSpace)
    if workspace(space) !== nothing
        return workspace(space).free_dof_local_indices
    end
    state = generate_workspace(space)
    state.free_dof_local_indices
end

function dirichlet_dof_local_indices(space::AbstractSpace)
    if workspace(space) !== nothing
        return workspace(space).dirichlet_dof_local_indices
    end
    state = generate_workspace(space)
    state.dirichlet_dof_local_indices
end

#function face_dofs(pspace::AbstractSpace{<:AbstractPMesh})
#    p_space = partition(pspace)
#    values = map(p_space) do space
#        face_to_dofs = face_dofs(space)
#        face_to_gdofs = JaggedArray(copy(face_to_dofs))
#        free_global = local_to_global(free_dof_local_indices(space))
#        diri_global = local_to_global(dirichlet_dof_local_indices(space))
#        f = dof -> begin
#            if dof > 0
#                free_global[dof]
#            else
#                -diri_global[-dof]
#            end
#        end
#        data = face_to_gdofs.data
#        data .= f.(data)
#        face_to_gdofs
#    end
#    # TODO this assumes that all faces are active
#    # Eventually, this will be correct once we change the meaning of face_dofs
#    pmesh = mesh(pspace)
#    d = num_dims(domain(pspace))
#    ids = face_partition(pmesh,d)
#    PVector(values,ids)
#end

#function face_dofs(space::AbstractSpace,field)
#    @assert field == 1
#    face_dofs(space)
#end

#function free_and_dirichlet_dofs(V::AbstractSpace)
#    if workspace(V) !== nothing
#        return workspace(V).free_and_dirichlet_dofs
#    end
#    state = generate_workspace(V)
#    state.free_and_dirichlet_dofs
#end

function dirichlet_dof_location(V::AbstractSpace)
    if workspace(V) !== nothing
        return workspace(V).dirichlet_dof_location
    end
    state = generate_workspace(V)
    state.dirichlet_dof_location
end

function num_fields(a::AbstractSpace)
    1
end

function field(a::AbstractSpace,fieldid)
    @assert fieldid == 1
    a
end

function dofs(a::AbstractSpace,free_or_diri::FreeOrDirichlet)
    if free_or_diri == FREE
        free_dofs(a)
    else
        dirichlet_dofs(a)
    end
end

function values(a::AbstractSpace,free_or_diri::FreeOrDirichlet)
    if free_or_diri == FREE
        free_values(a)
    else
        dirichlet_values(a)
    end
end

#function shape_function_quantity(a::AbstractSpace,dof;reference=is_reference_domain(GT.domain(a)))
#    face_to_refid = face_reference_id(a)
#    refid_to_reffes = reference_spaces(a)
#    refid_to_funs = map(GT.shape_functions,refid_to_reffes)
#    domain = GT.domain(a)
#    qty = shape_function_quantity(refid_to_funs,domain;reference=true,face_reference_id=face_to_refid,dof)
#    if reference
#        return qty
#    end
#    D = num_dims(domain)
#    ϕinv = GT.inverse_physical_map(mesh(domain),D)
#    push_forward(a,qty)∘ϕinv
#end
#
#function form_argument_quantity(a::AbstractSpace,axis,field=1)
#    face_to_refid = face_reference_id(a)
#    refid_to_reffes = reference_spaces(a)
#    refid_to_funs = map(GT.shape_functions,refid_to_reffes)
#    domain = GT.domain(a)
#    qty = form_argument(axis,field,refid_to_funs,domain;reference=true)# TODO,face_reference_id=face_to_refid)
#    if is_reference_domain(GT.domain(a))
#        return qty
#    end
#    D = num_dims(domain)
#    ϕinv = GT.inverse_physical_map(mesh(domain),D)
#    push_forward(a,qty)∘ϕinv
#end

function free_or_dirichlet_value(free_vals,diri_vals,dof)
    if dof < 0
        diri_vals[-dof]
    else
        free_vals[dof]
    end
end

#function discrete_field_quantity(a::AbstractSpace,free_vals,diri_vals)
#    ldof = gensym("fe-dof")
#    s = shape_function_quantity(a,ldof;reference=true)
#    # TODO ugly
#    if is_physical_domain(GT.domain(a))
#        s = push_forward(a,s)
#    end
#    face_to_dofs = GT.face_dofs(a)
#    D = num_dims(domain(a))
#    qty = quantity() do index
#        face_to_dofs_sym = get_symbol!(index,face_to_dofs,"face_to_dofs")
#        free_vals_sym = get_symbol!(index,free_vals,"free_vals")
#        diri_vals_sym = get_symbol!(index,diri_vals,"diri_vals")
#        face = face_index(index,D)
#        expr = @term begin
#            dof = $face_to_dofs_sym[$face][$ldof]
#            GalerkinToolkit.free_or_dirichlet_value($free_vals_sym,$diri_vals_sym,dof)
#        end
#        p = zero(eltype(free_vals))
#        coeffs = expr_term([D],expr,p,index)
#        expr = @term begin
#            length($face_to_dofs_sym[$face])
#        end
#        ndofs = expr_term([D],expr,0,index)
#        shapes = term(s,index)
#        discrete_function_term(coeffs,shapes,ldof,ndofs)
#    end
#    # TODO ugly
#    if is_reference_domain(GT.domain(a))
#        return qty
#    end
#    ϕinv = GT.inverse_physical_map(mesh(domain(a)),D)
#    qty∘ϕinv
#end

#function dual_basis_quantity(a::AbstractSpace,dof)
#    face_to_refid = face_reference_id(a)
#    refid_to_reffes = reference_spaces(a)
#    refid_to_funs = map(GT.dual_basis,refid_to_reffes)
#    domain = GT.domain(a)
#    D = num_dims(domain)
#    prototype = first(first(refid_to_funs))
#    s = GT.quantity() do index
#        face_to_sface = get_symbol!(index,inverse_faces(domain),"face_to_sface")
#        sface_to_refid_sym = get_symbol!(index,face_to_refid,"sface_to_refid")
#        refid_to_funs_sym = get_symbol!(index,refid_to_funs,"refid_to_funs")
#        face = face_index(index,D)
#        expr = @term begin
#            sface = $face_to_sface[$face]
#            refid = $sface_to_refid_sym[sface]
#            $refid_to_funs_sym[refid][$dof]
#        end
#        expr_term([D],expr,prototype,index;dof)
#    end
#    if is_reference_domain(GT.domain(a))
#        return s
#    end
#    ϕ = GT.physical_map(mesh(domain),D)
#    s2 = pull_back(a,s)
#    call(dual_compose,s2,ϕ)
#end

function dual_compose(s,g)
    f -> s(f∘g)
end

#function get_symbol!(index,::typeof(dual_compose),name="";prefix=index.data.prefix)
#    :(GalerkinToolkit.dual_compose)
#end

function generate_dof_ids(space::AbstractSpace)
    state0 = generate_dof_ids_step_0(space)
    state = generate_dof_ids_step_1(space,state0)
    generate_dof_ids_step_2(space,state,space |> GT.dirichlet_boundary)
end

function generate_dof_ids_step_0(space)
    # This is a function barrier to help type inference
    domain = GT.domain(space)
    D = GT.num_dims(domain)
    cell_to_Dface = GT.faces(domain) 
    mesh = GT.mesh(domain)
    topology =  GT.topology(mesh)
    ctype_to_reference_fe = space |> GT.reference_spaces
    d_to_ctype_to_ldface_to_own_dofs = map(d->GT.reference_face_own_dofs(space,d),0:D)
    d_to_ctype_to_ldface_to_pindex_to_perm = map(d->GT.reference_face_own_dof_permutations(space,d),0:D)
    d_to_ctype_to_ldface_to_num_own_dofs = map(d->map(ldface_to_own_dofs->length.(ldface_to_own_dofs),d_to_ctype_to_ldface_to_own_dofs[d+1]),0:D)
    d_to_ctype_to_ldface_to_dofs = map(d->map(fe->GT.face_dofs(fe,d),ctype_to_reference_fe),0:D)
    ctype_to_num_dofs = map(GT.num_dofs,ctype_to_reference_fe)
    (;
     d_to_ctype_to_ldface_to_own_dofs,
     d_to_ctype_to_ldface_to_pindex_to_perm,
     d_to_ctype_to_ldface_to_num_own_dofs,
     d_to_ctype_to_ldface_to_dofs,
     ctype_to_num_dofs
    )
end

function generate_dof_ids_step_1(space,state0)
    (;
     d_to_ctype_to_ldface_to_own_dofs,
     d_to_ctype_to_ldface_to_pindex_to_perm,
     d_to_ctype_to_ldface_to_num_own_dofs,
     d_to_ctype_to_ldface_to_dofs,
     ctype_to_num_dofs
    ) = state0
    domain = space |> GT.domain
    D = GT.num_dims(domain)
    cell_to_Dface = domain |> GT.faces
    mesh = domain |> GT.mesh
    topology = mesh |> GT.topology
    d_to_ndfaces = map(d->GT.num_faces(topology,d),0:D)
    Dface_to_ctype = space |> GT.face_reference_id
    ncells = length(cell_to_Dface)
    nDfaces = num_faces(topology,D)
    d_to_dface_to_dof_offset = map(d->zeros(Int32,GT.num_faces(topology,d)),0:D)
    d_to_Dface_to_dfaces = map(d->face_incidence(topology,D,d),0:D)
    d_to_Dface_to_ldface_to_pindex = map(d->face_permutation_ids(topology,D,d),0:D)
    # The DOFs are numbered on these faces. For a periodic space, each periodic image of a face is replaced by
    # its master face, so both sides share one set of DOFs. The original incidence is kept for the Dirichlet
    # tagging in step 2.
    if is_periodic(space)
        d_to_Dface_to_dofdfaces, d_to_Dface_to_ldface_to_dofpindex =
            periodic_dof_face_incidence(space,topology,d_to_Dface_to_dfaces,d_to_Dface_to_ldface_to_pindex,
                                        d_to_ctype_to_ldface_to_num_own_dofs)
    else
        d_to_Dface_to_dofdfaces = d_to_Dface_to_dfaces
        d_to_Dface_to_ldface_to_dofpindex = d_to_Dface_to_ldface_to_pindex
    end
    dof_offset = 0
    for d in 0:D
        ctype_to_ldface_to_num_own_dofs = d_to_ctype_to_ldface_to_num_own_dofs[d+1]
        dface_to_dof_offset = d_to_dface_to_dof_offset[d+1]
        Dface_to_dfaces = d_to_Dface_to_dofdfaces[d+1]
        ndfaces = length(dface_to_dof_offset)
        for cell in 1:ncells
            Dface = cell_to_Dface[cell]
            ctype = Dface_to_ctype[Dface]
            ldface_to_num_own_dofs = ctype_to_ldface_to_num_own_dofs[ctype]
            ldface_to_dface = Dface_to_dfaces[Dface]
            nldfaces = length(ldface_to_num_own_dofs)
            for ldface in 1:nldfaces
                num_own_dofs = ldface_to_num_own_dofs[ldface]
                dface = ldface_to_dface[ldface]
                dface_to_dof_offset[dface] = num_own_dofs
            end
        end
        for dface in 1:ndfaces
            num_own_dofs = dface_to_dof_offset[dface]
            dface_to_dof_offset[dface] = dof_offset
            dof_offset += num_own_dofs
        end
    end
    ndofs = dof_offset
    Dface_to_ptrs = zeros(Int32,nDfaces+1)
    for cell in 1:ncells
        Dface = cell_to_Dface[cell]
        ctype = Dface_to_ctype[Dface]
        num_dofs = ctype_to_num_dofs[ctype]
        Dface = cell_to_Dface[cell]
        Dface_to_ptrs[Dface+1] = num_dofs
    end
    length_to_ptrs!(Dface_to_ptrs)
    ndata = Dface_to_ptrs[end]-1
    Dface_to_dofs = JaggedArray(zeros(Int32,ndata),Dface_to_ptrs)
    # TODO we assume non oriented
    # Optimize for the oriented case?
    # TODO add different numbering strategies
    for d in 0:D
        Dface_to_dfaces = d_to_Dface_to_dofdfaces[d+1]
        ctype_to_ldface_to_own_ldofs = d_to_ctype_to_ldface_to_own_dofs[d+1]
        ctype_to_ldface_to_pindex_to_perm = d_to_ctype_to_ldface_to_pindex_to_perm[d+1]
        dface_to_dof_offset = d_to_dface_to_dof_offset[d+1]
        Dface_to_ldface_to_pindex = d_to_Dface_to_ldface_to_dofpindex[d+1]
        for cell in 1:ncells
            Dface = cell_to_Dface[cell]
            ctype = Dface_to_ctype[Dface]
            ldof_to_dof = Dface_to_dofs[Dface]
            ldface_to_dface = Dface_to_dfaces[Dface]
            ldface_to_own_ldofs = ctype_to_ldface_to_own_ldofs[ctype]
            ldface_to_pindex_to_perm = ctype_to_ldface_to_pindex_to_perm[ctype]
            ldface_to_pindex = Dface_to_ldface_to_pindex[Dface]
            nldfaces = length(ldface_to_dface)
            for ldface in 1:nldfaces
                dface = ldface_to_dface[ldface]
                own_ldofs = ldface_to_own_ldofs[ldface]
                dof_offset = Int(dface_to_dof_offset[dface])
                pindex_to_perm = ldface_to_pindex_to_perm[ldface]
                pindex = ldface_to_pindex[ldface]
                perm = pindex_to_perm[pindex]
                n_own_dofs = length(own_ldofs)
                for i in 1:n_own_dofs
                    j = perm[i]
                    dof = j + dof_offset
                    own_dof = own_ldofs[i]
                    ldof_to_dof[own_dof] = dof
                end
            end
        end
    end
    dof_local_indices = PartitionedArrays.block_with_constant_size(1,(1,),(ndofs,))
    (;ndofs,Dface_to_dofs,d_to_Dface_to_dfaces,
     d_to_ctype_to_ldface_to_dofs,d_to_ndfaces,
     Dface_to_ctype,cell_to_Dface,dof_local_indices)
end

# Periodic DOF identification.
#
# The periodic nodes of the mesh say which node owns which (see periodic_node_owners). Each vertex has an offset,
# its position minus the position of its owner (a sum of periods). Two d-faces (d < D) whose vertices are all
# periodic are periodic images of each other when their vertices have the same owners and one translation maps
# the vertices of one onto the vertices of the other, i.e. the offsets of the vertices with the same owner differ
# by the same vector for every vertex. Faces with the same owners but no common translation (possible on coarse
# meshes, or when owners are reached through different periods) are distinct faces and keep their own DOFs.
# Offsets are sums of periods, so for exact coordinates the translations of the vertices of two such faces differ
# either by zero (images) or by a nonzero period. A cell does not overlap its translate by a nonzero period, so the
# period is at least twice the inradius of any ball inside the cell (periodic_cell_inradius). The test uses a
# rounding tolerance below, and half that inradius above (see periodic_vertex_owners); a mismatch in between is
# an error.
# The images of a face are merged into one master face: the one with the fewest slave vertices (the lowest ID on a
# tie). The DOF loops of generate_dof_ids_step_1 see the master face in place of each of its images, with the
# permutation index computed against the master's vertices (vertices are matched through their owners), so all
# images share the DOFs of the master. The identification is the identity: no sign or phase is applied.

# The node of each vertex of the topology, read from the faces of the mesh as in fill_face_vertices_mesh_topology!
# (the IDs of the 0-faces of a mesh need not be the IDs of the vertices of its topology, e.g. after complexify).
function periodic_vertex_nodes(mesh,topology)
    vertex_to_node = zeros(Int32,num_faces(topology,0))
    for d in 1:num_dims(mesh)
        refid_to_lvertex_to_lnode = map(reference_spaces(mesh,d)) do refface
            Int32[first(lnodes) for lnodes in face_nodes(remove_interior(complexify(refface)),0)]
        end
        periodic_vertex_nodes!(vertex_to_node,face_incidence(topology,d,0),face_nodes(mesh,d),face_reference_id(mesh,d),
                               collect(refid_to_lvertex_to_lnode))
    end
    vertex_to_node
end

function periodic_vertex_nodes!(vertex_to_node,dface_to_vertices,dface_to_nodes,dface_to_refid,refid_to_lvertex_to_lnode)
    for dface in 1:length(dface_to_vertices)
        nodes = dface_to_nodes[dface]
        lvertex_to_lnode = refid_to_lvertex_to_lnode[dface_to_refid[dface]]
        for (lvertex,vertex) in enumerate(dface_to_vertices[dface])
            node = nodes[lvertex_to_lnode[lvertex]]
            if vertex_to_node[vertex] == 0
                vertex_to_node[vertex] = node
            elseif vertex_to_node[vertex] != node
                throw(ArgumentError("The vertex $vertex of the mesh topology is at two different nodes"))
            end
        end
    end
end

# The volume of the simplex with the vertices x (the vertex count minus one is its dimension; a point has volume 1),
# from a QR factorization of its edge vectors (forming their Gram matrix would square its condition number).
function periodic_simplex_volume(x::SVector{N,<:SVector{D}}) where {N,D}
    T = float(eltype(eltype(x)))
    N == 1 && return one(T)
    E = SMatrix{D,N-1,T}(ntuple(k->x[fld1(k,D)+1][mod1(k,D)]-x[1][mod1(k,D)],Val(D*(N-1))))
    abs(prod(diag(qr(E).R)))/factorial(N-1)
end

# The inradius of the simplex with the vertices x: its dimension times its volume over the volume of its facets.
function periodic_simplex_inradius(x::SVector{N}) where N
    facets = sum(ntuple(i->periodic_simplex_volume(deleteat(x,i)),Val(N)))
    iszero(facets) ? facets : (N-1)*periodic_simplex_volume(x)/facets
end

# The largest inradius of a simplex inside a cell, over the cells of a full-dimensional domain (D equal to the
# number of coordinates). The simplex is that of the first vertex of the cell and its neighbours along the edges of
# the reference cell (the cell itself for a simplex). Only cells for which it is known to lie inside the cell count:
# cells whose nodes are the affine image of the nodes of the reference cell up to the tolerance tol (simplices with
# straight edges, parallelograms, parallelepipeds), and strictly convex quadrilaterals with four nodes. Zero if no
# cell counts.
periodic_cell_inradius(mesh,D::Integer,cell_to_Dface,tol) = periodic_cell_inradius(mesh,Val(Int(D)),cell_to_Dface,tol)

function periodic_cell_inradius(mesh,::Val{D},cell_to_Dface,tol) where D
    node_x = node_coordinates(mesh)
    T = float(eltype(eltype(node_x)))
    Dface_to_nodes = face_nodes(mesh,D)
    Dface_to_rid = face_reference_id(mesh,D)
    rid_to_data = map(reference_spaces(mesh,D)) do refface
        lnode_to_ξ = node_coordinates(refface)
        lvertex_to_lnode = map(first,face_nodes(remove_interior(complexify(refface)),0))
        lvertex_to_ξ = lnode_to_ξ[lvertex_to_lnode]
        nlvertices = length(lvertex_to_lnode)
        lvertices = if nlvertices == D+1
            collect(1:nlvertices)
        elseif nlvertices == 2^D
            # n-cube: the neighbours of vertex 1 differ from it in one reference coordinate.
            [1;[lv for lv in 2:nlvertices if count(i->lvertex_to_ξ[lv][i] != lvertex_to_ξ[1][i],1:D) == 1]]
        else
            Int[]
        end
        length(lvertices) == D+1 || return nothing
        corner_lnodes = SVector{D+1,Int}(lvertex_to_lnode[lvertices])
        Ê = SMatrix{D,D,T}(T[lnode_to_ξ[corner_lnodes[j+1]][i]-lnode_to_ξ[corner_lnodes[1]][i] for i in 1:D, j in 1:D])
        # The vertices of a quadrilateral with four nodes, in cyclic order.
        quad_cycle = (D == 2 && nlvertices == 4 && length(lnode_to_ξ) == 4) ?
            sort(1:4,by=lv->atan(lvertex_to_ξ[lv][2]-1/2,lvertex_to_ξ[lv][1]-1/2)) : nothing
        (;corner_lnodes,lnode_to_ξ,Êinv=inv(Ê),lvertex_to_lnode,quad_cycle)
    end
    r = zero(T)
    for (rid,data) in enumerate(rid_to_data)
        data === nothing && continue
        r = max(r,periodic_cell_inradius(data,rid,node_x,Dface_to_nodes,Dface_to_rid,cell_to_Dface,tol))
    end
    r
end

# The same over the cells of the reference id rid (a function barrier: this loop visits all cells).
function periodic_cell_inradius(data::NamedTuple,rid,node_x::AbstractVector{SVector{D,Tx}},Dface_to_nodes,Dface_to_rid,
                                cell_to_Dface,tol) where {D,Tx}
    (;corner_lnodes,lnode_to_ξ,Êinv,lvertex_to_lnode,quad_cycle) = data
    r = zero(float(Tx))
    for Dface in cell_to_Dface
        Dface_to_rid[Dface] == rid || continue
        nodes = Dface_to_nodes[Dface]
        corner_x = map(lnode->node_x[nodes[lnode]],corner_lnodes)
        x0, ξ0 = corner_x[1], lnode_to_ξ[corner_lnodes[1]]
        E = SMatrix{D,D,float(Tx)}(ntuple(k->corner_x[fld1(k,D)+1][mod1(k,D)]-x0[mod1(k,D)],Val(D*D)))
        M = E*Êinv
        affine = all(eachindex(nodes)) do lnode
            norm(x0 + M*(lnode_to_ξ[lnode]-ξ0) - node_x[nodes[lnode]]) <= tol
        end
        if !affine
            quad_cycle === nothing && continue
            y = [node_x[nodes[lvertex_to_lnode[lv]]] for lv in quad_cycle]
            turn(i) = (a = y[mod1(i+1,4)]-y[i]; b = y[mod1(i+2,4)]-y[mod1(i+1,4)]; a[1]*b[2]-a[2]*b[1])
            (all(i->turn(i) > 0,1:4) || all(i->turn(i) < 0,1:4)) || continue
        end
        r = max(r,periodic_simplex_inradius(corner_x))
    end
    r
end

function periodic_vertex_owners(mesh,topology,D,cell_to_Dface)
    node_to_owner = periodic_node_owners(mesh)
    nnodes = length(node_to_owner)
    node_is_periodic = fill(false,nnodes)
    for node in 1:nnodes
        owner = node_to_owner[node]
        if owner != node
            node_is_periodic[node] = true
            node_is_periodic[owner] = true
        end
    end
    vertex_to_node = periodic_vertex_nodes(mesh,topology)
    nvertices = length(vertex_to_node)
    node_x = node_coordinates(mesh)
    vertex_to_owner = zeros(Int32,nvertices)
    vertex_is_slave = fill(false,nvertices)
    vertex_is_periodic = fill(false,nvertices)
    vertex_to_offset = fill(zero(eltype(node_x)),nvertices)
    for vertex in 1:nvertices
        node = vertex_to_node[vertex]
        # A vertex on no face of positive dimension carries no DOFs of a space and is left alone.
        node == 0 && continue
        owner = node_to_owner[node]
        vertex_to_owner[vertex] = owner
        vertex_is_slave[vertex] = owner != node
        vertex_is_periodic[vertex] = node_is_periodic[node]
        vertex_to_offset[vertex] = node_x[node] - node_x[owner]
    end
    # Offsets are sums of periods. Two translations between faces are taken as equal up to a rounding tolerance
    # relative to the size and the position of the mesh (coordinates of periodic nodes are translates up to
    # rounding). A nonzero period is at least 2r, with r from periodic_cell_inradius, so translations that differ
    # by at least sep = r/2 differ by a nonzero period. The coordinates must resolve the cells, i.e. tol < sep, so
    # that the two cases cannot be confused. (The domain has cells; D > 0, see periodic_dof_face_incidence.)
    T = float(eltype(eltype(node_x)))
    lo = reduce((a,b)->min.(a,b),node_x)
    hi = reduce((a,b)->max.(a,b),node_x)
    scale = max(norm(hi-lo),maximum(norm,node_x))
    tol = 1000*eps(T)*scale
    r = periodic_cell_inradius(mesh,D,cell_to_Dface,tol)
    r > 0 || throw(ArgumentError(
        "Periodic DOF identification needs a cell whose geometry is affine (a simplex with straight edges, a "*
        "parallelogram or a parallelepiped) or a convex quadrilateral, to bound the length of the periods; the "*
        "domain has none (up to the tolerance $tol)."))
    sep = r/2
    tol < sep || throw(ArgumentError(
        "The node coordinates do not resolve the cells well enough to identify periodic faces: the rounding "*
        "tolerance $tol (for coordinates up to $scale) is not below $sep, half the largest inradius of a simplex "*
        "in a cell. Translate the mesh closer to the origin or scale it up."))
    (;vertex_to_owner,vertex_is_slave,vertex_is_periodic,vertex_to_offset,tol,sep)
end

# The largest difference between the translations that map the vertices of face b onto the vertices of face a
# (vertices with the same owner correspond; the owners of the vertices of a face are distinct, as checked on the
# cells). The faces are periodic images of each other when it is zero up to the tolerance.
function periodic_translation_mismatch(a,b,dface_to_vertices,vertex_to_owner,vertex_to_offset)
    va = sort(dface_to_vertices[a],by=vertex->vertex_to_owner[vertex])
    vb = sort(dface_to_vertices[b],by=vertex->vertex_to_owner[vertex])
    t = vertex_to_offset[va[1]] - vertex_to_offset[vb[1]]
    maximum(i->norm(vertex_to_offset[va[i]] - vertex_to_offset[vb[i]] - t),eachindex(va);init=zero(norm(t)))
end

# The sorted owners of the vertices of a face.
periodic_owner_key(dface,dface_to_vertices,vertex_to_owner) =
    sort!(Int32[vertex_to_owner[vertex] for vertex in dface_to_vertices[dface]])

# The classes of faces among dfaces that are periodic images of each other (classes of one face included):
# faces with the same sorted vertex owners, split by their translations.
function periodic_face_groups(dface_to_vertices,dfaces,vertex_to_owner,vertex_is_periodic,vertex_to_offset,tol,
                              sep)
    key_to_dfaces = Dict{Vector{Int32},Vector{Int32}}()
    for dface in dfaces
        all(vertex->vertex_is_periodic[vertex],dface_to_vertices[dface]) || continue
        key = periodic_owner_key(dface,dface_to_vertices,vertex_to_owner)
        push!(get!(()->Int32[],key_to_dfaces,key),Int32(dface))
    end
    classes = Vector{Int32}[]
    for key_dfaces in Base.values(key_to_dfaces)
        key_classes = Vector{Int32}[]
        for dface in key_dfaces
            mismatches = map(key_classes) do class
                periodic_translation_mismatch(first(class),dface,dface_to_vertices,vertex_to_owner,vertex_to_offset)
            end
            i = findfirst(<=(tol),mismatches)
            if i === nothing
                # Distinct faces with the same owners differ by a nonzero period, at least sep; a smaller mismatch
                # means periodic nodes that are not translates of each other up to the tolerance.
                for (class,mismatch) in zip(key_classes,mismatches)
                    mismatch < sep && throw(ArgumentError(
                        "The faces $(first(class)) and $dface have the same periodic owners but differ from a "*
                        "translation by $mismatch (tolerance $tol, nonzero periods at least $sep): the periodic "*
                        "nodes are not translates of each other."))
                end
                push!(key_classes,Int32[dface])
            else
                push!(key_classes[i],dface)
            end
        end
        append!(classes,key_classes)
    end
    classes
end

function periodic_face_masters(topology,d,dfaces,vertex_to_owner,vertex_is_slave,vertex_is_periodic,
                               vertex_to_offset,tol,sep)
    dface_to_vertices = face_incidence(topology,d,0)
    ndfaces = length(dface_to_vertices)
    dface_to_master = collect(Int32,1:ndfaces)
    classes = periodic_face_groups(dface_to_vertices,dfaces,vertex_to_owner,vertex_is_periodic,vertex_to_offset,tol,
                                   sep)
    num_slaves = dface -> count(vertex->vertex_is_slave[vertex],dface_to_vertices[dface])
    for dfaces in classes
        length(dfaces) == 1 && continue
        # Faces related by a translation and sharing a vertex would be the same face (zero translation).
        for i in 1:length(dfaces), j in (i+1):length(dfaces)
            isdisjoint(dface_to_vertices[dfaces[i]],dface_to_vertices[dfaces[j]]) ||
                error("Internal error: the periodic images $(dfaces[i]) and $(dfaces[j]) of a $d-face share a vertex")
        end
        master = dfaces[1]
        for dface in dfaces
            if num_slaves(dface) < num_slaves(master)
                master = dface
            end
        end
        dface_to_master[dfaces] .= master
    end
    dface_to_master
end

function periodic_dof_face_incidence(space,topology,d_to_Dface_to_dfaces,d_to_Dface_to_ldface_to_pindex,
                                     d_to_ctype_to_ldface_to_num_own_dofs)
    continuous(space) || throw(ArgumentError("Periodic DOF identification requires a continuous space"))
    domain = GT.domain(space)
    D = num_dims(domain)
    mesh = GT.mesh(domain)
    cell_to_Dface = faces(domain)
    # The bound on the periods (periodic_cell_inradius) holds for cells of the full dimension only.
    (D >= 1 && D == num_ambient_dims(mesh)) || throw(ArgumentError(
        "Periodic DOF identification requires a domain of the same dimension as the node coordinates, at least 1 "*
        "(the domain has dimension $D and the coordinates $(num_ambient_dims(mesh)))."))
    # A domain without cells has no faces to identify.
    isempty(cell_to_Dface) && return d_to_Dface_to_dfaces, d_to_Dface_to_ldface_to_pindex
    (;vertex_to_owner,vertex_is_slave,vertex_is_periodic,vertex_to_offset,tol,sep) =
        periodic_vertex_owners(mesh,topology,D,cell_to_Dface)
    Dface_to_vertices = JaggedArray(face_incidence(topology,D,0))
    # The owners of the vertices of a cell must be distinct, otherwise the cell would be glued to itself.
    for Dface in cell_to_Dface
        vertices = Dface_to_vertices[Dface]
        n = length(vertices)
        for i in 1:n, j in (i+1):n
            vertex_to_owner[vertices[i]] == vertex_to_owner[vertices[j]] && throw(ArgumentError(
                "Cell $Dface has two vertices identified by the periodic boundary conditions "*
                "(it spans a whole period). The mesh is too coarse in a periodic direction."))
        end
    end
    # The cells are not identified with each other: a domain that holds two periodic images of a cell
    # (e.g. both sides of a periodic boundary) is not supported.
    for Dfaces in periodic_face_groups(Dface_to_vertices,cell_to_Dface,vertex_to_owner,vertex_is_periodic,
                                       vertex_to_offset,tol,sep)
        length(Dfaces) == 1 || throw(ArgumentError(
            "The cells $(Dfaces[1]) and $(Dfaces[2]) are periodic images of each other. "*
            "Periodic spaces on a domain that contains both sides of a periodic boundary are not supported."))
    end
    Dface_to_ctype = face_reference_id(topology,D)
    ctype_to_refDface = reference_topologies(topology,D)
    d_to_Dface_to_dofdfaces = map(d_to_Dface_to_dfaces) do Dface_to_dfaces
        a = JaggedArray(Dface_to_dfaces)
        JaggedArray(copy(a.data),a.ptrs)
    end
    d_to_Dface_to_ldface_to_dofpindex = map(d_to_Dface_to_ldface_to_pindex) do Dface_to_ldface_to_pindex
        a = JaggedArray(Dface_to_ldface_to_pindex)
        JaggedArray(copy(a.data),a.ptrs)
    end
    for d in 0:(D-1)
        # Faces of a dimension that carries no DOFs need no identification.
        ctype_to_ldface_to_num_own_dofs = d_to_ctype_to_ldface_to_num_own_dofs[d+1]
        any(ldface_to_num_own_dofs->any(!iszero,ldface_to_num_own_dofs),ctype_to_ldface_to_num_own_dofs) || continue
        # Only the faces of the cells of the domain are identified (and checked).
        Dface_to_dfaces = d_to_Dface_to_dfaces[d+1]
        dfaces = sort!(unique(dface for Dface in cell_to_Dface for dface in Dface_to_dfaces[Dface]))
        dface_to_master = periodic_face_masters(topology,d,dfaces,vertex_to_owner,vertex_is_slave,
                                                vertex_is_periodic,vertex_to_offset,tol,sep)
        dface_to_vertices = JaggedArray(face_incidence(topology,d,0))
        dface_to_ftype = face_reference_id(topology,d)
        ftype_to_pindex_to_cfvertex_to_fvertex = map(vertex_permutations,reference_topologies(topology,d))
        ctype_to_ldface_to_cvertices = map(refDface->face_incidence(boundary(refDface),d,0),ctype_to_refDface)
        Dface_to_dofdfaces = d_to_Dface_to_dofdfaces[d+1]
        Dface_to_ldface_to_dofpindex = d_to_Dface_to_ldface_to_dofpindex[d+1]
        for Dface in cell_to_Dface
            cvertices = Dface_to_vertices[Dface]
            ldface_to_cvertices = ctype_to_ldface_to_cvertices[Dface_to_ctype[Dface]]
            p = Dface_to_dofdfaces.ptrs[Dface]-1
            nldfaces = Dface_to_dofdfaces.ptrs[Dface+1]-Dface_to_dofdfaces.ptrs[Dface]
            for ldface in 1:nldfaces
                dface = Dface_to_dofdfaces.data[p+ldface]
                master = dface_to_master[dface]
                master == dface && continue
                Dface_to_dofdfaces.data[p+ldface] = master
                # Vertices have a single permutation (as in fill_face_permutation_ids!).
                d == 0 && continue
                # The permutation index as in fill_face_permutation_ids!, with the vertices of the master face
                # matched to the vertices of the cell through their owners.
                cfvertex_to_cvertex = ldface_to_cvertices[ldface]
                fvertex_to_vertex = dface_to_vertices[master]
                pindex_to_cfvertex_to_fvertex = ftype_to_pindex_to_cfvertex_to_fvertex[dface_to_ftype[master]]
                found = false
                for (pindex,cfvertex_to_fvertex) in enumerate(pindex_to_cfvertex_to_fvertex)
                    found = all(eachindex(cfvertex_to_fvertex)) do cfvertex
                        vertex1 = fvertex_to_vertex[cfvertex_to_fvertex[cfvertex]]
                        vertex2 = cvertices[cfvertex_to_cvertex[cfvertex]]
                        vertex_to_owner[vertex1] == vertex_to_owner[vertex2]
                    end
                    if found
                        Dface_to_ldface_to_dofpindex.data[p+ldface] = pindex
                        break
                    end
                end
                @assert found "Valid periodic pindex not found"
            end
        end
    end
    d_to_Dface_to_dofdfaces, d_to_Dface_to_ldface_to_dofpindex
end

function generate_dof_ids_step_2(space,state,dirichlet_boundary::Nothing)
    (;ndofs,Dface_to_dofs) = state
    dof_to_tag = zeros(Int32,ndofs)
    dirichlet_dof_location = zeros(Int32,0)
    free_dofs = Base.OneTo(ndofs)
    dirichlet_dofs = Base.OneTo(0)
    (;Dface_to_dofs, free_dofs, dirichlet_dofs, dirichlet_dof_location)
end

function generate_dof_ids_step_2(space,state,dirichlet_boundary::AbstractDomain)
    (;ndofs,Dface_to_dofs,d_to_Dface_to_dfaces,
     d_to_ctype_to_ldface_to_dofs,
     d_to_ndfaces,Dface_to_ctype,cell_to_Dface) = state
    dof_to_tag = zeros(Int32,ndofs)
    N = GT.num_dims(dirichlet_boundary)
    #group_names = dirichlet_boundary |> GT.group_names
    Nface_to_tag = zeros(Int32,d_to_ndfaces[N+1])
    mesh = dirichlet_boundary |> GT.mesh
    #classify_mesh_faces!(Nface_to_tag,mesh,N,group_names)
    Nface_to_tag[GT.faces(dirichlet_boundary)] .= 1
    ncells = length(cell_to_Dface)
    let d = N
        Dface_to_dfaces = d_to_Dface_to_dfaces[d+1]
        ctype_to_ldface_to_ldofs = d_to_ctype_to_ldface_to_dofs[d+1]
        for cell in 1:ncells
            Dface = cell_to_Dface[cell]
            ctype = Dface_to_ctype[Dface]
            ldof_to_dof = Dface_to_dofs[Dface]
            ldface_to_dface = Dface_to_dfaces[Dface]
            ldface_to_ldofs = ctype_to_ldface_to_ldofs[ctype]
            nldfaces = length(ldface_to_dface)
            dofs = Dface_to_dofs[Dface]
            for ldface in 1:nldfaces
                ldofs = ldface_to_ldofs[ldface]
                dface = ldface_to_dface[ldface]
                Nface = dface
                tag = Nface_to_tag[Nface]
                if tag == 0
                    continue
                end
                dof_to_tag[view(dofs,ldofs)] .= tag
            end
        end
    end
    free_and_dirichlet_dofs = GT.partition_from_mask(i->i==0,dof_to_tag)
    dof_permutation = GT.permutation(free_and_dirichlet_dofs)
    n_free_dofs = length(first(free_and_dirichlet_dofs))
    f = dof -> begin
        dof2 = dof_permutation[dof]
        T = typeof(dof2)
        if dof2 > n_free_dofs
            return T(n_free_dofs-dof2)
        end
        dof2
    end
    data = Dface_to_dofs.data
    data .= f.(data)
    ndiri = length(last(free_and_dirichlet_dofs))
    dirichlet_dof_location = ones(Int32,ndiri)
    free_dofs = Base.OneTo(n_free_dofs)
    dirichlet_dofs = Base.OneTo(ndiri)
    (;Dface_to_dofs, free_dofs, dirichlet_dofs,dirichlet_dof_location)
end

#function generate_dof_ids_step_2(space,state,q::AbstractField)
#    (;ndofs,Dface_to_dofs,d_to_Dface_to_dfaces,
#     d_to_ctype_to_ldface_to_dofs,
#     d_to_ndfaces,Dface_to_ctype,cell_to_Dface) = state
#    dirichlet_boundary = domain(q)
#    dof_to_tag = zeros(Int32,ndofs)
#    N = GT.num_dims(dirichlet_boundary)
#    #group_names = dirichlet_boundary |> GT.group_names
#    Nface_to_tag = zeros(Int32,d_to_ndfaces[N+1])
#    mesh = dirichlet_boundary |> GT.mesh
#    #classify_mesh_faces!(Nface_to_tag,mesh,N,group_names)
#    Nface_to_tag[GT.faces(dirichlet_boundary)] .= 1
#    ncells = length(cell_to_Dface)
#    dim = 1
#    ldof = :ldof
#    sigma = GT.dual_basis_quantity(space,ldof)
#    index1 = generate_index(domain(space))
#    Dface = face_index(index1,num_dims(domain(space)))
#    sigma_expr = term(sigma,index1) |> expression |> simplify
#    index2 = GT.generate_index(dirichlet_boundary)
#    dface = face_index(index2,num_dims(dirichlet_boundary))
#    q_expr = term(q,index2) |> expression |> simplify
#    sigma_texpr = topological_sort(sigma_expr,(Dface,ldof))
#    # TODO Why empty?
#    #q_texpr = topological_sort(q_expr,(dface,))
#    expr = quote
#        (args,storage1,storage2) -> begin
#            $(unpack_index_storage(index1,:storage1))
#            $(unpack_index_storage(index2,:storage2))
#            d = args.d
#            Dface_to_dfaces = args.d_to_Dface_to_dfaces[d+1]
#            ctype_to_ldface_to_ldofs = args.d_to_ctype_to_ldface_to_dofs[d+1]
#            $(sigma_texpr[1])
#            for cell in 1:args.ncells
#                ctype = args.cell_to_ctype[cell]
#                $Dface = args.cell_to_Dface[cell]
#                $(sigma_texpr[2])
#                ldface_to_dface = Dface_to_dfaces[$Dface]
#                ldface_to_ldofs = ctype_to_ldface_to_ldofs[ctype]
#                nldfaces = length(ldface_to_dface)
#                Dface = args.cell_to_Dface[cell]
#                dofs = args.Dface_to_dofs[Dface]
#                for ldface in 1:nldfaces
#                    ldofs = ldface_to_ldofs[ldface]
#                    $dface = ldface_to_dface[ldface]
#                    Nface = $dface
#                    tag = args.Nface_to_tag[Nface]
#                    if tag == 0
#                        continue
#                    end
#                    qfun = $(q_expr)
#                    for ldof in ldofs
#                        sfun = $(sigma_texpr[3])
#                        mask = sfun(qfun)
#                        if !(abs(mask) + 1 ≈ 1)
#                            dof = dofs[ldof]
#                            args.dof_to_tag[dof] = tag
#                        end
#                    end
#                end
#            end
#        end
#    end
#    loop! = eval(expr)
#    storage1 = GT.index_storage(index1)
#    storage2 = GT.index_storage(index2)
#    d = N
#    args = (;d,ncells,dof_to_tag,Nface_to_tag,state...)
#    invokelatest(loop!,args,storage1,storage2)
#    free_and_dirichlet_dofs = GT.partition_from_mask(i->i==0,dof_to_tag)
#    dof_permutation = GT.permutation(free_and_dirichlet_dofs)
#    n_free_dofs = length(first(free_and_dirichlet_dofs))
#    f = dof -> begin
#        dof2 = dof_permutation[dof]
#        T = typeof(dof2)
#        if dof2 > n_free_dofs
#            return T(n_free_dofs-dof2)
#        end
#        dof2
#    end
#    data = Dface_to_dofs.data
#    data .= f.(data)
#    ndiri = length(last(free_and_dirichlet_dofs))
#    dirichlet_dof_location = ones(Int32,ndiri)
#    free_dofs = Base.OneTo(n_free_dofs)
#    dirichlet_dofs = Base.OneTo(ndiri)
#    (;Dface_to_dofs, free_dofs, dirichlet_dofs, dirichlet_dof_location)
#end

function generate_dof_ids_step_2(space,state,dirichlet_boundary_all::PiecewiseDomain)
    (;ndofs,Dface_to_dofs,d_to_Dface_to_dfaces,
     d_to_ctype_to_ldface_to_dofs,
     d_to_ndfaces,Dface_to_ctype,cell_to_Dface) = state
    dof_to_location = zeros(Int32,ndofs)
    D = length(d_to_ndfaces)-1
    for d in D:-1:0
        for (location,dirichlet_boundary) in dirichlet_boundary_all.domains |> enumerate
            N = GT.num_dims(dirichlet_boundary)
            if d != N
                continue
            end
            #group_names = dirichlet_boundary |> GT.group_names
            Nface_to_tag = zeros(Int32,d_to_ndfaces[N+1])
            mesh = dirichlet_boundary |> GT.mesh
            #classify_mesh_faces!(Nface_to_tag,mesh,N,group_names)
            Nface_to_tag[GT.faces(dirichlet_boundary)] .= 1
            ncells = length(cell_to_Dface)
            Dface_to_dfaces = d_to_Dface_to_dfaces[d+1]
            ctype_to_ldface_to_ldofs = d_to_ctype_to_ldface_to_dofs[d+1]
            for cell in 1:ncells
                Dface = cell_to_Dface[cell]
                ctype = Dface_to_ctype[Dface]
                ldof_to_dof = Dface_to_dofs[Dface]
                ldface_to_dface = Dface_to_dfaces[Dface]
                ldface_to_ldofs = ctype_to_ldface_to_ldofs[ctype]
                nldfaces = length(ldface_to_dface)
                dofs = Dface_to_dofs[Dface]
                for ldface in 1:nldfaces
                    ldofs = ldface_to_ldofs[ldface]
                    dface = ldface_to_dface[ldface]
                    Nface = dface
                    tag = Nface_to_tag[Nface]
                    if tag == 0
                        continue
                    end
                    dof_to_location[view(dofs,ldofs)] .= location
                end
            end
        end
    end
    free_and_dirichlet_dofs = GT.partition_from_mask(i->i==0,dof_to_location)
    dof_permutation = GT.permutation(free_and_dirichlet_dofs)
    n_free_dofs = length(first(free_and_dirichlet_dofs))
    f = dof -> begin
        dof2 = dof_permutation[dof]
        T = typeof(dof2)
        if dof2 > n_free_dofs
            return T(n_free_dofs-dof2)
        end
        dof2
    end
    data = Dface_to_dofs.data
    data .= f.(data)
    dirichlet_dof_location = dof_to_location[last(free_and_dirichlet_dofs)]
    free_dofs = Base.OneTo(n_free_dofs)
    ndiri = length(last(free_and_dirichlet_dofs))
    dirichlet_dofs = Base.OneTo(ndiri)
    (;Dface_to_dofs, free_dofs, dirichlet_dofs, dirichlet_dof_location)
end

#function generate_dof_ids_step_2(space,state,q_all::PiecewiseField)
#    (;ndofs,Dface_to_dofs,d_to_Dface_to_dfaces,
#     d_to_ctype_to_ldface_to_dofs,
#     d_to_ndfaces,cell_to_ctype,cell_to_Dface) = state
#    dof_to_tag = zeros(Int32,ndofs)
#    D = length(d_to_ndfaces)-1
#    for d in D:-1:0
#        for (location,q) in enumerate(q_all.fields)
#            dirichlet_boundary = domain(q)
#            N = GT.num_dims(dirichlet_boundary)
#            if d != N
#                continue
#            end
#            #group_names = dirichlet_boundary |> GT.group_names
#            Nface_to_tag = zeros(Int32,d_to_ndfaces[N+1])
#            mesh = dirichlet_boundary |> GT.mesh
#            #classify_mesh_faces!(Nface_to_tag,mesh,N,group_names)
#            Nface_to_tag[GT.faces(dirichlet_boundary)] .= 1
#            ncells = length(cell_to_Dface)
#            dim = 1
#            ldof = :ldof
#            sigma = GT.dual_basis_quantity(space,ldof)
#            index1 = generate_index(domain(space))
#            Dface = face_index(index1,num_dims(domain(space)))
#            sigma_expr = term(sigma,index1) |> expression |> simplify
#            index2 = GT.generate_index(dirichlet_boundary)
#            dface = face_index(index2,num_dims(dirichlet_boundary))
#            q_expr = term(q,index2) |> expression |> simplify
#            sigma_texpr = topological_sort(sigma_expr,(Dface,ldof))
#            # TODO Why empty?
#            #q_texpr = topological_sort(q_expr,(dface,))
#            expr = quote
#                (args,storage1,storage2) -> begin
#                    $(unpack_index_storage(index1,:storage1))
#                    $(unpack_index_storage(index2,:storage2))
#                    d = args.d
#                    Dface_to_dfaces = args.d_to_Dface_to_dfaces[d+1]
#                    ctype_to_ldface_to_ldofs = args.d_to_ctype_to_ldface_to_dofs[d+1]
#                    $(sigma_texpr[1])
#                    for cell in 1:args.ncells
#                        ctype = args.cell_to_ctype[cell]
#                        $Dface = args.cell_to_Dface[cell]
#                        $(sigma_texpr[2])
#                        ldface_to_dface = Dface_to_dfaces[$Dface]
#                        ldface_to_ldofs = ctype_to_ldface_to_ldofs[ctype]
#                        nldfaces = length(ldface_to_dface)
#                        Dface = args.cell_to_Dface[cell]
#                        dofs = args.Dface_to_dofs[Dface]
#                        for ldface in 1:nldfaces
#                            ldofs = ldface_to_ldofs[ldface]
#                            $dface = ldface_to_dface[ldface]
#                            Nface = $dface
#                            tag = args.Nface_to_tag[Nface]
#                            if tag == 0
#                                continue
#                            end
#                            qfun = $(q_expr)
#                            for ldof in ldofs
#                                sfun = $(sigma_texpr[3])
#                                mask = sfun(qfun)
#                                if !(abs(mask) + 1 ≈ 1)
#                                    dof = dofs[ldof]
#                                    args.dof_to_tag[dof] = tag
#                                end
#                            end
#                        end
#                    end
#                end
#            end
#            loop! = eval(expr)
#            storage1 = GT.index_storage(index1)
#            storage2 = GT.index_storage(index2)
#            d = N
#            args = (;d,ncells,dof_to_tag,Nface_to_tag,state...)
#            invokelatest(loop!,args,storage1,storage2)
#        end
#    end
#    free_and_dirichlet_dofs = GT.partition_from_mask(i->i==0,dof_to_tag)
#    dof_permutation = GT.permutation(free_and_dirichlet_dofs)
#    n_free_dofs = length(first(free_and_dirichlet_dofs))
#    f = dof -> begin
#        dof2 = dof_permutation[dof]
#        T = typeof(dof2)
#        if dof2 > n_free_dofs
#            return T(n_free_dofs-dof2)
#        end
#        dof2
#    end
#    data = Dface_to_dofs.data
#    data .= f.(data)
#    ndiri = length(last(free_and_dirichlet_dofs))
#    dirichlet_dof_location = ones(Int32,ndiri)
#    free_dofs = Base.OneTo(n_free_dofs)
#    dirichlet_dofs = Base.OneTo(ndiri)
#    (;Dface_to_dofs, free_dofs, dirichlet_dofs, dirichlet_dof_location)
#end

struct LastDof end

function last_dof()
    LastDof()
end

function generate_dof_ids_step_2(space,state,dirichlet_boundary_all::LastDof)
    (;ndofs,Dface_to_dofs) = state
    dof_to_tag = zeros(Int32,ndofs)
    dof_to_tag[end] = 1
    free_and_dirichlet_dofs = GT.partition_from_mask(i->i==0,dof_to_tag)
    dof_permutation = GT.permutation(free_and_dirichlet_dofs)
    n_free_dofs = length(first(free_and_dirichlet_dofs))
    f = dof -> begin
        dof2 = dof_permutation[dof]
        T = typeof(dof2)
        if dof2 > n_free_dofs
            return T(n_free_dofs-dof2)
        end
        dof2
    end
    data = Dface_to_dofs.data
    data .= f.(data)
    ndiri = length(last(free_and_dirichlet_dofs))
    dirichlet_dof_location = ones(Int32,ndiri)
    free_dofs = Base.OneTo(n_free_dofs)
    dirichlet_dofs = Base.OneTo(ndiri)
    (;Dface_to_dofs, free_dofs, dirichlet_dofs, dirichlet_dof_location)
end

function reference_face_own_dofs(space::AbstractSpace,d)
    ctype_to_reference_fe = reference_spaces(space)
    ctype_to_ldface_to_own_ldofs = map(fe->GT.face_own_dofs(fe,d),ctype_to_reference_fe)
    r = if GT.continuous(space)
        ctype_to_ldface_to_own_ldofs
    else
        ctype_to_num_dofs = map(GT.num_dofs,ctype_to_reference_fe)
        domain = space |> GT.domain
        D = GT.num_dims(domain)
        map(ctype_to_num_dofs,ctype_to_ldface_to_own_ldofs) do ndofs,ldface_to_own_ldofs
            map(ldface_to_own_ldofs) do own_ldofs
                dofs = if d == D
                    collect(1:ndofs)
                else
                    Int[]
                end
                convert(typeof(own_ldofs),dofs)
            end
        end
    end
    collect(r)
end

function reference_face_own_dof_permutations(space::AbstractSpace,d)
    ctype_to_reference_fe = reference_spaces(space)
    ctype_to_ldface_to_pindex_to_perm = map(fe->GT.face_own_dof_permutations(fe,d),ctype_to_reference_fe)
    r = if GT.continuous(space)
        ctype_to_ldface_to_pindex_to_perm
    else
        ctype_to_num_dofs = map(GT.num_dofs,ctype_to_reference_fe)
        domain = space |> GT.domain
        D = GT.num_dims(domain)
        map(ctype_to_num_dofs,ctype_to_ldface_to_pindex_to_perm) do ndofs,ldface_to_pindex_to_perm
            map(ldface_to_pindex_to_perm) do pindex_to_perm
                map(pindex_to_perm) do perm
                    dofs = if d == D
                        collect(1:ndofs)
                    else
                        Int[]
                    end
                    convert(typeof(perm),dofs)
                end
            end
        end
    end
    collect(r)
end

partition_from_mask(a) = partition_from_mask(identity,a)

function partition_from_mask(f,node_to_mask)
    T = Vector{Int32}
    free_nodes = convert(T,findall(f,node_to_mask))
    dirichlet_nodes = convert(T,findall(i->!f(i),node_to_mask))
    nfree = length(free_nodes)
    ndiri = length(dirichlet_nodes)
    permutation = T(undef,nfree+ndiri)
    permutation[free_nodes] = 1:nfree
    permutation[dirichlet_nodes] = (1:ndiri) .+ nfree
    TwoWayPartition(free_nodes,dirichlet_nodes,permutation)
end

struct TwoWayPartition{A} <: AbstractVector{A}
    first::A
    last::A
    permutation::A
end

permutation(a::TwoWayPartition) = a.permutation
Base.size(a::TwoWayPartition) = (2,)
Base.IndexStyle(::Type{<:TwoWayPartition}) = IndexLinear()
function Base.getindex(a::TwoWayPartition,i::Int)
    @boundscheck @assert i in (1,2)
    if i == 1
        a.first
    else
        a.last
    end
end

"""
"""
function shape_functions(fe::AbstractSpace)
    primal = primal_basis(fe)
    dual = dual_basis(fe)
    primal_t = permutedims(primal)
    A = value.(dual,primal_t)
    B = A\I
    n = length(primal)
    map(1:n) do i
        Bi = view(B,:,i)
        x->begin
            primal_t_x = map(f->f(x),primal_t)
            (primal_t_x*Bi)[1,1]#TODO
        end
    end
end

"""
"""
function tabulator(fe::AbstractSpace)
    primal = primal_basis(fe)
    dual = dual_basis(fe)
    primal_t = permutedims(primal)
    A = value.(dual,primal_t)
    B = A\I
    (f,x) -> begin
        C = broadcast(f,primal_t,x)
        C*B
    end
end

options(fe::AbstractFaceSpace) = options(domain(fe))
num_dims(fe::AbstractFaceSpace) = num_dims(domain(fe))

"""
"""
function lagrange_space end

const LagrangeFaceDomain = Union{UnitNCube,UnitSimplex}

function lagrange_space(domain::LagrangeFaceDomain, order;
        space_type = Val(default_space_type(domain)),
        lib_to_user_nodes = Val(:default),
        major = Val(:component),
        tensor_size = Val(:scalar),
        dirichlet_boundary = nothing,
    )

    D = num_dims(domain)
    order_per_dir = ntuple(d->order,Val(D))
    lagrange_face_space(
               domain,
               order_per_dir,
               Val(val_parameter(space_type)),
               lib_to_user_nodes,
               major,
               tensor_size,
               dirichlet_boundary,
              )
end

function default_space_type(geom::UnitNCube)
    :Q
end

function default_space_type(geom::UnitSimplex)
    :P
end

# The DOFs of a tensor-valued Lagrange space are numbered component-major: local DOF
# (node-1)*C + component, nodes outer and components inner, the order of shape_functions and
# dual_basis. major=Val(:node) (components outer) was only partly implemented (the DOF
# numbering, not the basis) and assembled wrong matrices, so it is rejected.
function check_lagrange_major(major)
    val_parameter(major) === :component || throw(ArgumentError(
        "major=Val($(repr(val_parameter(major)))) is not supported: Lagrange spaces number their DOFs with " *
        "major=Val(:component) (the components of a node are consecutive)"))
    major
end

function lagrange_face_space(
        domain,
        order_per_dir,
        space_type,
        lib_to_user_nodes,
        major,
        tensor_size,
        dirichlet_boundary,
    )
    check_lagrange_major(major)
    space = LagrangeFaceSpace(
        domain,
        order_per_dir,
        space_type,
        lib_to_user_nodes,
        major,
        tensor_size,
        dirichlet_boundary,
        nothing
       )
    workspace = generate_workspace(space)
    space2 = replace_workspace(space,workspace)
end

@auto_hash_equals struct LagrangeFaceSpace{A,B,C,D,E,F,G,W} <: AbstractFaceSpace
    domain::A
    order_per_dir::B
    space_type::Val{C}
    lib_to_user_nodes::D
    major::Val{E}
    tensor_size::Val{F}
    dirichlet_boundary::G
    workspace::W
end

@auto_hash_equals struct LagrangeFaceSpaceWorskspace{D,Ti,Tx,A,F1,F2} <: AbstractType
    monomial_exponents::Vector{StaticArrays.SVector{D,Ti}}
    node_coordinates::Vector{StaticArrays.SVector{D,Tx}} # Tx is real_type(options(domain)) (the type or coordinates).
    tensor_basis::A # can be a scalar or a vector
    primal_basis::Vector{F1} # F1 and F2 are lambda functions in lambda
    dual_basis::Vector{F2}
    face_dofs::PartitionedArrays.JaggedArray{Ti,Ti}
    free_dofs::Vector{Ti}
    dirichlet_dofs::Vector{Ti}
    dirichlet_dof_location::Vector{Ti}
end

domain(a::LagrangeFaceSpace) = a.domain
order_per_dir(a::LagrangeFaceSpace) = a.order_per_dir
order(fe::LagrangeFaceSpace) = maximum(order_per_dir(fe);init=0)
space_type(fe::LagrangeFaceSpace) = val_parameter(fe.space_type)
major(fe::LagrangeFaceSpace) = val_parameter(fe.major)
tensor_size(fe::LagrangeFaceSpace) = val_parameter(fe.tensor_size)
dirichlet_boundary(fe::LagrangeFaceSpace) = fe.dirichlet_boundary

function lib_to_user_nodes(fe::LagrangeFaceSpace)
    if val_parameter(fe.lib_to_user_nodes) === :default
        nnodes = num_nodes(fe)
        Ti = int_type(options(fe))
        collect(Ti.(1:nnodes))
    else
        lib_to_user_nodes(fe)
    end
end


function replace_workspace(fe::LagrangeFaceSpace,workspace)
    space = LagrangeFaceSpace(
        fe.domain,
        fe.order_per_dir,
        fe.space_type,
        fe.lib_to_user_nodes,
        fe.major,
        fe.tensor_size,
        fe.dirichlet_boundary,
        workspace,
       )
end

function generate_workspace(fe::LagrangeFaceSpace)
    monomial_exponents = GT.monomial_exponents(fe)
    node_coordinates = GT.node_coordinates(fe)
    tensor_basis = GT.tensor_basis(fe)
    primal_basis = GT.primal_basis(fe)
    dual_basis = GT.dual_basis(fe)
    Ti = int_type(options(fe))
    if dirichlet_boundary(fe) === nothing
        ndofs = num_dofs(fe)
        face_dofs = JaggedArray([collect(Ti,1:ndofs)])
        free_dofs = collect(Ti,1:ndofs)
        dirichlet_dofs = Ti[]
        dirichlet_dof_location = Ti[]
    else
        state = generate_dof_ids(fe)
        face_dofs = state.Dface_to_dofs
        free_dofs = collect(Ti,state.free_dofs)
        dirichlet_dofs = collect(Ti,state.dirichlet_dofs)
        dirichlet_dof_location = state.dirichlet_dof_location
    end
    workspace = LagrangeFaceSpaceWorskspace(monomial_exponents,node_coordinates,tensor_basis,primal_basis,dual_basis,
                face_dofs,free_dofs,dirichlet_dofs,dirichlet_dof_location)
end

function reference_spaces(fe::LagrangeFaceSpace)
    (fe,)
end

function face_reference_id(fe::LagrangeFaceSpace)
    Ti = reference_int_type(options(fe))
    [Ti(1)]
end

function continuous(fe::LagrangeFaceSpace)
    true
end


function monomial_exponents(a::LagrangeFaceSpace)
    if a.workspace !== nothing
        return a.workspace.monomial_exponents
    end
    range_per_dir = map(k->0:k,order_per_dir(a))
    exponents_list = map(CartesianIndices(range_per_dir)) do ci
        exponent = Tuple(ci)
        Ti = int_type(options(a))
        D = length(exponent)
        SVector{D,Ti}(exponent)
    end[:]
    if space_type(a) === :Q
        exponents_list = exponents_list
    elseif space_type(a) === :P
        exponents_list = filter(exponents->sum(exponents)<=order(a),exponents_list)
    else
        error("space_type == $(space_type(a)) case not implemented (yet)")
    end
end

num_nodes(fe::LagrangeFaceSpace) = length(monomial_exponents(fe))

function node_coordinates(a::LagrangeFaceSpace)
    if a.workspace !== nothing
        return a.workspace.node_coordinates
    end
    if order(a) == 0 && num_dims(a) != 0
        a_linear = lagrange_space(domain(a),1)
        x  = node_coordinates(a_linear)
        return [ sum(x)/length(x) ]
    end
    @assert a |> domain |> is_unitary
    exponents_list = monomial_exponents(a)
    lib_node_to_coords = map(exponents_list) do exponent
        t = map(exponent,order_per_dir(a)) do e,order
            Tv = real_type(options(a))
            if order != 0
               Tv(e/order)
            else
               Tv(e)
            end
        end
        SVector{length(order_per_dir(a)),real_type(options(a))}(t)
    end
    if lib_to_user_nodes(a) === :default
        return lib_node_to_coords
    end
    user_node_to_coords = similar(lib_node_to_coords)
    user_node_to_coords[lib_to_user_nodes(a)] = lib_node_to_coords
    user_node_to_coords
end



function tensor_basis(fe::LagrangeFaceSpace)
    if fe.workspace !== nothing
        return fe.workspace.tensor_basis
    end
    s = tensor_size(fe)
    Tv = fe |> options |> real_type
    if tensor_size(fe) === :scalar
        return Tv(1)
    else
        cis = CartesianIndices(s)
        l = prod(s)
        vl = Val(l)
        init_tensor = SArray{Tuple{s...},Tv, length(s), l}
        cis_flat = cis[:]
        result::Vector{init_tensor} = map(cis_flat) do ci
            tensor = init_tensor(ntuple(j->cis[j]==ci ? 1 : 0 ,vl))
            tensor 
        end
        return result
    end
end


function primal_basis(fe::LagrangeFaceSpace)
    if fe.workspace !== nothing
        return fe.workspace.primal_basis
    end
    scalar_basis = map(e->(x-> prod(x.^e)),monomial_exponents(fe))
    if tensor_size(fe) === :scalar
        return scalar_basis
    else
        # TODO: ugly
        tb = tensor_basis(fe)
        func_template = (e, monomial) -> x -> monomial(x)*e
        proto = func_template(tb[1], scalar_basis[1])
        primal_nested::Vector{Vector{typeof(proto)}} = map(scalar_basis) do monomial
            map(tb) do e
                func_template(e, monomial)
            end
        end
        return reduce(vcat,primal_nested)
    end
end

function dual_basis(fe::LagrangeFaceSpace)
    if fe.workspace !== nothing
        return fe.workspace.dual_basis
    end
    node_coordinates_reffe = node_coordinates(fe)
    scalar_basis = map(x->(f->f(x)),node_coordinates_reffe)
    ts = tensor_size(fe) 
    if ts === :scalar
        return scalar_basis
    else
        tb = tensor_basis(fe)
        # TODO: ugly
        # Nodes outer, tensor components inner (component-major, see check_lagrange_major).
        func_template = (a, b) -> f -> contraction(a, f(b))
        proto = func_template(tb[1], node_coordinates_reffe[1])
        dual_nested::Vector{Vector{typeof(proto)}} = map(node_coordinates_reffe) do x
            temp::Vector{typeof(proto)} = map(tb) do e
                temp2::typeof(proto) = func_template(e, x)
                # f->contraction(e,f(x))
            end
        end
        return reduce(vcat,dual_nested)
    end
end

contraction(a,b) = sum(map(*,a,b))

value(f,x) = f(x)

# Lagrange shape functions in closed form on the (equispaced) nodes of the space. The generic
# shape_functions and tabulator invert the Vandermonde matrix of the monomials, which is badly
# conditioned on n-cubes (cond 1e6 for Q3 and 3e8 for Q4 in 3D) and loses digits.
# :Q uses products of 1D Lagrange polynomials. :P uses Silvester's formula in barycentric
# coordinates, also on n-cubes, where the :P nodes are those of the corner simplex.
struct LagrangeQShapeFunction{D,Tv}
    exponent::NTuple{D,Int}
    order_per_dir::NTuple{D,Int}
end

struct LagrangePShapeFunction{D,Tv}
    exponent::NTuple{D,Int}
    order::Int
end

struct LagrangeTensorShapeFunction{F,E}
    scalar::F
    tensor::E
end

# 1D Lagrange polynomial of node m on the nodes j/k (j = 0:k), as in node_coordinates.
function lagrange_polynomial_1d(::Type{Tv},k,m,t) where Tv
    r = one(promote_type(typeof(t),Tv))
    k == 0 && return r
    tm = Tv(m/k)
    for j in 0:k
        j == m && continue
        tj = Tv(j/k)
        r *= (t-tj)/(tm-tj)
    end
    r
end

function (f::LagrangeQShapeFunction{D,Tv})(x) where {D,Tv}
    r = one(promote_type(eltype(x),Tv))
    for d in 1:D
        r *= lagrange_polynomial_1d(Tv,f.order_per_dir[d],f.exponent[d],x[d])
    end
    r
end

# Factor of Silvester's formula for barycentric coordinate λ with multi-index entry a.
function silvester_factor(::Type{T},k,a,λ) where T
    r = one(T)
    for j in 0:(a-1)
        r *= (k*λ-j)/(j+1)
    end
    r
end

function (f::LagrangePShapeFunction{D,Tv})(x) where {D,Tv}
    T = promote_type(eltype(x),Tv)
    k = f.order
    λ0 = one(T)
    for d in 1:D
        λ0 -= x[d]
    end
    r = silvester_factor(T,k,k-sum(f.exponent;init=0),λ0)
    for d in 1:D
        r *= silvester_factor(T,k,f.exponent[d],x[d])
    end
    r
end

(f::LagrangeTensorShapeFunction)(x) = f.scalar(x)*f.tensor

# Scalar nodal basis in user node order, or nothing for the cases the closed forms do not
# cover (they fall back to the generic Vandermonde construction).
# D and Tv come from argument types (not from captured values), so the element type of the
# result is inferred: code that builds accessors from these bases needs concrete types.
function lagrange_scalar_shape_functions(fe::LagrangeFaceSpace)
    Tv = real_type(options(fe))
    orders = map(Int,Tuple(order_per_dir(fe)))
    exponents = monomial_exponents(fe)
    lib = if space_type(fe) === :Q
        lagrange_q_shape_functions(Tv,orders,exponents)
    elseif space_type(fe) === :P && all(==(order(fe)),orders)
        lagrange_p_shape_functions(Tv,order(fe),orders,exponents)
    else
        return nothing
    end
    user = similar(lib)
    user[lib_to_user_nodes(fe)] = lib
    user
end

function lagrange_q_shape_functions(::Type{Tv},orders::NTuple{D,Int},exponents) where {Tv,D}
    map(e->LagrangeQShapeFunction{D,Tv}(map(Int,Tuple(e)),orders),exponents)
end

function lagrange_p_shape_functions(::Type{Tv},k,::NTuple{D,Int},exponents) where {Tv,D}
    map(e->LagrangePShapeFunction{D,Tv}(map(Int,Tuple(e)),Int(k)),exponents)
end

function shape_functions(fe::LagrangeFaceSpace)
    scalar = lagrange_scalar_shape_functions(fe)
    scalar === nothing && return invoke(shape_functions,Tuple{AbstractSpace},fe)
    tensor_size(fe) === :scalar && return scalar
    # Same order as dual_basis: nodes outer, tensor components inner. (A comprehension, not
    # reduce(vcat,...), whose element type is computed at run time.)
    tb = tensor_basis(fe)
    [LagrangeTensorShapeFunction(s,e) for s in scalar for e in tb]
end

function tabulator(fe::LagrangeFaceSpace)
    lagrange_scalar_shape_functions(fe) === nothing && return invoke(tabulator,Tuple{AbstractSpace},fe)
    shapes_t = permutedims(shape_functions(fe))
    (f,x) -> broadcast(f,shapes_t,x)
end

function node_dofs(fe::LagrangeFaceSpace)
    Tv = int_type(options(fe))
    nnodes = num_nodes(fe)
    nodes =  1:nnodes
    s = tensor_size(fe)
    if s === :scalar
        node_to_ldofs = nodes
    else
        ndofs_per_node = prod(tensor_size(fe))
        init_tensor = SArray{Tuple{tensor_size(fe)...},Tv}
        node_to_ldofs = map(nodes) do node
            t = ntuple(Val(ndofs_per_node)) do li
                (node-1)*ndofs_per_node + li
            end
            init_tensor(t)
        end
    end
    if dirichlet_boundary(fe) === nothing
        node_to_ldofs
    else
        ldof_to_dof = first(face_dofs(fe))
        map(ldofs->map(ldof->ldof_to_dof[ldof],ldofs),node_to_ldofs)
    end
end


function dof_node(fe::LagrangeFaceSpace)
    Tv = int_type(options(fe))
    ndofs = num_dofs(fe)
    if tensor_size(fe) === :scalar
        return collect(Tv,1:ndofs)
    else
        dof_to_node = zeros(Tv,ndofs)
        node_to_dofs = node_dofs(fe)
        for (node,dofs) in enumerate(node_to_dofs)
            for dof in dofs
                dof_to_node[dof] = node
            end
        end
        return dof_to_node
    end
end

function conforming(fe::LagrangeFaceSpace)
    if order(fe) == 0
        return false
    end
    if num_dims(fe) in (0,1)
        return true
    end
    nonconforming = (is_n_cube(domain(fe)) && space_type(fe) === :P)
    ! nonconforming
end


function interior_nodes(fe::LagrangeFaceSpace)
    if !conforming(fe)
        return collect(Int,1:num_nodes(fe))
    end
    nnodes = num_nodes(fe)
    D = num_dims(fe)
    if D == 0
        return collect(Int,1:nnodes)
    else
        mesh = complexify(fe)
        node_is_touched = fill(true,nnodes)
        for d in 0:(D-1)
            face_to_nodes = face_nodes(mesh,d)
            for nodes in face_to_nodes
                node_is_touched[nodes] .= false
            end
        end
        return findall(node_is_touched)
    end
end

function num_interior_nodes(fe::LagrangeFaceSpace)
    length(interior_nodes(fe))
end

function face_nodes(fe::LagrangeFaceSpace,d)
    if conforming(fe)
        face_nodes_from_mesh_face(fe,d)
    else
        D = num_dims(fe)
        if d == D
            [collect(Int32,1:GT.num_nodes(fe))]
        else
            [Int32[] for _ in 1:num_faces(mesh(domain(fe)),d)]
        end
    end
end

function face_nodes_from_mesh_face(fe,d)
    D = num_dims(fe)
    if d == D
        [collect(Int32,1:GT.num_nodes(fe))]
    else
        boundary = GT.complexify(fe)
        GT.face_nodes(boundary,d)
    end
end

function face_interior_nodes(fe::LagrangeFaceSpace,d)
    if conforming(fe)
        face_interior_nodes_from_mesh_face(fe,d)
    else
        face_nodes(fe,d)
    end
end

function face_interior_nodes_from_mesh_face(fe,d)
    D = num_dims(fe)
    if  d == D
        Vector{Int32}[GT.interior_nodes(fe)]
    else
        boundary = GT.complexify(fe)
        dface_to_lnode_to_node = GT.face_nodes(boundary,d)
        dface_to_ftype = GT.face_reference_id(boundary,d)
        d_ftype_to_refdface = GT.reference_spaces(boundary)
        d_ftype_to_lnodes = map(d_ftype_to_refdface) do ftype_to_refdface
            map(GT.interior_nodes,ftype_to_refdface)
        end
        ftype_to_lnodes = d_ftype_to_lnodes[d+1]
        map(dface_to_ftype,dface_to_lnode_to_node) do ftype,lnode_to_node
            lnodes = ftype_to_lnodes[ftype]
            Int32.(lnode_to_node[lnodes])
        end
    end
end

# Permutations for the d-faces of a reference geometry that own no nodes or DOFs: one empty
# permutation per admissible vertex permutation of each face, because the DOF numbering
# indexes this list with the ids of face_permutation_ids.
function empty_face_permutations(geo,d)
    geo_mesh = mesh(geo)
    ftype_to_nperms = map(g->length(vertex_permutations(g)),reference_domains(geo_mesh,d))
    map(face_reference_id(geo_mesh,d)) do ftype
        [Int32[] for _ in 1:ftype_to_nperms[ftype]]
    end
end

function face_interior_node_permutations(fe::LagrangeFaceSpace,d)
    if conforming(fe)
        face_interior_node_permutations_from_mesh_face(fe,d)
    else
        D = num_dims(fe)
        if  d == D
            [[ collect(Int32,1:num_interior_nodes(fe)) ]]
        else
            empty_face_permutations(domain(fe),d)
        end
    end
end

function face_interior_node_permutations_from_mesh_face(fe,d)
    D = num_dims(fe)
    if  d == D
        [[ collect(Int32,1:num_interior_nodes(fe)) ]]
    else
        boundary = GT.complexify(fe)
        dface_to_ftype = GT.face_reference_id(boundary,d)
        d_ftype_to_refdface = GT.reference_spaces(boundary)
        d_ftype_to_perms = map(d_ftype_to_refdface) do ftype_to_refdface
            map(GT.interior_node_permutations,ftype_to_refdface)
        end
        ftype_to_perms = d_ftype_to_perms[d+1]
        map(dface_to_ftype) do ftype
            perms = ftype_to_perms[ftype]
        end
    end
end

"""
"""
function interior_node_permutations(fe::LagrangeFaceSpace)
    interior_ho_nodes = interior_nodes(fe)
    node_permutations_from_mesh_face(fe,interior_ho_nodes)
end

"""
"""
function node_permutations(fe::LagrangeFaceSpace)
    interior_ho_nodes = 1:num_nodes(fe)
    node_permutations_from_mesh_face(fe,interior_ho_nodes)
end

function node_permutations_from_mesh_face(refface,interior_ho_nodes)
    ho_nodes_coordinates = node_coordinates(refface)
    geo = domain(refface)
    vertex_perms = vertex_permutations(geo)
    if length(interior_ho_nodes) == 0
        return map(i->Int32[],vertex_perms)
    end
    if length(vertex_perms) == 1
        return map(i->collect(Int32,1:length(interior_ho_nodes)),vertex_perms)
    end
    if order(refface) == 0 # TODO ugly. It assumes the hack above for node coordinates of faces of order 0
        return map(i->collect(Int32,1:length(interior_ho_nodes)),vertex_perms)
    end
    geo_mesh = mesh(geo)
    vertex_to_geo_nodes = face_nodes(geo_mesh,0)
    vertex_to_geo_node = map(first,vertex_to_geo_nodes)
    ref_face = lagrange_space(geo,1)
    fun_mesh = complexify(ref_face)
    geo_node_coords = node_coordinates(geo_mesh)
    fun_node_coords = node_coordinates(fun_mesh)
    vertex_coords = geo_node_coords[vertex_to_geo_node]
    q = ho_nodes_coordinates[interior_ho_nodes]
    Tx = eltype(vertex_coords)
    A = zeros(Float64,length(q),length(fun_node_coords))
    A = tabulator(ref_face)(value,q)
    perm_vertex_coords = similar(vertex_coords)
    node_perms = similar(vertex_perms,Vector{Int32})
    for (iperm,permutation) in enumerate(vertex_perms)
        for (j,cj) in enumerate(permutation)
          perm_vertex_coords[j] = vertex_coords[cj]
        end
        node_to_pnode = fill(INVALID_ID,length(interior_ho_nodes))
        for iq in 1:size(A,1)
            y = zero(Tx)
            for fun_node in 1:size(A,2)
                vertex = fun_node # TODO we are assuming that the vertices and nodes match
                g = A[iq,fun_node]
                x = perm_vertex_coords[vertex]
                y += g*x
            end
            pnode = findfirst(i->(norm(i-y)+1)≈1,q)
            if !isnothing(pnode)
               node_to_pnode[iq] = pnode
            end
        end
        node_perms[iperm] = node_to_pnode
    end
    node_perms
end

function face_dofs(a::LagrangeFaceSpace,d)
    face_to_nodes = face_nodes(a,d)
    face_dofs_from_nodes(a,face_to_nodes)
end

function face_own_dofs(a::LagrangeFaceSpace,d)
    face_to_nodes = face_interior_nodes(a,d)
    face_dofs_from_nodes(a,face_to_nodes)
end

function face_dofs_from_nodes(fe::LagrangeFaceSpace,face_to_nodes)
    if tensor_size(fe) === :scalar
        return face_to_nodes
    else
        node_to_dofs = node_dofs(fe)
        face_to_dofs = map(face_to_nodes) do nodes
            nested = map(nodes) do node
                dofs = node_to_dofs[node]
                collect(dofs[:])
            end
            reduce(vcat,nested;init=Int32[])
        end
    end
end

function face_own_dof_permutations(fe::LagrangeFaceSpace,d)
    face_to_pindex_to_inodes = face_interior_node_permutations(fe,d)
    if tensor_size(fe) === :scalar
        return convert(Vector{Vector{Vector{Int32}}},face_to_pindex_to_inodes)
    else
        Tv = Int32
        node_to_dofs = node_dofs(fe)
        face_to_inodes = face_interior_nodes(fe,d)
        face_to_idofs = face_own_dofs(fe,d)
        nfaces = length(face_to_inodes)
        ndofs = num_dofs(fe)
        dof_to_idof = zeros(Tv,ndofs)
        r = map(1:nfaces) do face
            pindex_to_inodes = face_to_pindex_to_inodes[face]
            inode_to_node = face_to_inodes[face]
            idof_to_dof = face_to_idofs[face]
            fill!(dof_to_idof,Tv(0))
            dof_to_idof[idof_to_dof] = 1:length(idof_to_dof)
            map(pindex_to_inodes) do inodes
                nested = map(inodes) do inode
                    node = inode_to_node[inode]
                    dofs = vec(node_to_dofs[node]) # a matrix for matrix-valued spaces
                    map(dofs) do dof
                        idof = dof_to_idof[dof]
                        @assert idof != 0
                        idof
                    end
                end
                reduce(vcat,nested;init=Tv[])
            end
        end
        return convert(Vector{Vector{Vector{Tv}}},r)
    end
end


function num_dofs(a::LagrangeFaceSpace)
    nnodes = num_nodes(a)
    if tensor_size(a) === :scalar
        Int(nnodes)
    else
        ndofs_per_node = prod(tensor_size(a))
        Int(nnodes*ndofs_per_node)
    end
end


function node_quadrature(fe::LagrangeFaceSpace)
    coordinates = node_coordinates(fe)
    Tv = real_type(options(fe))
    nnodes = length(coordinates)
    weights = fill(Tv(1/nnodes),nnodes)
    domain = GT.domain(fe)
    face_quadrature(;domain,coordinates,weights)
end

function complexify(refface::LagrangeFaceSpace)
    geom = domain(refface)
    mesh = GT.mesh(geom)
    D = num_dims(geom)
    order_inter = order(refface)
    round_coord(coord) = map(xi->round(Int,order_inter*xi),coord)
    node_coordinates = GT.node_coordinates(refface)
    node_coordinates_mapped = map(round_coord,node_coordinates)
    Ti = int_type(options(geom))
    dims = ntuple(d->d-1,Val(D+1))
    face_reference_id = GT.face_reference_id(mesh)
    reference_spaces = map(GT.reference_domains(mesh)) do rid_to_domain
        map(domain->lagrange_space(domain,order_inter),rid_to_domain)
    end
    face_nodes_tuple = map(dims) do d
        domain = GT.domain(mesh,d)
        rid_to_refqua = map(reference_domains(domain)) do refdom
            reffe = lagrange_space(refdom,order_inter)
            node_quadrature(reffe)
        end
        face_to_rid = face_reference_id[d+1]
        quadrature = GT.mesh_quadrature(;
            domain,
            reference_quadratures=rid_to_refqua,
            face_reference_id = face_to_rid
           )
        face_point_x = coordinate_accessor(quadrature)
        face_npoints = num_points_accessor(quadrature)
        nfaces = num_faces(mesh,d)
        dface_to_nodes = Vector{Vector{Ti}}(undef,nfaces)
        for face in 1:nfaces
            npoints = face_npoints(face)
            point_x = face_point_x(face)
            x_mapped = map(1:npoints) do point
                x = point_x(point)
                round_coord(x)
            end
            my_nodes = indexin(x_mapped,node_coordinates_mapped)
            dface_to_nodes[face] = my_nodes
        end
        dface_to_nodes
    end
    face_nodes = collect(face_nodes_tuple)
    normals = GT.normals(mesh)
    GT.mesh(;
        node_coordinates,
        face_nodes,
        face_reference_id,
        reference_spaces,
        is_cell_complex = Val(true),
        normals
       )
end

function simplexify(ref_face::LagrangeFaceSpace)
    mesh_geom  = simplexify(domain(ref_face))
    D = num_dims(mesh_geom)
    node_coordinates_geom = node_coordinates(mesh_geom)
    ref_faces_geom = reference_spaces(mesh_geom,D)
    face_nodes_geom = face_nodes(mesh_geom,D)
    face_ref_id_geom = face_reference_id(mesh_geom,D)
    nfaces = length(face_ref_id_geom)
    # We need the same order in all directions
    # for this to make sense
    my_order = order(ref_face)
    ref_faces_inter = map(r_geom->lagrange_space(domain(r_geom),my_order),ref_faces_geom)
    s_ref = map(ref_faces_geom,ref_faces_inter) do r_geom,r
        m = num_nodes(r)
        n = num_nodes(r_geom)
        x = node_coordinates(r)
        tabulator(r_geom)(value,x)
    end
    node_coordinates_inter = node_coordinates(ref_face)
    node_coordinates_aux = map(xi->map(xii->round(Int,my_order*xii),xi),node_coordinates_inter)
    face_nodes_inter = Vector{Vector{Int}}(undef,nfaces)
    for face in 1:nfaces
        ref_id_geom = face_ref_id_geom[face]
        s = s_ref[ref_id_geom]
        nodes_geom = face_nodes_geom[face]
        nnodes, nnodes_geom = size(s)
        x_mapped = map(1:nnodes) do i
            x = zero(eltype(node_coordinates_inter))
            for k in 1:nnodes_geom
                x += node_coordinates_geom[nodes_geom[k]]*s[i,k]
            end
            map(xi->round(Int,my_order*xi),x)
        end
        my_nodes = indexin(x_mapped,node_coordinates_aux)
        face_nodes_inter[face] = my_nodes
    end
    ref_inter = 
    chain = GT.chain(;
        node_coordinates=node_coordinates_inter,
        face_nodes = face_nodes_inter,
        face_reference_id = face_ref_id_geom,
        reference_spaces = ref_faces_inter,
    )
    mesh = GT.mesh(chain)
    mesh_complex = complexify(mesh)
    pg = group_faces(mesh_complex)
    pg .= group_faces(mesh_geom)
    mesh_complex
end

"""
    lagrange_space(domain::AbstractDomain,order;
        continuous = Val(:default),
        dirichlet_boundary = nothing,
        space_type = Val(:default),
        major = Val(:component),
        tensor_size = Val(:scalar),
        periodic = Val(false),
        workspace = nothing,
        setup = Val(true))

Return a Lagrange space of the given `order` on the faces of `domain`.

With `periodic = Val(true)`, the DOFs on the periodic images of a face are identified with the DOFs of the master
face, following the periodic nodes of the mesh (see [`periodic_nodes`](@ref)). Two faces are periodic images when
their vertices have the same owners (see [`periodic_node_owners`](@ref)) and one translation maps the vertices of
one onto those of the other. Only translational periodicity is supported (a gmsh mesh with a rotational periodic
transform is not detected and gives a wrong space). The domain must have the dimension of the node coordinates. The
coordinates of periodic nodes must be translates of each other up to a tolerance of 1000 machine epsilons relative
to the size and position of the mesh, and must resolve the cells. Let r be the largest inradius of the simplex of
the first vertex of a cell and its neighbours, over the cells of the domain that are affine (simplices with straight
edges, parallelograms, parallelepipeds) or convex four-node quadrilaterals; a nonzero period is at least 2r. An
`ArgumentError` is raised for faces whose translations differ by more than the tolerance but less than r/2, when
the tolerance is not below r/2 (e.g. a tiny mesh far from the origin), and when no cell of the domain is of these
kinds (e.g. a mesh of curved cells only). The identification is the identity (no phase). It requires a continuous
space. An `ArgumentError` is raised for a cell with two vertices of the same owner (a cell that spans a whole
period) and for a domain that contains two periodic images of a cell. A DOF shared by the two sides is a Dirichlet
DOF if either side is on `dirichlet_boundary`. Interpolation and node coordinates use the values of one of the sides
for a shared DOF, so interpolate periodic functions only.

# Level

Beginner
"""
function lagrange_space(domain::AbstractDomain,order;
    continuous = Val(:default),
    dirichlet_boundary=nothing,
    space_type = Val(:default),
    major = Val(:component),
    tensor_size = Val(:scalar),
    periodic = Val(false),
    workspace = nothing,
    setup = Val(true),
    )

    continuous = lagrange_continuity(domain,order,val_parameter(space_type),val_parameter(continuous))
    space = lagrange_mesh_space(;
                        domain,
                        order,
                        continuous,
                        dirichlet_boundary,
                        space_type,
                        major,
                        tensor_size,
                        periodic,
                        workspace,
                       )
    if val_parameter(setup)
        setup_space(space)
    else
        space
    end
end

# Continuity of a Lagrange space on a mesh domain. Non-conforming reference spaces (order 0,
# or space_type=:P on n-cubes, whose nodes do not cover the cell boundary) have no nodes to
# share between cells, so the space is discontinuous: `continuous` defaults to whether all
# reference spaces are conforming, and `continuous=true` is rejected for the others.
function lagrange_continuity(domain,order,space_type,continuous)
    continuous === false && return Val(false)
    continuous === true || continuous === :default || throw(ArgumentError(
        "continuous must be true or false, got $(repr(continuous))"))
    D = num_dims(domain)
    conforming = D == 0 || all(map(GT.domain,reference_spaces(mesh(domain),D))) do geometry
        geometry_space_type = space_type === :default ? default_space_type(geometry) : space_type
        GT.conforming(lagrange_space(geometry,order;space_type=Val(geometry_space_type)))
    end
    continuous === :default && return Val(conforming)
    conforming || throw(ArgumentError(
        "continuous=true is not possible for this Lagrange space: order $order with " *
        "space_type=$(repr(space_type)) has no nodes on the cell boundary (order 0, or :P on " *
        "n-cubes). Omit continuous (it then defaults to false) or pass continuous=false."))
    Val(true)
end

function lagrange_mesh_space(;
        domain,
        order,
        continuous,
        dirichlet_boundary,
        space_type,
        major,
        tensor_size,
        periodic = Val(false),
        workspace,
    )
    check_lagrange_major(major)
    val_parameter(periodic) && !val_parameter(continuous) && throw(ArgumentError(
        "Periodic DOF identification requires a continuous space"))
    LagrangeMeshSpace(
        domain,
        order,
        Val(val_parameter(continuous)),
        dirichlet_boundary,
        Val(val_parameter(space_type)),
        Val(val_parameter(major)),
        Val(val_parameter(tensor_size)),
        Val(val_parameter(periodic)),
        workspace,
       )
end

struct LagrangeMeshSpace{A,B,C,D,E,F,G,P,W} <: AbstractSpace
    domain::A
    order::B
    continuous::Val{C}
    dirichlet_boundary::D
    space_type::Val{E}
    major::Val{F}
    tensor_size::Val{G}
    periodic::Val{P}
    workspace::W
end

#function PartitionedArrays.partition(pspace::LagrangeMeshSpace)
#    if GT.workspace(pspace) !== nothing
#        return GT.workspace(pspace).space_partition
#    end
#    p_domain = partition(GT.domain(pspace))
#    pdirichlet_boundary = GT.dirichlet_boundary(pspace)
#    if pdirichlet_boundary isa AbstractDomain
#        p_dirichlet_boundary = partition(GT.dirichlet_boundary(pspace))
#        map(p_domain,p_dirichlet_boundary) do domain, dirichlet_boundary
#            lagrange_space(
#                           domain,
#                           order(pspace);
#                           continuous = Val(continuous(pspace)),
#                           dirichlet_boundary,
#                           space_type = Val(space_type(pspace)),
#                           major = Val(major(pspace)),
#                           tensor_size = Val(tensor_size(pspace)),
#                           setup = Val(false),
#                          )
#        end
#
#    else
#        map(p_domain) do domain
#            lagrange_space(
#                           domain,
#                           order(pspace);
#                           continuous = Val(continuous(pspace)),
#                           dirichlet_boundary = pdirichlet_boundary,
#                           space_type = Val(space_type(pspace)),
#                           major = Val(major(pspace)),
#                           tensor_size = Val(tensor_size(pspace)),
#                           setup = Val(false),
#                          )
#        end
#    end
#end

continuous(space::LagrangeMeshSpace) = val_parameter(space.continuous)
dirichlet_boundary(space::LagrangeMeshSpace) = space.dirichlet_boundary
domain(space::LagrangeMeshSpace) = space.domain
order(space::LagrangeMeshSpace) = space.order
space_type(space::LagrangeMeshSpace) = val_parameter(space.space_type)
major(space::LagrangeMeshSpace) = val_parameter(space.major)
tensor_size(space::LagrangeMeshSpace) = val_parameter(space.tensor_size)
is_periodic(space::LagrangeMeshSpace) = val_parameter(space.periodic)
workspace(space::LagrangeMeshSpace) = space.workspace

function replace_workspace(space::LagrangeMeshSpace,workspace)
    LagrangeMeshSpace(
                      space.domain,
                      space.order,
                      space.continuous,
                      space.dirichlet_boundary,
                      space.space_type,
                      space.major,
                      space.tensor_size,
                      space.periodic,
                      workspace)
end

function face_reference_id(space::LagrangeMeshSpace)
    domain = space |> GT.domain
    mesh = domain |> GT.mesh
    #cell_to_Dface = domain |> GT.faces
    D = domain |> GT.num_dims
    Dface_to_ctype = GT.face_reference_id(mesh,D)
    #cell_to_ctype = Dface_to_ctype[cell_to_Dface]
    #cell_to_ctype
end

function reference_spaces(space::LagrangeMeshSpace)
    domain = space |> GT.domain
    mesh = domain |> GT.mesh
    D = domain |> GT.num_dims
    ctype_to_refface = GT.reference_spaces(mesh,D)
    ctype_to_geometry = map(GT.domain,ctype_to_refface)
    ctype_to_reffe = map(ctype_to_geometry) do geometry
        space_type = GT.space_type(space)
        space_type_2 = space_type === :default ? default_space_type(geometry) : space_type
        lagrange_space(geometry,order(space);
           space_type=Val(space_type_2),
           major=Val(major(space)),
           tensor_size = Val(tensor_size(space)))
    end
    ctype_to_reffe
end

# Local DOF layout of a tensor-valued Lagrange space (component-major, see
# check_lagrange_major): (number of components C, number of nodes), with local DOF
# (node-1)*C + component (shape_functions: nodes outer, components inner). Nothing for scalar
# spaces and for mesh spaces whose reference spaces differ in layout.
function tensor_dof_layout(fe::LagrangeFaceSpace)
    s = tensor_size(fe)
    s === :scalar && return nothing
    (Int(prod(s)),Int(num_nodes(fe)))
end

function tensor_dof_layout(space::LagrangeMeshSpace)
    tensor_size(space) === :scalar && return nothing
    layouts = map(tensor_dof_layout,reference_spaces(space))
    layout = first(layouts)
    all(==(layout),layouts) ? layout : nothing
end

tensor_dof_layout(space) = nothing

# Whether the shape functions of a tensor-valued Lagrange mesh space are products s_node(x) e_c
# of the scalar Lagrange basis and the unit tensors (lagrange_scalar_shape_functions).
has_lagrange_scalar_basis(space::LagrangeMeshSpace) =
    all(fe -> lagrange_scalar_shape_functions(fe) !== nothing, reference_spaces(space))
has_lagrange_scalar_basis(space) = false

function num_nodes(a::LagrangeMeshSpace)
    ndofs = num_free_dofs(a) + num_dirichlet_dofs(a)
    if tensor_size(a) === :scalar
        ncoms = 1
    else
        ncoms = Int(prod(tensor_size(a)))
    end
    div(ndofs,ncoms)
end

function face_nodes(a::LagrangeMeshSpace)
    V = lagrange_space(
                       domain(a),
                       order(a);
                       continuous = GT.continuous(a),
                       space_type = space_type(a),
                       periodic = Val(is_periodic(a)))

    face_dofs(V)
end


@noinline function node_coordinates_LagrangeMeshSpace_barrier!(vface_to_mface,mface_to_vrid,mface_to_mrid,vrid_mrid_tabulator,mface_to_mnodes,mface_to_nodes,mnode_to_x,node_to_x)
    T = eltype(mnode_to_x)
    z = zero(T)
    nvfaces = length(vface_to_mface)
    for vface in 1:nvfaces
        mface = vface_to_mface[vface]
        vrid = mface_to_vrid[mface]
        mrid = mface_to_mrid[mface]
        tab = vrid_mrid_tabulator[vrid][mrid]
        mnodes = mface_to_mnodes[mface]
        nlnodes,nlmnodes = size(tab)
        nodes = mface_to_nodes[mface]
        for lnode in 1:nlnodes
            x = z
            for lmnode in 1:nlmnodes
                x += tab[lnode,lmnode]*mnode_to_x[mnodes[lmnode]]
            end
            node = nodes[lnode]
            node_to_x[node] = x
        end
    end
end

function node_coordinates(a::LagrangeMeshSpace)
    V = lagrange_space(
                       GT.domain(a),
                       GT.order(a);
                       continuous = Val(GT.continuous(a)),
                       space_type = Val(GT.space_type(a)),
                       periodic = Val(is_periodic(a)))
    vrid_to_reffe = reference_spaces(V)
    mface_to_vrid = face_reference_id(V)
    domain = GT.domain(a)
    mesh = GT.mesh(domain)
    d = num_dims(domain)
    mrid_to_refface = reference_spaces(mesh,d)
    mface_to_mrid = face_reference_id(mesh,d)
    vface_to_mface = faces(domain)
    mface_to_nodes = face_dofs(V)
    nnodes = length(free_dofs(V))
    mnode_to_x = node_coordinates(mesh)
    T = eltype(mnode_to_x)
    node_to_x = zeros(T,nnodes)
    mface_to_mnodes = face_nodes(mesh,d)
    vrid_mrid_tabulator = map(vrid_to_reffe) do reffe
        map(mrid_to_refface) do refface
            tabulator(refface)(value,node_coordinates(reffe))
        end
    end
    node_coordinates_LagrangeMeshSpace_barrier!(vface_to_mface,mface_to_vrid,mface_to_mrid,vrid_mrid_tabulator,mface_to_mnodes,mface_to_nodes,mnode_to_x,node_to_x)
    node_to_x
end

function node_dofs(space::LagrangeMeshSpace)
    ctype_fe = reference_spaces(space)
    ctype_lnode_comp_ldof = map(GT.node_dofs,ctype_fe)
    face_ctype = face_reference_id(space)
    face_dofs = GT.face_dofs(space)
    face_nodes = GT.face_nodes(space)
    nnodes = num_nodes(space)
    T = eltype(eltype(ctype_lnode_comp_ldof))
    node_dofs = zeros(T,nnodes)
    domain = GT.domain(space)
    for face in faces(domain)
        ctype = face_ctype[face]
        lnode_comp_ldof = ctype_lnode_comp_ldof[ctype]
        lnode_node = face_nodes[face]
        ldof_dof = face_dofs[face]
        nlnodes = length(lnode_node)
        for lnode in 1:nlnodes
            comp_ldof = lnode_comp_ldof[lnode]
            dofs = map(ldof->ldof_dof[ldof],comp_ldof)
            node = lnode_node[lnode]
            node_dofs[node] = dofs
        end
    end
    node_dofs
end

function free_dof_node(space::LagrangeMeshSpace)
    free_and_dirichlet_dof_node(space)[1]
end

function dirichlet_dof_node(space::LagrangeMeshSpace)
    free_and_dirichlet_dof_node(space)[2]
end

function free_and_dirichlet_dof_node(space::LagrangeMeshSpace)
    T = Float64
    D = num_ambient_dims(GT.domain(space))
    V = lagrange_space(
                       GT.domain(space),
                       GT.order(space);
                       continuous = GT.continuous(space),
                       space_type = GT.space_type(space),
                       periodic = Val(is_periodic(space)))
    face_to_nodes = GT.face_dofs(V)
    face_to_dofs = GT.face_dofs(space)
    nfree = length(free_dofs(space))
    ndiri = length(dirichlet_dofs(space))
    free_dof_to_node = zeros(Int32,nfree)
    diri_dof_to_node = zeros(Int32,ndiri)
    rid_to_lnode_to_ldofs = map(node_dofs,reference_spaces(space))
    face_to_rid = face_reference_id(space)
    nfaces = length(face_to_rid)
    for face in 1:nfaces
        nodes = face_to_nodes[face]
        dofs = face_to_dofs[face]
        rid = face_to_rid[face]
        lnode_to_ldofs = rid_to_lnode_to_ldofs[rid]
        for (lnode,node) in enumerate(nodes)
            ldofs = lnode_to_ldofs[lnode]
            for ldof in ldofs
                dof = dofs[ldof]
                if dof < 0
                    diri_dof_to_node[-dof] = node
                else
                    free_dof_to_node[dof] = node
                end
            end
        end
    end
    free_dof_to_node, diri_dof_to_node
end

function interpolate_impl!(
    f::AnalyticalField,
    u::DiscreteField,
    space::Union{LagrangeFaceSpace,LagrangeMeshSpace},
    free_or_diri::FreeOrDirichlet;location=1)
    fun = f.definition
    free_vals = GT.free_values(u)
    diri_vals = GT.dirichlet_values(u)
    dirichlet_dof_location = GT.dirichlet_dof_location(space)
    domain = GT.domain(space)
    @assert is_physical_domain(domain)
    node_x = node_coordinates(space)
    node_dofs = GT.node_dofs(space)
    nnodes = num_nodes(space)
    #TODO better handling of cases
    if ! is_piecewise(f)
        for node in 1:nnodes
            x = node_x[node]
            comp_v = fun(x)
            comp_dof = node_dofs[node]
            ncomps = length(comp_v)
            for comp in 1:ncomps
                dof = comp_dof[comp]
                v = comp_v[comp]
                if dof > 0
                    if free_or_diri != DIRICHLET
                        free_vals[dof] = v
                    end
                else
                    diri_dof = -dof
                    if free_or_diri != FREE
                        diri_vals[diri_dof] = v
                    end
                end
            end
        end
    else
        if num_dims(f.domain) == num_dims(space.domain)
            cell_nodes = GT.face_nodes(space)
            names = GT.group_names(f.domain)
            for cell in GT.faces(f.domain)
                nodes = cell_nodes[cell]
                loc = f.location[cell]
                name = names[loc]
                for node in nodes
                    x = node_x[node]
                    comp_v = fun(x,name)
                    comp_dof = node_dofs[node]
                    ncomps = length(comp_v)
                    for comp in 1:ncomps
                        dof = comp_dof[comp]
                        v = comp_v[comp]
                        if dof > 0
                            if free_or_diri != DIRICHLET
                                free_vals[dof] = v
                            end
                        else
                            diri_dof = -dof
                            if free_or_diri != FREE
                                diri_vals[diri_dof] = v
                            end
                        end
                    end
                end
            end
        else
            Dface_nodes = GT.face_nodes(space)
            names = GT.group_names(f.domain)
            domain_D = space.domain
            D = num_dims(domain_D)
            domain_d = f.domain
            d = num_dims(domain_d)
            mesh = GT.mesh(domain_D)
            topo = GT.topology(mesh)
            dface_Dfaces = face_incidence(topo,d,D)
            for dface in GT.faces(domain_d)
                loc = f.location[dface]
                name = names[loc]
                Dfaces = dface_Dfaces[dface]
                for Dface in Dfaces
                    nodes = Dface_nodes[Dface]
                    for node in nodes
                        x = node_x[node]
                        comp_v = fun(x,name)
                        comp_dof = node_dofs[node]
                        ncomps = length(comp_v)
                        for comp in 1:ncomps
                            dof = comp_dof[comp]
                            v = comp_v[comp]
                            if dof > 0
                                if free_or_diri != DIRICHLET
                                    free_vals[dof] = v
                                end
                            else
                                diri_dof = -dof
                                if free_or_diri != FREE
                                    diri_vals[diri_dof] = v
                                end
                            end
                        end
                    end
                end
            end

        end
    end
    u
end

"""
"""
function raviart_thomas_space end

function raviart_thomas_space(domain::AbstractFaceDomain,order)
    workspace = rt_setup((;domain,order))
    RaviartThomasFaceSpace(domain,order,workspace)
end

struct RaviartThomasFaceSpace{A,B,C} <: AbstractFaceSpace
    domain::A
    order::B
    workspace::C
end

function rt_setup(fe)
    face_workspace,offset = rt_setup_dual_basis_boundary(fe)
    if is_n_cube(fe.domain)
        cell_workspace,ndofs = rt_setup_dual_basis_interior_n_cube(fe,offset)
        primal_basis = rt_primal_basis_n_cube(fe)
    elseif is_simplex(fe.domain)
        cell_workspace,ndofs = rt_setup_dual_basis_interior_simplex(fe,offset)
        primal_basis = rt_primal_basis_simplex(fe)
    else
        error("case not implemented")
    end
    face_dof_point_moment = map(workspace->workspace.moments,face_workspace)
    push!(face_dof_point_moment,cell_workspace.moments)
    face_point_x = map(workspace->workspace.points,face_workspace)
    push!(face_point_x,cell_workspace.points)
    dual_basis_nested = map(face_dof_point_moment,face_point_x) do dof_point_moment,point_x
        map(dof_point_moment) do point_moment
            npoints = length(point_x)
            v -> sum(1:npoints) do point
                moment = point_moment[point]
                x = point_x[point]
                moment⋅v(x)
            end
        end
    end
    dual_basis = reduce(vcat,dual_basis_nested)
    @assert length(dual_basis) == length(primal_basis)
    (;face_workspace,cell_workspace,primal_basis,dual_basis,ndofs)
end

function rt_primal_basis_n_cube(fe)
    D = num_dims(fe.domain)
    k = fe.order
    nested = map(1:D) do d
        ranges = ntuple(d2-> d==d2 ? (0:k+1) : (0:k) ,Val(D))
        exponents_list = map(Tuple,CartesianIndices(ranges))[:]
        map(exponents_list) do exponents
            x -> ntuple(Val(D)) do d3
                v = prod( x.^exponents )
                d==d3 ? v : zero(v)
            end |> SVector
        end
    end
    reduce(vcat,nested)
end

function rt_primal_basis_simplex(fe)
    D = num_dims(fe.domain)
    k = fe.order
    ranges = ntuple(d2-> (0:k) ,Val(D))
    exponents_list_all = map(Tuple,CartesianIndices(ranges))[:]
    exponents_list = filter(exponents->sum(exponents)<=k,exponents_list_all)
    nested = map(1:D) do d
        map(exponents_list) do exponents
            x -> ntuple(Val(D)) do d3
                v = prod( x.^exponents )
                d==d3 ? v : zero(v)
            end |> SVector
        end
    end
    list1 = reduce(vcat,nested)
    exponents_list = filter(exponents->sum(exponents)==k,exponents_list_all)
    list2 = map(exponents_list) do exponents
        x -> begin
            v = prod( x.^exponents )
            x*v
        end
    end
    # TODO this array does not have concrete eltype
    vcat(list1,list2)
end

function rt_setup_dual_basis_boundary(fe)
    # TODO this function can perhaps be implemented
    # with a higher level API
    k = fe.order # TODO k
    cell = fe.domain
    D = num_dims(cell)
    cell_boundary = mesh(cell)
    face_to_rid = face_reference_id(cell_boundary,D-1)
    rid_to_refface = reference_spaces(cell_boundary,D-1)
    rid_to_fe = map(rid_to_refface) do refface
        lagrange_space(domain(refface),k) # TODO k
    end
    rid_to_quad = map(rid_to_fe) do fe
        quadrature(domain(fe),2*k) # TODO 2*K
    end
    rid_to_xs = map(coordinates,rid_to_quad)
    rid_to_ws = map(weights,rid_to_quad)
    rid_to_tabface = map(rid_to_refface,rid_to_xs) do refface,xs
        tabulator(refface)(value,xs)
    end
    rid_to_tabface_grad = map(rid_to_refface,rid_to_xs) do refface,xs
        tabulator(refface)(ForwardDiff.gradient,xs)
    end
    rid_to_tabfe = map(rid_to_fe,rid_to_xs) do fe,xs
        tabulator(fe)(value,xs)
    end
    rid_to_permutations = map(fe->node_permutations(fe),rid_to_fe)
    face_to_n = GT.normals(cell_boundary)
    face_to_nodes = face_nodes(cell_boundary,D-1)
    node_to_x = node_coordinates(cell_boundary)
    nfaces = length(face_to_n)
    offset = 0
    face_workspace = map(1:nfaces) do face
        rid = face_to_rid[face]
        tabfe = rid_to_tabfe[rid]
        tabface = rid_to_tabface[rid]
        tabface_grad = rid_to_tabface_grad[rid]
        npoints,ndofs = size(tabfe)
        nodes = face_to_nodes[face]
        nnodes = length(nodes)
        n = face_to_n[face]
        point_to_w = rid_to_ws[rid]
        point_to_x = map(1:npoints) do point
            sum(1:nnodes) do node
                x = node_to_x[nodes[node]]
                coeff = tabface[point,node]
                coeff*x
            end
        end
        point_to_dV = map(1:npoints) do point
            w = point_to_w[point]
            J = sum(1:nnodes) do node
                x = node_to_x[nodes[node]]
                coeff = tabface_grad[point,node]
                outer(x,coeff)
            end
            change_of_measure(J)*w
        end
        #scaling = sum(point_to_dV)
        moments = map(1:ndofs) do dof
            map(1:npoints) do point
                x = point_to_x[point]
                dV = point_to_dV[point]
                s = tabfe[point,dof]
                n*(s*dV)#/scaling)
            end
        end
        points = point_to_x
        permutations = rid_to_permutations[rid]
        ids = collect(Int32,1:ndofs) .+ offset
        offset += ndofs
        (;moments,points,ids,permutations)
    end
    face_workspace,offset
end

function rt_setup_dual_basis_interior_n_cube(fe,offset)
    k = fe.order
    cell = fe.domain
    quad = quadrature(cell,2*k) # TODO 2*k
    point_to_x = coordinates(quad)
    point_to_dV = weights(quad)
    npoints = length(point_to_x)
    D = num_dims(cell)
    nested = map(1:D) do d
        ranges = ntuple(d2-> d==d2 ? (0:k-1) : (0:k) ,Val(D))
        exponents_list = map(Tuple,CartesianIndices(ranges))[:]
        map(exponents_list) do exponents
            #scaling = sum(point_to_dV)
            map(1:npoints) do point
                x = point_to_x[point]
                dV = point_to_dV[point]
                s = ntuple(Val(D)) do d3
                    si = prod( x.^exponents )
                    d==d3 ? si : zero(si)
                end |> SVector
                s*dV#/scaling
            end |> Ref
        end
    end
    moments = map(r->r[],reduce(vcat,nested))
    nmoments = length(moments)
    permutations = [collect(Int32,1:nmoments)]
    points = point_to_x
    ids = collect(Int32,1:nmoments).+offset
    offset += nmoments
    (;moments,points,ids,permutations), offset
end

function rt_setup_dual_basis_interior_simplex(fe,offset)
    k = fe.order - 1
    cell = fe.domain
    quad = quadrature(cell,2*k) # TODO 2*k
    point_to_x = coordinates(quad)
    point_to_dV = weights(quad)
    npoints = length(point_to_x)
    D = num_dims(cell)
    nested = map(1:D) do d
        ranges = ntuple(d2->(0:k),Val(D))
        exponents_list = map(Tuple,CartesianIndices(ranges))[:]
        exponents_list = filter(exponents->sum(exponents)<=(k),exponents_list)
        map(exponents_list) do exponents
            #scaling = sum(point_to_dV)
            map(1:npoints) do point
                x = point_to_x[point]
                dV = point_to_dV[point]
                s = ntuple(Val(D)) do d3
                    si = prod( x.^exponents )
                    d==d3 ? si : zero(si)
                end |> SVector
                s*dV#/scaling
            end |> Ref
        end
    end
    moments = map(r->r[],reduce(vcat,nested))
    nmoments = length(moments)
    permutations = [collect(Int32,1:nmoments)]
    points = point_to_x
    ids = collect(Int32,1:nmoments).+offset
    offset += nmoments
    (;moments,points,ids,permutations), offset
end

function num_dofs(fe::RaviartThomasFaceSpace)
    fe.workspace.ndofs
end

function primal_basis(fe::RaviartThomasFaceSpace)
    fe.workspace.primal_basis
end

function dual_basis(fe::RaviartThomasFaceSpace)
    fe.workspace.dual_basis
end

function face_own_dofs(fe::RaviartThomasFaceSpace,d)
    D = num_dims(fe.domain)
    if D == d
        [fe.workspace.cell_workspace.ids]
    elseif D-1 == d
        map(workspace->workspace.ids,fe.workspace.face_workspace)
    else
        [ Int32[] for _ in 1:num_faces(mesh(fe.domain),d)]
    end
end

function face_dofs(fe::RaviartThomasFaceSpace,d)
    face_own_dofs(fe,d)
end

function face_own_dof_permutations(fe::RaviartThomasFaceSpace,d)
    D = num_dims(fe.domain)
    if D == d
        [fe.workspace.cell_workspace.permutations]
    elseif D-1 == d
        map(workspace->workspace.permutations,fe.workspace.face_workspace)
    else
        empty_face_permutations(fe.domain,d)
    end
end

function raviart_thomas_space(domain::AbstractMeshDomain,order::Integer;continuous=true,dirichlet_boundary=nothing)
    mesh = domain |> GT.mesh
    cell_to_Dface = domain |> GT.faces
    D = domain |> GT.num_dims
    Dface_to_ctype = GT.face_reference_id(mesh,D)
    cell_to_ctype = Dface_to_ctype[cell_to_Dface]
    ctype_to_refface = GT.reference_spaces(mesh,D)
    ctype_to_geometry = map(GT.domain,ctype_to_refface)
    ctype_to_reffe = map(ctype_to_geometry) do geometry
        raviart_thomas_space(geometry,order)
    end
    workspace = nothing
    RaviartThomasMeshSpace(
        mesh,
        domain,
        order,
        continuous,
        dirichlet_boundary,
        cell_to_ctype,
        ctype_to_reffe,
        workspace) |> setup_space
end

struct RaviartThomasMeshSpace{M,A,B,C,D,E,F} <: AbstractSpace
    mesh::M
    domain::A
    order::B
    continuous::Bool
    dirichlet_boundary::C
    face_reference_id::D
    reference_spaces::E
    workspace::F
end

domain(a::RaviartThomasMeshSpace) = a.domain
order(a::RaviartThomasMeshSpace) = a.order
continuous(a::RaviartThomasMeshSpace) = a.continuous
dirichlet_boundary(a::RaviartThomasMeshSpace) = a.dirichlet_boundary
face_reference_id(a::RaviartThomasMeshSpace) = a.face_reference_id
reference_spaces(a::RaviartThomasMeshSpace) = a.reference_spaces
workspace(a::RaviartThomasMeshSpace) = a.workspace

function replace_workspace(space::RaviartThomasMeshSpace,workspace)
    GT.RaviartThomasMeshSpace(
        space.mesh,
        space.domain,
        space.order,
        space.continuous,
        space.dirichlet_boundary,
        space.face_reference_id,
        space.reference_spaces,
        workspace
    )
end

# Physical shape functions of a Raviart-Thomas space: the contravariant Piola map
# s(x) = sign * J/|det(J)| * ŝ(x̂), which preserves the outward flux through each facet. The two
# cells around an interior facet have opposite outward normals, so the shape functions of
# its DOFs get opposite signs: +1 on the first cell around the facet, -1 on the second one.
# The map is applied in generated code (piola_expr) with these signs, [local_dof,mesh_cell].
# TODO: the Jacobian neglects the derivatives of J/|det(J)|. It is exact on affine cells, and
# its trace (the divergence) is exact on all cells.
function dof_signs(space::RaviartThomasMeshSpace)
    mesh = GT.mesh(space)
    D = num_dims(mesh)
    topo = topology(mesh)
    cell_facets,facet_cells = face_incidence(topo,D,D-1),face_incidence(topo,D-1,D)
    rid_lfacet_ldofs = map(fe -> face_own_dofs(fe,D-1),reference_spaces(space))
    signs = ones(Int8,max_num_reference_dofs(space),num_faces(mesh,D))
    for (cell,rid) in zip(faces(domain(space)),face_reference_id(space))
        for (facet,ldofs) in zip(cell_facets[cell],rid_lfacet_ldofs[rid])
            signs[ldofs,cell] .= first(facet_cells[facet]) == cell ? 1 : -1
        end
    end
    signs
end

# The DOFs are moments of the field pulled back to the reference cell.
function interpolate_impl!(f::AnalyticalField,u::DiscreteField,space::RaviartThomasMeshSpace,
        free_or_diri::FreeOrDirichlet;location=1)
    is_piecewise(f) && throw(ArgumentError("piecewise fields cannot be interpolated on Raviart-Thomas spaces yet"))
    free_vals,diri_vals = free_values(u),dirichlet_values(u)
    mesh = GT.mesh(space)
    D = num_dims(mesh)
    node_x,cell_nodes,cell_geometry_rid = node_coordinates(mesh),face_nodes(mesh,D),face_reference_id(mesh,D)
    rid_geometry_functions = map(shape_functions,reference_spaces(mesh,D))
    rid_dof_sigma = map(dual_basis,reference_spaces(space))
    cell_dofs,signs = face_dofs(space),dof_signs(space)
    for (cell,rid) in zip(faces(domain(space)),face_reference_id(space))
        geometry_functions,nodes = rid_geometry_functions[cell_geometry_rid[cell]],cell_nodes[cell]
        function pulled_back(x)
            J = evaluate_physical_map(ForwardDiff.jacobian,geometry_functions,node_x,nodes,x)
            v = f.definition(physical_map_value(x,geometry_functions,node_x,nodes))
            change_of_measure(J)*(J\v)
        end
        for (ldof,dof) in enumerate(cell_dofs[cell])
            v = signs[ldof,cell]*rid_dof_sigma[rid][ldof](pulled_back)
            if dof > 0
                free_or_diri != DIRICHLET && (free_vals[dof] = v)
            else
                free_or_diri != FREE && (diri_vals[-dof] = v)
            end
        end
    end
    u
end

function cartesian_product(spaces::AbstractSpace...)
    CartesianProductSpace(spaces)
end

struct CartesianProductSpace{A} <: GT.AbstractSpace
    spaces::A
end

function mesh(space::CartesianProductSpace)
    GT.mesh(first(space.spaces))
end

function LinearAlgebra.:×(a::AbstractSpace,b::AbstractSpace)
    cartesian_product(a,b)
end

function LinearAlgebra.:×(a::CartesianProductSpace,b::AbstractSpace)
    cartesian_product(a.spaces...,b)
end

function LinearAlgebra.:×(a::AbstractSpace,b::CartesianProductSpace)
    cartesian_product(a,b.spaces...)
end

function LinearAlgebra.:×(a::CartesianProductSpace,b::CartesianProductSpace)
    cartesian_product(a.spaces...,b.spaces...)
end

# TODO rename to components
function fields(a::CartesianProductSpace)
    a.spaces
end

function field(u::CartesianProductSpace,field::Integer)
    u.spaces[field]
end

function num_fields(a::CartesianProductSpace)
    length(a.spaces)
end

function domain(a::CartesianProductSpace)
    domains = map(GT.domain,a.spaces)
    domain = first(domains)
    if all(dom -> dom == domain,domains)
        domain
    else
        # TODO generalize the concept of AbstractQuantity
        # by introducing PiecewiseQuantity and PiecewiseDomain
        # include also domain id in index
        # I am not sure about this. Not needed in practice
        error("Case not yet implemented")
    end
end

#function domain(a::CartesianProductSpace,field)
#    GT.domain(GT.field(a,field))
#end

function face_dofs(a::CartesianProductSpace)
    error("Not implemented, not needed in practice")
end

#function face_dofs(a::CartesianProductSpace,field)
#    face_dofs(a.spaces[field])
#end

function free_dofs(a::CartesianProductSpace)
    nfields = GT.num_fields(a)
    map(1:nfields) do field
        free_dofs(GT.field(a,field))
    end |> BRange
end

#function free_dofs(a::CartesianProductSpace,field)
#    f = GT.field(a,field)
#    free_dofs(f)
#end

function dirichlet_dofs(a::CartesianProductSpace)
    nfields = GT.num_fields(a)
    map(1:nfields) do field
        dirichlet_dofs(GT.field(a,field))
    end |> BRange
end

#function dirichlet_dofs(a::CartesianProductSpace,field)
#    f = GT.field(a,field)
#    dirichlet_dofs(f)
#end

function form_argument_quantity(a::CartesianProductSpace,axis)
    fields = ntuple(identity,GT.num_fields(a))
    map(fields) do field
        GT.form_argument_quantity(GT.field(a,field),axis,field)
    end
end

#The following functions and the previous ones are a hack
# Should the CartesianProductSpace really have a different behavior?
Base.iterate(m::DiscreteField{A,<:CartesianProductSpace} where A) = iterate(fields(m))
Base.iterate(m::DiscreteField{A,<:CartesianProductSpace} where A,state) = iterate(fields(m),state)
Base.getindex(m::DiscreteField{A,<:CartesianProductSpace} where A,i::Integer) = field(m,i)
Base.length(m::DiscreteField{A,<:CartesianProductSpace} where A) = num_fields(m)

function discrete_field_quantity(a::CartesianProductSpace,free_vals,diri_vals)
    nothing
end

function shape_function_quantity(a::CartesianProductSpace,field)
    error("Not implemented yet. Not needed in practice.")
end

function dual_basis_quantity(a::CartesianProductSpace)
    error("Not implemented yet. Not needed in practice.")
end

function dual_basis_quantity(a::CartesianProductSpace,field)
    error("Not implemented yet. Not needed in practice.")
end

#function generate_workspace(space::AbstractSpace{<:PMesh})
#    D = num_dims(domain(space))
#    mesh = GT.mesh(space)
#    spaces = partition(space)
#    p_state_1 = map(setup_space_local_step_1,spaces)
#    p_d_n_oddofs = map(state->state.d_n_oddofs,p_state_1)
#    d_p_n_oddofs = tuple_of_arrays(p_d_n_oddofs)
#    d_n_gddofs = map(d->sum(d_p_n_oddofs[d+1]),0:D)
#    d_first_gdof = zeros(Int,D+1)
#    d_first_gdof[1] = 1
#    for d in 1:D
#        d_first_gdof[d+1]=d_first_gdof[d]+d_n_gddofs[d]
#    end
#    d_p_doffset = map(0:D) do d
#        p_n_oddofs = d_p_n_oddofs[d+1]
#        scan(+,p_n_oddofs,type=:exclusive,init=d_first_gdof[d+1])
#    end
#    p_d_doffset = array_of_tuples(d_p_doffset)
#    p_state_2 = map(setup_space_local_step_2,p_state_1,p_d_doffset)
#    p_d_dface_dof_goffset = map(state->state.d_dface_dof_goffset,p_state_2)
#    d_p_dface_dof_goffset = tuple_of_arrays(p_d_dface_dof_goffset)
#    d_p_dface_ids = map(d->face_partition(mesh,d),0:D)
#    for d in 0:D
#        p_dface_dof_goffset = d_p_dface_dof_goffset[d+1]
#        p_dface_ids = d_p_dface_ids[d+1]
#        v = PVector(p_dface_dof_goffset,p_dface_ids)
#        wait(consistent!(v))
#    end
#    ngdofs = d_first_gdof[end]+d_n_gddofs[end]-1
#    p_ngdofs = map(s->ngdofs,spaces)
#    p_state_3 = map(setup_space_local_step_3,p_state_2,p_ngdofs)
#    p_dof_partition = map(state->state.dof_local_indices,p_state_3)
#    p_dof_isfree = map(state->state.dof_isfree,p_state_3)
#    gdof_isfree = PVector(p_dof_isfree,p_dof_partition)
#    wait(consistent!(gdof_isfree))
#    gdof_isdiri = .!(gdof_isfree)
#    free_gdof_dof, gdof_free_dof = find_local_indices(gdof_isfree)
#    diri_gdof_dof, gdof_diri_dof = find_local_indices(gdof_isdiri)
#    p_dof_free_dof = partition(gdof_free_dof)
#    p_dof_diri_dof = partition(gdof_diri_dof)
#    free_dofs = axes(free_gdof_dof,1)
#    diri_dofs = axes(diri_gdof_dof,1)
#    p_free_dofs_ids = partition(free_dofs)
#    p_diri_dofs_ids = partition(diri_dofs)
#    p_state_4 = map(setup_space_local_step_4,p_state_3,p_dof_free_dof,p_dof_diri_dof,p_free_dofs_ids,p_diri_dofs_ids)
#    space_partition = map(state->state.space_with_setup,p_state_4)
#    p_diri_dof_location = map(state->state.dirichlet_dof_location,p_state_4)
#    dirichlet_dof_location = PVector(p_diri_dof_location,p_diri_dofs_ids)
#    workspace = (;space_partition,free_dofs,dirichlet_dofs=diri_dofs,dirichlet_dof_location)
#end

function setup_space_local_step_1(space)
    domain = space |> GT.domain
    D = GT.num_dims(domain)
    cell_Dface = domain |> GT.faces
    mesh = domain |> GT.mesh
    topology = mesh |> GT.topology
    ctype_reference_fe = space |> GT.reference_spaces
    cell_ctype = space |> GT.face_reference_id
    d_dface_dof_goffset = ntuple(t->zeros(Int32,GT.num_faces(topology,t-1)),D+1)
    d_ctype_ldface_own_dofs = map(d->GT.reference_face_own_dofs(space,d),0:D)
    d_ctype_ldface_num_own_dofs = map(d->map(ldface_own_dofs->length.(ldface_own_dofs),d_ctype_ldface_own_dofs[d+1]),0:D)
    d_Dface_dfaces = map(d->face_incidence(topology,D,d),0:D)
    ncells = length(cell_ctype)
    d_n_oddofs = ntuple(D+1) do t
        d = t-1
        dof_offset = Int32(0)
        ctype_ldface_num_own_dofs = d_ctype_ldface_num_own_dofs[d+1]
        dface_dof_goffset = d_dface_dof_goffset[d+1]
        Dface_dfaces = d_Dface_dfaces[d+1]
        ndfaces = length(dface_dof_goffset)
        face_ids = face_local_indices(mesh,d)
        part = part_id(face_ids)
        dface_owner = local_to_owner(face_ids)
        for cell in 1:ncells
            ctype = cell_ctype[cell]
            Dface = cell_Dface[cell]
            ldface_num_own_dofs = ctype_ldface_num_own_dofs[ctype]
            ldface_dface = Dface_dfaces[Dface]
            nldfaces = length(ldface_num_own_dofs)
            for ldface in 1:nldfaces
                num_own_dofs = ldface_num_own_dofs[ldface]
                dface = ldface_dface[ldface]
                dface_dof_goffset[dface] = num_own_dofs
            end
        end
        for dface in 1:ndfaces
            owner = dface_owner[dface]
            if owner != part
                continue
            end
            num_own_dofs = dface_dof_goffset[dface]
            dface_dof_goffset[dface] = dof_offset
            dof_offset += num_own_dofs
        end
        dof_offset
    end
    (;space,d_n_oddofs,d_dface_dof_goffset)
end

function setup_space_local_step_2(state,d_doffset)
    (;space,d_n_oddofs,d_dface_dof_goffset) = state
    domain = space |> GT.domain
    D = GT.num_dims(domain)
    mesh = domain |> GT.mesh
    for d in 0:D
        dface_dof_goffset = d_dface_dof_goffset[d+1]
        ndfaces = length(dface_dof_goffset)
        dof_offset = d_doffset[d+1]
        face_ids = face_local_indices(mesh,d)
        part = part_id(face_ids)
        dface_owner = local_to_owner(face_ids)
        for dface in 1:ndfaces
            owner = dface_owner[dface]
            if owner != part
                continue
            end
            dface_dof_goffset[dface] += dof_offset
        end
    end
    state
end

function setup_space_local_step_3(state,ngdofs)
    space = state.space
    dirichlet_boundary = GT.dirichlet_boundary(space)
    state1 = setup_space_local_step_3_1(state,ngdofs)
    state2 = setup_space_local_step_3_2(state1,dirichlet_boundary)
    state2
end

function setup_space_local_step_3_1(state,ngdofs)
    (;space,d_n_oddofs,d_dface_dof_goffset) = state
    domain = space |> GT.domain
    D = GT.num_dims(domain)
    cell_Dface = domain |> GT.faces
    mesh = domain |> GT.mesh
    topology = mesh |> GT.topology
    ctype_reference_fe = space |> GT.reference_spaces
    cell_ctype = space |> GT.face_reference_id
    d_dface_dof_offset = map(d->zeros(Int32,GT.num_faces(topology,d)),0:D)
    d_ctype_ldface_own_dofs = map(d->GT.reference_face_own_dofs(space,d),0:D)
    d_ctype_ldface_pindex_perm = map(d->GT.reference_face_own_dof_permutations(space,d),0:D)
    d_ctype_ldface_num_own_dofs = map(d->map(ldface_own_dofs->length.(ldface_own_dofs),d_ctype_ldface_own_dofs[d+1]),0:D)
    d_ctype_ldface_dofs = map(d->map(fe->GT.face_dofs(fe,d),ctype_reference_fe),0:D)
    d_Dface_dfaces = map(d->face_incidence(topology,D,d),0:D)
    d_Dface_ldface_pindex = map(d->face_permutation_ids(topology,D,d),0:D)
    ctype_num_dofs = map(GT.num_dofs,ctype_reference_fe)
    ncells = length(cell_ctype)
    nDfaces = num_faces(topology,D)
    dof_offset = 0
    for d in 0:D
        ctype_ldface_num_own_dofs = d_ctype_ldface_num_own_dofs[d+1]
        dface_dof_offset = d_dface_dof_offset[d+1]
        Dface_dfaces = d_Dface_dfaces[d+1]
        ndfaces = length(dface_dof_offset)
        for cell in 1:ncells
            ctype = cell_ctype[cell]
            Dface = cell_Dface[cell]
            ldface_num_own_dofs = ctype_ldface_num_own_dofs[ctype]
            ldface_dface = Dface_dfaces[Dface]
            nldfaces = length(ldface_num_own_dofs)
            for ldface in 1:nldfaces
                num_own_dofs = ldface_num_own_dofs[ldface]
                dface = ldface_dface[ldface]
                dface_dof_offset[dface] = num_own_dofs
            end
        end
        for dface in 1:ndfaces
            num_own_dofs = dface_dof_offset[dface]
            dface_dof_offset[dface] = dof_offset
            dof_offset += num_own_dofs
        end
    end
    ndofs = dof_offset
    dof_gdof = zeros(Int,ndofs)
    dof_owner = zeros(Int,ndofs)
    Dface_ptrs = zeros(Int32,nDfaces+1)
    for cell in 1:ncells
        ctype = cell_ctype[cell]
        num_dofs = ctype_num_dofs[ctype]
        Dface = cell_Dface[cell]
        Dface_ptrs[Dface+1] = num_dofs
    end
    length_to_ptrs!(Dface_ptrs)
    ndata = Dface_ptrs[end]-1
    Dface_dofs = JaggedArray(zeros(Int32,ndata),Dface_ptrs)
    for d in 0:D
        Dface_dfaces = d_Dface_dfaces[d+1]
        ctype_ldface_own_ldofs = d_ctype_ldface_own_dofs[d+1]
        ctype_ldface_pindex_perm = d_ctype_ldface_pindex_perm[d+1]
        dface_dof_offset = d_dface_dof_offset[d+1]
        dface_dof_goffset = d_dface_dof_goffset[d+1]
        Dface_ldface_pindex = d_Dface_ldface_pindex[d+1]
        face_ids = face_local_indices(mesh,d)
        part = part_id(face_ids)
        dface_owner = local_to_owner(face_ids)
        for cell in 1:ncells
            ctype = cell_ctype[cell]
            Dface = cell_Dface[cell]
            Dface = cell_Dface[cell]
            ldof_dof = Dface_dofs[Dface]
            ldface_dface = Dface_dfaces[Dface]
            ldface_own_ldofs = ctype_ldface_own_ldofs[ctype]
            ldface_pindex_perm = ctype_ldface_pindex_perm[ctype]
            ldface_pindex = Dface_ldface_pindex[Dface]
            nldfaces = length(ldface_dface)
            for ldface in 1:nldfaces
                dface = ldface_dface[ldface]
                own_ldofs = ldface_own_ldofs[ldface]
                dof_offset = dface_dof_offset[dface]
                dof_goffset = dface_dof_goffset[dface]
                pindex_perm = ldface_pindex_perm[ldface]
                pindex = ldface_pindex[ldface]
                perm = pindex_perm[pindex]
                n_own_dofs = length(own_ldofs)
                owner = dface_owner[dface]
                for i in 1:n_own_dofs
                    j = perm[i]
                    dof = j + dof_offset
                    gdof = j + dof_goffset
                    dof_gdof[dof] = gdof
                    dof_owner[dof] = owner
                    own_dof = own_ldofs[i]
                    ldof_dof[own_dof] = dof
                end
            end
        end
    end
    part = part_id(face_local_indices(mesh,0))
    dof_local_indices = PartitionedArrays.LocalIndices(ngdofs,part,dof_gdof,dof_owner)
    (;ndofs,Dface_dofs,dof_local_indices,state...)
end

function setup_space_local_step_3_2(state,dirichlet_boundary::Nothing)
    (;ndofs,space) = state
    dof_isfree = fill(true,ndofs)
    dof_location = fill(1,ndofs)
    (;dof_isfree,dof_location,state...)
end

function setup_space_local_step_3_2(state,dirichlet_boundary::AbstractDomain)
    (;ndofs,Dface_dofs,space) = state
    domain = space |> GT.domain
    D = GT.num_dims(domain)
    cell_Dface = domain |> GT.faces
    mesh = domain |> GT.mesh
    topology = mesh |> GT.topology
    ctype_reference_fe = space |> GT.reference_spaces
    cell_ctype = space |> GT.face_reference_id
    d_ctype_ldface_dofs = map(d->map(fe->GT.face_dofs(fe,d),ctype_reference_fe),0:D)
    d_Dface_dfaces = map(d->face_incidence(topology,D,d),0:D)
    dof_isfree = fill(true,ndofs)
    dof_location = fill(1,ndofs)
    N = GT.num_dims(dirichlet_boundary)
    nNfaces = num_faces(topology,N)
    Nface_tag = zeros(Int32,nNfaces)
    mesh = dirichlet_boundary |> GT.mesh
    Nface_tag[GT.faces(dirichlet_boundary)] .= 1
    ncells = length(cell_Dface)
    let d = N
        Dface_dfaces = d_Dface_dfaces[d+1]
        ctype_ldface_ldofs = d_ctype_ldface_dofs[d+1]
        for cell in 1:ncells
            ctype = cell_ctype[cell]
            Dface = cell_Dface[cell]
            ldof_dof = Dface_dofs[Dface]
            ldface_dface = Dface_dfaces[Dface]
            ldface_ldofs = ctype_ldface_ldofs[ctype]
            nldfaces = length(ldface_dface)
            dofs = Dface_dofs[Dface]
            for ldface in 1:nldfaces
                ldofs = ldface_ldofs[ldface]
                dface = ldface_dface[ldface]
                Nface = dface
                tag = Nface_tag[Nface]
                if tag == 0
                    continue
                end
                dof_isfree[view(dofs,ldofs)] .= false
            end
        end
    end
    (;dof_isfree,dof_location,state...)
end

function setup_space_local_step_4(state,dof_free_dof,dof_diri_dof,free_dofs_ids,diri_dofs_ids)
    (;Dface_dofs,dof_isfree,ndofs,dof_location,space) = state
    f = dof -> begin
        isfree = dof_isfree[dof]
        if isfree
            dof2 = dof_free_dof[dof]
        else
            dof2 = -dof_diri_dof[dof]
        end
    end
    data = Dface_dofs.data
    data .= f.(data)
    nfree = local_length(free_dofs_ids)
    ndiri = local_length(diri_dofs_ids)
    dirichlet_dof_location = zeros(Int32,ndiri)
    for dof in 1:ndofs
        if !dof_isfree[dof]
            diri_dof = dof_diri_dof[dof]
            location = dof_location[diri_dof]
            dirichlet_dof_location[diri_dof] = location
        end
    end
    free_dofs = Base.OneTo(nfree)
    dirichlet_dofs = Base.OneTo(ndiri)
    face_dofs = Dface_dofs
    free_dof_local_indices = free_dofs_ids
    dirichlet_dof_local_indices = diri_dofs_ids
    workspace = (;face_dofs,free_dofs,dirichlet_dofs,dirichlet_dof_location,free_dof_local_indices,dirichlet_dof_local_indices)
    space_with_setup = replace_workspace(space,workspace)
    (;space_with_setup,dirichlet_dof_location,state...)
end

