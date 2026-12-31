"""
    SnakeGraph(rules::BindingRules)

A graph representation of `rules`, used to determine whether the number of polyforms compatible with
`rules` is finite.

A `SnakeGraph` encodes the possible snakes, one-dimensional chain-like polyforms, as a directed graph on
the binding sites of the species in `rules`. Each snake corresponds to a walk on the `SnakeGraph`, making
it possible to systematically evaluate them.

Every snake is a succession of bonded binding sites. The `SnakeGraph` has one "outgoing" node for every
non-inert binding site, and one "incoming" node for every such site in every twist it can be bonded in.
Outgoing nodes are connected to the incoming nodes of the sites they can bind to. Incoming nodes are
connected to the outgoing nodes on the same particle. Every edge is associated with a rigid
transformation `h ∈ SE(d)`, making the `SnakeGraph` a graph with group-valued edge labels.

See also [`isacyclic`](@ref), [`isconfined`](@ref), [`isbounded`](@ref).
"""
struct SnakeGraph{R<:BindingRules,P<:Pose} <: AbstractGraph{Int}
    rules::R
    graph::SimpleDiGraph{Int}
    species::Vector{Int}
    sites::Vector{Int}
    twists::Vector{BondTwist}
    incoming::BitVector
    motions::Dict{Edge{Int},P}
end

"""
    SnakeGraph(rules::BindingRules{D}) where {D}

Return the `SnakeGraph` associated with `rules`.
"""
function SnakeGraph(rules::BindingRules{D}) where {D}
    P = posetype(rules)
    R = rotationtype(rules)
    F = numtype(rules)
    spcs, sites, twists, incoming = Int[], Int[], BondTwist[], Bool[]
    nodeindex = Dict{Tuple{Int,Int,BondTwist,Bool},Int}()
    notwist = BondTwist(0, 1)   # an outgoing node is not yet in any bond
    function node!(spc, site, tw, inc)
        return get!(nodeindex, (spc, site, tw, inc)) do
            push!(spcs, spc)
            push!(sites, site)
            push!(twists, tw)
            push!(incoming, inc)
            return length(spcs)
        end
    end
    motions = Dict{Edge{Int},P}()

    # bond edges
    for spc in 1:nspecies(rules)
        for s in 1:nsites(species(rules, spc))
            site = bindingsite(species(rules, spc), s)
            isinert(rules, color(site)) && continue

            exitnode = node!(spc, s, notwist, false)
            for loc in compatible_speciessitelocs(rules, color(site))
                site2 = bindingsite(rules, loc)
                for tw in distinctbondtwists(site, site2)
                    entrynode = node!(loc.species, loc.site, tw, true)
                    motions[Edge(exitnode, entrynode)] = P(zero(SVector{D,F}), R(standard_rotation(F, Val(D), tw)))
                end
            end
        end
    end

    # internal edges
    for i in eachindex(spcs, sites, twists, incoming)
        incoming[i] || continue
        ps = species(rules, spcs[i])
        entrypose = bindingsite(ps, sites[i]).pose
        for k in 1:nsites(ps)
            k == sites[i] && continue
            exitnode = get(nodeindex, (spcs[i], k, notwist, false), nothing)
            isnothing(exitnode) && continue
            motions[Edge(i, exitnode)] = inv(entrypose) * bindingsite(ps, k).pose
        end
    end

    graph = SimpleDiGraph(length(spcs))
    for e in keys(motions)
        add_edge!(graph, e)
    end
    return SnakeGraph{typeof(rules),P}(rules, graph, spcs, sites, twists, BitVector(incoming), motions)
end

bindingrules(sg::SnakeGraph) = sg.rules

Graphs.nv(sg::SnakeGraph) = nv(sg.graph)
Graphs.ne(sg::SnakeGraph) = ne(sg.graph)
Graphs.vertices(sg::SnakeGraph) = vertices(sg.graph)
Graphs.edges(sg::SnakeGraph) = edges(sg.graph)
Graphs.has_vertex(sg::SnakeGraph, v::Integer) = has_vertex(sg.graph, v)
Graphs.has_edge(sg::SnakeGraph, u::Integer, v::Integer) = has_edge(sg.graph, u, v)
Graphs.inneighbors(sg::SnakeGraph, v::Integer) = inneighbors(sg.graph, v)
Graphs.outneighbors(sg::SnakeGraph, v::Integer) = outneighbors(sg.graph, v)
Graphs.is_directed(::Type{<:SnakeGraph}) = true
Graphs.edgetype(::SnakeGraph) = Edge{Int}
Base.eltype(::SnakeGraph) = Int

function Base.show(io::Core.IO, sg::SnakeGraph)
    nin = count(sg.incoming)
    return print(io, "SnakeGraph[", nv(sg) - nin, " out-nodes, ", nin, " in-nodes, ", ne(sg), " edges]")
end

"""
    isacyclic(rules::BindingRules)
    isacyclic(sg::SnakeGraph)

Return `true` if `rules` only allows finite, treelike polyforms, and `false` if its polyforms may contain
cycles or grow without bound.

`true` means that the [`SnakeGraph`](@ref) of `rules` has no cycle, so no snake passes through the same
binding site twice. The converse does not hold: a cycle can be blocked by overlapping particles, so
`false` does not imply that rings or unbounded growth actually occur.

See also [`isconfined`](@ref), [`isbounded`](@ref).
"""
isacyclic(rules::BindingRules) = isacyclic(SnakeGraph(rules))
isacyclic(sg::SnakeGraph) = !is_cyclic(sg.graph)

# Generate the holonomy groups of all strongly connected components.
# We basically construct the directed cycle basis from an arbitrary vertex,
# and then form the group generators correponding to each basis element.
function _holonomies(sg::SnakeGraph)
    P = posetype(sg.rules)
    components = Tuple{Vector{Int},Vector{P}}[]
    for comp in strongly_connected_components(sg.graph)
        length(comp) == 1 && !has_edge(sg.graph, comp[1], comp[1]) && continue
        member = Set(comp)
        frames = Dict(first(comp) => one(P))
        generators = P[]
        queue = [first(comp)]

        # Implicitly construct a spanning tree, once an edge that closes a loop is found,
        # record it as a group generator
        while !isempty(queue)
            u = popfirst!(queue)
            for v in outneighbors(sg.graph, u)
                v in member || continue
                if haskey(frames, v) # found an edge that closes a loop
                    push!(generators, frames[u] * sg.motions[Edge(u, v)] * inv(frames[v]))
                else
                    frames[v] = frames[u] * sg.motions[Edge(u, v)]
                    push!(queue, v)
                end
            end
        end
        push!(components, (comp, generators))
    end
    return components
end

# Whether the rigid motions `gs` share a fixed point, which they do exactly when the group they
# generate keeps every orbit bounded. The motion `x -> R x + t` fixes `x` exactly when `(R - I) x = -t`,
# and the stacked system has a solution exactly when appending `b` leaves the rank of `A` unchanged.
function _hasfixedpoint(gs::AbstractVector{<:Pose{D,F}}, scale::Real) where {D,F}
    A = reduce(vcat, [SMatrix{D,D,F}(g.psi) - I for g in gs])
    b = reduce(vcat, [-g.x for g in gs]) / scale
    return rank([A b]; atol=sqrt(eps(F))) == rank(A; atol=sqrt(eps(F)))
end

# The strongly connected components whose holonomy group has no fixed point: their closed walks can
# carry a snake arbitrarily far. Every other component keeps the particles of a snake inside a bounded
# region, which only finitely many of them fit into.
function _unconfinedcomponents(sg::SnakeGraph)
    scale = maximum(bounding_radius(ps) for ps in species(sg.rules))
    return [sort(comp) for (comp, gens) in _holonomies(sg) if !_hasfixedpoint(gens, scale)]
end

"""
    isconfined(rules::BindingRules)
    isconfined(sg::SnakeGraph)

Return `true` if the geometry of the binding sites bounds the size of the polyforms of `rules`,
which implies that the number of polyforms is finite. Return `false` if the way particles bind does not by itself
rule out unbounded growth.

`true` means that in every strongly connected component of [`SnakeGraph`](@ref) of `rules`, the motions along the closed
walks share a fixed point. Every snake then stays within a bounded distance of those points, where only finitely many 
particles fit. The converse does not hold: overlapping particles can stop snakes that the motions alone would let 
escape, so `false` does not imply that polyforms grow without bound.

See also [`isacyclic`](@ref), [`isbounded`](@ref).
"""
isconfined(rules::BindingRules) = isconfined(SnakeGraph(rules))
isconfined(sg::SnakeGraph) = isempty(_unconfinedcomponents(sg))

# Return the particles at the ends of `p` if its bonds form a path, or `nothing` if they do not. A single particle is a
# path with one end.
function _pathends(p::Polyform)
    n = nparticles(p)
    n == 1 && return [1]
    neighbors = zeros(Int, n)
    for (a, b) in unique!([minmax(a.particle, b.particle) for (a, b) in bonds(p)])
        neighbors[a] += 1
        neighbors[b] += 1
    end
    ends = findall(==(1), neighbors)
    return length(ends) == 2 && all(<=(2), neighbors) ? ends : nothing
end

# Search for a path of particles that repeats without end, among the paths of up to `maxlength` particles. Return it as a
# `Tiling`, or `nothing`, and one of the status codes `:unbounded`, `:bounded` and `:undecided`.
#
# An unbounded set of rules allows arbitrarily long shortest paths between two particles, in which each particle touches
# only its neighbors. In the snake graph, an endless path eventually stays within one of the unconfined `components`, so
# only bonds within these are considered. Without one of its ends, a path is still a path, so all ancestors of a path in
# the enumeration of polyforms are paths. The length is doubled in every round, so that a short repeat is found first.
function _repeatingpath(sg::SnakeGraph, components=_unconfinedcomponents(sg); maxlength::Integer, kwargs...)
    rules = sg.rules
    isempty(components) && return nothing, :bounded
    location(v) = SpeciesSiteLoc(sg.species[v], sg.sites[v])
    allowed = Set{NTuple{2,SpeciesSiteLoc}}()
    for component in components, x in component, y in outneighbors(sg.graph, x)
        (sg.incoming[x] || !insorted(y, component)) && continue
        push!(allowed, (location(x), location(y)), (location(y), location(x)))
    end

    function select!(attachments, p)
        ends = _pathends(p)
        return filter!(attachments) do (site, loc, _)
            (; particle, site) = _vertex_to_particle_site(p, first(site.vertices); canonidxs=false)
            return particle in ends && (SpeciesSiteLoc(speciesindex(p.particles[particle]), site), loc) in allowed
        end
    end

    witness = Ref{Union{Nothing,_tilingtype(rules)}}(nothing)
    witnesslock = ReentrantLock()
    L = 1
    while true
        result = _polyenum(rules, select!; maxsize=L, kwargs...) do p, _
            isnothing(_pathends(p)) && return REJECT
            ts = tilings(p; maxtilings=1)
            isempty(ts) && return ACCEPT
            # two parallel tasks can find a witness at once
            @lock witnesslock isnothing(witness[]) && (witness[] = first(ts))
            return BREAK
        end
        isnothing(witness[]) || return witness[], :unbounded
        result.status == Complete && return nothing, :bounded
        L >= maxlength && return nothing, :undecided
        L = min(2L, maxlength)
    end
end

"""
    isbounded(rules::BindingRules[; maxlength=4nv(SnakeGraph(rules)), threaded=false, depth_per_task=8,
              verts_per_task=1000])

Return `true` if `rules` admits finitely many polyforms and `false` otherwise. Return `missing` if the problem
cannot be decided within the imposed `maxlength`.

Whether a set of binding rules is bounded is mathematically undecidable in general [1, 2]. This function applies
increasingly strict tests that nevertheless often give a definite answer in practice.

Every infinite polyform contains an infinite snake, a 1d chain of particles, so boundedness can be decided by 
considering only the snakes of `rules`. This is done in three steps:

 1. if the [`SnakeGraph`](@ref) of `rules` has no cycle, every snake is finite and the rules must be bounded.
 2. if, in every strongly connected component of that graph, the motions along the closed walks share a fixed point,
    every snake stays inside a bounded region. Particle overlaps then guarantee that the rules must be bounded.
 3. otherwise, the snakes in which every particle touches only its neighbors are enumerated up to `maxlength`. They are
    polyforms whose bonds form a path, and are listed as in [`polyenum`](@ref). If one of them can repeat without end,
    which [`tilings`](@ref) tests, the rules are unbounded. If there is a longest one, the rules are bounded. If the
    length limit is reached first, the problem cannot be decided and a larger `maxlength` is needed, but there is no
    guarantee that a finite `maxlength` will lead to a settled outcome.

If the third step becomes necessary, this function can take long to finish. With `threaded=true`, the enumeration of the
third step runs in parallel. The size of the tasks can be adjusted by `depth_per_task` and `verts_per_task`, although this
should only rarely be necessary.

See also [`isacyclic`](@ref), [`isconfined`](@ref).

# References

 1. Kari, J. Infinite snake tiling problems. Developments in Language Theory (eds Ito, M. & Toyama, M.),
    Lecture Notes in Computer Science vol. 2450 (Springer, 2003). https://doi.org/10.1007/3-540-45005-X_6
 2. Adleman, L., Kari, J., Kari, L. & Reishus, D. On the decidability of self-assembly of infinite ribbons.
    Proc. 43rd Annual IEEE Symposium on Foundations of Computer Science 1-8 (2002). https://doi.org/10.1109/sfcs.2002.1181977
"""
function isbounded(rules::BindingRules; maxlength::Union{Nothing,Integer}=nothing, threaded::Bool=false,
                   depth_per_task::Integer=8, verts_per_task::Integer=1000)
    sg = SnakeGraph(rules)
    isacyclic(sg) && return true

    components = _unconfinedcomponents(sg)
    isempty(components) && return true

    L = something(maxlength, 4 * nv(sg))
    taskbudget = threaded ? (; depth_per_task, verts_per_task) : (;)
    _, verdict = _repeatingpath(sg, components; maxlength=L, threaded, taskbudget...)

    verdict == :unbounded && return false
    verdict == :bounded && return true
    return missing
end
