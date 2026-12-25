"""
    bfs!(neighbors, dist, queue, seeds; maxdepth=typemax(Int))

Breadth-first search from `seeds` over the adjacency defined by `neighbors(v)`, which must return
an iterable of the neighbors of `v`. The result is consumed before the next call, so `neighbors`
may fill and return a reusable buffer.

`dist` must hold -1 for every unvisited vertex on entry; any other value marks a vertex as
unvisitable. On return, reached vertices hold their distance from the seeds. Vertices at `maxdepth`
are reached but not expanded. `queue` is a scratch buffer of the same length as `dist`.
"""
function bfs!(neighbors::F, dist::AbstractVector{<:Integer}, queue::AbstractVector{<:Integer},
              seeds; maxdepth=typemax(Int)) where {F}
    qend = 1
    for s in seeds
        dist[s] = 0
        queue[qend] = s
        qend += 1
    end
    qstart = 1
    while qend > qstart
        v = queue[qstart]
        qstart += 1
        d = dist[v]
        d >= maxdepth && continue
        for w in neighbors(v)
            dist[w] == -1 || continue
            dist[w] = d + 1
            queue[qend] = w
            qend += 1
        end
    end
    return dist
end

"""
    sat_overlap(axes, corners1, pose1, corners2, pose2, skin)

Return `true` unless some axis in `axes` separates the two convex bodies, i.e. `true` if they
overlap, with a `skin` of clearance counting as separated.

Two convex bodies are disjoint exactly when some axis exists on which their projections do not
overlap, and it is enough to test a finite candidate set. In 2D the edge normals of both polygons suffice.
In 3D it takes both solids' face normals and the cross products of their edge directions,
which catch the edge-on-edge configurations no face normal separates.

Axes need not be normalized: each axis is scaled, and degenerate ones (e.g. from parallel edges) are skipped.
"""
function sat_overlap(axes, corners1, pose1, corners2, pose2, skin::Real)
    for axis in axes
        n2 = dot(axis, axis)
        n2 < eps(typeof(n2)) && continue
        a = axis / sqrt(n2)
        lo1, hi1 = extrema(dot(a, pose1 * c) for c in corners1)
        lo2, hi2 = extrema(dot(a, pose2 * c) for c in corners2)
        (hi2 < lo1 + skin || hi1 < lo2 + skin) && return false
    end
    return true
end

"""
    edgenormals(corners, pose)

The normals of a 2D polygon's edges, in world coordinates: candidate separating
axes for [`sat_overlap`](@ref). Only the direction matters, so the sign is not fixed.
"""
function edgenormals(corners, pose)
    (let e = pose.psi * (corners[mod1(i + 1, length(corners))] - corners[i])
        SVector(-e[2], e[1])
    end for i in eachindex(corners))
end

"""
    is_cutset(g, vs[; target, dist, queue])

Return `true` if removing vertices `vs` from `g` disconnects the graph.

`target`, `dist`, and `queue` are buffer arrays of length `nv(g)`, which will be modified.
"""
function is_cutset(
    g::AbstractNautyGraph,
    vs::AbstractVector{<:Integer};
    target::AbstractVector{Bool}=zeros(Bool, nv(g)),
    dist::AbstractVector{<:Integer}=zeros(Int, nv(g)),
    queue::AbstractVector{<:Integer}=zeros(Int, nv(g)),
)
    fill!(target, false)
    fill!(dist, -1)
    for v in vs
        for w in _eachoutneighbor(g, v)
            target[w] = true
        end
        dist[v] = -2   # removed vertices are unvisitable
    end
    target[vs] .= false

    count(target) < 2 && return false

    bfs!(v -> _eachoutneighbor(g, v), dist, queue, (something(findfirst(target)),))

    # `vs` is a cutset iff some vertex adjacent to it was not reached from the others.
    for (w, t) in enumerate(target)
        t && dist[w] < 0 && return true
    end
    return false
end

# Return an iterator over the out-neighbors of `v` that does not allocate. For a dense graph, it reads the row of
# the adjacency matrix directly.
function _eachoutneighbor(g::DenseNautyGraph, v::Integer)
    row = NautyGraphs.adjrow(g, v)
    return (w for w in eachindex(row) if row[w])
end
_eachoutneighbor(g::AbstractNautyGraph, v::Integer) = outneighbors(g, v)

# Return a new graph of type `G` with the vertices, edges and labels of `g`.
_graphcopy(::Type{G}, g::G) where {G<:AbstractNautyGraph} = copy(g)
_graphcopy(::Type{G}, g::AbstractNautyGraph) where {G<:AbstractNautyGraph} = G(g)

const _NautyDiBuffer = typeof(NautyBuffer(NautyDiGraph{UInt}(0)))
const _SpNautyDiBuffer = typeof(NautyBuffer(SpNautyDiGraph(0)))

# Return the `NautyBuffer` that the current task uses for graphs of the type of `g`. nauty overwrites the buffer in
# every run, so each task has its own buffer.
function _nautybuffer(::NautyDiGraph{UInt})
    return get!(() -> NautyBuffer(NautyDiGraph{UInt}(0)), task_local_storage(), :roly_nautybuffer)::_NautyDiBuffer
end
function _nautybuffer(::SpNautyDiGraph)
    return get!(() -> NautyBuffer(SpNautyDiGraph(0)), task_local_storage(), :roly_spnautybuffer)::_SpNautyDiBuffer
end
_nautybuffer(g::AbstractNautyGraph) = NautyBuffer(g)

# Canonize `g` in place and return its canonical permutation and the order of its automorphism group, without
# allocating memory. The permutation belongs to the buffer of the current task, and the next run of nauty on this
# task overwrites it. It has to be read or copied before.
function _canonize!(g::AbstractNautyGraph)
    result = NautyGraphs.run!(_nautybuffer(g), g; canonize=true)
    return canonical_permutation(result), round(Int, order(result))
end

function blockdiag!(g::AbstractNautyGraph, h::AbstractNautyGraph)
    ng, nh = nv(g), nv(h)
    add_vertices!(g, nh; vertex_labels=labels(h))
    for e in edges(h)
        add_edge!(g, e.src+ng, e.dst+ng)
    end
    return g
end

# Use ReverseSearch to implement a basic backtrack search. Assumes that adj! already doesnt not lead to duplicates.
function _backtrack(f, adj!, v₀; aux=nothing, kwargs...)
    rsys = RSSystem((k, _) -> k, adj!, v₀; compare=Returns(true), aux)
    return reversesearch(f, rsys; cache=CacheAll(), kwargs...)
end

"""
    _twistangle(R0, R)

Return the angle about the local x axis that turns frame `R0` into frame `R`, for two frames that
share that axis.
"""
function _twistangle(R0, R)
    M = R0' * R
    return atan(M[3, 2], M[2, 2])
end
