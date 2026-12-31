# The group of motions that a periodic structure repeats by: a lattice of translations with the basis `vectors`, or the
# powers of one screw, which shifts by `climb` along `axis`. The rows of `dual` are the dual basis of `vectors`. Without
# vectors and without a screw, the group is trivial and the structure is finite. Points closer than `atol` are the same.
struct _MotionGroup{D,F,P<:Pose{D,F}}
    vectors::Vector{SVector{D,F}}
    dual::Vector{SVector{D,F}}
    screw::Union{Nothing,P}
    axis::SVector{D,F}
    climb::F
    atol::F
end

const _MOTIONTOL = 1e-5     # tolerance for orientations, and for positions in units of the particle size

function _latticegroup(basis, rules::BindingRules{D}) where {D}
    V, F = _vectortype(rules), numtype(rules)
    dual = isempty(basis) ? V[] : V[V(row) for row in eachrow(_dualbasis(basis))]
    return _MotionGroup{D,F,posetype(rules)}(basis, dual, nothing, zero(V), zero(F),
                                             F(_MOTIONTOL) * _lengthscale(rules))
end

# Return the group that the motion `g` generates, or `nothing` if its powers keep a structure in a bounded region.
function _cyclicgroup(g::Pose, rules::BindingRules{D}) where {D}
    V, F = _vectortype(rules), numtype(rules)
    _isturned(g) || return norm(g.x) < _lengthscale(rules) / 100 ? nothing : _latticegroup(V[g.x], rules)
    axis, climb = _screwclimb(g)
    (isnothing(climb) || abs(climb) < _lengthscale(rules) / 100) && return nothing
    return _MotionGroup{D,F,posetype(rules)}(V[], V[], g, V(axis), climb, F(_MOTIONTOL) * _lengthscale(rules))
end

# Return `(axis, climb)` of a rigid motion. Any rigid motion can be viewed as screw along `axis`,
# where `climb` is the distance along the axis the body is translated by. (The normal distance from the axis
# is not returned by this function.)
function _screwclimb(g::Pose{D,F}) where {D,F}
    tol = sqrt(eps(F))
    turning = abs(rem(rotation_angle(g.psi), 2 * F(π), RoundNearest)) > tol
    if !turning
        # with no turn there is no rotation axis, so the axis is just the direction of translation
        n = norm(g.x)
        n > tol || return nothing, nothing        # the identity: no repeat at all
        return g.x / n, n
    end
    D == 3 || return nothing, nothing
    axis = rotation_axis(g.psi)
    climb = dot(g.x, axis)
    return axis, abs(climb) > tol ? climb : nothing
end

# Return the group that `group` and the motion `g` generate, or `nothing` if no periodic structure has this group.
function _extendgroup(group::_MotionGroup, g::P, rules::BindingRules) where {P<:Pose}
    _rank(group) == 0 && return _cyclicgroup(g, rules)
    if isnothing(group.screw) && !_isturned(g)
        basis = _latticebasis([group.vectors; [g.x]], _lengthscale(rules))
        return isnothing(basis) ? nothing : _latticegroup(basis, rules)
    end
    _rank(group) == 1 || return nothing

    # Motions of one chain have the same axis and commute. The Euclidean algorithm for their shifts gives a generator.
    a, b = _motion(group, (1,)), g
    _isclose(a * b, b * a, group.atol) || return nothing
    axis, _ = _screwclimb(a)
    shift(m) = dot(m.x, axis)
    while abs(shift(b)) > _lengthscale(rules) / 100
        a, b = b, convert(P, a * _power(b, -round(Int, shift(a) / shift(b))))
    end
    return _isclose(b, one(b), group.atol) ? _cyclicgroup(a, rules) : nothing
end

_isturned(g::Pose) = !_isclose(g.psi, one(g.psi))
_isclose(a::Rotation{D,F}, b::Rotation{D,F}) where {D,F} = norm(SMatrix{D,D,F}(a) - SMatrix{D,D,F}(b)) < _MOTIONTOL
_isclose(a::Pose, b::Pose, atol) = norm(a.x - b.x) < atol && _isclose(a.psi, b.psi)
_rank(group::_MotionGroup) = isnothing(group.screw) ? length(group.vectors) : 1

function _power(g::P, k::Integer) where {P<:Pose}
    k < 0 && return _power(inv(g), -k)
    out = one(g)
    for _ in 1:k
        out = convert(P, out * g)
    end
    return out
end

# Return the motion of `group` with the coefficients `c`, one for each generator.
function _motion(group::_MotionGroup{D,F,P}, c) where {D,F,P}
    isnothing(group.screw) || return _power(group.screw, only(c))
    return P(sum(c .* group.vectors; init=zero(SVector{D,F})), one(P).psi)
end

# Return the motion of `group` that carries the point `x` onto `y`, or `nothing`.
function _motionbetween(group::_MotionGroup{D,F,P}, x, y) where {D,F,P}
    d = y - x
    if !isnothing(group.screw)
        g = _power(group.screw, round(Int, dot(d, group.axis) / group.climb))
        return norm(g * x - y) < group.atol ? g : nothing
    end
    rest = d
    for (a, b) in zip(group.vectors, group.dual)
        rest -= round(dot(b, d)) * a
    end
    return norm(rest) < group.atol ? P(d, one(P).psi) : nothing
end

# Return the motion of `group` that carries `p` onto `q`, or `nothing`. Orientations that are related by a symmetry of
# the species are the same.
function _motionbetween(group::_MotionGroup, p::Particle, q::Particle, rules::BindingRules)
    speciesindex(p) == speciesindex(q) || return nothing
    ps = species(rules, speciesindex(p))
    center = _rotationcenter(ps)
    g = _motionbetween(group, p.pose * center, q.pose * center)
    isnothing(g) && return nothing
    turned = (g * p.pose).psi
    _isclose(turned, q.pose.psi) && return g
    symmetrynumber(ps) == 1 && return nothing
    return any(S -> _isclose(turned * S, q.pose.psi), rotationgroup(ps)) ? g : nothing
end

# Return every motion that carries `p` onto `q`, one for each rotation in the symmetry group of the species.
function _motionsonto(p::Particle, q::Particle, rules::BindingRules)
    P = posetype(rules)
    speciesindex(p) == speciesindex(q) || return P[]
    ps = species(rules, speciesindex(p))
    symmetrynumber(ps) == 1 && return [convert(P, q.pose * inv(p.pose))]
    center = _rotationcenter(ps)
    return [convert(P, q.pose * Pose(center - S * center, S) * inv(p.pose)) for S in rotationgroup(ps)]
end

"""
    Tiling

A `Tiling` is a periodic aggregate of particles connected at binding sites, represented by the particles of its
smallest cell, by the motions that repeat it, and by a directed graph of all bonds per cell.

The motions are translations along the vectors of a lattice. The lattice may have a lower rank than the dimension of
space, for example for a chain of particles in the plane. A chain in space can also repeat by a screw, which is a
rotation about an axis combined with a translation along it. The angle does not have to be a fraction of a full turn.
"""
struct Tiling{D,P<:Particle,S<:BindingRules,G<:AbstractNautyGraph,R<:_MotionGroup{D}} <: AbstractPolyform{D}
    graphrep::G
    sigma::Int
    canon2orig::Vector{Int}
    orig2canon::Vector{Int}
    particles::Vector{P}
    bindingrules::S
    group::R
end

"""
    Tiling(cell::Polyform, vectors)
    Tiling(cell::Polyform, motions::AbstractVector{<:Pose})

Return the tiling formed by the copies of `cell` under all integer combinations of the translations `vectors`, or under
all products of `motions`. These have to be translations or a single screw.

The result is reduced to its smallest cell, which can hold fewer particles than `cell`.
Throws an `ArgumentError` if the copies do not form a valid structure that is connected by bonds.
"""
function Tiling(cell::Polyform, vectors)
    rules = bindingrules(cell)
    parts = _renumber(cell.particles, rules)
    isempty(parts) && throw(ArgumentError("The cell of a tiling needs at least one particle."))

    basis = _latticebasis(_vectortype(rules)[v for v in vectors], _lengthscale(rules))
    isnothing(basis) && throw(ArgumentError("`vectors` do not generate a lattice."))
    isempty(basis) && throw(ArgumentError("A tiling needs at least one nonzero lattice vector."))

    group = _latticegroup(basis, rules)
    contacts = _periodiccontacts(parts, group, rules)
    isnothing(contacts) && throw(ArgumentError("Copies of the cell overlap, or touch in a way the rules do not allow."))
    bonded = _latticebasis([v for (_, v) in contacts], _lengthscale(rules))
    all(v -> _inlattice(v, bonded), basis) ||
        throw(ArgumentError("The copies of the cell are not all connected by bonds."))
    return _tiling(parts, group, contacts, rules)
end
function Tiling(cell::Polyform, motions::AbstractVector{<:Pose})
    any(_isturned, motions) || return Tiling(cell, [g.x for g in motions])
    length(motions) == 1 || throw(ArgumentError("A tiling can repeat by one screw or by translations."))
    rules = bindingrules(cell)
    isempty(cell.particles) && throw(ArgumentError("The cell of a tiling needs at least one particle."))
    parts = _renumber(cell.particles, rules)

    group = _cyclicgroup(convert(posetype(rules), only(motions)), rules)
    isnothing(group) && throw(ArgumentError("The motion does not repeat the cell without end."))
    contacts = _periodiccontacts(parts, group, rules)
    isnothing(contacts) && throw(ArgumentError("Copies of the cell overlap, or touch in a way the rules do not allow."))
    gcd([k for (_, k) in contacts]) == 1 ||
        throw(ArgumentError("The copies of the cell are not all connected by bonds."))
    return _tiling(parts, group, contacts, rules)
end

# Return the tiling with the given cell, reduced to its smallest cell. The vertices of `parts` have to be numbered
# consecutively, and `contacts` have to be the periodic contacts of `parts` under `group`.
function _tiling(parts, group::_MotionGroup, contacts, rules::BindingRules{D}) where {D}
    smaller = _smallestcell(parts, group, rules)
    if !isnothing(smaller)
        parts, group = smaller
        contacts = _periodiccontacts(parts, group, rules)
    end

    g = SpNautyDiGraph(0)
    for part in parts
        blockdiag!(g, graphrep(species(rules, speciesindex(part))))
    end

    # Every bonded pair of vertices is joined through an additional vertex with a label no species uses. A direct
    # edge could coincide with an edge of the species graph if a particle binds its own translate.
    bondlabel = 1 + maximum(maximum(labels(graphrep(ps))) for ps in species(rules))
    for (contact, _) in contacts, (v1, v2) in contact_pairing(contact)
        add_vertices!(g, 1; vertex_labels=[bondlabel])
        for v in (v1, v2)
            add_edge!(g, v, nv(g))
            add_edge!(g, nv(g), v)
        end
    end

    perm, sigma = _canonize!(g)
    cvs = collect(Int, perm)
    t = _tilingtype(rules)(g, sigma, cvs, invperm(cvs), copy(parts), rules, group)
    return _canonicalcell!(t)
end

# Move the particles of `t` by the motions of the tiling such that they are connected by bonds within the cell. The bonds are
# followed in canonical order, so the cells of equal tilings are equal polyforms.
function _canonicalcell!(t::Tiling)
    parts, pairs = t.particles, bonds(t)
    placed = falses(length(parts))
    v = t.canon2orig[findfirst(<=(_nparticlevertices(t)), t.canon2orig)]
    placed[findfirst(part -> v in graphvertices(part, bindingrules(t)), parts)] = true
    while !all(placed)
        a, b = pairs[findfirst(((a, b),) -> placed[a.particle] != placed[b.particle], pairs)]
        placed[a.particle] || ((a, b) = (b, a))
        g = _motionbetween(t.group, bindingsite(t, b).pose.x, bindingsite(t, a).pose.x)
        parts[b.particle] = g * parts[b.particle]
        placed[b.particle] = true
    end
    return t
end

_vectortype(rules::BindingRules{D}) where {D} = SVector{D,numtype(rules)}
function _tilingtype(rules::BindingRules{D}) where {D}
    return Tiling{D,particletype(rules),typeof(rules),SpNautyDiGraph,_MotionGroup{D,numtype(rules),posetype(rules)}}
end

function Base.copy(t::Tiling)
    return typeof(t)(copy(t.graphrep), t.sigma, copy(t.canon2orig), copy(t.orig2canon), copy(t.particles),
                     t.bindingrules, t.group)
end

# The axis of a screw moves with the particles
function translate(t::Tiling, v)
    parts = [translate(part, v) for part in t.particles]
    group = t.group
    if !isnothing(group.screw)
        g = group.screw
        moved = typeof(g)(g.x + v - g.psi * v, g.psi)
        group = typeof(group)(group.vectors, group.dual, moved, group.axis, group.climb, group.atol)
    end
    return typeof(t)(copy(t.graphrep), t.sigma, copy(t.canon2orig), copy(t.orig2canon), parts, t.bindingrules, group)
end

function Base.show(io::Core.IO, t::Tiling{D}) where {D}
    return print(io,
                 "Tiling{$D}[n=$(nparticles(t)), rank=$(_rank(t.group))$(isnothing(t.group.screw) ? "" : ", screw")]")
end
Base.show(io::Core.IO, ::Type{Tiling{D}}) where {D} = print(io, "Tiling{$D}")
Base.:(==)(t1::Tiling, t2::Tiling) = bindingrules(t1) === bindingrules(t2) && graphrep(t1) == graphrep(t2)
Base.hash(t::Tiling, h::UInt) = hash(graphrep(t), h)

"""
    motions(t::Tiling)

Return the motions that generate all copies of the cell of `t`, as [`Pose`](@ref)s: one translation for each vector of
the lattice, or one screw.
"""
motions(t::Tiling) = [_motion(t.group, ntuple(==(i), _rank(t.group))) for i in 1:_rank(t.group)]

"""
    latticevectors(t::Tiling)

Return a basis of the lattice of `t`, made of vectors that are as short as possible.

Throws an `ArgumentError` if `t` repeats by a screw, see [`motions`](@ref).
"""
function latticevectors(t::Tiling)
    isnothing(t.group.screw) || throw(ArgumentError("The tiling repeats by a screw and has no lattice vectors."))
    return t.group.vectors
end

"""
    symmetrynumber(t::Tiling)

Return the symmetry number of `t`, i.e. the number of rotations that, combined with a suitable translation, map `t`
onto itself. For a chain that repeats by a screw, rotations that differ by a power of the screw count once.
"""
symmetrynumber(t::Tiling) = t.sigma

"""
    unitcell(t::Tiling)

Return the smallest cell of `t` as a [`Polyform`](@ref), without the bonds between different cells.

Equal tilings have equal unit cells.
"""
unitcell(t::Tiling) = _assemble(copy(t.particles), bindingrules(t))

"""
    Polyform(t::Tiling, repeats)

Return the finite piece of `t` in which the unit cell is repeated `repeats[i]` times by the `i`-th of the [`motions`](@ref) of `t`.

`repeats` can also be a single integer that applies to all motions.
Throws an `ArgumentError` if the repeated cells are not connected by bonds, which can occur for few repeats.
"""
function Polyform(t::Tiling, repeats)
    rules, n = bindingrules(t), _rank(t.group)
    length(repeats) == n && all(>=(1), repeats) ||
        throw(ArgumentError("`repeats` needs one positive number for each of the $n motions."))

    parts = particletype(rules)[]
    for c in Iterators.product((0:(n - 1) for n in repeats)...)
        g = _motion(t.group, c)
        append!(parts, (g * part for part in t.particles))
    end
    poly = _assemble(_renumber(parts, rules), rules)

    groups = IntDisjointSets(nparticles(poly))
    foreach(((a, b),) -> union!(groups, a.particle, b.particle), bonds(poly))
    num_groups(groups) == 1 || throw(ArgumentError("The repeated cells are not connected by bonds."))
    return poly
end
Polyform(t::Tiling, repeats::Integer) = Polyform(t, fill(repeats, _rank(t.group)))

"""
    bonds(t::Tiling)

Return the bonds per cell of `t`, each one once, as [`ParticleSiteLoc`](@ref) pairs.

A bond between two cells is included, so a particle can be bonded to itself, i.e. to its own copy.
"""
function bonds(t::Tiling)
    n = _nparticlevertices(t)
    bondvertices = Iterators.filter(v -> toorig(t, v) > n, vertices(graphrep(t)))
    pairs = map(collect(bondvertices)) do v
        a, b = (_vertex_to_particle_site(t, w; canonidxs=true) for w in outneighbors(graphrep(t), v))
        return Pair(minmax(a, b)...)
    end
    return unique!(pairs)
end

# The number of vertices that belong to particles. The vertices of the bonds follow after them.
_nparticlevertices(t::Tiling) = last(graphvertices(last(t.particles), bindingrules(t)))

# The vertices of the bonds belong to no particle, so every edge at one of them is an exterior edge.
function _same_particle(t::Tiling, u::Integer, v::Integer; canonidxs::Bool)
    canonidxs && ((u, v) = (toorig(t, u), toorig(t, v)))
    max(u, v) > _nparticlevertices(t) && return false
    return @invoke _same_particle(t::AbstractPolyform, u::Integer, v::Integer; canonidxs=false)
end

"""
    tilings(cell::Polyform; maxtilings=Inf)

Return all distinct tilings formed by copies of `cell`, including those that leave sites open. The search stops after
`maxtilings` tilings, because their number can grow exponentially with the number of open sites.

The copies are related by translations, or in space by a screw. Copies in other orientations are not considered. See
`tilings(rules; maxsize)` for cells of several particles.
"""
function tilings(cell::Polyform; maxtilings=Inf)
    rules = bindingrules(cell)
    found = _screwtilings(cell; maxtilings)
    candidates = _bondtranslations(cell)
    (isempty(candidates) || length(found) >= maxtilings) && return unique!(found)

    # Contracting two open sites, i.e. bonding a site to the translate of another one, fixes a lattice translation, and
    # the contracted pairs together generate the lattice. All further bonds between the copies follow from it.
    #
    # Adding a translation to a lattice only adds copies of the cell, so a lattice whose copies overlap has no valid
    # extension. The bonds between the copies determine the lattice, which identifies the ones already visited.
    parts = _renumber(cell.particles, rules)
    scale = _lengthscale(rules)
    seen = Set{Vector{NTuple{2,Int}}}()
    stack = [_vectortype(rules)[]]
    while !isempty(stack)
        vectors = pop!(stack)
        for v in candidates
            _inlattice(v, vectors) && continue
            extended = _latticebasis([vectors; [v]], scale)
            isnothing(extended) && continue
            group = _latticegroup(extended, rules)
            contacts = _periodiccontacts(parts, group, rules)
            isnothing(contacts) && continue
            key = sort!([minmax(first(c.vs1), first(c.vs2)) for (c, _) in contacts])
            key in seen && continue
            push!(seen, key)
            push!(stack, extended)
            push!(found, _tiling(parts, group, contacts, rules))
            length(found) >= maxtilings && return unique!(found)
        end
    end
    return unique!(found)
end

# Return the chains in which each copy of `cell` follows from the one before by a turn and a shift along the same axis.
# A bond between two open sites and its twist fix such a motion, and several of them can generate the screw together.
function _screwtilings(cell::Polyform{D}; maxtilings=Inf) where {D}
    rules = bindingrules(cell)
    found = _tilingtype(rules)[]
    D == 3 || return found
    P = posetype(rules)
    parts = _renumber(cell.particles, rules)
    # A symmetric particle looks the same after a rotation, but the motion that carries it there and the chain differ
    candidates, known = P[], Set{NTuple{12,Int}}()
    scale = _lengthscale(rules)
    key(g) = (round.(Int, 1e4 .* g.x ./ scale)..., round.(Int, 1e4 .* SMatrix{3,3}(g.psi))...)
    for a in opensites(cell), loc in compatible_speciessitelocs(rules, color(a))
        any(part -> speciesindex(part) == loc.species, parts) || continue
        mate = bindingsite(rules, loc)
        for twist in distinctbondtwists(a, mate)
            next = Particle(convert(P, standard_twist(a, twist) * inv(mate.pose)), 1, loc.species)
            for part in parts, g in _motionsonto(part, next, rules)
                (key(g) in known || key(inv(g)) in known) && continue
                push!(known, key(g))
                isnothing(_cyclicgroup(g, rules)) || push!(candidates, g)
            end
        end
    end

    visited = Set{NTuple{12,Int}}()
    stack = [_latticegroup(_vectortype(rules)[], rules)]
    while !isempty(stack)
        group = pop!(stack)
        for g in candidates
            larger = _extendgroup(group, g, rules)
            (isnothing(larger) || _rank(larger) > 1) && continue
            _rank(group) == 0 || _isfiner(larger, group) || continue
            generator = _motion(larger, (1,))
            (key(generator) in visited || key(inv(generator)) in visited) && continue
            push!(visited, key(generator))
            contacts = _periodiccontacts(parts, larger, rules)
            isnothing(contacts) && continue
            push!(stack, larger)
            isnothing(larger.screw) || push!(found, _tiling(parts, larger, contacts, rules))
            length(found) >= maxtilings && return found
        end
    end
    return found
end

# Whether the generator of the chain `a` has a smaller shift than that of `b`.
function _isfiner(a::_MotionGroup, b::_MotionGroup)
    shift(group) = abs(last(_screwclimb(_motion(group, (1,)))))
    return shift(a) < 0.99 * shift(b)
end

"""
    tilings(rules::BindingRules; maxsize)

Return all tilings allowed by `rules` whose smallest cell has at most `maxsize` particles, sorted by the number of
particles per cell.

See also [`tilingenum`](@ref).
"""
function tilings(rules::BindingRules; maxsize)
    found = _tilingtype(rules)[]
    tilingenum((t, _) -> (push!(found, t); ACCEPT), rules; maxsize)
    return sort!(found; by=nparticles)
end

"""
    tilingenum([f], rules::BindingRules; maxsize)

Iterate over all tilings allowed by `rules` whose smallest cell has at most `maxsize` particles, including those that
leave sites open.

`f(t, n)` must take a tiling `t` and its number of particles per cell `n`, and return one of three signals:

- `ACCEPT` (or `true`): `t` is counted.
- `REJECT` (or `false`): `t` is not counted. Unlike in [`polyenum`](@ref), this does not affect any other tiling.
- `BREAK`: the enumeration terminates immediately.

Returns a [`PolyformCount`](@ref) with the number of tilings.
"""
function tilingenum(f, rules::BindingRules; maxsize)
    n = 0
    # The canonical cell of a tiling is its parent in the reverse search over polyforms, so every tiling is generated
    # from exactly one polyform and no list of the tilings found is needed.
    result = polyenum(rules; maxsize) do cell, _
        for t in tilings(cell)
            nparticles(t) == nparticles(cell) && graphrep(unitcell(t)) == graphrep(cell) || continue
            signal = isnothing(f) ? ACCEPT : f(t, nparticles(t))
            signal == BREAK && return BREAK
            signal == REJECT || (n += 1)
        end
        return ACCEPT
    end
    return PolyformCount(n, result.maxsize, result.status)
end
tilingenum(rules::BindingRules; kwargs...) = tilingenum(nothing, rules; kwargs...)

"""
    findrepeat(p::Polyform)

Return a [`Tiling`](@ref) of rank 1 whose cell is a chain of particles in `p` that can repeat without end, or `nothing`
if none is found.

Only the shortest chain of bonded particles between two particles of the same species is tested, for a repeat by a
translation or by a screw. `nothing` therefore does not imply that the growth of `p` is bounded.
"""
function findrepeat(p::Polyform)
    rules = bindingrules(p)
    n = nparticles(p)
    neighbors = [Int[] for _ in 1:n]
    for (a, b) in bonds(p)
        push!(neighbors[a.particle], b.particle)
        push!(neighbors[b.particle], a.particle)
    end

    dist = [bfs!(j -> neighbors[j], fill(-1, n), zeros(Int, n), (i,)) for i in 1:n]
    pairs = [(i, j) for i in 1:n for j in (i + 1):n]
    for (i, j) in sort!(pairs; by=((i, j),) -> dist[i][j])
        repeats = filter(g -> !isnothing(_cyclicgroup(g, rules)),
                         _motionsonto(p.particles[i], p.particles[j], rules))
        isempty(repeats) && continue
        chain = [i]
        while dist[j][last(chain)] > 1
            push!(chain, argmin(k -> dist[j][k], neighbors[last(chain)]))
        end
        parts = p.particles[chain]
        for g in repeats
            t = _repeat(parts, g, rules)
            isnothing(t) || return t
        end
    end
    return nothing
end

# Return the tiling in which the particles `chain` repeat by the motion `g`, or `nothing` if they cannot repeat without
# end.
function _repeat(chain, g::Pose, rules::BindingRules)
    group = _cyclicgroup(convert(posetype(rules), g), rules)
    (isnothing(group) || isnothing(_periodiccontacts(chain, group, rules))) && return nothing
    parts = _renumber(chain, rules)
    return _tiling(parts, group, _periodiccontacts(parts, group, rules), rules)
end

### Geometry of periodic structures

# Return `parts` with their graph vertices numbered consecutively.
function _renumber(parts, rules::BindingRules)
    offset = 0
    return map(parts) do part
        new = shift_leadingvertex(part, offset + 1 - leadingvertex(part))
        offset += length(graphvertices(part, rules))
        return new
    end
end

_lengthscale(rules::BindingRules) = maximum(bounding_radius, species(rules))

# Return every distinct translation, up to its sign, that brings two open sites of `cell` into a bond.
function _bondtranslations(cell::Polyform)
    rules = bindingrules(cell)
    intmat = interactionmatrix(rules)
    sites = opensites(cell)
    tol = _tolerance(_lengthscale(rules))
    vectors = _vectortype(rules)[]
    for (i, a) in enumerate(sites), b in view(sites, 1:(i - 1))
        intmat[color(a), color(b)] && isaligned(a, b) || continue
        v = a.pose.x - b.pose.x
        any(w -> norm(v - w) < tol || norm(v + w) < tol, vectors) || push!(vectors, v)
    end
    return vectors
end

# Return all contacts per cell of the structure formed by `parts` under `group`, or `nothing` if the structure is not
# valid. Every contact is paired with the translation of its second particle, or with the power of the screw.
function _periodiccontacts(parts, group::_MotionGroup, rules::BindingRules)
    isnothing(group.screw) && !isempty(group.vectors) && return _periodiccontacts(parts, group.vectors, rules)
    contacts = Tuple{Contact,Int}[]
    for (j, part) in enumerate(parts)
        invalid, found = _overlap_and_contacts(view(parts, 1:(j - 1)), part, rules)
        invalid && return nothing
        append!(contacts, ((contact, 0) for contact in found))
    end
    isnothing(group.screw) && return contacts

    # Copies that are further apart along the axis than the cell is long do not touch
    heights = [dot(part.pose.x, group.axis) for part in parts]
    reach = maximum(heights) - minimum(heights) +
            2 * maximum(p -> bounding_radius(species(rules, speciesindex(p))), parts)
    g = group.screw
    for k in 1:ceil(Int, reach / abs(group.climb))
        for part in parts
            invalid, found = _overlap_and_contacts(parts, g * part, rules)
            invalid && return nothing
            append!(contacts, ((contact, k) for contact in found))
        end
        g = convert(typeof(g), g * group.screw)
    end
    return contacts
end
function _periodiccontacts(parts, vectors, rules::BindingRules)
    # Test the shortest translations first, since a lattice that is too dense has a very large number of points
    overlaps(v) = any(part -> first(_overlap_and_contacts(parts, translate(part, v), rules)), parts)
    any(overlaps, vectors) && return nothing

    contacts = Tuple{Contact,eltype(vectors)}[]
    center = sum(part.pose.x for part in parts) / length(parts)
    reach = 2 * maximum(norm(part.pose.x - center) + bounding_radius(species(rules, speciesindex(part)))
                        for part in parts)
    for v in _latticepoints(vectors, reach + _tolerance(reach)), (j, part) in enumerate(parts)
        others = iszero(v) ? view(parts, 1:(j - 1)) : view(parts, :)
        invalid, found = _overlap_and_contacts(others, translate(part, v), rules)
        invalid && return nothing
        append!(contacts, ((contact, v) for contact in found))
    end
    return contacts
end

# Return the translation that carries `p` onto `q`, or `nothing` if they differ in species or orientation. Orientations
# that are related by a symmetry of the species are the same.
function _translation(p::Particle, q::Particle, rules::BindingRules)
    speciesindex(p) == speciesindex(q) || return nothing
    ps = species(rules, speciesindex(p))
    sameorientation(S) = isapprox(p.pose.psi * S, q.pose.psi; atol=_tolerance(one(numtype(rules))))
    sameorientation(one(p.pose.psi)) || any(sameorientation, rotationgroup(ps)) || return nothing
    return q.pose * _rotationcenter(ps) - p.pose * _rotationcenter(ps)
end

# The point in the frame of the species that its rotational symmetries leave in place.
_rotationcenter(ps::ParticleSpecies{D}) where {D} = zero(SVector{D,numtype(ps)})

# Return the particles and the motions of the smallest cell, or `nothing` if the given one is the smallest.
function _smallestcell(parts, group::_MotionGroup, rules::BindingRules{D}) where {D}
    D == 3 && _rank(group) == 1 && return _smallestchain(parts, group, rules)
    smaller = _smallestcell(parts, group.vectors, rules)
    return isnothing(smaller) ? nothing : (first(smaller), _latticegroup(last(smaller), rules))
end

# A chain in space can have several screws of the same shift, if it has a rotation around its axis. The one with the
# smallest turn is taken, and of two opposite turns the right-handed one, so equal chains have equal cells.
function _smallestchain(parts, group::_MotionGroup, rules::BindingRules)
    generator = _motion(group, (1,))
    axis, climb = _screwclimb(generator)
    axis, climb = climb < 0 ? (-axis, -climb) : (axis, climb)
    function measures(g)
        turn = rem(rotation_angle(g.psi) * sign(dot(rotation_axis(g.psi), axis)), 2pi, RoundNearest)
        _isturned(g) || (turn = 0.0)
        return round(dot(g.x, axis) / climb; digits=6), round(abs(turn); digits=5), -pi + 1e-5 < turn < -1e-5
    end

    heights = [dot(part.pose.x, axis) for part in parts]
    n = ceil(Int, (maximum(heights) - minimum(heights)) / climb) + 1
    best, screw = (1.0, measures(generator)[2:3]...), nothing
    for part in parts, k in (-n):n, g in _motionsonto(first(parts), _motion(group, (k,)) * part, rules)
        # a motion that maps the cell into the chain maps every copy into it if it has the same axis
        _isclose(g * generator, generator * g, group.atol) || continue
        m = measures(g)
        (1e-6 < m[1] && m < best) || continue
        all(p -> any(q -> !isnothing(_motionbetween(group, g * p, q, rules)), parts), parts) || continue
        best, screw = m, g
    end
    isnothing(screw) && return nothing
    smaller = _cyclicgroup(screw, rules)

    # The number of particles per length stays the same. Some particles of the new cell can lie in copies of the old one
    number = round(Int, first(best) * length(parts))
    kept, k = empty(parts), 0
    while length(kept) < number
        for part in parts
            copy = _motion(group, (k,)) * part
            any(p -> !isnothing(_motionbetween(smaller, p, copy, rules)), kept) || push!(kept, copy)
        end
        k += 1
    end
    return _renumber(kept, rules), smaller
end

function _smallestcell(parts, vectors, rules::BindingRules)
    # Any translation of the structure carries the first particle onto another one of the cell
    shifts = [_translation(first(parts), part, rules) for part in view(parts, 2:length(parts))]
    filter!(shifts) do v
        isnothing(v) && return false
        return all(p -> any(q -> _isequivalent(translate(p, v), q, vectors, rules), parts), parts)
    end
    isempty(shifts) && return nothing
    smaller = _latticebasis([vectors; shifts], _lengthscale(rules))

    kept = empty(parts)
    for part in parts
        any(p -> _isequivalent(p, part, smaller, rules), kept) || push!(kept, part)
    end
    return _renumber(kept, rules), smaller
end

# Return `true` if a lattice translation carries `p` onto `q`.
function _isequivalent(p::Particle, q::Particle, vectors, rules::BindingRules)
    v = _translation(p, q, rules)
    return !isnothing(v) && _inlattice(v, vectors)
end

### Lattices

_tolerance(scale::F) where {F<:Real} = 10 * sqrt(eps(F)) * scale

# Return the coefficients of `v` in `basis`, by least squares if `v` is not in its span.
_coefficients(v, basis) = _dualbasis(basis) * v

# Return the matrix whose rows are the dual basis of the linearly independent vectors in `basis`.
function _dualbasis(basis)
    B = Matrix(reduce(hcat, basis))
    return inv(B' * B) * B'
end

# Return `true` if `v` is an integer combination of the vectors in `basis`.
function _inlattice(v, basis)
    isempty(basis) && return norm(v) < _tolerance(oneunit(norm(v)))
    return norm(v - sum(round.(_coefficients(v, basis)) .* basis)) < _tolerance(maximum(norm, basis))
end

# Return a reduced basis of the lattice generated by the integer combinations of `generators`, or `nothing` if these
# come arbitrarily close to each other. `scale` is the size of a particle.
function _latticebasis(generators, scale::Real)
    basis = eltype(generators)[]
    queue = copy(generators)
    while !isempty(queue)
        v = popfirst!(queue)
        if isempty(basis)
            norm(v) < _tolerance(scale) || push!(basis, v)
            continue
        end

        c = _coefficients(v, basis)
        if norm(v - sum(c .* basis)) > _tolerance(max(scale, norm(v)))
            # a full basis spans every vector, so this is the rounding error of a cell that is far too thin
            length(basis) == length(v) && return nothing
            push!(basis, v)
            continue
        end
        _inlattice(v, basis) && continue

        # The part of `v` outside the lattice replaces a basis vector, which then has to be added again. This reduces
        # the volume of the cell at least by half, so the loop ends or the volume becomes too small for a particle.
        c -= round.(c)
        k = argmax(abs.(c))
        push!(queue, basis[k])
        basis[k] = sum(c .* basis)
        volume = sqrt(abs(det([dot(a, b) for a in basis, b in basis])))
        volume < (scale / 100)^length(basis) && return nothing
    end
    return _reducebasis!(basis)
end

# Shorten the vectors of `basis` until no sum or difference with the others is shorter. In up to three dimensions, this
# gives the shortest possible basis.
function _reducebasis!(basis)
    # Subtract multiples of single vectors first. The steps of the second loop are short, and a skewed basis needs many.
    shortened = true
    while shortened
        shortened = false
        for i in eachindex(basis), j in eachindex(basis)
            i == j && continue
            w = basis[i] - round(dot(basis[i], basis[j]) / dot(basis[j], basis[j])) * basis[j]
            norm(w) < norm(basis[i]) - _tolerance(norm(basis[i])) || continue
            basis[i] = w
            shortened = true
        end
    end

    shortened = true
    while shortened
        shortened = false
        for i in eachindex(basis)
            others = basis[eachindex(basis) .!= i]
            for c in Iterators.product((-1:1 for _ in others)...)
                w = sum(c .* others; init=basis[i])
                norm(w) < norm(basis[i]) - _tolerance(norm(basis[i])) || continue
                basis[i] = w
                shortened = true
            end
        end
    end
    return basis
end

# Return the points of the lattice with the given basis that are at most `radius` from the origin, one of each pair `v`
# and `-v`.
function _latticepoints(basis, radius::Real)
    ranges = [(-n):n for n in (ceil(Int, radius * norm(row)) for row in eachrow(_dualbasis(basis)))]
    points = eltype(basis)[]
    for c in Iterators.product(ranges...)
        c >= zero.(c) || continue
        v = sum(c .* basis)
        norm(v) <= radius && push!(points, v)
    end
    return points
end
