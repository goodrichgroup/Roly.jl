"""
    Tiling

A `Tiling` is a periodic aggregate of particles connected at binding sites, represented by the particles of its
smallest cell, by its lattice vectors, and by a directed graph of all bonds per cell.

The lattice may have a lower rank than the dimension of space, for example for a chain of particles in the plane.
"""
struct Tiling{D,P<:Particle,S<:BindingRules,G<:AbstractNautyGraph,V<:SVector{D}} <: AbstractPolyform{D}
    graphrep::G
    sigma::Int
    canon2orig::Vector{Int}
    orig2canon::Vector{Int}
    particles::Vector{P}
    bindingrules::S
    vectors::Vector{V}
end

"""
    Tiling(cell::Polyform, vectors)

Return the tiling formed by the copies of `cell` under all integer combinations of the translations `vectors`.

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

    contacts = _periodiccontacts(parts, basis, rules)
    isnothing(contacts) && throw(ArgumentError("Copies of the cell overlap, or touch in a way the rules do not allow."))
    bonded = _latticebasis([v for (_, v) in contacts], _lengthscale(rules))
    all(v -> _inlattice(v, bonded), basis) ||
        throw(ArgumentError("The copies of the cell are not all connected by bonds."))
    return _tiling(parts, basis, contacts, rules)
end

# Return the tiling with the given cell, reduced to its smallest cell. The vertices of `parts` have to be numbered
# consecutively, and `contacts` have to be the periodic contacts of `parts` under the lattice basis `vectors`.
function _tiling(parts, vectors, contacts, rules::BindingRules{D}) where {D}
    smaller = _smallestcell(parts, vectors, rules)
    if !isnothing(smaller)
        parts, vectors = smaller
        contacts = _periodiccontacts(parts, vectors, rules)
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
    t = _tilingtype(rules)(g, sigma, cvs, invperm(cvs), copy(parts), rules, vectors)
    return _canonicalcell!(t)
end

# Move the particles of `t` by lattice translations such that they are connected by bonds within the cell. The bonds are
# followed in canonical order, so the cells of equal tilings are equal polyforms.
function _canonicalcell!(t::Tiling)
    parts, pairs = t.particles, bonds(t)
    placed = falses(length(parts))
    v = t.canon2orig[findfirst(<=(_nparticlevertices(t)), t.canon2orig)]
    placed[findfirst(part -> v in graphvertices(part, bindingrules(t)), parts)] = true
    while !all(placed)
        a, b = pairs[findfirst(((a, b),) -> placed[a.particle] != placed[b.particle], pairs)]
        placed[a.particle] || ((a, b) = (b, a))
        shift = bindingsite(t, a).pose.x - bindingsite(t, b).pose.x
        parts[b.particle] = translate(parts[b.particle], shift)
        placed[b.particle] = true
    end
    return t
end

_vectortype(rules::BindingRules{D}) where {D} = SVector{D,numtype(rules)}
function _tilingtype(rules::BindingRules{D}) where {D}
    return Tiling{D,particletype(rules),typeof(rules),SpNautyDiGraph,_vectortype(rules)}
end

function Base.copy(t::Tiling)
    return typeof(t)(copy(t.graphrep), t.sigma, copy(t.canon2orig), copy(t.orig2canon), copy(t.particles),
                     t.bindingrules, copy(t.vectors))
end

function Base.show(io::Core.IO, t::Tiling{D}) where {D}
    return print(io, "Tiling{$D}[n=$(nparticles(t)), rank=$(length(t.vectors))]")
end
Base.show(io::Core.IO, ::Type{Tiling{D}}) where {D} = print(io, "Tiling{$D}")
Base.:(==)(t1::Tiling, t2::Tiling) = bindingrules(t1) === bindingrules(t2) && graphrep(t1) == graphrep(t2)
Base.hash(t::Tiling, h::UInt) = hash(graphrep(t), h)

"""
    latticevectors(t::Tiling)

Return a basis of the lattice of `t`, made of vectors that are as short as possible.
"""
latticevectors(t::Tiling) = t.vectors

"""
    symmetrynumber(t::Tiling)

Return the symmetry number of `t`, i.e. the number of rotations that, combined with a suitable translation, map `t`
onto itself.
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

Return the finite piece of `t` in which the unit cell is repeated `repeats[i]` times along the `i`-th lattice vector.

`repeats` can also be a single integer that applies to all lattice vectors.
Throws an `ArgumentError` if the repeated cells are not connected by bonds, which can occur for few repeats.
"""
function Polyform(t::Tiling, repeats)
    rules, vectors = bindingrules(t), latticevectors(t)
    length(repeats) == length(vectors) && all(>=(1), repeats) ||
        throw(ArgumentError("`repeats` needs one positive number for each of the $(length(vectors)) lattice vectors."))

    parts = particletype(rules)[]
    for c in Iterators.product((0:(n - 1) for n in repeats)...)
        append!(parts, (translate(part, sum(c .* vectors)) for part in t.particles))
    end
    poly = _assemble(_renumber(parts, rules), rules)

    groups = IntDisjointSets(nparticles(poly))
    foreach(((a, b),) -> union!(groups, a.particle, b.particle), bonds(poly))
    num_groups(groups) == 1 || throw(ArgumentError("The repeated cells are not connected by bonds."))
    return poly
end
Polyform(t::Tiling, repeats::Integer) = Polyform(t, fill(repeats, length(latticevectors(t))))

"""
    bonds(t::Tiling)

Return the bonds per cell of `t`, each one once, as [`ParticleSiteLoc`](@ref) pairs.

A bond between two cells is included, so a particle can be bonded to itself, i.e. to its own translate.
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
    tilings(cell::Polyform)

Return all distinct tilings formed by translated copies of `cell`, including those that leave sites open.

Copies in other orientations are not considered. See `tilings(rules; maxsize)` for cells of several particles.
"""
function tilings(cell::Polyform)
    rules = bindingrules(cell)
    found = _tilingtype(rules)[]
    candidates = _bondtranslations(cell)
    isempty(candidates) && return found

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
            contacts = _periodiccontacts(parts, extended, rules)
            isnothing(contacts) && continue
            key = sort!([minmax(first(c.vs1), first(c.vs2)) for (c, _) in contacts])
            key in seen && continue
            push!(seen, key)
            push!(stack, extended)
            push!(found, _tiling(parts, extended, contacts, rules))
        end
    end
    return unique!(found)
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

Only the shortest chain of bonded particles between two particles of the same species and orientation is tested.
`nothing` therefore does not imply that the growth of `p` is bounded. In particular, growth along a screw axis in 3D can
lack any repeat by translation.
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
        v = _translation(p.particles[i], p.particles[j], rules)
        isnothing(v) && continue
        chain = [i]
        while dist[j][last(chain)] > 1
            push!(chain, argmin(k -> dist[j][k], neighbors[last(chain)]))
        end
        parts = _renumber(p.particles[chain], rules)
        contacts = _periodiccontacts(parts, [v], rules)
        isnothing(contacts) || return _tiling(parts, [v], contacts, rules)
    end
    return nothing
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

# Return all contacts per cell of the structure formed by `parts` under the lattice basis `vectors`, or `nothing` if
# the structure is not valid. Every contact is paired with the translation of its second particle.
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

# Return the particles and the lattice basis of the smallest cell, or `nothing` if the given one is the smallest.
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
