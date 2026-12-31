# Tilings

```@meta
CurrentModule = Roly
```

Rules that are not bounded can form periodic structures, such as chains, sheets and crystals.
A [`Tiling`](@ref) describes such a structure by the particles of one cell, the motions by which the cell repeats, and all bonds per cell.
The motions are translations along lattice vectors, or in space a screw, which is a rotation about an axis combined with a translation along it.
The lattice can have a lower rank than the dimension of space, for example 1 for a chain of squares in the plane.

## Tilings of a given cell

[`tilings`](@ref)`(cell)` returns all tilings formed by copies of a polyform that differ by translations or by the powers of a screw.
Squares whose opposite edges bind each other form two kinds of chains and the square lattice.

```jldoctest tilings
julia> using Roly

julia> rules = BindingRules([1 1 1 3; 1 2 1 4], UnitSquare);

julia> cell = polygen(rules; maxsize=1)[1];

julia> ts = tilings(cell);

julia> sort([(length(latticevectors(t)), nbonds(t), length(opensitelocs(t))) for t in ts])
3-element Vector{Tuple{Int64, Int64, Int64}}:
 (1, 1, 2)
 (1, 1, 2)
 (2, 2, 0)
```

A `Tiling` is an [`AbstractPolyform`](@ref), so [`composition`](@ref), [`bonds`](@ref), [`nbonds`](@ref) and [`opensitelocs`](@ref) apply to it, and all count per cell.
A bond between two cells is included, and can join a particle to its own copy.
A tiling in which every site that can bond is bonded has no open sites, which `isempty(opensitelocs(t))` tests.

If the lattice vectors are known, [`Tiling`](@ref)`(cell, vectors)` constructs the tiling directly, and throws an error if the copies overlap or are not connected by bonds.
Every tiling is reduced to its smallest cell, so two tilings are equal exactly when they describe the same structure up to a rotation and translation.

```jldoctest tilings
julia> t = Tiling(cell, [[1.0, 0.0], [0.0, 1.0]])
Tiling{2}[n=1, rank=2]

julia> piece = Polyform(t, (1, 2))
Polyform{2}[n=2]

julia> any(==(t), tilings(piece))
true
```

[`Polyform`](@ref Polyform(::Tiling, ::Any))`(t, repeats)` returns a finite piece of a tiling, and [`unitcell`](@ref) a single cell.

## Chains with a screw axis

In space, the copies along a chain can be rotated relative to each other.
A tetrahedron that binds a copy of itself with one of its faces forms a helix.

```jldoctest tilings
julia> helixrules = BindingRules([1 1 1 2], UnitTetrahedron);

julia> helix = only(tilings(helixrules; maxsize=1))
Tiling{3}[n=1, rank=1, screw]

julia> screw = only(motions(helix));

julia> round(rad2deg(rotation_angle(screw.psi)); digits=2)
131.81
```

The angle is ``\arccos(-2/3)``, which is not a fraction of a full turn, so no translation maps this chain onto itself.
[`motions`](@ref) returns the generators of the group by which a tiling repeats, one translation per lattice vector or one screw.
[`latticevectors`](@ref) applies only to tilings that repeat by translations.

A chain whose rotations add up to a full turn after several copies also repeats by a translation.
It is still described by its screw, since the smallest cell is the smallest under translations and screws.
Tilings with two or more independent directions always repeat by translations.
A screw that maps such a tiling onto itself has a power that is a translation, and the cell then holds several orientations of a particle.

## Enumerating tilings

[`tilings`](@ref)`(rules; maxsize)` returns all tilings whose smallest cell has at most `maxsize` particles, and [`tilingenum`](@ref) passes them to a function one at a time.

```jldoctest tilings
julia> tilingenum(rules; maxsize=3)
PolyformCount[n=22, exact, maxsize=3, MaxSizeReached]

julia> polyominoes = BindingRules([1 1 1 1], SymmetricUnitSquare);

julia> [nparticles(t) for t in tilings(polyominoes; maxsize=4) if length(latticevectors(t)) == 2]'
1×9 adjoint(::Vector{Int64}) with eltype Int64:
 1  3  3  4  4  4  4  4  4
```

The `maxsize` of the smallest cell bounds the number of particles that are not related by a motion of the tiling, whatever their species and orientation.

- With `maxsize=1`, all particles are copies of each other, by translation unless the tiling has a screw.
- With a larger `maxsize`, a cell can hold copies of one species in several orientations, and particles of several species.
- To use a polyform as the tile, wrap it as a species, `BindingRules(MetaParticleSpecies(p))`. A cell then holds one or more copies of `p`, in any orientation its bonds allow.

In contrast to the mathematical use of the term, a `Tiling` does not have to cover the plane or space without gaps.

To restrict the cells, for example by their composition, call `tilings(p)` within the callback of [`polyenum`](@ref).
A tiling can be cut into cells in several ways, and is then found once for each of them.
It is found exactly once if only those with `Roly.graphrep(unitcell(t)) == Roly.graphrep(p)` are kept.

## Drawing tilings

[`render`](@ref) and [`polyformplot!`](@ref) draw the cell of a tiling together with fainter copies around it.
The keyword `copies` sets how many copies are drawn on either side of the cell by each of its motions, and `copyalpha` their opacity.
With `showlattice=true`, the lattice vectors are drawn as arrows from the center of the cell, or the axis of the screw as one arrow.

```@example tilings
using Roly, CairoMakie
CairoMakie.activate!(type = "png") # hide
polyominoes = BindingRules([1 1 1 1], SymmetricUnitSquare)
sheets = filter(t -> length(latticevectors(t)) == 2, tilings(polyominoes; maxsize=3))
render(sheets[end]; copies=2, showlattice=true)
```

A finite piece `Polyform(t, repeats)` is drawn like any other polyform.

## Finding a repeat in a polyform

[`findrepeat`](@ref) looks for a chain of particles in a polyform that can repeat without end, which shows that the rules are not bounded.

```jldoctest tilings
julia> p = polygen(rules; maxsize=4)[end];

julia> findrepeat(p)
Tiling{2}[n=1, rank=1]
```

If it returns `nothing`, the polyform may still belong to a structure that grows without bound.
Whether a set of rules is bounded is decided by [`isbounded`](@ref).
