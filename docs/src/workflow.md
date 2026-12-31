# Getting started

```@meta
CurrentModule = Roly
```

This page walks through the basic workflow of Roly.jl: defining binding rules, enumerating the polyforms they allow, storing and counting them, inspecting individual polyforms, saving them to files, and drawing them.

## Binding rules

A [`BindingRules`](@ref) object specifies an assembly system.
It holds a list of particle species, each a shape with numbered binding sites, together with the list of pairs of sites that are allowed to bond.
Each allowed bond is a row `[species_i site_i species_j site_j]` of a matrix, meaning that site `site_i` of species `species_i` may bind site `site_j` of species `species_j`.
Bonds are symmetric, so `[1 3 2 3]` and `[2 3 1 3]` describe the same bond.

```jldoctest workflow
julia> using Roly

julia> bonds = [1 3 2 3;
                2 2 3 2;
                2 1 4 1;
                3 1 4 1];

julia> rules = BindingRules(bonds, UnitTriangle)
2d BindingRules[n=4, k=4]
```

The display gives the dimension, the number of species `n` and the number of allowed bonds `k`.
When all species share one shape, a single species suffices as the second argument, and the number of species is read off the bond table.
Species of different shapes are passed as a vector, with one entry per species index used in `bonds`.

```jldoctest workflow
julia> mixed = BindingRules([1 1 2 1; 1 2 1 4], [UnitSquare, UnitTriangle])
2d BindingRules[n=2, k=2]
```

By default, two sites with no allowed bond also cannot touch, so a polyform in which they do is not valid.
With the keyword `allow_noninteracting=true` they may touch, and the contact forms no bond.
The following rules allow a chain of four squares, whose two ends touch without a bond if it is bent into a square.

```jldoctest workflow
julia> chain = [1 1 2 2; 2 1 3 2; 3 1 4 2];

julia> polycount(BindingRules(chain, UnitSquare))
PolyformCount[n=9, exact, maxsize=3, Complete]

julia> polycount(BindingRules(chain, UnitSquare; allow_noninteracting=true))
PolyformCount[n=10, exact, maxsize=4, Complete]
```

The additional polyform is the closed square.
Sites that cannot form any bond are drawn in gray, so the contact without a bond is the one between two gray sites.

```@setup workflow
using Roly, CairoMakie
CairoMakie.activate!(type = "png")
chain = [1 1 2 2; 2 1 3 2; 3 1 4 2]
```

```@example workflow
square = polygen(BindingRules(chain, UnitSquare; allow_noninteracting=true))[end]
render(square; figure=(; size=(300, 300)))
```

How the binding sites of a species are numbered, and which species Roly.jl provides, is described in [Particle species](species.md).

## Enumerating polyforms

[`polyenum`](@ref) traverses every polyform the rules allow.

```jldoctest workflow
julia> result = polyenum(rules)
PolyformCount[n=16, exact, maxsize=5, Complete]

julia> result.n, result.maxsize
(16, 5)
```

The result is a [`PolyformCount`](@ref).
Its field `n` is the number of polyforms visited, `maxsize` is the number of particles in the largest of them, and `status` records why the enumeration stopped.
The status is one of `Complete`, `MaxSizeReached`, `MaxPolysReached` and `Interrupted`.

The traversal can be limited in two ways.
The keyword `maxsize` restricts it to polyforms of at most that many particles, and `maxpolys` stops it after that many polyforms.

```jldoctest workflow
julia> polyenum(rules; maxsize=3)
PolyformCount[n=12, exact, maxsize=3, MaxSizeReached]
```

## Finite and infinite rule sets

A set of binding rules may allow infinitely many polyforms.
For instance, squares whose opposite edges bind each other form the square lattice, which grows without limit.
Before an enumeration without a size limit, Roly.jl therefore decides whether the rules are bounded and refuses to start if they are not.
The same test is available as [`isbounded`](@ref).

```jldoctest workflow
julia> isbounded(rules)
true

julia> lattice = BindingRules([1 2 1 4; 1 3 1 1], UnitSquare);

julia> isbounded(lattice)
false

julia> polyenum(lattice; maxsize=4)
PolyformCount[n=28, exact, maxsize=4, MaxSizeReached]
```

Whether a set of binding rules is bounded is undecidable in general, but the tests `isbounded` applies settle most practical cases.
A result of `true` or `false` is a proof.
When the tests are inconclusive, `isbounded` returns `missing`, and an enumeration of these rules requires a `maxsize`.
How the decision is made is explained in [Bounded and unbounded rules](dev/growth.md).

## Storing polyforms

[`polygen`](@ref) collects the polyforms in a vector, sorted by the number of particles.
It accepts the same keywords as `polyenum`.

```jldoctest workflow
julia> polys = polygen(rules);

julia> length(polys)
16

julia> nparticles.(polys)'
1×16 adjoint(::Vector{Int64}) with eltype Int64:
 1  1  1  1  2  2  2  2  3  3  3  3  4  4  4  5
```

## Inspecting a polyform

A [`Polyform`](@ref) records its particles, their poses and the bonds between them.
The most common questions about it have direct answers.

```jldoctest workflow
julia> p = polys[end];

julia> nparticles(p), nbonds(p)
(5, 4)

julia> composition(p)
8-element Vector{Int64}:
 1
 1
 1
 2
 1
 1
 1
 1
```

The composition vector counts the particles of each species, followed by the bonds of each bond type.
Its first [`nspecies`](@ref)`(rules)` entries are the species counts, here one particle each of species 1 to 3 and two of species 4.
The remaining entries count the bonds of each type, here one bond of each of the four types.
Bond types are identified by the colors of the two sites they join, and are ordered as in `Roly.bonded_colors(rules)`.
[`bonds`](@ref) lists the individual bonds as pairs of `(particle, site)` locations.

The symmetry number of a polyform is the number of rotations that carry it onto itself, matching the species and orientation of every particle.
It enters, for example, the rotational partition function of a rigid cluster.

```jldoctest workflow
julia> symmetrynumber(p)
1

julia> squares = polygen(BindingRules([1 1 1 1], SymmetricUnitSquare); maxsize=4);

julia> [symmetrynumber(q) for q in squares if nparticles(q) == 4]'
1×7 adjoint(::Vector{Int64}) with eltype Int64:
 2  4  2  1  1  2  1
```

The second example enumerates the seven tetrominoes, the polyforms of four squares joined edge to edge.
The square tetromino has symmetry number 4, the straight tetromino and the two skew tetrominoes have 2, and the remaining three have 1.
Mirror images count as distinct polyforms, since no rotation in the plane relates them.

## Counting polyforms

When only the number of polyforms is needed, [`polycount`](@ref) counts them without storing them.

```jldoctest workflow
julia> polycount(rules)
PolyformCount[n=16, exact, maxsize=5, Complete]
```

`polycount` enumerates exactly as long as the number of polyforms stays within the keyword `budget`, 5000 by default.
Beyond it, it switches to a statistical estimate.
The polyforms within the budget are counted exactly, and each larger polyform is kept with a fixed probability, so that the traversal explores a random subtree of the reverse-search tree.
Weighting each kept polyform by the inverse probability of reaching it gives an unbiased estimate of the total, in the spirit of Knuth's estimator for the size of a backtrack tree.
The estimate averages several independent trials and is reported with its standard error.
An unbounded rule set has infinitely many polyforms, so counting it requires a `maxsize`.

```@example workflow
using Roly
lattice = BindingRules([1 2 1 4; 1 3 1 1], UnitSquare)
polycount(lattice; maxsize=9)
```

The symbol `≈` and the error bar mark the count as an estimate.
Its field `exact` is `false`, and `err` holds the standard error.

## Imposing constraints

An enumeration can be restricted by a callback, passed as the first argument of `polyenum`.
The callback receives each polyform and its number of particles, and returns one of three signals.

- `ACCEPT` counts the polyform and continues the enumeration from it.
- `REJECT` skips the polyform together with every polyform grown from it.
- `BREAK` stops the enumeration.

For example, to enumerate only the polyforms with at most one particle of species 4:

```jldoctest workflow
julia> constraint(p, n) = composition(p)[4] <= 1 ? ACCEPT : REJECT;

julia> polyenum(constraint, rules).n
14
```

Since `REJECT` removes a polyform from the tree together with its descendants, a constraint has to be inherited by larger polyforms.
If a polyform violates it, every polyform obtained by adding particles to it must violate it too.
Upper bounds on species counts, as above, have this property, while lower bounds do not.
A condition without it can still be applied by accepting every polyform and filtering the results.

## Saving and loading

[`tofile`](@ref) writes a set of binding rules, a single polyform, or a vector of polyforms to a file, and [`fromfile`](@ref) reads it back.
A file with polyforms also contains their binding rules, so it can be read without access to the code that defined them.

```jldoctest workflow
julia> dir = mktempdir();

julia> rulesfile = tofile(joinpath(dir, "triangles.rly"), rules);

julia> polyenum(fromfile(rulesfile)).n
16

julia> polysfile = tofile(joinpath(dir, "polyforms.rly"), polys);

julia> loaded = fromfile(polysfile);

julia> length(loaded), composition(loaded[end]) == composition(polys[end])
(16, true)
```

All polyforms in a vector have to share one set of binding rules.
A polyform read from a file has the same particles and bonds as the one written, but not necessarily the same absolute position and orientation.

The file format follows the extension.
Files ending in `.rly` or `.toml` are written as TOML, a plain text format that can be read and edited by hand, and files ending in `.rlyb` or `.jld2` as JLD2, a binary format that is more compact for large numbers of polyforms.
Files with any other extension are written as TOML, and the keyword `format`, either `:toml` or `:jld2`, overrides the extension.
Writing and reading JLD2 files requires `using JLD2`.
Species defined outside Roly.jl can be saved only if they implement serialization, as described in [Saving and loading](dev/io.md) of the developer documentation, which also documents the file format.

## Visualization

Roly.jl draws polyforms through a [Makie](https://docs.makie.org) extension, which becomes active once a Makie backend is loaded.
[`render`](@ref) draws a polyform or a particle species into a new figure, with a 2D or 3D axis to match.

```@setup workflow
using CairoMakie
CairoMakie.activate!(type = "png")
```

```@example workflow
using CairoMakie
rules = BindingRules([1 3 2 3; 2 2 3 2; 2 1 4 1; 3 1 4 1], UnitTriangle)
render(polygen(rules)[end])
```

Rendering a species shows the colors of its binding sites and the directions they face.
With the keyword `bindingrules`, sites that no bond of the rules can use are drawn as inert.

```@example workflow
render(UnitTriangle; bindingrules=rules)
```

[`polyformplot!`](@ref)`(ax, p)` draws onto an existing axis, for example to arrange several polyforms in one figure.

```@example workflow
fig = Figure(size=(800, 200))
for (i, p) in enumerate(polygen(rules)[end-3:end])
    ax = Axis(fig[1, i]; aspect=DataAspect())
    hidedecorations!(ax)
    hidespines!(ax)
    polyformplot!(ax, p)
end
fig
```

Both functions accept keyword arguments that change how the particles are drawn, such as `strokewidth`, `alpha` or `sitecolor`, which are listed in the documentation of [`polyformplot!`](@ref).
[`render`](@ref) also passes the keyword arguments `figure` and `axis` to the Makie figure and axis it creates.

```@example workflow
render(polygen(rules)[end]; strokewidth=1, alpha=0.6, figure=(; size=(300, 300)))
```

CairoMakie suffices for 2D figures.
For 3D polyforms, use GLMakie or WGLMakie, since CairoMakie sorts primitives instead of testing their depth and leaves visible seams where faces meet.
