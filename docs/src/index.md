# Roly.jl

```@meta
CurrentModule = Roly
```

![Roly.jl banner](assets/banner.svg)

Roly.jl (Reverse Search Polyform Enumerator) is a Julia package for the exhaustive enumeration of polyforms.
A polyform is a connected aggregate of rigid building blocks, in which neighboring particles are joined at binding sites on their surfaces.
Polyominoes (unit squares joined edge to edge), polyiamonds (equilateral triangles) and polycubes are the classic examples.
Roly.jl generalizes these in two ways.
First, the building blocks may have any shape, in two or three dimensions: polygons, polyhedra, disks and spheres with patches, or shapes defined by the user.
Second, a set of binding rules specifies which binding sites may bond to which, so that the enumeration is restricted to the structures a given design allows.
Two polyforms are regarded as the same when a rotation and translation carries one onto the other, matching the species of every particle and every bond.

Roly.jl enumerates polyforms by reverse search.
Every polyform has a unique parent, obtained by removing one particle chosen by a canonical ordering, and the parent relation organizes all polyforms into a tree.
A depth-first traversal of this tree visits every polyform exactly once, without comparing it against the polyforms found before, so that the memory required grows with the size of the largest polyform rather than with the number of polyforms.
Isomorphism is decided by canonical graph labeling with [nauty](https://pallini.di.uniroma1.it/).

With Roly.jl you can

- enumerate every polyform a set of binding rules allows, optionally up to a maximum size or subject to constraints,
- generate and store these polyforms for further analysis,
- count them exactly, or estimate their number when exhaustive enumeration is too expensive,
- determine whether a set of binding rules allows finitely or infinitely many polyforms,
- inspect the composition and symmetry number of a polyform, save it to a file, and render it with Makie.

Roly.jl is under active development, and breaking changes can occur between releases.

## Installation

Roly.jl is not yet registered.
To install it, enter Pkg mode in the Julia REPL by pressing `]`, and run

```
pkg> add https://github.com/goodrichgroup/Roly.jl
```

Because of its dependencies, Roly.jl currently does not work on Windows.

## A first example

An enumeration starts from a [`BindingRules`](@ref) object, which combines a list of particle species with the bonds allowed between their binding sites.
Each bond is written as a row `[species_i site_i species_j site_j]`.
For example, `[1 3 2 3]` allows site 3 of species 1 to bind site 3 of species 2.
The following rules describe four species of equilateral triangles.

```jldoctest index
julia> using Roly

julia> bonds = [1 3 2 3;
                2 2 3 2;
                2 1 4 1;
                3 1 4 1];

julia> rules = BindingRules(bonds, UnitTriangle)
2d BindingRules[n=4, k=4]
```

[`polyenum`](@ref) traverses every polyform these rules allow and returns with information about the polyform ensemble.

```jldoctest index
julia> polyenum(rules)
PolyformCount[n=16, exact, maxsize=5, Complete]
```

The rules allow 16 polyforms, the largest of which has 5 particles.
[`polygen`](@ref) returns the polyforms themselves, sorted by size, and [`polycount`](@ref) counts them without storing them, switching to a statistical estimate when the number is too large to enumerate exactly.
It is possible to provide a callback to restrict the enumeration or immediately process the enumerated structures.
For example, here we define a callback to limit the enumeration to polyforms with at most one particle of species 4.

```jldoctest index
julia> polys = polygen(rules);

julia> length(polys)
16

julia> polyenum((p, n) -> composition(p)[4] <= 1 ? ACCEPT : REJECT, rules).n
14
```

With a Makie backend loaded, you can use [`render`](@ref) to render a polyform.

```@setup index
using CairoMakie
CairoMakie.activate!(type = "png")
```

```@example index
using Roly, CairoMakie
rules = BindingRules([1 3 2 3; 2 2 3 2; 2 1 4 1; 3 1 4 1], UnitTriangle)
render(polygen(rules)[end])
```

## Contents

The user guide covers the use of the package.

- [Getting started](workflow.md) introduces binding rules and the enumeration, generation, counting, inspection, saving and visualization of polyforms.
- [Particle species](species.md) summarizes the built-in particle species and their constructors, describes how the coloring of binding sites determines symmetry, and shows how to define a new species.
- [API reference](api.md) documents the functions used in this workflow.

The [developer documentation](dev/index.md) explains how Roly.jl works internally: the reverse search, the graph encoding of particle symmetry, bond orientation and twists, the decision of boundedness, and import/export file formats.

## Citation

If you use Roly.jl in your work, please cite

> M. C. Hübl and C. P. Goodrich, Accessing Semiaddressable Self-Assembly with Efficient Structure Enumeration, [Phys. Rev. Lett. 134, 058204 (2025)](https://doi.org/10.1103/physrevlett.134.058204).

```
@article{roly2025,
    year = {2025},
    title = {{Accessing Semiaddressable Self-Assembly with Efficient Structure Enumeration}},
    author = {Hübl, Maximilian C. and Goodrich, Carl P.},
    journal = {Physical Review Letters},
    doi = {10.1103/physrevlett.134.058204},
    pages = {058204},
    number = {5},
    volume = {134}
}
```
