# Particle species

```@meta
CurrentModule = Roly
```

A particle species is a rigid shape together with a set of binding sites on its surface.
Each binding site has a position, an outward normal, and an integer color.
The colors are what binding rules refer to: two sites can bond only if the bond table pairs them, and sites of the same color on one species are interchangeable.
Together with the geometry, the coloring also determines the symmetry of a species, that is, which rotations carry the particle onto itself with every site landing on a site of the same color.

Every species is a subtype of [`ParticleSpecies`](@ref)`{D,B}`, where `D` is the spatial dimension and `B` the type of its binding sites.

## Built-in species

Roly.jl provides three families of species: polygons in 2D, polyhedra in 3D, and patchy disks and spheres in either dimension.
The table summarizes them and their constructors.
Arguments in brackets are optional, `a` is an edge length and `r` a radius, both 1 by default.

| Species | Dimension | Binding sites | Constructor |
|:--|:--|:--|:--|
| [`PolygonParticleSpecies`](@ref) | 2 | one per edge | `PolygonParticleSpecies(n[, a])` for a regular `n`-gon, `PolygonParticleSpecies(corners)` for any convex polygon |
| [`UnitNgon`](@ref) | 2 | one per edge | `UnitNgon(n[, a])`, a regular `n`-gon |
| [`UnitTriangle`](@ref), [`UnitSquare`](@ref), [`UnitHexagon`](@ref) | 2 | one per edge, all colors distinct | constants |
| [`SymmetricUnitTriangle`](@ref), [`SymmetricUnitSquare`](@ref), [`SymmetricUnitHexagon`](@ref) | 2 | one per edge, all of one color | constants |
| [`PolyhedronParticleSpecies`](@ref) | 3 | one per face | `PolyhedronParticleSpecies(p)` for a [`Polyhedron`](@ref) `p` |
| [`UnitTetrahedron`](@ref), [`UnitCube`](@ref), [`UnitOctahedron`](@ref), [`UnitDodecahedron`](@ref), [`UnitIcosahedron`](@ref) | 3 | one per face, all colors distinct | constants |
| [`SymmetricUnitTetrahedron`](@ref), [`SymmetricUnitCube`](@ref), [`SymmetricUnitOctahedron`](@ref), [`SymmetricUnitDodecahedron`](@ref), [`SymmetricUnitIcosahedron`](@ref) | 3 | one per face, all of one color | constants |
| [`UnitPyramid`](@ref), [`UnitPrism`](@ref), [`UnitAntiprism`](@ref) | 3 | one per face | `UnitPrism(n[, a]; h=a)` over a regular `n`-gon, and likewise for the others (the antiprism takes no height) |
| [`PatchyDisk`](@ref) | 2 | at given angles on the rim | `PatchyDisk(angles[, r])` |
| [`PatchySphere`](@ref) | 3 | one in the direction of each face of a polyhedron | `PatchySphere(p[, r])` for a [`Polyhedron`](@ref) `p` |

Every constructor accepts the keyword `colors`, with one color per binding site, which defaults to a distinct color for every site.
The constants are instances built with the default arguments and the coloring given in the table.
The 3D constructors `PolyhedronParticleSpecies`, `UnitPyramid`, `UnitPrism`, `UnitAntiprism` and `PatchySphere` additionally accept the keywords `locking` and `twists`, which are described under [Colors and symmetry](#Colors-and-symmetry).

### Polygons

A polygon carries one binding site at the midpoint of each edge, facing outward.
On a regular polygon built with `PolygonParticleSpecies(n)` or `UnitNgon(n)` the sites are numbered clockwise, starting from the bottom edge.
On a polygon built from its corners, site `i` sits on the edge from `corners[i]` to `corners[i+1]`.
The corners are given in order around the polygon, in either direction, and the origin has to lie inside it.

```julia
pentagon = UnitNgon(5)
rhombus = PolygonParticleSpecies([SVector(1.0, 0.0), SVector(0.0, 0.6), SVector(-1.0, 0.0), SVector(0.0, -0.6)])
striped = PolygonParticleSpecies(4; colors=[1, 2, 1, 2])
```

### Polyhedra

A polyhedron carries one binding site at the centroid of each face.
It is built from a [`Polyhedron`](@ref), which is either one of the named solids or an arbitrary convex solid given by its corners.

| Solid | Constructor |
|:--|:--|
| Platonic solids | [`Tetrahedron`](@ref)`([a])`, [`Cube`](@ref)`([a])`, [`Octahedron`](@ref)`([a])`, [`Dodecahedron`](@ref)`([a])`, [`Icosahedron`](@ref)`([a])` |
| Pyramid, prism and antiprism over a regular `n`-gon | [`Pyramid`](@ref)`(n[, a]; h=a)`, [`Prism`](@ref)`(n[, a]; h=a)`, [`Antiprism`](@ref)`(n[, a])` |
| Any convex polyhedron | [`Polyhedron`](@ref)`(corners)` |

```julia
cube = PolyhedronParticleSpecies(Cube())                     # built like UnitCube
column = UnitPrism(6; h=2.0)                                 # a hexagonal prism of height 2
box = PolyhedronParticleSpecies(Polyhedron([SVector(x, y, z) for x in (-1.0, 1.0)
                                                             for y in (-2.0, 2.0)
                                                             for z in (-3.0, 3.0)]))
```

Faces are stored in no particular order, so the site numbering of a polyhedron is best inspected by rendering it, or by selecting faces through their normals, as in the example under [Colors and symmetry](#Colors-and-symmetry).

### Patchy particles

A patchy particle is a disk or sphere with binding sites, or patches, at chosen points of its surface.
`PatchyDisk(angles)` places one patch at each angle, in radians counterclockwise from the x axis, on the rim of a disk.
`PatchySphere(p)` places one patch in the direction of each face of the polyhedron `p`, so that the arrangement of the patches has the rotational symmetry of `p`.

```julia
rod = PatchyDisk([0, π])                                     # two patches on opposite sides
tetrapod = PatchySphere(Tetrahedron(); colors=fill(1, 4))    # four equivalent patches
```

### Mixing species

Species of different shapes can be combined in one set of binding rules, provided they have the same dimension.
They are passed to [`BindingRules`](@ref) as a vector with one entry per species index, as in [Getting started](workflow.md#Binding-rules).

```julia
rules = BindingRules([1 1 2 1; 1 2 1 4], [UnitSquare, UnitTriangle])
```

## Colors and symmetry

Every species constructor accepts the keyword `colors`, with one color per binding site.
The symmetry of the resulting species follows from the coloring and the geometry, and Roly.jl derives it.
[`symmetrynumber`](@ref) reports the number of rotations that carry the particle onto itself.

```jldoctest species
julia> using Roly

julia> symmetrynumber(PolyhedronParticleSpecies(Cube()))                    # every face distinct
1

julia> symmetrynumber(PolyhedronParticleSpecies(Cube(); colors=fill(1, 6)))  # all faces alike
24

julia> caps = [abs(Roly.facenormal(Cube(), i)[3]) > 0.5 ? 2 : 1 for i in 1:6];

julia> symmetrynumber(PolyhedronParticleSpecies(Cube(); colors=caps))       # top and bottom apart from the sides
8
```

With all faces colored alike, the cube retains its full rotation group, of order 24.
Distinguishing the top and bottom faces from the four sides leaves the eight rotations that preserve the vertical axis, the dihedral group `D_4`.

Rendering a species is the quickest way to check its coloring and the directions its sites face.

```julia
render(PolyhedronParticleSpecies(Prism(3); colors=[1, 2, 2, 2, 1]))
```

Polyhedra and patchy spheres take two further keywords, `locking` and `twists`.
They do not change which bonds exist, but what a bond fixes about the relative orientation of the two particles it joins.
They matter only for faces that have a rotational symmetry of their own, such as the square faces of a cube, and are described in [Orientation and twists](dev/orientation.md).

## Defining a new species

A shape that none of the built-in species covers is added by defining a new subtype of `ParticleSpecies` and implementing a small interface.

### The interface

A species must implement the following methods.

| Method | Purpose |
|:--|:--|
| `graphrep(ps)` | The directed graph that encodes the symmetry of the species, described below. |
| `nsites(ps)` | The number of binding sites. |
| `bindingsite(ps, i)` | The `i`th [`BindingSite`](@ref). |
| `bounding_radius(ps)` | The radius of a sphere about the origin of the particle frame that encloses the particle. |
| `overlap(p1::SpeciesAndPose, p2::SpeciesAndPose)` | Whether two particles at the given poses overlap. |
| `Base.copy(ps)` | A deep copy. [`BindingRules`](@ref) copies each species in order to assign its colors. |

The following methods have defaults that a species may override.

| Method | Default |
|:--|:--|
| `isconvex(ps)` | `false`. Returning `true` for a convex shape speeds up the overlap test. |
| `could_contact(p1, p2)` | A comparison of bounding spheres. A species can override it with a tighter test. |
| `symmetrynumber(ps)` | The order of the automorphism group of `graphrep(ps)`, computed with nauty. |

### The graph representation

Roly.jl detects isomorphic polyforms by canonical labeling of graphs, and each species contributes a directed graph that records how its binding sites are related, independently of their geometry.
Every automorphism of this graph must correspond to a rotation of the particle, and every rotation of the particle to an automorphism.
The vertex labels of the graph carry the symmetry classes of the sites, so that rotations which would carry a site onto a site of a different color are excluded.

In 2D the standard choice is a directed cycle with one vertex per site, which [`cycleencoding`](@ref) constructs.
Roly.jl represents species and polyforms by sparse graphs (`SpNautyDiGraph`).
If `graphrep(ps)` returns a dense graph (`NautyDiGraph`), Roly.jl converts it when it creates a polyform.
The labels are best derived with [`siteorbits`](@ref), which places two sites in the same class exactly when a rotation of the shape carries one onto the other and the two have the same color.
Each [`BindingSite`](@ref) records the graph vertices it owns, so a site on vertex `i` is constructed as `BindingSite(pose, color, i:i, ...)`.
Species in 3D, whose faces can bond in several orientations, need a richer graph in which a site owns several vertices.
The [developer documentation](dev/encoding.md) describes this encoding and shows that it exists for every finite rotation group.

### Example: a rectangle

As an example, consider a rectangle with unequal sides and a binding site at the midpoint of each edge.
It exercises the whole interface without requiring special geometry.

```julia
using Roly
using Roly: BindingSite, ParticleSpecies, SpeciesAndPose
import Roly: graphrep, nsites, bindingsite, bounding_radius, isconvex, overlap
using NautyGraphs
using StaticArrays, LinearAlgebra, Rotations
```

The struct holds what Roly.jl needs, the graph and the binding sites, together with the geometry of the shape.
The type parameters `{2,B}` declare the species two-dimensional and let Roly.jl infer the pose type from the binding sites.

```julia
struct Rectangle{F,B<:BindingSite} <: ParticleSpecies{2,B}
    g::SpNautyDiGraph
    sites::Vector{B}
    corners::Vector{SVector{2,F}}
    width::F
    height::F
    skin::F
end
```

The constructor places one outward-facing site at each edge midpoint, derives the site labels from the geometry and colors, and builds the graph.
The field `skin` is a small tolerance for distance comparisons, so that sites which should touch are recognized as touching despite rounding errors.

```julia
function Rectangle(width::Real, height::Real; colors=1:4)
    F = float(promote_type(typeof(width), typeof(height)))
    w, h = F(width), F(height)
    tol = sqrt(eps(F)) * max(w, h)

    # site poses, ordered clockwise: right, bottom, left, top
    poses = [
        Pose(SVector{2,F}(w / 2, 0), Angle2d{F}(0)),
        Pose(SVector{2,F}(0, -h / 2), Angle2d{F}(-F(π) / 2)),
        Pose(SVector{2,F}(-w / 2, 0), Angle2d{F}(F(π))),
        Pose(SVector{2,F}(0, h / 2), Angle2d{F}(F(π) / 2)),
    ]
    # a site in 2D has no rotational symmetry of its own, so every site symmetry is 1
    labels = siteorbits(poses, ones(Int, 4), collect(colors))
    g, ranges = cycleencoding(4; labels)
    sites = [BindingSite(poses[i], colors[i], ranges[i], tol, tol) for i in 1:4]

    corners = [SVector{2,F}(w / 2, h / 2), SVector{2,F}(w / 2, -h / 2),
               SVector{2,F}(-w / 2, -h / 2), SVector{2,F}(-w / 2, h / 2)]
    return Rectangle{F,eltype(sites)}(g, sites, corners, w, h, tol)
end
```

For this rectangle, `siteorbits` returns the labels `[1, 2, 1, 2]` even when all four colors are equal, since a half turn exchanges opposite edges but no rotation exchanges adjacent ones.
For a square with a single color it returns `[1, 1, 1, 1]`.
Labels written by hand should be checked with [`check_encoding`](@ref) in the constructor.
It requires the labels to be exactly the symmetry classes of the sites, not merely fine enough to give the correct symmetry number, because the rest of the package interprets a shared label as the statement that a rotation carries one site onto the other.

Most interface methods read the struct.

```julia
graphrep(ps::Rectangle) = ps.g
nsites(ps::Rectangle) = length(ps.sites)
bindingsite(ps::Rectangle, i::Integer) = ps.sites[i]
bounding_radius(ps::Rectangle) = sqrt(ps.width^2 + ps.height^2) / 2
isconvex(::Rectangle) = true

function Base.copy(ps::Rectangle)
    return typeof(ps)(copy(ps.g), copy(ps.sites), copy(ps.corners), ps.width, ps.height, ps.skin)
end
```

[`setcolors!`](@ref) needs no method of its own.
The generic method finds the sites in the field `sites`, assigns the new colors, and derives the labels and stabilizers anew.
A species that stores its sites elsewhere has to define it.

The overlap test of two convex shapes follows from the separating axis theorem.
Two convex bodies are disjoint exactly when their projections onto some axis are disjoint, and a finite set of candidate axes suffices: the edge normals of both polygons in 2D, and in 3D the face normals of both solids together with the cross products of their edge directions.
[`sat_overlap`](@ref) performs the test for a given set of axes, which need be neither normalized nor nonzero.

```julia
function overlap(p1::SpeciesAndPose{<:Rectangle}, p2::SpeciesAndPose{<:Rectangle}; kwargs...)
    s1, pose1 = p1
    s2, pose2 = p2
    axes = Iterators.flatten((edgenormals(s1.corners, pose1), edgenormals(s2.corners, pose2)))
    return sat_overlap(axes, s1.corners, pose1, s2.corners, pose2, s1.skin + s2.skin)
end
```

The rectangle now behaves like any built-in species.

```julia
rect = Rectangle(2.0, 1.0)
bonds = [1 1 1 3;  # right edge binds left edge
         1 2 1 4]  # bottom edge binds top edge
rules = BindingRules(bonds, rect)
polys = polygen(rules; maxsize=6)
```

A species that should be saved to files additionally defines `todict` and `fromdict`, as described in [Saving and loading](dev/io.md).
