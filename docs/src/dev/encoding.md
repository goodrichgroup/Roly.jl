# Graph encodings and symmetry

```@meta
CurrentModule = Roly
```

Roly.jl never compares polyforms geometrically.
Each particle species instead carries a vertex-labeled directed graph, and polyforms are compared through the graphs assembled from those of their particles.
This page describes the requirements on a species graph, the two standard constructions, and the tools for checking that a species is encoded correctly.

## Requirements

The graph `graphrep(ps)` of a species must have exactly the rotations of the particle as its automorphisms.
A rotation of the particle here means a proper rotation that carries the shape onto itself and every binding site onto a site of the same color.
If the graph had additional automorphisms, distinct polyforms could be identified with each other, and if it lacked some, a single polyform could be enumerated more than once.

The order of the automorphism group is the [`symmetrynumber`](@ref) of the species.
Each [`BindingSite`](@ref) owns a contiguous range of vertices, recorded in its field `vertices`.
A graph must keep the vertices of each site together, so that no automorphism carries part of one site onto part of another.

## Cycle encoding

The simplest construction, [`cycleencoding`](@ref), is a directed cycle with one vertex per site.
Its automorphisms are the cyclic shifts, so a directed `n`-cycle with uniform labels has the rotation group `C_n` of a regular polygon, and nonuniform labels reduce it to the shifts that preserve the labeling.
Since every finite group of rotations of the plane is cyclic, the cycle encoding covers every species in 2D.
It is also valid in 3D when every site admits a single twist and all labels are distinct, and not otherwise.

## Dart encoding

In 3D a single vertex per site is not enough, since a face with a rotational symmetry of its own, such as the square face of a cube, can bond in several orientations, and the graph has to record which.
[`dartencoding`](@ref) therefore assigns each face of a polyhedron one vertex per dart.
A dart is a directed edge of the face, one of the two traversals of a polyhedron edge.
The graph consists of a directed cycle through the darts of each face, following its counterclockwise boundary, together with edges joining each dart to its partner, the opposite traversal of the same edge in the adjacent face.
A face with `k` edges thus owns `k` vertices, and the whole graph has two vertices per edge of the polyhedron.
When two faces bond, the bond edges pair the darts of one face with those of the other, and the pairing records the relative turn of the two faces, that is, the twist of the bond.

### Every finite rotation group has a dart encoding

Whatever the shape of a species, its symmetry can be encoded as the dart encoding of one of the solids Roly.jl provides, provided its rotation group is finite.
The argument has three steps.

1. The finite subgroups of `SO(3)` are the cyclic groups `C_n`, the dihedral groups `D_n`, and the tetrahedral, octahedral and icosahedral groups `T`, `O` and `I`.
   [`RotationGroup`](@ref) names these five families and no others.
2. Each of them is the rotation group of a convex polyhedron that Roly.jl can construct: `C_n` of [`Pyramid`](@ref)`(n)`, `D_n` of [`Prism`](@ref)`(n)` and [`Antiprism`](@ref)`(n)`, and `T`, `O` and `I` of the Platonic solids.
3. The automorphism group of the dart encoding of a polyhedron is its rotation group.
   A rotation is determined by the image of a single dart, and no rotation other than the identity fixes a dart, so the group acts freely on the darts, and the graph records it exactly.

Vertex labels then select any subgroup.
[`dartencoding`](@ref) gives the darts of a face the label of that face, and the automorphisms that survive are those that preserve the labeling.
Distinct labels on all faces leave the trivial group, equal labels leave the full rotation group, and [`faceorbits`](@ref) gives the labeling for any group in between.
Encoding a custom species in 3D is therefore a matter of identifying the solid with the same rotation group, rather than of constructing a graph.

## Site labels and stabilizers

The labels of a species graph must be exactly the symmetry classes, or orbits, of its sites.
It is not sufficient for them to give the correct symmetry number, because the rest of the package interprets a shared label as the statement that a rotation carries one site onto the other.
[`siteorbits`](@ref) computes the orbits from the site poses, colors and site symmetries, and every built-in species derives its labels with it.

Besides its pose, color and vertices, a binding site records three quantities that determine how a partner attaches.

| Field | Meaning |
|:--|:--|
| `sitesym` | The order of the rotational symmetry of the site about its own normal, always 1 in 2D. [`facesym`](@ref) computes it for a face of a polyhedron. |
| `stab` | The order of the stabilizer of the site in the rotation group of the particle, computed by [`stabilizerorders`](@ref). |
| `locking` | Whether the site holds its partner in the orientation named by its frame, the default, or admits every orientation the shape permits. |

In 2D both `sitesym` and `stab` equal 1, so the five-argument constructor `BindingSite(pose, color, vertices, touching_tol, alignment_tol)` is correct.
In 3D a site on a single vertex still has `sitesym` equal to 1, but `stab` may exceed 1, since a rotation about the axis of a patch can carry the particle onto itself.
It is then computed with [`stabilizerorders`](@ref) and passed as `BindingSite(pose, color, vertices, tol, tol, sitesym, stab)`.
How these quantities determine the number of distinct bonds is the subject of [Orientation and twists](orientation.md).

## Rotation groups

The solids [`Tetrahedron`](@ref), [`Cube`](@ref), [`Octahedron`](@ref), [`Dodecahedron`](@ref), [`Icosahedron`](@ref), [`Pyramid`](@ref), [`Prism`](@ref) and [`Antiprism`](@ref) all return a [`Polyhedron`](@ref).
[`rotationgroup`](@ref) lists the rotations of a body as matrices, and [`grouporder`](@ref) gives the order of a named group.

```jldoctest encoding
julia> using Roly

julia> length(Roly.rotationgroup(Cube()))
24

julia> grouporder(Octahedral())
24

julia> grouporder(Dihedral(5))
10
```

The named groups are [`Cyclic`](@ref), [`Dihedral`](@ref), [`Tetrahedral`](@ref), [`Octahedral`](@ref) and [`Icosahedral`](@ref).

## Checking a species

[`permutationgroup`](@ref) lists, as permutations of the sites, the rotations that carry every site onto a site of the same label, and [`rotationgroup`](@ref) lists the same group as rotations.
The two are computed from the geometry, independently of the graph.
[`check_encoding`](@ref) compares the order of this group with the symmetry number of the graph, and with the labeling, and throws an error if they disagree.
Every built-in species calls it in its constructor, and a custom species whose labels are written by hand should do the same.
