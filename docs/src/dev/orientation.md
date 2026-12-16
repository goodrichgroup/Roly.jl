# Orientation and twists

```@meta
CurrentModule = Roly
```

A bond fixes which two binding sites touch, and with them the position of the partner particle and the direction of its site normal.
What remains is a rotation of the partner about the bond axis.
On a particle without symmetry the site frames fix this rotation completely, but a site with a rotational symmetry of its own, such as the square face of a cube, can meet its partner in several orientations.
Each of these is a twist of the bond.
In 2D every bond has exactly one twist, so this page concerns species in 3D whose faces are symmetric.

## The frame of a site

The pose of a binding site gives its position, its outward normal, which is the local x axis of the pose, and a twist reference, the remaining freedom of the frame.
For a face of a polyhedron, the twist reference is the convention that the local z axis points at the midpoint of the first edge of the face.
It is therefore a choice of the corner at which the corner list of the face begins.

Faces that a rotation of the particle relates start their corner lists at corresponding corners, so that a bond has the same meaning at each of them.
Roly.jl arranges this when a species is constructed, using the rotations that preserve the coloring.

## Three quantities per site

| Quantity | Meaning | Square face of a triangular prism |
|:--|:--|:--|
| `degree` | The number of graph vertices the site owns under [`dartencoding`](@ref) | 4 |
| `sitesym` | The order of the rotational symmetry of the face about its normal | 4 |
| `stab` | The order of the stabilizer of the site in the rotation group of the particle | 2 |

Each of these divides the one before it, and for a face of a cube all three are equal.
[`facesym`](@ref) computes `sitesym` from the face, and [`stabilizerorders`](@ref) computes `stab` from the particle.

## The number of distinct twists

A bond leaves the partner free to turn about the bond axis, and two turns describe the same structure when a rotation of the particle relates them.
The number of distinct bonds between two sites therefore follows from the symmetries of the particles.
Let `q` denote the twist freedom of a single site, [`twistfreedom`](@ref), which equals `stab` for a locking site and `sitesym` otherwise.
Then

```
ntwists = lcm(q₁, q₂)
ndistinct = ntwists / stab₂
```

Here `ntwists` is the two-argument [`twistfreedom`](@ref), the number of turns the bond admits, and `ndistinct` is the number of those that give different structures, with `stab₂` the stabilizer order of the site being attached.
A particle without symmetry has a single twist per bond.
[`twist`](@ref) reports the twist in which two bonded sites are, as a [`BondTwist`](@ref).

## Controlling the twist

[`PolyhedronParticleSpecies`](@ref) and [`PatchySphere`](@ref) take two keywords that control the twist, each either one value for the whole species or one value per face.

The keyword `locking` decides whether a site fixes the orientation of its partner.
With the default `locking=true`, a site holds its partner in the orientation that its frame names.
With `locking=false`, it admits every orientation the shape of the face allows.
For example, a triangular prism whose square faces are not locking forms both the flat and the out-of-plane lattice, while with locking faces it forms the flat lattice only.

The keyword `twists` turns the frame of a site about its normal, by an angle in radians, and thereby selects which orientation a bond means.
Turning both faces of a bond by the same angle turns the partner by twice that angle.
Turning one face of a symmetry orbit differently from the others splits the orbit and lowers the symmetry number, while turning a whole orbit leaves the symmetry unchanged.

On a symmetric particle the twists come as a set, since a rotation of the particle relates them.
To allow all of them, use `locking=false`.
To single one out, give the faces different colors.
