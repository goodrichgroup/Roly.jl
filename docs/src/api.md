# API reference

```@meta
CurrentModule = Roly
```

This page documents the functions of the basic workflow and the particle species interface.
The remaining functions are documented in the [internal API](dev/api.md).

## Binding rules

```@docs
BindingRules
nspecies
species
nbonds
ncolors
```

## Enumeration

```@docs
polyenum
polygen
polycount
PolyformCount
EnumerationStatus
isbounded
```

An enumeration reports why it stopped as an [`EnumerationStatus`](@ref), one of `Complete`, `MaxSizeReached`, `MaxPolysReached` and `Interrupted`.
A callback returns `ACCEPT`, `REJECT` or `BREAK`, as described in [Imposing constraints](workflow.md#Imposing-constraints).

## Polyforms

```@docs
AbstractPolyform
Polyform
nparticles
composition
symmetrynumber
bonds
bondtypes
bindingrules
```

## Tilings

```@docs
Tiling
Tiling(::Polyform, ::Any)
tilings
tilingenum
motions
latticevectors
symmetrynumber(::Tiling)
bonds(::Tiling)
unitcell
Polyform(::Tiling, ::Any)
findrepeat
```

## Particle species

```@docs
ParticleSpecies
setcolors!
```

### Polygons

```@docs
PolygonParticleSpecies
UnitNgon
UnitTriangle
UnitSquare
UnitHexagon
SymmetricUnitTriangle
SymmetricUnitSquare
SymmetricUnitHexagon
```

### Polyhedra

```@docs
PolyhedronParticleSpecies
Polyhedron
Tetrahedron
Cube
Octahedron
Dodecahedron
Icosahedron
Pyramid
Prism
Antiprism
UnitTetrahedron
UnitCube
UnitOctahedron
UnitDodecahedron
UnitIcosahedron
SymmetricUnitTetrahedron
SymmetricUnitCube
SymmetricUnitOctahedron
SymmetricUnitDodecahedron
SymmetricUnitIcosahedron
UnitPyramid
UnitPrism
UnitAntiprism
```

### Patchy particles

```@docs
PatchyParticleSpecies
PatchyDisk
PatchySphere
```

### Species interface

The methods a new species implements, and the functions that help implement them.
See [Defining a new species](species.md#Defining-a-new-species).

```@docs
graphrep
nsites
bindingsite
bindingsites
bounding_radius
overlap
isconvex
could_contact
SpeciesAndPose
BindingSite
color
Pose
cycleencoding
siteorbits
check_encoding
sat_overlap
edgenormals
```

## Visualization

These functions are provided by the Makie extension, which requires a Makie backend to be loaded.

```@docs
render
polyformplot
polyformplot!
```

## Saving and loading

```@docs
tofile
fromfile
```
