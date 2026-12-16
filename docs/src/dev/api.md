# Internal API

```@meta
CurrentModule = Roly
```

This page documents the functions that the basic workflow does not need: the internals of poses, binding sites, polyhedra and polyforms, the tools behind the symmetry and boundedness analysis, meta-species, and file input and output.
Many of these names are public but not exported, and are called with the prefix `Roly.`.

## Poses

```@docs
dimension
numtype
posetype
rotationtype
sitetype
particletype
```

## Bonds and twists

How many distinct ways a partner may attach at a site, and which of them a given attachment is.
See [Orientation and twists](orientation.md).

```@docs
twistfreedom(::BindingSite)
twistfreedom(::BindingSite, ::BindingSite)
twist
standard_twist
BondTwist
bondtwists
distinctbondtwists
Contact
contact_pairing
```

## Polyhedra and graph encodings

See [Graph encodings and symmetry](encoding.md).

```@docs
corners
faces
facevertices
nfaces
nedges
facecentroid
facenormal
edgemidpoint
minedgelength
inradius
polyhedron
rotationgroup(::Polyhedron)
rotationgroup(::ParticleSpecies)
faceorbits
facesym
sitelabel
permutationgroup
stabilizerorders(::ParticleSpecies)
stabilizerorders(::Any, ::Any, ::Any)
dartencoding
```

### Rotation groups

```@docs
RotationGroup
Cyclic
Dihedral
Tetrahedral
Octahedral
Icosahedral
grouporder
```

## Meta-species

A [`Polyform`](@ref) wrapped as a species, so that assemblies can be built out of assemblies.

```@docs
MetaParticleSpecies
BindingRules(::MetaParticleSpecies)
BindingRules(::AbstractVector{<:MetaParticleSpecies})
polyform
inducedrules
recast
```

## Binding rules

```@docs
SpeciesSiteLoc
interactionmatrix
bonded_colors
bonded_sites
bonded_species
isinert
```

## Polyforms

```@docs
ParticleSiteLoc
canonbindingsite
canonbindingsites
exposedsites
opensites
cangrow
exposedsitelocs
opensitelocs
rotationgroup(::Polyform)
bondindex
interior_edges
exterior_edges
```

## Boundedness

See [Bounded and unbounded rules](growth.md).

```@docs
SnakeGraph
isacyclic
isconfined
```

## Saving and loading

See [Saving and loading](io.md).

```@docs
todict
fromdict
```
