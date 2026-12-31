module Roly

using LinearAlgebra, StaticArrays, SparseArrays, Rotations, Statistics, Random
using Base.Iterators, DataStructures
using Graphs, NautyGraphs
using ReverseSearch
using TOML

# Geometry primitives
export Pose, dimension, translate, translate!
public numtype, posetype, rotationtype, sitetype, particletype
export Rotation, Angle2d, RotXYZ, RotMatrix3, rotation_angle, rotation_axis, SVector

# Binding sites
export BindingSite, color

# Bodies and their symmetry groups
export Polyhedron
export Tetrahedron, Cube, Octahedron, Dodecahedron, Icosahedron, Pyramid, Prism, Antiprism
export RotationGroup, Cyclic, Dihedral, Tetrahedral, Octahedral, Icosahedral, grouporder

# Particle species
export ParticleSpecies
public SpeciesAndPose
export nsites, bindingsite, bindingsites, graphrep, symmetrynumber

# Assembly system
export BindingRules, SpeciesSiteLoc, interactionmatrix
export ncolors, nspecies, nbonds, isinert, species
public bonded_colors, bonded_sites, bonded_species, sitesofcolor, speciesofcolor

# Polyforms
export AbstractPolyform, Polyform, ParticleSiteLoc, nparticles, bindingrules, composition, bonds
export exposedsites, opensites, exposedsitelocs, opensitelocs
export cangrow

# The graph a polyform carries, and the vertices it is written in, are an implementation detail:
# every one of these takes or yields bare graph vertices, whose numbering (canonical or original)
# a caller has to get right. Nothing exported does, so that hazard stops at the boundary.
public bondindex, interior_edges, exterior_edges, subpolyform
public canonbindingsite, canonbindingsites, rotationcenter

export bondtypes

# Files
export tofile, fromfile
public todict, fromdict

# Enumeration
export ACCEPT, REJECT, BREAK
export EnumerationStatus, Complete, MaxSizeReached, MaxPolysReached, Interrupted
export polyenum, polygen, polycount, PolyformCount, isbounded
export SnakeGraph, isacyclic, isconfined

# Tilings
export Tiling, tilings, tilingenum, latticevectors, unitcell, findrepeat

# Species
export PolygonParticleSpecies, UnitNgon, UnitTriangle, UnitSquare, UnitHexagon
export SymmetricUnitTriangle, SymmetricUnitSquare, SymmetricUnitHexagon
export PolyhedronParticleSpecies
export UnitTetrahedron, UnitCube, UnitOctahedron, UnitDodecahedron, UnitIcosahedron
export SymmetricUnitTetrahedron, SymmetricUnitCube, SymmetricUnitOctahedron
export SymmetricUnitDodecahedron, SymmetricUnitIcosahedron
export UnitPyramid, UnitPrism, UnitAntiprism
export PatchyParticleSpecies, PatchyDisk, PatchySphere
export MetaParticleSpecies, polyform, inducedrules, recast

# Public, but not exported: reach for these as `Roly.faces(p)`, or import them by name.
# They are stable API, but specific enough to a body, an encoding or a species that putting
# them in every user's namespace is not worth it.

# Polyhedron geometry
public corners, faces, facevertices, nfaces, nedges
public facecentroid, facecentroids, facenormal, facenormals, edgemidpoint
public inradius, minedgelength

# Graph encodings and the symmetry they record
public dartencoding, cycleencoding
public rotationgroup, faceorbits, facesym, siteorbits, stabilizerorders, sitelabel
public permutationgroup, check_encoding

# What a bond fixes about relative orientation
public contact_pairing, standard_twist, twistfreedom, twist, Contact, BondTwist, bondtwists, distinctbondtwists

# The `ParticleSpecies` interface, implemented rather than called
public isconvex, bounding_radius, could_contact, overlap
public sat_overlap, edgenormals, polyhedron

include("utils.jl")
include("pose.jl")
include("bindingsite.jl")
include("particlespecies.jl")
include("encoding.jl")
include("bindingrules.jl")
include("particle.jl")
include("polyform.jl")
include("enumeration.jl")
include("snakes.jl")
include("tiling.jl")

include("species/polygonparticlespecies.jl")
include("species/polyhedronparticlespecies.jl")
include("species/patchyparticlespecies.jl")
include("species/metaparticlespecies.jl")

include("io.jl")

export render, polyformplot, polyformplot!

"""
    render(p; hidedecorations=true, figure=(;), axis=(;), kwargs...)

Draw a [`Polyform`](@ref), [`Tiling`](@ref) or [`ParticleSpecies`](@ref) into a fresh figure, picking a 2D or 3D
axis to match its dimension, and return the figure. Provided by the Makie extension, so it needs a backend loaded.

3D output needs a backend with a depth buffer, GLMakie or WGLMakie. CairoMakie sorts
primitives instead of depth-testing them, so 3D polyforms show artifacts where faces meet.

# Keyword arguments

  - `hidedecorations`: hide the ticks, labels and grid of the axis.
  - `figure`: keyword arguments for the Makie `Figure`, for example `(; size=(300, 300))`.
  - `axis`: keyword arguments for the Makie `Axis` or `Axis3`.
  - `bindingrules`: binding rules of a bare species. Sites that no bond of the rules can use are drawn as inert.
  - `pose`: [`Pose`](@ref) applied to everything drawn.
  - `speciesindex`: index that selects the color palette of a bare species. By default it is looked up in
    `bindingrules`, and is 1 without rules.
  - `sitecolor`: function `(speciesindex, siteindex) -> color` that sets the color of every site.
  - `alpha`: factor between 0 and 1 that scales the opacity of everything drawn.
  - `strokewidth`, `strokecolor`: width and color of the outlines of 2D particles.
  - `cornerradius`: radius of the rounded corners of polygon particles.
  - `thickness`: width of the colored band along each edge of a polygon particle.
  - `siteradius`: radius of the patches of patchy particles.
  - `border`: fraction of each face of a polyhedron particle that is covered by its darker rim.
  - `interiorcolor`: color of the sites of a meta-particle that are bonded inside the polyform it wraps.
  - `copies`: number of translated copies of the cell of a tiling on either side of it along each lattice vector, 1 by
    default, or one number per lattice vector.
  - `copyalpha`: factor between 0 and 1 that scales the opacity of these copies, 0.4 by default.
  - `showlattice`: whether to draw the lattice vectors of a tiling as arrows from the center of the cell, `false` by
    default.

A keyword argument that is not given keeps the default of each species, and one that does not apply to the species
being drawn is ignored.
"""
function render end

"""
    polyformplot(p; kwargs...)

Makie recipe behind [`render`](@ref), drawing a polyform, tiling or species into a new axis.
Provided by the Makie extension.

# Keyword arguments

  - `bindingrules`: binding rules of a bare species. Sites that no bond of the rules can use are drawn as inert.
  - `pose`: [`Pose`](@ref) applied to everything drawn.
  - `speciesindex`: index that selects the color palette of a bare species. By default it is looked up in
    `bindingrules`, and is 1 without rules.
  - `sitecolor`: function `(speciesindex, siteindex) -> color` that sets the color of every site.
  - `alpha`: factor between 0 and 1 that scales the opacity of everything drawn.
  - `strokewidth`, `strokecolor`: width and color of the outlines of 2D particles.
  - `cornerradius`: radius of the rounded corners of polygon particles.
  - `thickness`: width of the colored band along each edge of a polygon particle.
  - `siteradius`: radius of the patches of patchy particles.
  - `border`: fraction of each face of a polyhedron particle that is covered by its darker rim.
  - `interiorcolor`: color of the sites of a meta-particle that are bonded inside the polyform it wraps.
  - `copies`: number of translated copies of the cell of a tiling on either side of it along each lattice vector, 1 by
    default, or one number per lattice vector.
  - `copyalpha`: factor between 0 and 1 that scales the opacity of these copies, 0.4 by default.
  - `showlattice`: whether to draw the lattice vectors of a tiling as arrows from the center of the cell, `false` by
    default.

A keyword argument that is not given keeps the default of each species, and one that does not apply to the species
being drawn is ignored.
"""
function polyformplot end

"""
    polyformplot!(ax, p; kwargs...)

Draw a polyform, tiling or species onto an axis you already have, the mutating form of
[`polyformplot`](@ref). Provided by the Makie extension.

# Keyword arguments

  - `bindingrules`: binding rules of a bare species. Sites that no bond of the rules can use are drawn as inert.
  - `pose`: [`Pose`](@ref) applied to everything drawn.
  - `speciesindex`: index that selects the color palette of a bare species. By default it is looked up in
    `bindingrules`, and is 1 without rules.
  - `sitecolor`: function `(speciesindex, siteindex) -> color` that sets the color of every site.
  - `alpha`: factor between 0 and 1 that scales the opacity of everything drawn.
  - `strokewidth`, `strokecolor`: width and color of the outlines of 2D particles.
  - `cornerradius`: radius of the rounded corners of polygon particles.
  - `thickness`: width of the colored band along each edge of a polygon particle.
  - `siteradius`: radius of the patches of patchy particles.
  - `border`: fraction of each face of a polyhedron particle that is covered by its darker rim.
  - `interiorcolor`: color of the sites of a meta-particle that are bonded inside the polyform it wraps.
  - `copies`: number of translated copies of the cell of a tiling on either side of it along each lattice vector, 1 by
    default, or one number per lattice vector.
  - `copyalpha`: factor between 0 and 1 that scales the opacity of these copies, 0.4 by default.
  - `showlattice`: whether to draw the lattice vectors of a tiling as arrows from the center of the cell, `false` by
    default.

A keyword argument that is not given keeps the default of each species, and one that does not apply to the species
being drawn is ignored.
"""
function polyformplot! end

end
