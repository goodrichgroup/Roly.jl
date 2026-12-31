module MakieExt

using Roly
using Makie
using LinearAlgebra: I, cross, dot, norm, normalize, pinv
import Roly: species, bindingrules, polyformplot, polyformplot!, render
import Roly: Pose, latticevectors
import Roly: corners, faces, facevertices, nfaces, facecentroid, facenormal, polyhedron, bounding_radius

@recipe PolyformPlot (poly,) begin
    "Binding rules of a bare species. Sites that no bond of the rules can use are drawn as inert."
    bindingrules = nothing
    "Pose applied to everything drawn."
    pose = nothing
    "Index that selects the color palette of a bare species. By default it is looked up in `bindingrules`, and is 1 without rules."
    speciesindex = nothing
    "Function `(speciesindex, siteindex) -> color` that sets the color of every site."
    sitecolor = nothing
    "Factor between 0 and 1 that scales the opacity of everything drawn."
    alpha = nothing
    "Width of the outlines of 2D particles."
    strokewidth = nothing
    "Color of the outlines of 2D particles."
    strokecolor = nothing
    "Radius of the rounded corners of polygon particles."
    cornerradius = nothing
    "Width of the colored band along each edge of a polygon particle."
    thickness = nothing
    "Radius of the patches of patchy particles."
    siteradius = nothing
    "Fraction of each face of a polyhedron particle that is covered by its darker rim."
    border = nothing
    "Color of the sites of a meta-particle that are bonded inside the polyform it wraps."
    interiorcolor = nothing
    "Number of copies of the cell of a tiling on either side of it by each of its motions, or one number per motion."
    copies = 1
    "Factor between 0 and 1 that scales the opacity of the copies of the cell of a tiling."
    copyalpha = 0.4
    "Whether to draw the lattice vectors of a tiling, or the axis of its screw, as arrows from the center of the cell."
    showlattice = false
    Makie.mixin_generic_plot_attributes()...
end

const STYLE_ATTRIBUTES = (:sitecolor, :alpha, :strokewidth, :strokecolor, :cornerradius, :thickness, :siteradius,
                          :border, :interiorcolor)

"""
    _style(p::PolyformPlot, names=STYLE_ATTRIBUTES)

Return the attributes `names` of `p` that are set, as keyword arguments for the species methods.
An attribute left at `nothing` is omitted, so that each species keeps its own default.
"""
function _style(p::PolyformPlot, names=STYLE_ATTRIBUTES)
    return (; (name => getproperty(p, name)[] for name in names if !isnothing(getproperty(p, name)[]))...)
end

function Makie.plot!(p::PolyformPlot{<:Tuple{<:Polyform}})
    plot_polyform!(p, p.poly[], p.pose[]; _style(p)...)
    return p
end
function Makie.plot!(p::PolyformPlot{<:Tuple{<:ParticleSpecies}})
    # With no pose given, let each species method supply its own identity-pose default. The
    # rules are optional too, and decide which sites are drawn as bonding.
    pose = p.pose[]
    particle = isnothing(pose) ? (p.poly[],) : (p.poly[], pose)
    plot_particles!(p, [particle]; rules=p.bindingrules[], _style(p, (:speciesindex, STYLE_ATTRIBUTES...))...)
    return p
end
function Makie.plot!(p::PolyformPlot{<:Tuple{<:Tiling}})
    t = p.poly[]
    plot_tiling!(p, t, p.pose[]; copies=p.copies[], copyalpha=p.copyalpha[], _style(p)...)
    p.showlattice[] && _plot_latticevectors!(p, t, p.pose[])
    return p
end

# Documented on the stub in `Roly`, so that Documenter finds it without loading this extension.
function render(p; hidedecorations=true, figure=(;), axis=(;), kwargs...)
    f = Figure(; figure...)
    ax = dimension(p) == 3 ? Axis3(f[1, 1]; aspect=:data, axis...) : Axis(f[1, 1]; aspect=DataAspect(), axis...)
    hidedecorations && hidedecorations!(ax)
    polyformplot!(ax, p; kwargs...)
    return f
end

"""
    plot_particlespecies!(ax, spcs::ParticleSpecies, pose::Pose; sitecolor, kwargs...)

Draw the particle species `spcs` at `pose` onto `ax`.

`sitecolor` is an optional callback `(speciesindex, siteindex) -> color` that controls
per-site coloring. When omitted, the species' palette is used, with sites that no bond can
use greyed out.

A method receives every style attribute of the recipe that the caller has set, and has to accept
and ignore the ones that do not apply to its species.
"""
function plot_particlespecies!(ax, spcs::ParticleSpecies, args...; kwargs...)
    return error("$(typeof(spcs)) does not implement `plot_particlespecies`!")
end

"""
    particlemesh(spcs::ParticleSpecies, pose; kwargs...)

Return `(points, triangles, colors)` for `spcs` drawn at `pose`, or `nothing` for a species
with no triangle-mesh form.

This exists so that a whole polyform can go into a *single* `mesh!` call. A backend that
composites plot by plot rather than depth-testing — CairoMakie — draws whole plots in
insertion order, so one plot per particle means particles occlude each other by construction
order rather than by depth. Within one mesh CairoMakie does sort the triangles, so merging
fixes it. GLMakie has a depth buffer and is unaffected either way.
"""
particlemesh(::ParticleSpecies, args...; kwargs...) = nothing

# Triangle triples as the `ntriangles × 3` index matrix `mesh!` wants.
_facematrix(tris::Vector{NTuple{3,Int}}) = [tris[i][j] for i in eachindex(tris), j in 1:3]

"""
    plot_polyform!(ax, poly::Polyform, pose=nothing; kwargs...)

Draw all particles of `poly` onto `ax`, coloring inert sites with `INERT_COLOR`.
The keyword arguments are those of [`plot_particles!`](@ref).
"""
function plot_polyform!(ax, poly::Polyform, pose=nothing; kwargs...)
    rules = bindingrules(poly)
    particles = [(species(rules, part.speciesindex), isnothing(pose) ? part.pose : pose * part.pose)
                 for part in poly.particles]
    return plot_particles!(ax, particles; rules, kwargs...)
end

"""
    plot_tiling!(ax, t::Tiling, pose=nothing; copies=1, copyalpha=0.4, alpha=1, kwargs...)

Draw the cell of `t` and its copies onto `ax`, `copies` on either side by each of the [`motions`](@ref) of `t`.
The opacity of the copies is scaled by `copyalpha`.
The remaining keyword arguments are those of [`plot_particles!`](@ref).
"""
function plot_tiling!(ax, t::Tiling, pose=nothing; copies=1, copyalpha=0.4, alpha=1, kwargs...)
    rules, rank = bindingrules(t), Roly._rank(t.group)
    counts = copies isa Integer ? fill(copies, rank) : copies
    length(counts) == rank && all(>=(0), counts) ||
        throw(ArgumentError("`copies` needs one nonnegative number for each of the $rank motions."))

    # The cell comes last, so that it is drawn on top of its copies in 2D
    coefficients = sort!(vec(collect(Iterators.product(((-n):n for n in counts)...))); by=c -> all(iszero, c))
    particles = [(species(rules, part.speciesindex),
                  let q = Roly._motion(t.group, c) * part.pose
                      isnothing(pose) ? q : pose * q
                  end) for c in coefficients for part in t.particles]
    alphas = [all(iszero, c) ? alpha : alpha * copyalpha for c in coefficients for _ in t.particles]
    return plot_particles!(ax, particles; rules, alpha=alphas, kwargs...)
end

# Draw the lattice vectors of `t` as arrows that start at the center of the cell. For a screw, the arrow lies on its axis
# and is as long as the shift of the screw.
function _plot_latticevectors!(ax, t::Tiling{D}, pose) where {D}
    center = sum(part.pose.x for part in t.particles) / nparticles(t)
    if isnothing(t.group.screw)
        vectors = latticevectors(t)
    else
        (; screw, axis, climb) = t.group
        vectors = [climb * axis]
        # the points of the axis are only shifted by the screw
        onaxis = pinv(Matrix(I - screw.psi)) * (screw.x - climb * axis)
        center = onaxis + dot(center - onaxis, axis) * axis
    end
    if !isnothing(pose)
        center, vectors = pose * center, [pose.psi * v for v in vectors]
    end
    tails, directions = fill(Point{D,Float32}(center), length(vectors)), [Vec{D,Float32}(v) for v in vectors]
    D == 3 && return arrows3d!(ax, tails, directions; color=:black, overdraw=true)
    return arrows2d!(ax, tails, directions; color=:black)
end

"""
    plot_particles!(ax, particles; alpha=1, kwargs...)

Draw every element of `particles` onto `ax`, where an element is a tuple `(species, pose)`, or `(species,)` for a
species at its default pose.

Species that provide a [`particlemesh`](@ref) are merged into one mesh so they depth-sort
against each other; the rest are drawn one plot per particle.

`alpha` scales the transparency of everything drawn, for showing one polyform behind another, and can hold one value
per particle.
The remaining keyword arguments are passed to the method of each species.
"""
function plot_particles!(ax, particles; alpha=1, kwargs...)
    pts, tris, cols = Point3f[], NTuple{3,Int}[], RGBAf[]

    alphas = alpha isa Real ? fill(alpha, length(particles)) : alpha
    for (particle, alpha) in zip(particles, alphas)
        geom = particlemesh(particle...; kwargs...)
        if isnothing(geom)
            # a species with no mesh form draws itself, so the transparency has to go with it
            faded = alpha == 1 ? kwargs : (; kwargs..., alpha)
            plot_particlespecies!(ax, particle...; faded...)
            continue
        end
        p, t, c = geom
        offset = length(pts)
        append!(pts, p)
        append!(cols, alpha == 1 ? c : [RGBAf(x.r, x.g, x.b, x.alpha * alpha) for x in c])
        for (a, b, d) in t
            push!(tris, (a + offset, b + offset, d + offset))
        end
    end

    isempty(tris) || mesh!(ax, pts, _facematrix(tris); color=cols, shading=NoShading)
    return
end

include("palette.jl")
include("plot_polygonparticle.jl")
include("plot_polyhedronparticle.jl")
include("plot_patchyparticle.jl")
include("plot_metaparticle.jl")

end # module
