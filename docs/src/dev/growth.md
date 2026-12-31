# Bounded and unbounded rules

```@meta
CurrentModule = Roly
```

Some sets of binding rules allow only finitely many polyforms, while others allow polyforms of every size.
[`isbounded`](@ref) decides which is the case, and the enumeration functions call it before any traversal without a size limit.
This page explains how the decision is made.

The figures below are drawn with CairoMakie, since the documentation is built without a display.
For 3D figures of your own, GLMakie or WGLMakie give better results.

```@setup growth
using Roly, CairoMakie, LinearAlgebra, Rotations
CairoMakie.activate!(type = "png")
```

## Snakes and the snake graph

Whether a set of binding rules is bounded is undecidable in general, so `isbounded` applies a sequence of tests that settle most cases in practice.
All of them rest on one observation.
An infinite polyform contains an infinite snake, a chain of particles in which each is bonded to the one before it.
It therefore suffices to decide whether infinite snakes exist.

Every snake is a walk in a finite graph, the [`SnakeGraph`](@ref) of the rules.
It has an outgoing node for every binding site that can bond, and an incoming node for every such site in every twist in which it can be bonded.
Each outgoing node is joined to the incoming nodes of the sites it can bind, and each incoming node to the outgoing nodes of the same particle.
Every edge carries a rigid motion, so that following a walk composes the motions along the snake.
The tests proceed in three steps.

1. If the snake graph has no cycle, every snake is finite and the rules are bounded, which [`isacyclic`](@ref) tests.
2. If, within every strongly connected component of the graph, the motions along all closed walks share a fixed point, every snake stays within a bounded distance of that point.
   Since only finitely many particles fit into a bounded region, the rules are bounded, which [`isconfined`](@ref) tests.
3. Otherwise, the snakes are enumerated in which each particle touches only its neighbors in the snake.
   They are sufficient, because unbounded rules allow arbitrarily long shortest paths between two particles of a polyform, and a shortest path has this property.
   Such snakes are polyforms whose bonds form a path, so [`polyenum`](@ref) lists them if all other polyforms are rejected.
   Only bonds that belong to an unconfined component of the snake graph are considered, since an infinite snake eventually stays within one of them.
   A snake that repeats under a motion that carries it ever further away, which [`tilings`](@ref) tests, proves the rules unbounded.
   If instead there is a longest snake, the rules are bounded.
   If the length limit is reached first, the question remains open and `isbounded` returns `missing`.

## A bounded system

Squares whose site 1 binds site 2 turn by the same angle at every bond, so a snake of them closes on itself.

```@example growth
ring = BindingRules([1 1 1 2], UnitSquare)
isbounded(ring)
```

Here every closed walk of the snake graph moves the snake by quarter turns about a common center, so the second test applies.
The system is finite, and [`polycount`](@ref) counts it exactly.

```@example growth
polycount(ring)
```

There are four polyforms, and the largest closes into a ring with no open site left.

```@example growth
polys = polygen(ring)
biggest = polys[argmax(nparticles.(polys))]
nparticles(biggest), nbonds(biggest), length(opensitelocs(biggest))
```

```@example growth
render(biggest)
```

## An unbounded system

Binding opposite edges of a square instead gives the square lattice.

```@example growth
square = BindingRules([1 2 1 4; 1 3 1 1], UnitSquare)
isbounded(square)
```

A single square repeats under a pure translation, which is the simplest way for a snake to escape: each copy lies one step further along, so no two copies ever meet.
The polyforms grow without limit.

```@example growth
maximum(nparticles, polygen(square; maxsize=6))
```

```@example growth
render(polygen(square; maxsize=6)[end])
```

An unbounded system has infinitely many polyforms, so counting it requires a `maxsize`.
Up to that size, [`polycount`](@ref) counts exactly while the number stays within its budget, and estimates the number beyond it.

```@example growth
polycount(square; maxsize=9)
```

## Unbounded without a repeat by translation

In the plane, a repeated rigid motion is a translation or a rotation, and only a translation escapes.
In space, a motion can also be a screw, a rotation about an axis combined with a translation along it, and a screw escapes whether or not its angle is a rational fraction of a full turn.
Regular tetrahedra are the standard example.
Joined face to face they form the Boerdijk-Coxeter helix, whose twist per tetrahedron is `acos(-2/3)`, an irrational fraction of a full turn.

```@example growth
tetrahedra = PolyhedronParticleSpecies(Tetrahedron(); colors=fill(1, 4))
helixrules = BindingRules([1 1 1 1], tetrahedra)
isbounded(helixrules)
```

Copies sufficiently far apart along the axis never touch, which makes the growth infinite, and since no multiple of the angle is a full turn, the snake never closes.
This is why `isbounded` examines the repeated motion itself rather than searching for a translation.

The helix is visible in the polyforms.
Among the snakes of eight tetrahedra, the one with the largest extent advances well under one particle distance per particle, because it curls.

```@example growth
function ischain(p)
    degree = zeros(Int, nparticles(p))
    for (a, b) in bonds(p)
        degree[a.particle] += 1
        degree[b.particle] += 1
    end
    return all(<=(2), degree)
end

chains = filter(ischain, polygen(helixrules; maxsize=8))
helix = chains[argmax(nparticles.(chains))]
xs = [p.pose.x for p in helix.particles]
norm(xs[end] - xs[1]) / (nparticles(helix) - 1)
```

```@example growth
render(helix)
```

## References

- J. Kari, Infinite snake tiling problems, in Developments in Language Theory, [Lecture Notes in Computer Science 2450 (Springer, 2003)](https://doi.org/10.1007/3-540-45005-X_6).
- L. Adleman, J. Kari, L. Kari and D. Reishus, On the decidability of self-assembly of infinite ribbons, [Proc. 43rd IEEE Symposium on Foundations of Computer Science, 1 (2002)](https://doi.org/10.1109/sfcs.2002.1181977).
