# Developer documentation

```@meta
CurrentModule = Roly
```

This part of the documentation describes how Roly.jl works internally.
It is intended for those who extend the package, define species with nontrivial symmetry, or need to understand the guarantees behind its results.
The functions it refers to are documented in the [internal API](api.md).

- [Graph encodings and symmetry](encoding.md) explains how the symmetry of a particle species is encoded as a graph, and why such an encoding exists for every finite rotation group.
- [Orientation and twists](orientation.md) describes what a bond fixes about the relative orientation of two particles, and how many distinct bonds a pair of sites admits.
- [Bounded and unbounded rules](growth.md) explains how [`isbounded`](@ref) decides whether a set of binding rules allows finitely many polyforms.
- [Saving and loading](io.md) documents the file format of binding rules and polyforms, and how custom species are serialized.

## Polyforms as graphs

A [`Polyform`](@ref) stores the poses of its particles together with a vertex-labeled directed graph.
The graph is the disjoint union of the graphs of its particles, as returned by `graphrep` for each species, joined by bond edges.
Within a particle the edges are directed, and the vertex labels encode the symmetry classes of the sites.
A bond between two sites adds edges in both directions between corresponding vertices of the two sites, as given by [`contact_pairing`](@ref).
Interior edges and bond edges are therefore distinguished by direction alone, which [`interior_edges`](@ref) and [`exterior_edges`](@ref) make use of.

Two polyforms are isomorphic, in the sense of a rotation and translation that matches particle species, site colors and bonds, exactly when their graphs are isomorphic as labeled directed graphs.
This rests on the requirement, stated in [Graph encodings and symmetry](encoding.md), that the automorphisms of every particle graph are exactly the rotations of the particle, and on the fact that in a rigid structure the bonds determine all relative poses.
Roly.jl keeps the graph of every polyform in canonical form, computed by nauty, so that isomorphism is a comparison of canonical graphs and the order of the automorphism group is available as the [`symmetrynumber`](@ref).

## Tilings as graphs

The graph of a [`Tiling`](@ref) describes the structure modulo its lattice.
It contains the graphs of the particles of one cell, and every bond per cell, whether or not it crosses the boundary of the cell.
In contrast to a `Polyform`, two vertices paired by [`contact_pairing`](@ref) are not joined by an edge but through an additional vertex, which has a label that no species uses.
This is necessary because a particle can bind its own translate, and a direct edge could then coincide with an edge of the particle graph.

As for polyforms, the bonds determine all relative poses, and the closed paths of the graph determine the lattice.
Two tilings are therefore equal exactly when their canonical graphs are equal, provided that both are given by their smallest cell.
A cell is reduced by searching for translations that carry the first particle onto another particle of the cell and map the whole structure onto itself, where orientations related by a symmetry of the species count as equal.

The tilings of a given cell are found by contracting pairs of open sites, i.e. by bonding one site to the translate of another.
Every contraction fixes a translation, and the translations of all contracted pairs generate the lattice, from which all other bonds between the copies follow.
The translations found are not a basis in general, and need not generate a lattice at all, which occurs for example with pentagons.
A basis is computed by an extension of the Euclidean algorithm, and generators that would lead to an arbitrarily small cell are rejected.

The enumeration of all tilings applies this to every polyform and extends the reverse search described below.
A tiling can be cut into cells in several ways, so one of them, the canonical cell, is chosen as its parent.
It is obtained by following the bonds in the canonical order of the graph, starting from the first particle, and placing every particle next to the one it is reached from.
A tiling is accepted only if it is generated from its canonical cell.
Since this cell is a connected polyform, which [`polyenum`](@ref) visits exactly once, every tiling is found exactly once without a list of the tilings found before.
Duplicates among the tilings of a single cell are removed by comparing their graphs.

## Reverse search

The enumeration follows the reverse search of Avis and Fukuda.
It requires a parent function that maps every polyform to a smaller one, such that repeated application reaches a common root from every polyform.
In Roly.jl the root is the empty polyform, and the parent of a polyform is obtained by removing one particle: among the particles whose removal leaves the polyform connected, the one that comes last in the canonical vertex order.
Since the canonical order depends only on the isomorphism class, so does the parent.

The parent function turns the set of polyforms into a tree, which [`polyenum`](@ref) traverses depth first.
From a polyform with `n` particles, it generates candidates with `n + 1` particles by attaching a particle at every open binding site in every allowed way, rejecting those in which particles overlap.
A candidate is a child, and is visited, exactly when its parent is the polyform it was generated from.
Every polyform is thereby generated from exactly one other, and no list of previously found polyforms is needed.
Duplicates among the candidates of a single polyform, which arise when two attachments are related by a symmetry of the polyform, are removed by comparing canonical graphs within that polyform alone.
The memory required by the traversal therefore grows with the size of the largest polyform and the number of candidates per polyform, not with the number of polyforms.

A callback that returns `REJECT` prunes the subtree below a polyform.
Since every polyform appears in exactly one place in the tree, pruning is consistent only if the rejected property is inherited by all descendants, which is the condition stated in [Getting started](../workflow.md).

## Estimating counts

Beyond its exact budget, [`polycount`](@ref) estimates the number of polyforms by a random traversal of the same tree.
All polyforms up to the largest size that fits into the budget are counted exactly.
Every larger polyform is visited with probability `pkeep`, and only if its parent was visited, so that a polyform `k` levels below the exactly counted part is reached with probability `pkeep^k`.
Weighting it by `pkeep^(-k)` makes the sum an unbiased estimate of the size of the tree, the scheme of Knuth for estimating the size of a backtrack tree.
Several independent trials give the mean and its standard error.
Unless it is given, `pkeep` is chosen from the branching factor of the exactly counted levels and refined on pilot runs.

## References

- D. Avis and K. Fukuda, Reverse search for enumeration, [Discrete Appl. Math. 65, 21 (1996)](https://doi.org/10.1016/0166-218X(95)00026-N).
- B. D. McKay, Isomorph-free exhaustive generation, [J. Algorithms 26, 306 (1998)](https://doi.org/10.1006/jagm.1997.0898).
- B. D. McKay and A. Piperno, Practical graph isomorphism, II, [J. Symb. Comput. 60, 94 (2014)](https://doi.org/10.1016/j.jsc.2013.09.003).
- D. E. Knuth, Estimating the efficiency of backtrack programs, [Math. Comp. 29, 122 (1975)](https://doi.org/10.1090/S0025-5718-1975-0373371-6).
