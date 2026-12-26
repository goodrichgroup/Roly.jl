using Roly: subpolyform

@testset "graph representation" begin
    square = PolygonParticleSpecies(4, 1.0; colors=fill(1, 4))
    cube = PolyhedronParticleSpecies(Cube(); colors=fill(1, 6))
    positions = [SVector(cos(a), sin(a)) for a in 2pi .* (0:2) ./ 3]
    patchy = PatchyParticleSpecies(SpNautyDiGraph(cycle_digraph(3)), 1.0, positions)

    # the graph of a species is sparse and its type is inferred
    for sp in (square, cube, patchy, PatchyDisk([0, 2pi / 3, 4pi / 3]))
        @test @inferred(graphrep(sp)) isa SpNautyDiGraph
    end

    # the general constructor of a patchy species converts a dense graph
    frompdense = PatchyParticleSpecies(NautyDiGraph(cycle_digraph(3)), 1.0, positions)
    @test graphrep(frompdense) isa SpNautyDiGraph
    @test graphrep(frompdense) == graphrep(patchy)

    # the graph of a polyform is sparse
    rules = BindingRules([1 1 1 1], square)
    @test graphrep(rules) isa SpNautyDiGraph
    @test graphrep(Polyform(rules)) isa SpNautyDiGraph
    @test graphrep(Polyform(rules, 1)) isa SpNautyDiGraph
    @test all(p -> graphrep(p) isa SpNautyDiGraph, polygen(rules; maxsize=4))

    # the graph of a species is copied into the polyform and not modified
    before = copy(graphrep(species(rules, 1)))
    polygen(rules; maxsize=3)
    @test graphrep(species(rules, 1)) == before

    # the dense graphs of the enumerated polyforms are pairwise non-isomorphic
    for (bonds, sp, maxsize) in (([1 1 1 1], square, 6), ([1 1 1 1], cube, 4), ([1 1 2 3; 2 1 2 2], UnitTriangle, 6))
        polys = polygen(BindingRules(bonds, sp); maxsize)
        @test length(polys) > 1
        @test allunique(canonical_id(NautyDiGraph(graphrep(p))) for p in polys)
    end

    # sub-polyforms, polyforms of meta-species and recast polyforms
    chains = polygen(BindingRules([1 1 1 3], UnitSquare); maxsize=4)
    dimer = chains[findfirst(p -> nparticles(p) == 2, chains)]
    @test graphrep(subpolyform(last(chains), [1, 2])) isa SpNautyDiGraph
    @test graphrep(MetaParticleSpecies(dimer)) isa SpNautyDiGraph
    @test all(p -> graphrep(p) isa SpNautyDiGraph, polygen(BindingRules(MetaParticleSpecies(dimer)); maxsize=2))

    inert = [l for l in exposedsitelocs(dimer) if !(l in opensitelocs(dimer))]
    activerules = BindingRules([1 1 1 2], MetaParticleSpecies(dimer, inert[1:2]; colors=[1, 2]))
    recasted = recast(polygen(activerules; maxsize=2)[end], inducedrules(activerules))
    @test graphrep(recasted) isa SpNautyDiGraph
    @test nparticles(recasted) == 2nparticles(dimer)
end
