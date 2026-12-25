using Roly: graphtype, subpolyform, todict, fromdict, polyform

@testset "graph representation" begin
    square = PolygonParticleSpecies(4, 1.0; colors=fill(1, 4))
    cube = PolyhedronParticleSpecies(Cube(); colors=fill(1, 6))

    # a polyform is represented by a sparse graph by default
    @test graphrep(Polyform(BindingRules([1 1 1 1], square), 1)) isa SpNautyDiGraph
    @test graphrep(Polyform(BindingRules(Bool[1;;], square), 1)) isa SpNautyDiGraph
    for (sparsegraphrep, G) in ((true, SpNautyDiGraph), (false, NautyDiGraph))
        for rules in (BindingRules([1 1 1 1], square; sparsegraphrep), BindingRules([1 1 1 1], [square]; sparsegraphrep),
                BindingRules(Bool[1;;], square; sparsegraphrep))
            @test graphtype(rules) <: G
            @test isconcretetype(graphtype(rules))
            @test graphrep(Polyform(rules)) isa G
            @test graphrep(Polyform(rules, 1)) isa G
            @test all(p -> graphrep(p) isa G, polygen(rules; maxsize=4))
        end
    end

    # the graph of a species is copied into the polyform and not modified
    rules = BindingRules([1 1 1 1], square)
    before = copy(graphrep(species(rules, 1)))
    polygen(rules; maxsize=3)
    @test graphrep(species(rules, 1)) == before

    # the graph of a species has a concrete type, also if the graph passed to the constructor has another word type
    positions = [SVector(cos(a), sin(a)) for a in 2pi .* (0:2) ./ 3]
    patchy = PatchyParticleSpecies(NautyDiGraph(cycle_digraph(3)), 1.0, positions)
    patchy32 = PatchyParticleSpecies(NautyDiGraph{UInt32}(cycle_digraph(3)), 1.0, positions)
    for sp in (square, cube, patchy, patchy32, PatchyDisk([0, 2pi / 3, 4pi / 3]))
        @test @inferred(graphrep(sp)) isa NautyDiGraph{UInt64}
    end
    @test graphrep(patchy32) == graphrep(patchy)

    # both representations give the same polyforms
    canonids(polys) = sort!([canonical_id(NautyDiGraph(graphrep(p))) for p in polys])
    sizes(polys) = sort!([(nparticles(p), symmetrynumber(p)) for p in polys])
    for (bonds, sp, maxsize) in (([1 1 1 1], square, 6), ([1 1 1 1], cube, 4), ([1 1 2 3; 2 1 2 2], UnitTriangle, 6))
        sparse = BindingRules(bonds, sp)
        dense = BindingRules(sparse; sparsegraphrep=false)
        @test graphtype(dense) <: NautyDiGraph
        @test typeof(BindingRules(dense; sparsegraphrep=true)) === typeof(sparse)
        @test interactionmatrix(dense) == interactionmatrix(sparse)

        fromsparse, fromdense = polygen(sparse; maxsize), polygen(dense; maxsize)
        @test length(fromsparse) == length(fromdense) > 1
        @test canonids(fromsparse) == canonids(fromdense)
        @test sizes(fromsparse) == sizes(fromdense)
        @test polyenum(sparse; maxsize).n == polyenum(dense; maxsize).n
    end

    # sub-polyforms, meta-species and recast polyforms keep the representation of their rules
    for (sparsegraphrep, G) in ((true, SpNautyDiGraph), (false, NautyDiGraph))
        chainlike = BindingRules([1 1 1 3], UnitSquare; sparsegraphrep)
        chains = polygen(chainlike; maxsize=4)
        dimer = chains[findfirst(p -> nparticles(p) == 2, chains)]
        @test graphrep(subpolyform(last(chains), [1, 2])) isa G

        metarules = BindingRules(MetaParticleSpecies(dimer))
        @test graphtype(metarules) <: G
        @test graphtype(BindingRules(MetaParticleSpecies(dimer); sparsegraphrep=!sparsegraphrep)) !== graphtype(metarules)
        @test all(p -> graphrep(p) isa G, polygen(metarules; maxsize=2))

        inert = [l for l in exposedsitelocs(dimer) if !(l in opensitelocs(dimer))]
        activerules = BindingRules([1 1 1 2], MetaParticleSpecies(dimer, inert[1:2]; colors=[1, 2]))
        projected = inducedrules(activerules)
        @test graphtype(projected) <: G
        recasted = recast(polygen(activerules; maxsize=2)[end], projected)
        @test graphrep(recasted) isa G
        @test nparticles(recasted) == 2nparticles(dimer)
    end

    # the representation is stored with the rules
    for sparsegraphrep in (true, false)
        rules = BindingRules([1 1 1 1], square; sparsegraphrep)
        d = todict(rules)
        @test d["sparsegraphrep"] == sparsegraphrep
        @test graphtype(fromdict(BindingRules, d)) === graphtype(rules)
        # data written before the option existed
        delete!(d, "sparsegraphrep")
        @test graphtype(fromdict(BindingRules, d)) <: SpNautyDiGraph
    end
end
