@testset "enumeration" begin
    I16 = BindingRules([1 3 2 3;
                        2 1 4 1;
                        2 2 3 2;
                        3 1 4 1],
                       UnitTriangle)

    I137 = BindingRules([1 2 2 1;
                         1 3 3 1;
                         1 3 3 2;
                         1 3 4 3;
                         2 1 3 3;
                         3 2 4 2;
                         3 1 4 2;
                         1 2 5 1],
                        UnitTriangle)

    Icyc = BindingRules([1 3 2 3;
                         2 2 3 2;
                         3 3 1 1;
                         3 3 4 3;
                         4 2 1 1],
                        UnitTriangle)

    nstrs_16_enum = polyenum(I16).n
    nstrs_137_enum = polyenum(I137).n
    nstrs_cyc_enum = polyenum(Icyc).n

    @test nstrs_16_enum == 16
    @test nstrs_137_enum == 137
    @test nstrs_cyc_enum == 283

    # nstrs_16_gen = polygen(I16) |> length
    # nstrs_137_gen = polygen(I137) |> length
    # nstrs_cyc_gen = polygen(Icyc) |> length

    # @test nstrs_16_gen == 16
    # @test nstrs_137_gen == 137
    # @test nstrs_cyc_gen == 283

    I_polymino = BindingRules([1 1 1 1], PolygonParticleSpecies(4, 1.0; colors=fill(1, 4)))

    # Number of one-sided polyminoes (https://oeis.org/A000988) [starting from 1]
    n_polyminoes = [1, 1, 2, 7, 18, 60, 196, 704, 2500]
    n_polyminoes_cumulative = cumsum(n_polyminoes)

    I_polyiamond = BindingRules([1 1 1 1], PolygonParticleSpecies(3, 1.0; colors=fill(1, 3)))

    # Number of one-sided polyiamonds (https://oeis.org/A006534)
    n_polyiamonds = [1, 1, 1, 4, 6, 19, 43, 120, 307, 866]
    n_polyiamonds_cumulative = cumsum(n_polyiamonds)

    # 3D lattice animals
    sidefaces(p) = [i for i in 1:nfaces(p) if abs(Roly.facenormal(p, i)[3]) < 1e-8]
    function sidebonded(shp, sticky)
        colors = [i in sticky ? 1 : 2 for i in 1:nfaces(shp)]
        return BindingRules([1 first(sticky) 1 first(sticky)],
                            PolyhedronParticleSpecies(shp; colors))
    end

    lattice_animals = [("polycubes (https://oeis.org/A000162)", Cube(), 1:nfaces(Cube()),
                        [1, 1, 2, 8, 29, 166, 1023]),
                       ("polyominoes (https://oeis.org/A000105)", Prism(4, 1.0; h=2.0),
                        sidefaces(Prism(4, 1.0; h=2.0)), [1, 1, 2, 5, 12, 35, 108]),
                       ("polyiamonds (https://oeis.org/A000577)", Prism(3, 1.0; h=2.0),
                        sidefaces(Prism(3, 1.0; h=2.0)), [1, 1, 1, 3, 4, 12, 24]),
                       ("polyhexes (https://oeis.org/A000228)", Prism(6, 1.0; h=2.0),
                        sidefaces(Prism(6, 1.0; h=2.0)), [1, 1, 3, 7, 22, 82, 333])]

    for (name, shp, sticky, want) in lattice_animals
        rules = sidebonded(shp, sticky)
        ps = species(rules, 1)
        # one twist per bond, so it cannot leave the lattice.
        @test all(i -> Roly._ndistincttwists(Roly.bindingsite(ps, i), Roly.bindingsite(ps, i)) == 1,
                  sticky)
        @test [polyenum(rules; maxsize=i).n for i in eachindex(want)] == cumsum(want)
    end

    # The same two tilings from prisms whose side faces are *squares* rather than rectangles.
    # The face is then 4-fold about its normal where the prism is only 2-fold about it, so the
    # two solids differ in `sitesym` but not in `stab`.
    for (shp, want) in [(Prism(3), [1, 2, 3, 6, 10, 22]), (Prism(6), [1, 2, 5, 12, 34])]
        rules = sidebonded(shp, sidefaces(shp))
        b = Roly.bindingsite(species(rules, 1), first(sidefaces(shp)))
        @test (b.sitesym, b.stab) == (4, 2)
        @test Roly._ndistincttwists(b, b) == 1
        @test [polyenum(rules; maxsize=i).n for i in eachindex(want)] == want
    end

    # setting locking=false, allows out of plane binding
    for (shp, want) in [(Prism(3), [1, 3, 6, 22, 73, 357]), (Prism(6), [1, 3, 12, 81, 812])]
        sides = sidefaces(shp)
        colors = [i in sides ? 1 : 2 for i in 1:nfaces(shp)]
        ps = PolyhedronParticleSpecies(shp; colors, locking=[!(i in sides) for i in 1:nfaces(shp)])
        b = Roly.bindingsite(ps, first(sides))
        @test Roly.twistfreedom(b) == b.sitesym == 4
        @test Roly._ndistincttwists(b, b) == 2
        rules = BindingRules([1 first(sides) 1 first(sides)], ps)
        @test [polyenum(rules; maxsize=i).n for i in eachindex(want)] == want
    end

    # 2D hexagons (one-sided) vs 3D hexagons (free)
    hexagons = BindingRules([1 1 1 1], PolygonParticleSpecies(6, 1.0; colors=fill(1, 6)))
    n_polyhexes_onesided = [1, 1, 3, 10, 33, 147]     # https://oeis.org/A006535
    @test [polyenum(hexagons; maxsize=i).n for i in eachindex(n_polyhexes_onesided)] ==
          cumsum(n_polyhexes_onesided)

    nstrs_polymino_enum = [polyenum(I_polymino, maxsize=i).n for i in 1:length(n_polyminoes_cumulative)]
    nstrs_polyiamond_enum = [polyenum(I_polyiamond, maxsize=i).n for i in 1:length(n_polyiamonds_cumulative)]

    @test nstrs_polymino_enum == n_polyminoes_cumulative
    @test nstrs_polyiamond_enum == n_polyiamonds_cumulative

    # nstrs_polymino_gen = [length(polygen(I_polymino, maxsize=i)) for i in 1:length(n_polyminoes_cumulative)]
    # nstrs_polyiamond_gen = [length(polygen(I_polyiamond, maxsize=i)) for i in 1:length(n_polyiamonds_cumulative)]

    # @test nstrs_polymino_gen == n_polyminoes_cumulative
    # @test nstrs_polyiamond_gen == n_polyiamonds_cumulative

    # Count polyforms
    @test polyenum(I16).status == Complete
    @test polyenum(I_polymino; maxsize=6).status == MaxSizeReached
    @test polyenum(I_polymino; maxpolys=50).status == MaxPolysReached

    # Small enough to enumerate exactly, so no estimation should happen at all.
    c = polycount(I137)
    @test c.exact
    @test c.n == 137
    @test c.err == 0.0
    @test (c.status == Complete)

    # Bounded but too large for the budget: estimated, and with no cutoff the estimate covers
    # every structure there is.
    c = polycount(I137; budget=20, rng=Xoshiro(2))
    @test !c.exact
    @test (c.status == Complete)
    @test abs(c.n - 137) / 137 < 0.5
    # with the check waived nothing says the estimate would terminate, so it is refused
    @test_throws ArgumentError polycount(I137; budget=20, checkbounded=false)

    # Capped by maxsize, but still exactly enumerated up to that cap.
    c = polycount(I_polymino; maxsize=6)
    @test c.exact
    @test c.n == n_polyminoes_cumulative[6]
    @test (c.status == MaxSizeReached)
    @test c.maxsize == 6

    # Polyominoes are unbounded, so a count without a maxsize should error.
    @test_throws ArgumentError polycount(I_polymino; budget=500)

    for maxsamples in (300, 3000)
        c = polycount(I_polymino; maxsize=9, budget=500, maxsamples, rng=Xoshiro(7))
        @test c.n >= 285 # we should get at least this many from the exact budget
        @test abs(c.n - n_polyminoes_cumulative[9]) / n_polyminoes_cumulative[9] < 0.5
    end

    # Estimation. The tolerance is deliberately loose
    c = polycount(I_polymino; maxsize=9, budget=500, ntrials=5, rng=Xoshiro(1))
    @test !c.exact
    @test (c.status == MaxSizeReached)
    @test c.maxsize == 9
    @test c.n >= 285 # we should get at least this many from the exact budget
    @test abs(c.n - n_polyminoes_cumulative[9]) / n_polyminoes_cumulative[9] < 0.25
    @test length(c.trials) == 5
    @test sum(c.trials) / 5 ≈ c.n

    # Counts per size
    counts, _, status = Roly._count_upto_budget(Icyc; maxsize=12, budget=40)
    @test status == MaxPolysReached
    @test counts == [4, 9, 15, 22, 31]
    @test let counts_per_size = diff([0; counts])
        counts_per_size[end] / counts_per_size[end-1]
    end ≈ 9 / 7

    # A thinning probability with p*B < 1 makes the estimate collapse towards zero while
    # reporting a small spread, so the default heuristic must stay on the p*B > 1 side.
    for (rules, budget) in ((I_polymino, 500), (Icyc, 40))
        persize = diff([0; Roly._count_upto_budget(rules; maxsize=12, budget)[1]])
        branching = persize[end] / persize[end-1]
        @test clamp(1.2 / branching, eps(), 0.95) * branching >= 1
    end

    # A budget too small to reach size 2 is raised to one that can, instead of failing.
    c = polycount(I_polymino; maxsize=9, budget=1, rng=Xoshiro(5))
    @test c.n >= 4

    # A keep probability given outright is used as given, and has to be one.
    @test_throws ArgumentError polycount(I_polymino; maxsize=9, budget=500, pkeep=0.0)
    @test_throws ArgumentError polycount(I_polymino; maxsize=9, budget=500, pkeep=1.5)
    @test polycount(I_polymino; maxsize=7, budget=500, pkeep=0.95, rng=Xoshiro(3)).n > 0

    # Every trial running out of samples leaves nothing to average, which is an error rather
    # than a count of zero.
    @test_throws ErrorException polycount(I_polymino; maxsize=9, budget=500,
                                          pkeep=0.95, maxsamples=1, rng=Xoshiro(3))

    # Calibration walks the keep probability towards one that reaches the bottom of the tree.
    # Starting far too low, every pilot dies out early, so each doubles it and the last one
    # stands -- never above `pmax`, which is what the estimate needs to stay a sample.
    depth, n0 = 5, Roly._count_upto_budget(I_polymino; maxsize=12, budget=500)[1][5]
    low = Roly._calibrate_pkeep(I_polymino; pkeep=1e-6, depth, n0, maxsize=9,
                                maxsamples=10^6, rng=Xoshiro(11))
    @test 1e-6 < low <= 0.95
    # and one already large enough is returned unchanged rather than raised further
    @test Roly._calibrate_pkeep(I_polymino; pkeep=0.99, depth, n0, maxsize=9,
                                maxsamples=10^6, rng=Xoshiro(11)) == 0.95

    # replacable species test

    # `k` copies of one species, every bonding site compatible across every pair of them, so
    # the shapes are exactly the single-species shapes and the only new freedom is which
    # species sits at each position. 

    # Each species below has its two bonding sites facing opposite ways, so assemblies are
    # straight chains: one shape per size, and the only automorphism that moves particles is
    # reversal. Whether reversal is available is decided by `alike` — with the two sites the
    # same color it maps the chain onto itself, with different colors it would have to swap
    # two colors and is not an automorphism at all. So
    #
    #   distinct sites:  k^n            (trivial action on particles, every assignment distinct)
    #   alike sites:     (k^n + k^⌈n/2⌉)/2   (Burnside over {id, reversal}, which has ⌈n/2⌉ cycles)
    #
    # Four geometries, so the identity is checked against both graph encodings and in both
    # dimensions, and across species symmetry numbers 1, 2, 3, 4, 6 and 8 — including the
    # chiral C₃ and C₄, which no other enumeration test reaches.
    opposite(p, i) = findfirst(j -> isapprox(dot(Roly.facenormal(p, i), Roly.facenormal(p, j)), -1;
                                             atol=1e-8), 1:nfaces(p))
    # Each entry builds a species whose two bonding sites carry colors `a` and `b`, and states
    # the symmetry numbers it should have with those two distinct and with them alike.
    function prismchain(a, b)
        p = Prism(3, 1.0; h=2.0)
        caps = [i for i in 1:nfaces(p) if abs(Roly.facenormal(p, i)[3]) > 1e-8]
        return PolyhedronParticleSpecies(p; colors=[i == caps[1] ? a : i == caps[2] ? b : 3 for i in 1:nfaces(p)])
    end
    function cubechain(a, b)
        p = Cube()
        return PolyhedronParticleSpecies(p; colors=[i == 1 ? a : i == opposite(p, 1) ? b : 3 for i in 1:nfaces(p)])
    end
    chains = [("disk", (a, b) -> PatchyDisk([0.0, π]; colors=[a, b]), (1, 2)),
              ("square", (a, b) -> PolygonParticleSpecies(4, 1.0; colors=[a, 3, b, 3]), (1, 2)),
              ("prism", prismchain, (3, 6)),
              ("cube", cubechain, (4, 8))]

    N = 5
    for (name, build, symnums) in chains
        chainspecies(alike) = alike ? build(1, 1) : build(1, 2)
        for (alike, want_sym) in zip((false, true), symnums)
            ps = chainspecies(alike)
            @test symmetrynumber(ps) == want_sym
            # The two bonding sites, found by color so each geometry can index its own faces.
            s1 = findfirst(i -> color(bindingsite(ps, i)) == 1, 1:nsites(ps))
            s2 = alike ? s1 : findfirst(i -> color(bindingsite(ps, i)) == 2, 1:nsites(ps))

            for k in 1:3
                bonds = reduce(vcat, [[s s1 t s2] for s in 1:k for t in 1:k])
                rules = BindingRules(bonds, [chainspecies(alike) for _ in 1:k])
                @test nspecies(rules) == k
                want = alike ? [(k^n + k^cld(n, 2)) ÷ 2 for n in 1:N] : [k^n for n in 1:N]
                @test [polyenum(rules; maxsize=n).n for n in 1:N] == cumsum(want)
            end
        end
    end

    # Reference enumerations

    # `data/enumeration_reference.txt` holds 2725 assembly systems together with the size counts
    # each produced under commit 1bfe470, the last revision of the old implementation.
    # One system per line, `geometry|bond rows|expected counts`, the bond rows comma-separated and
    # each row `species1 site1 species2 site2`.
    referencespecies(s) = s === :square ? UnitSquare :
                          s === :triangle ? UnitTriangle :
                          s === :hexagon ? UnitHexagon :
                          error("unknown geometry $s")

    function sizecounts(rules)
        counts = Int[]
        polyenum(rules) do _, n
            while length(counts) < n
                push!(counts, 0)
            end
            counts[n] += 1
            return ACCEPT
        end
        return counts
    end

    mismatches = String[]
    nchecked = 0
    for (i, line) in enumerate(eachline(joinpath(@__DIR__, "data", "enumeration_reference.txt")))
        isempty(line) && continue
        geom, table, want = split(line, '|')
        bonds = reduce(vcat, (reshape(parse.(Int, split(r, ' ')), 1, 4)
                              for r in split(table, ',')))
        expected = parse.(Int, split(want, ','))
        counts = sizecounts(BindingRules(bonds, referencespecies(Symbol(geom))))
        counts == expected || push!(mismatches, "system $i: got $counts, want $expected")
        nchecked += 1
    end

    @test mismatches == String[]
    # Guards against a truncated or unreadable data file passing silently.
    @test nchecked == 2725
    @testset "bounded" begin
        chainlike = BindingRules([1 1 1 3], UnitSquare)
        squarerules = BindingRules([1 2 1 4; 1 3 1 1], UnitSquare)
        dimerrules = BindingRules([1 1 2 1], UnitSquare)
        ring = BindingRules([1 1 1 2], UnitSquare)
        turnrules = BindingRules([1 1 1 2; 1 3 1 4], UnitSquare)
        shifted = BindingRules([1 4 2 2; 2 1 1 3], UnitSquare)
        cubes = PolyhedronParticleSpecies(Cube(); colors=fill(1, 6))
        stack = BindingRules([1 1 1 1], cubes)
        # one bondable face per cube: dimers and nothing else
        capped = BindingRules([1 1 1 1], PolyhedronParticleSpecies(Cube(); colors=[1, 2, 2, 2, 2, 2]))
        helix = BindingRules([1 1 1 1], PolyhedronParticleSpecies(Tetrahedron(); colors=fill(1, 4)))
        # patches a third of a turn apart close into a hexagon; opposite ones run on forever
        hexring = BindingRules([1 1 1 2], PatchyDisk([0.0, 2π / 3], 0.5; colors=1:2))
        rod = BindingRules([1 1 1 2], PatchyDisk([0.0, π], 0.5; colors=1:2))

        # non-convex meta-particles, in the plane and in space: an L of three squares or cubes,
        # whose notch the overlap test has to see. Exposing one site leaves dimers; exposing them
        # all under the squares' own rules lets the Ls chain and tile
        notcollinear(p) = rank(reduce(hcat, [q.pose.x - p.particles[1].pose.x for q in p.particles])) > 1
        L = first(p for p in polygen(squarerules; maxsize=3) if nparticles(p) == 3 && notcollinear(p))
        cubeL = first(p for p in polygen(stack; maxsize=3) if nparticles(p) == 3 && notcollinear(p))
        single(shape) = BindingRules([1 1 1 1], MetaParticleSpecies(shape, opensitelocs(shape)[1:1]; colors=[1]))
        whole(shape) = BindingRules(MetaParticleSpecies(shape))

        bounded = [dimerrules, ring, capped, hexring, single(L), single(cubeL)]
        unbounded = [chainlike, squarerules, turnrules, shifted, stack, helix, rod, whole(L), whole(cubeL)]
        @test all(isbounded, bounded)
        @test !any(isbounded, unbounded)
        @test all(r -> isbounded(r; threaded=true), bounded)
        @test !any(r -> isbounded(r; threaded=true), unbounded)
        @test all(r -> isbounded(r; threaded=true, depth_per_task=2, verts_per_task=10), bounded)
        @test !any(r -> isbounded(r; threaded=true, depth_per_task=2, verts_per_task=10), unbounded)

        # against enumeration, which knows nothing of chains or motions. A bounded system is one
        # whose exact enumeration finishes
        for r in bounded
            @test polyenum(r; checkbounded=false).status == Complete
        end
        # an unbounded one does not finish, and its witness lays down copies that neither collide
        # nor circle: ten of them, judged by geometry alone
        # the tiling that the search finds first, searching as far as `isbounded` does
        witness(rules) = first(Roly._repeatingpath(SnakeGraph(rules); maxlength=4 * nv(SnakeGraph(rules))))
        function escapes(w, rules; copies=10)
            g, C = only(motions(w)), w.particles
            parts = copy(C)
            gm = g
            for _ in 1:copies
                for p in C
                    moved = gm * p
                    first(Roly._overlap_and_contacts(parts, moved, rules)) && return false
                    push!(parts, moved)
                end
                gm = gm * g
            end
            span = maximum(norm(p.pose.x - q.pose.x) for p in C, q in C)
            return norm(parts[end].pose.x - parts[1].pose.x) > span
        end
        for r in unbounded
            @test polyenum(r; maxpolys=20, checkbounded=false).status == MaxPolysReached
            w = witness(r)
            @test w !== nothing && escapes(w, r)
        end

        # the enumeration behind the answer visits every polyform whose bonds form a path. All bonds of these rules belong
        # to unconfined components of the snake graph
        for r in (squarerules, helix, stack)
            sg = SnakeGraph(r)
            @test length(Roly._unconfinedcomponents(sg)) > 0
            paths = filter(p -> !isnothing(Roly._pathends(p)), polygen(r; maxsize=5))
            found = Set{Any}()
            ends(attachments, p) = filter!(attachments) do (site, _, _)
                loc = Roly._vertex_to_particle_site(p, first(site.vertices); canonidxs=false)
                return loc.particle in Roly._pathends(p)
            end
            Roly._polyenum(r, ends; maxsize=5) do p, _
                isnothing(Roly._pathends(p)) && return REJECT
                push!(found, copy(graphrep(p)))
                return ACCEPT
            end
            @test found == Set(graphrep(p) for p in paths)
        end

        # a square of four particles, and a branched polyform, are not paths
        @test isnothing(Roly._pathends(polygen(ring)[end]))
        @test Roly._pathends(polygen(ring)[1]) == [1]
        @test length(Roly._pathends(polygen(ring)[2])) == 2

        # an enumeration with no cap refuses an unbounded system before it starts; a cap, or
        # asking it not to check, lets it run
        @test_throws ArgumentError polyenum(squarerules)
        @test_throws ArgumentError polygen(squarerules)
        @test_throws ArgumentError polycount(squarerules)
        @test polyenum(squarerules; maxsize=3).status == MaxSizeReached
        @test polyenum(squarerules; maxpolys=5).status == MaxPolysReached
        @test polyenum(squarerules; checkbounded=false, maxpolys=5).status == MaxPolysReached
        @test length(polygen(ring)) == 4

        # the motion behind the answer
        @test length(witness(chainlike).particles) == 1
        @test witness(ring) === nothing
        # two quarter turns compose to a translation over two particles; the motion accumulates a
        # full 2pi, which has to be wrapped before it is judged to be turning at all
        wt = witness(turnrules)
        gt = only(motions(wt))
        @test length(wt.particles) == 2
        @test isapprox(rem(rotation_angle(gt.psi), 2pi, RoundNearest), 0; atol=1e-8)
        @test norm(gt.x) ≈ 2
        # the helix repeats under a screw whose turn is irrational, so it never closes, and whose
        # climb is what escapes
        gh = only(motions(witness(helix)))
        @test isapprox(rotation_angle(gh.psi), acos(-2 / 3); atol=1e-6)
        @test abs(dot(gh.x, rotation_axis(gh.psi))) > 0.1

        # the snake graph has an out-node per bondable site and an in-node per site and twist it
        # can be entered in: three species of squares with four bondable sites between them
        abc = BindingRules([1 1 2 1; 2 2 3 1], UnitSquare)
        @test nv(SnakeGraph(abc)) == 8
        @test count(SnakeGraph(abc).incoming) == 4
        # a snake through it cannot come back to a site, so every polyform is a finite tree
        @test isacyclic(abc) && isacyclic(dimerrules)
        @test !isacyclic(ring) && !isacyclic(chainlike)
        # the ring of four closes under quarter turns about one centre, which the holonomy of its
        # snake graph fixes, so it is bounded before any snake is grown
        @test isconfined(ring) && isconfined(dimerrules)
        @test !isconfined(chainlike)
        # a left and a right quarter turn, each closing on its own, compose to a staircase
        leftright = BindingRules([1 3 2 1; 1 3 3 1; 2 2 1 1; 3 4 1 1], [UnitSquare, UnitSquare, UnitSquare])
        @test !isbounded(leftright)
        @test escapes(witness(leftright), leftright)
        # disks whose two patches are 40 degrees apart can turn either way, so left and right turns
        # compose to translations and the holonomy leaves the answer to the search; but a third disk
        # would overlap the first, so every snake ends at two, which the search shows by running out
        narrow = BindingRules([1 1 1 1], PatchyDisk([0.0, deg2rad(40)], 0.5; colors=[1, 1]))
        @test !isconfined(narrow)
        @test isbounded(narrow)
        @test polyenum(narrow; checkbounded=false).status == Complete
        # 70 degrees apart, the same zigzag escapes
        wide = BindingRules([1 1 1 1], PatchyDisk([0.0, deg2rad(70)], 0.5; colors=[1, 1]))
        @test !isbounded(wide)
        @test escapes(witness(wide), wide)

        # the search is cut off at `maxlength`, which leaves the answer open rather than claiming one:
        # this repeat needs two particles
        @test ismissing(isbounded(turnrules; maxlength=1))
        @test !isbounded(turnrules; maxlength=4)
        # with no bond at all there is nothing to grow, and one particle is the whole system
        inert = BindingRules(falses(4, 4), UnitSquare)
        @test isbounded(inert) && length(polygen(inert)) == 1
    end
end;
