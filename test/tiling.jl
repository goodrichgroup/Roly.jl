@testset "tilings" begin
    chain = BindingRules([1 1 1 3], UnitSquare)
    lattice = BindingRules([1 1 1 3; 1 2 1 4], UnitSquare)
    turned = BindingRules([1 1 1 2; 1 3 1 4], UnitSquare)
    polyominoes = BindingRules([1 1 1 1], SymmetricUnitSquare)
    cubes = BindingRules([1 1 1 1], SymmetricUnitCube)
    keyedcubes = BindingRules([1 1 1 6; 1 2 1 5; 1 3 1 4], UnitCube)
    rank(t) = length(motions(t))
    isscrew(t) = !isnothing(t.group.screw)
    x, y = SVector(1.0, 0.0), SVector(0.0, 1.0)

    @testset "Tiling" begin
        square = Polyform(lattice, 1)
        t = Tiling(square, [x, y])
        @test t isa AbstractPolyform{2}
        @test nparticles(t) == 1
        @test rank(t) == 2
        @test nbonds(t) == 2
        @test sort(bondtypes(t)) == [1, 2]
        @test composition(t) == [1, 1, 1]
        @test isempty(opensitelocs(t))
        @test symmetrynumber(t) == 1
        @test graphrep(unitcell(t)) == graphrep(square)
        @test length(collect(Roly.interior_edges(t))) == length(collect(Roly.interior_edges(square)))
        @test length(collect(Roly.exterior_edges(t))) == 4
        @test sprint(show, t) == "Tiling{2}[n=1, rank=2]"

        # a lattice of lower rank leaves sites open
        strip = Tiling(square, [x])
        @test rank(strip) == 1
        @test nbonds(strip) == 1
        @test length(opensitelocs(strip)) == length(exposedsitelocs(strip)) == 2
        @test strip != t

        # the generators do not have to be a basis, or contain one
        @test Tiling(square, [x, y, x + y]) == t
        @test Tiling(square, [2x, 3x]) == strip

        # a skewed basis is reduced to a shortest one
        @test Tiling(square, [x, 1000x + y]) == t
        for vectors in ([x, 10^5 * x + y], [10^5 * x + y, x], [3x + 2y, 1000 * (3x + 2y) + x + y])
            @test sort(norm.(Roly._reducebasis!(copy(vectors)))) ≈ [1, 1]
        end
        z = SVector(0.0, 0.0, 1.0)
        a, b = SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0)
        @test norm.(Roly._reducebasis!([a, 1000a + b, 1000a + 1000b + z])) ≈ [1, 1, 1]

        moved = translate(t, x)
        @test moved == t
        @test moved.particles[1].pose.x ≈ t.particles[1].pose.x + x

        @test_throws ArgumentError Tiling(square, [])
        @test_throws ArgumentError Tiling(square, [zero(x)])
        @test_throws "do not generate a lattice" Tiling(square, [x, sqrt(2) * x])
        @test_throws "not all connected" Tiling(square, [2x])
        @test_throws "not all connected" Tiling(square, [x, 2y])
        @test_throws "overlap" Tiling(polygen(lattice; maxsize=2)[end], [x, y])
        @test_throws "overlap" Tiling(Polyform(chain, 1), [x, y])
        @test_throws ArgumentError Tiling(Polyform(lattice), [x])
    end

    @testset "smallest cell" begin
        # cells of several squares, cut in different ways, describe the same lattice
        for rules in (lattice, polyominoes), p in polygen(rules; maxsize=3)
            t = Tiling(Polyform(rules, 1), [x, y])
            n = nparticles(p)
            for a in 0:(n - 1)
                index((i, j)) = mod(i + a * j, n)
                q = inv(p.particles[1].pose)
                sites = [round.(Int, (q * part).pose.x) for part in p.particles]
                allunique(index.(sites)) || continue
                found = Tiling(p, [p.particles[1].pose.psi * v for v in (n * x, y - a * x)])
                @test found == t
                @test hash(found) == hash(t)
                @test nparticles(found) == nparticles(unitcell(found)) == 1
            end
        end

        # the rotation center of a meta-particle is not at its origin
        dimer = polygen(polyominoes; maxsize=2)[end]
        meta = BindingRules(MetaParticleSpecies(dimer))
        monomers = tilings(Polyform(meta, 1))
        @test length(monomers) == 6
        @test all(t -> nparticles(t) > 1 || t in monomers, tilings(meta; maxsize=2))
    end

    @testset "symmetry numbers" begin
        @test sort(map(t -> (rank(t), symmetrynumber(t)), tilings(polyominoes; maxsize=1))) == [(1, 2), (2, 4)]
        @test sort(map(t -> (rank(t), symmetrynumber(t)), tilings(cubes; maxsize=1))) ==
              [(1, 2), (1, 2), (1, 2), (1, 8), (2, 8), (3, 24)]
    end

    @testset "enumeration" begin
        counts(ts, maxsize) = [count(t -> nparticles(t) == n && rank(t) == r, ts) for n in 1:maxsize, r in 1:2]

        # counted independently, as connected unions of cosets of the sublattices of the square lattice
        @test counts(tilings(lattice; maxsize=4), 4) == [2 1; 4 0; 12 3; 34 10]
        @test counts(tilings(polyominoes; maxsize=4), 4) == [1 1; 2 0; 5 2; 13 6]

        # the enumeration keeps no list of tilings, and still finds each one once
        for (rules, maxsize) in ((polyominoes, 5), (lattice, 4), (turned, 4), (cubes, 3), (keyedcubes, 2))
            ts = tilings(rules; maxsize)
            @test allunique(ts)
            @test Set(ts) == Set(t for p in polygen(rules; maxsize) for t in tilings(p))
            @test all(t -> t in tilings(unitcell(t)), ts)
        end

        # two copies of a tile in different orientations, with the tile as a meta-particle
        ltromino = first(p for p in polygen(polyominoes; maxsize=3) if nparticles(p) == 3 && symmetrynumber(p) == 1)
        tile = BindingRules(MetaParticleSpecies(ltromino))
        full(t) = isempty(opensitelocs(t))
        @test any(full, tilings(tile; maxsize=1))
        @test any(t -> full(t) && nparticles(t) == 2, tilings(tile; maxsize=2))

        @test length(tilings(chain; maxsize=3)) == 1
        @test length(tilings(turned; maxsize=4)) == 20
        @test length(tilings(BindingRules([1 1 1 4; 1 2 1 5; 1 3 1 6], UnitHexagon); maxsize=3)) == 42
        @test length(tilings(keyedcubes; maxsize=2)) == 32
        @test isempty(tilings(BindingRules([1 1 2 1], UnitSquare); maxsize=2))

        # two species per cell, with open sites whose colors do not start at 1
        two = tilings(BindingRules([1 4 2 2; 2 1 1 3], UnitSquare); maxsize=2)
        @test length(two) == 1
        @test composition(only(two))[1:2] == [1, 1]

        # opposite faces of an octahedron bind with a half turn, so one particle repeats by a screw
        colors = [findfirst(j -> dot(Roly.facenormal(Octahedron(), i), Roly.facenormal(Octahedron(), j)) < -0.99, 1:8)
                  for i in 1:8]
        octahedra = BindingRules([[1, i, 1, j] for (i, j) in enumerate(colors) if i < j],
                                 PolyhedronParticleSpecies(Octahedron()))
        @test !isempty(tilings(octahedra; maxsize=1))
        @test all(isscrew, tilings(octahedra; maxsize=1))

        # bonds of pentagons generate translations that share no lattice
        pentagons = BindingRules([1 1 1 1], UnitNgon(5; colors=fill(1, 5)))
        @test counts(tilings(pentagons; maxsize=4), 4) == [0 0; 2 1; 4 1; 21 6]

        patchy = tilings(BindingRules([1 1 1 1], PatchySphere(Cube(), 0.5; colors=fill(1, 6))); maxsize=2)
        @test length(patchy) == length(tilings(cubes; maxsize=2)) == 25

        # the distance of touching spheres equals the sum of their radii, whichever way it is rounded
        spheres(r) = BindingRules([1 1 1 1], PatchySphere(Cube(), r; colors=fill(1, 6)))
        # the straight row, the zigzag, the two helices, the sheet and the crystal
        @test all(r -> length(tilings(spheres(r); maxsize=1)) == 6, (0.1, 0.3, 1 / 3, 0.7, 1.1, 13.3))

        @test length(tilings(Polyform(lattice, 1))) == 3
        @test isempty(tilings(Polyform(lattice)))
    end

    @testset "tilingenum" begin
        sizes = Int[]
        result = tilingenum((t, n) -> (push!(sizes, n); ACCEPT), lattice; maxsize=3)
        @test result.n == length(sizes) == tilingenum(lattice; maxsize=3).n == 22
        @test result.status == MaxSizeReached
        @test tilingenum(BindingRules([1 1 1 2], UnitSquare); maxsize=5).status == Complete
        @test tilingenum((t, n) -> isempty(opensitelocs(t)), lattice; maxsize=3).n ==
              count(t -> isempty(opensitelocs(t)), tilings(lattice; maxsize=3))

        visited = Ref(0)
        stopped = tilingenum((t, n) -> (visited[] += 1; BREAK), lattice; maxsize=3)
        @test visited[] == 1
        @test stopped.n == 0
        @test stopped.status == Interrupted
    end

    @testset "finite pieces" begin
        for (rules, maxsize) in ((lattice, 3), (polyominoes, 3), (turned, 3), (cubes, 2), (keyedcubes, 2))
            for t in tilings(rules; maxsize)
                # the number of bonds is a polynomial in the number of repeats, whose leading term counts the bonds of
                # the interior cells, once the piece is larger than the range of the bonds
                r = rank(t)
                pieces = [Polyform(t, n) for n in 2:(2 + r)]
                @test nparticles.(pieces) == [n^r * nparticles(t) for n in 2:(2 + r)]
                @test only(foldl((d, _) -> diff(d), 1:r; init=nbonds.(pieces))) == factorial(r) * nbonds(t)
                @test 2 * nbonds(t) + length(exposedsitelocs(t)) == nsites(t)
            end
        end
        @test nbonds(Polyform(Tiling(Polyform(lattice, 1), [x, y]), (2, 3))) == 7
        @test nbonds(Polyform(only(filter(t -> rank(t) == 3, tilings(cubes; maxsize=1))), 3)) == 54
        @test_throws ArgumentError Polyform(Tiling(Polyform(lattice, 1), [x, y]), (2, 3, 1))
        @test_throws ArgumentError Polyform(Tiling(Polyform(lattice, 1), [x, y]), 0)
    end

    @testset "findrepeat" begin
        @test isnothing(findrepeat(Polyform(lattice, 1)))
        @test findrepeat(polygen(chain; maxsize=2)[end]) == only(tilings(chain; maxsize=1))

        # the ring of four squares contains no repeat, and neither does any part of it
        @test all(p -> isnothing(findrepeat(p)), polygen(BindingRules([1 1 1 2], UnitSquare)))

        repeats = filter(!isnothing, map(findrepeat, polygen(turned; maxsize=4)))
        @test !isempty(repeats)
        @test all(t -> rank(t) == 1 && t in tilings(turned; maxsize=3), repeats)

        # a chain of tetrahedra repeats by a screw but not by a translation
        tetrahedra = BindingRules([1 1 1 1], SymmetricUnitTetrahedron)
        @test isbounded(tetrahedra) == false
        found = filter(!isnothing, map(findrepeat, polygen(tetrahedra; maxsize=4)))
        @test !isempty(found) && all(t -> isscrew(t), found)
    end

    @testset "screws" begin
        # each tetrahedron of the chain is turned by arccos(-2/3), which no number of repeats closes
        tetrahedra = BindingRules([1 1 1 2], UnitTetrahedron)
        helix = only(tilings(tetrahedra; maxsize=1))
        @test rank(helix) == 1 && nparticles(helix) == 1 && nbonds(helix) == 1
        @test rotation_angle(only(motions(helix)).psi) ≈ acos(-2 / 3)
        @test_throws ArgumentError latticevectors(helix)
        @test nparticles(Polyform(helix, 7)) == 7 && nbonds(Polyform(helix, 7)) == 6
        @test sprint(show, helix) == "Tiling{3}[n=1, rank=1, screw]"
        # longer cells, moved ones, and the opposite direction describe the same chain
        for n in 1:4
            g = only(motions(helix))
            power = foldl(*, fill(g, n))
            @test Tiling(Polyform(helix, n), [power]) == Tiling(Polyform(helix, n), [inv(power)]) == helix
        end
        v = SVector(1.0, 2.0, 3.0)
        @test Tiling(unitcell(translate(helix, v)), motions(translate(helix, v))) == helix
        @test_throws "without end" Tiling(Polyform(tetrahedra, 1), [Pose(zero(v), RotMatrix3(RotXYZ(0.3, 0, 0)))])

        # a turn of 120 degrees: three cubes repeat by a translation, and that is the same chain
        cubes120 = BindingRules([1 1 1 2], UnitCube)
        chain120 = only(tilings(cubes120; maxsize=3))
        piece = Polyform(chain120, 3)
        g = foldl(*, fill(only(motions(chain120)), 3))
        @test nparticles(chain120) == 1 && Tiling(piece, [g.x]) == chain120

        # cubes in a straight row are the same chain for every multiple of a quarter turn, and the translation is taken
        row = first(t for t in tilings(cubes; maxsize=1) if rank(t) == 1 && !isscrew(t))
        x = only(latticevectors(row))
        for k in 1:3
            quarter = RotMatrix3(AngleAxis(k * pi / 2, x...))
            c = only(unitcell(row).particles).pose.x
            @test Tiling(unitcell(row), [Pose(x + c - quarter * c, quarter)]) == row
        end

        # every piece of a chain repeats with the bonds of the tiling
        for rules in (tetrahedra, cubes120, BindingRules([1 1 2 1; 1 2 2 2; 1 3 2 4], UnitTetrahedron),
                      BindingRules([1 1 1 3; 1 2 2 1; 2 4 2 5], UnitCube))
            ts = tilings(rules; maxsize=3)
            @test allunique(ts) && Set(ts) == Set(t for p in polygen(rules; maxsize=3) for t in tilings(p))
            for t in ts
                rank(t) == 1 || continue
                @test composition(Polyform(t, 9)) - composition(Polyform(t, 8)) == composition(t)
                @test t in tilings(unitcell(t))
            end
        end
    end
end
