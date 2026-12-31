@testset "plotting" begin
    # every species must have a `plot_particlespecies!`
    # method reachable through `render`, and a polyform of them must draw as well.
    ext = Base.get_extension(Roly, :MakieExt)
    @test !isnothing(ext)

    tri = PolygonParticleSpecies(3)
    disk = PatchyDisk([0.0, 2π / 3, 4π / 3])
    # Distinct colors per face, so a rules table naming one bond leaves the other four inert
    # and the inert-site rendering below has something to grey out.
    cube = PolyhedronParticleSpecies(Cube())
    sphere = PatchySphere(Cube(), 1.0)

    for spcs in (tri, disk, cube, sphere, UnitTetrahedron, UnitDodecahedron, UnitPrism(5))
        @test render(spcs) isa Figure
    end

    # irregular polygons draw from their own corners, in either winding
    rect = PolygonParticleSpecies([[1, 0.5], [-1, 0.5], [-1, -0.5], [1, -0.5]])
    @test render(rect) isa Figure
    @test render(PolygonParticleSpecies(reverse(rect.corners))) isa Figure

    # A 3D polyform, drawn particle by particle at its bonded pose.
    opposite(p, i) = findfirst(j -> isapprox(dot(facenormal(p, i), facenormal(p, j)), -1; atol=1e-8), 1:nfaces(p))
    pairs = unique([minmax(i, opposite(Cube(), i)) for i in 1:6])
    rules = BindingRules(reduce(vcat, [[1 a 1 b] for (a, b) in pairs]), cube)
    polys = polygen(rules; maxsize=3)
    @test render(polys[end]) isa Figure

    # A 2D polyform, so the shared color resolution is covered in both dimensions.
    sys2d = BindingRules([1 1 1 1], tri)
    polys2d = polygen(sys2d; maxsize=3)
    @test render(polys2d[end]) isa Figure

    ### keyword arguments of `render` and `polyformplot!`
    style = (; strokewidth=1, strokecolor=:gray, cornerradius=0.05, thickness=0.1, siteradius=0.2, border=0.1,
             alpha=0.5, sitecolor=(_, i) -> ext.INERT_COLOR, interiorcolor=:white)
    # every species accepts the full set and ignores what does not apply to it
    for p in (tri, disk, cube, sphere, polys[end], polys2d[end])
        @test render(p; style...) isa Figure
    end
    @test_throws Exception render(tri; notanattribute=1)

    # `speciesindex` selects which species of the rules a bare species is drawn as
    two = BindingRules([1 1 2 2], tri)
    ax = Axis(Figure()[1, 1])
    sitecolors(i) = only(polyformplot!(ax, tri; speciesindex=i, bindingrules=two).plots).color[]
    @test sitecolors(1) != sitecolors(2)

    fig = render(polys2d[end]; figure=(; size=(200, 150)), axis=(; title="trimer"))
    @test size(fig.scene) == (200, 150)
    @test only(c for c in fig.content if c isa Axis).title[] == "trimer"

    ax = Axis(Figure()[1, 1])
    plot = polyformplot!(ax, polys2d[end]; strokewidth=0.5, alpha=0.5)
    @test length(plot.plots) == nparticles(polys2d[end])
    @test all(sc.strokewidth[] == 0.5 && sc.alpha[] == 0.5 for sc in plot.plots)

    # `alpha` scales the opacity of a merged mesh, for a bare species as for a polyform
    meshalpha(plot) = [c.alpha for c in only(plot.plots).color[]]
    ax3 = Axis3(Figure()[1, 1])
    @test meshalpha(polyformplot!(ax3, cube; alpha=0.5)) ≈ 0.5 .* meshalpha(polyformplot!(ax3, cube))
    @test meshalpha(polyformplot!(ax3, polys[end]; alpha=0.5)) ≈ 0.5 .* meshalpha(polyformplot!(ax3, polys[end]))

    # `sitecolor` and `border` reach the mesh of a polyhedron
    @test all(c -> ext.RGBf(c) == ext.RGBf(ext._shade(ext.INERT_COLOR, 0.35)) ||
                   ext.RGBf(c) == ext.RGBf(ext.INERT_COLOR),
              only(polyformplot!(ax3, cube; sitecolor=(_, i) -> ext.INERT_COLOR).plots).color[])
    @test ext.particlemesh(cube; border=0.2)[1] != ext.particlemesh(cube)[1]

    ### a tiling draws its cell on top of fainter copies
    square = Tiling(Polyform(BindingRules([1 1 1 3; 1 2 1 4], UnitSquare), 1), [[1.0, 0.0], [0.0, 1.0]])
    crystal = only(filter(t -> length(latticevectors(t)) == 3, tilings(rules; maxsize=1)))
    helix = only(tilings(BindingRules([1 1 1 2], UnitTetrahedron); maxsize=1))
    for t in (square, crystal, helix)
        @test render(t; showlattice=true, style...) isa Figure
        @test render(t; showlattice=true, pose=t.particles[1].pose) isa Figure
    end
    opacities(; kwargs...) = [sc.alpha[] for sc in polyformplot!(ax, square; kwargs...).plots]
    @test opacities() == [fill(0.4, 8); 1]
    @test opacities(; copies=2, copyalpha=0.2, alpha=0.5) == [fill(0.1, 24); 0.5]
    @test opacities(; copies=(1, 0)) == [0.4, 0.4, 1]
    @test opacities(; copies=0) == [1]
    faint = first(polyformplot!(ax, square).plots)
    @test ext.Makie.to_color(faint.strokecolor[]).alpha ≈ 0.4
    @test length(polyformplot!(ax, square; showlattice=true).plots) == 10
    @test length(only(polyformplot!(ax3, crystal).plots).color[]) == 27 * length(ext.particlemesh(cube)[1])
    @test_throws ArgumentError ext.plot_tiling!(ax, square; copies=(1, 1, 1))

    ### a meta-particle draws as the polyform it wraps
    metaseed = first(p for p in polys if nparticles(p) == 2)
    mp = MetaParticleSpecies(metaseed)
    @test render(mp) isa Figure
    @test render(mp; bindingrules=BindingRules(mp)) isa Figure
    # and a whole meta-assembly draws too
    @test render(polygen(BindingRules(mp); maxsize=2)[end]) isa Figure

    # its exposed sites keep their colors; everything else is one wash of the species color
    si, exposed = ext._metasites(mp, nothing, nothing, nothing)
    @test length(exposed) == nsites(mp)
    @test Set(keys(exposed)) == Set(Roly.opensitelocs(metaseed))
    parts = ext._metaparts(mp, Roly.Pose{3,Float64}(), nothing, nothing, nothing, nothing)
    @test length(parts) == nparticles(metaseed)
    wash = ext.RGBf(ext.INERT_COLOR)
    for (p, (_, _, _, sitecolor)) in enumerate(parts), k in 1:nsites(cube)
        want = get(exposed, ParticleSiteLoc(p, k), wash)
        @test sitecolor(0, k) == want
    end
    # every exposed color stays clear of the interior one. A species palette ramps from pale to
    # dark, so a tinted species color would land on its pale end and the two would not read apart
    chan(c) = (ext.RGBf(c).r, ext.RGBf(c).g, ext.RGBf(c).b)
    apart(a, b) = sum(abs, chan(a) .- chan(b))
    @test minimum(apart(c, wash) for c in values(exposed)) > 0.25

    # the sites a bond inside the cluster consumes are exactly the washed ones
    @test count(((p, k),) -> get(exposed, ParticleSiteLoc(p, k), wash) == wash,
                [(p, k) for p in 1:nparticles(metaseed) for k in 1:nsites(cube)]) ==
          nparticles(metaseed) * nsites(cube) - nsites(mp)

    # a site the *new* rules leave inert is drawn inert, whatever it was inside the polyform.
    # The default colors repeat across the two copies, so naming one site makes every site
    # sharing its color live -- colors are the whole interface to the rules.
    onebond = BindingRules([1 1 1 2], mp)
    _, inertexposed = ext._metasites(mp, 1, onebond, nothing)
    inertcount = count(i -> Roly.isinert(onebond, SpeciesSiteLoc(1, i)), 1:nsites(mp))
    @test 0 < inertcount < nsites(mp)
    @test count(==(ext.INERT_COLOR), values(inertexposed)) == inertcount

    # the merged mesh is the constituents' meshes, and nothing else
    geom = ext.particlemesh(mp)
    one = ext.particlemesh(cube)
    @test length(geom[1]) == nparticles(metaseed) * length(one[1])
    @test length(geom[2]) == nparticles(metaseed) * length(one[2])

    # An explicitly passed `speciesindex` picks the palette instead of being overridden by
    # the default of 1.
    _, _, colors1, bonding1 = ext._resolve_colors(cube, 1, nothing, nothing)
    _, _, colors2, _ = ext._resolve_colors(cube, 2, nothing, nothing)
    @test length(colors1) == length(colors2) == nsites(cube)
    @test colors1 != colors2
    # With no rules in scope every site counts as bonding, so nothing is tinted away.
    @test all(bonding1)

    # By default inert site are greyed out, which is what markers do.
    rules = BindingRules([1 1 1 6], cube)
    _, pal, colors, bonding = ext._resolve_colors(cube, 1, rules, nothing)
    @test count(!, bonding) == 4
    for i in 1:nsites(cube)
        @test (colors[i] == ext.INERT_COLOR) == !bonding[i]
    end
    # A polyhedron keeps the species hue throughout and separates by tint instead.
    _, pal, colors, _ = ext._resolve_colors(cube, 1, rules, nothing; bond_tint=ext.FACE_TINT, inert_color=nothing)
    for i in 1:nsites(cube)
        want = ext._tint(pal[i], bonding[i] ? ext.FACE_TINT : ext.BODY_TINT)
        @test colors[i] == want
    end
    # Tinting is skipped entirely when a `sitecolor` callback is given.
    _, _, colors, _ = ext._resolve_colors(cube, 1, rules, (_, i) -> ext.INERT_COLOR)
    @test all(==(ext.INERT_COLOR), colors)
end
