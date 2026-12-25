# Tests for triangulated surfaces, lines and polygons; those that require Meshes.jl or GeoIO.jl are in test_GeoIO.jl
using Test, GeophysicalModelGenerator

dir = mktempdir()
vtu(name) = read(joinpath(dir, name * ".vtu"), String)
ncells(name) = parse(Int, match(r"NumberOfCells=\"(\d+)\"", vtu(name))[1])

# triangulated box; `overturned` surfaces and bodies are made from it
function box(xlim, ylim, zlim)
    V = [[x, y, z] for z in zlim for y in ylim for x in xlim]
    T = [1 3 2; 2 3 4; 5 6 7; 6 8 7; 1 2 5; 2 6 5; 3 7 4; 4 7 8; 1 5 3; 3 5 7; 2 4 6; 4 8 6]'
    return getindex.(V, 1), getindex.(V, 2), getindex.(V, 3), Matrix(T)
end

@testset "constructors" begin
    lon, lat, depth = [10.0, 11.0, 11.0, 10.0], [40.0, 40.0, 41.0, 41.0], [0.0, 0.0, -20.0, -20.0]
    surf = TriSurfData{:geo}(lon, lat, depth, [1 1; 2 3; 3 4], (Slip = [0.0, 0.0, 1.0, 1.0], V = (lon, lat, depth)), (Name = ["A", "B"],))
    @test size(surf) == 2
    @test all(coordinate_grids(surf) .≈ (lon, lat, depth))
    @test surf.triangles == [1 1; 2 3; 3 4]
    @test surf.fields.V == (lon, lat, depth)
    @test surf.cellfields.Name == ["A", "B"]
    @test extrema(surf)[3] == (-20.0, 0.0)
    @test occursin("triangles : 2", sprint(show, surf))
    # units are converted, also those of the depth of geographic data
    @test coordinate_grids(TriSurfData{:geo}(lon, lat, depth * 1000 * m, [1 1; 2 3; 3 4]))[3] ≈ depth
    @test coordinate_grids(TriSurfData{:cart}([0, 1000, 0]m, [0, 0, 1]km, [0, 0, 0], [1; 2; 3;;]))[1] ≈ [0, 1, 0]
    # the data is copied
    x, name = [0.0, 1.0, 0.0], ["A"]
    copied = TriSurfData{:cart}(x, [0, 0, 1], 0, [1; 2; 3;;], (X = x,), (Name = name,))
    x[1] = 5; name[1] = "B"
    @test copied.x[1] == copied.fields.X[1] == 0 && copied.cellfields.Name == ["A"]

    @test_throws DimensionMismatch TriSurfData{:geo}(lon, lat, depth[1:3], [1; 2; 3;;])
    @test_throws DimensionMismatch TriSurfData{:geo}(lon, lat, depth, [1; 2; 3;;], (a = [1.0],))
    @test_throws BoundsError TriSurfData{:geo}(lon, lat, depth, [1; 2; 5;;])
    @test_throws ArgumentError TriSurfData{:polar}(lon, lat, depth, [1; 2; 3;;])
    @test_throws ArgumentError TriSurfData{:utm}(lon, lat, depth, [1; 2; 3;;])
    @test_throws ArgumentError TriSurfData{:cart}(lon, lat, [0, 0, 0, NaN], [1; 2; 3;;])
    @test_throws DimensionMismatch TriSurfData{:geo}(lon, lat, depth, [1; 2; 3;;], (V = (lon, lat, depth[1:3]),))

    lines = LineData{:geo}([(lon, lat, 0.0), (lon[1:2], lat[1:2], [-1.0, -2.0])], (Name = ["A", missing], Rate = [1.0, 2.0]))
    @test size(lines) == 2
    @test geometry_rings(lines)[2] == [([10.0, 11.0], [40.0, 40.0], [-1.0, -2.0])]
    @test_throws ArgumentError LineData{:geo}([([1.0], [1.0], 0.0)])

    outline, hole = ([0, 10, 10, 0, 0], [0, 0, 10, 10, 0], 0), ([2, 4, 4, 2], [2, 2, 4, 4], 0)
    units = PolygonData{:cart}([[outline, hole], hole], (Unit = ["Granite", "Schist"],))
    @test length.(geometry_rings(units)) == [2, 1]
    @test length(geometry_rings(units)[1][1][1]) == 4        # the repeated point is removed
    borders = LineData(units)
    @test size(borders) == 3
    @test borders.fields.Hole == [0, 1, 0]
    @test borders.fields.Unit == ["Granite", "Granite", "Schist"]

    outlines = [(; name = "Adria", closed = true, x = [0.0, 1.0, 1.0], y = [0.0, 0.0, 1.0]), (; name = "Trench", closed = false, x = [0.0, 1.0], y = [0.0, 2.0])]
    @test LineData{:cart}(outlines).fields.Name == ["Adria", "Trench"]
    @test PolygonData{:cart}(outlines; z = -3).fields.Name == ["Adria"]
end

@testset "surface from grid" begin
    X, Y, Z = xyz_grid(0:4, 0:3, 0)
    Z = Z .- X
    full = TriSurfData(CartData(X, Y, Z, (Z = Z,)))
    @test size(full) == 2 * 4 * 3
    @test full.fields.Z ≈ coordinate_grids(full)[3]
    Z[1, 1, 1] = NaN; Z[3, 2, 1] = NaN
    holes = TriSurfData(CartData(X, Y, Z, (Z = Z,)))
    # a cell with one missing corner keeps one triangle: 1 cell at the corner and 4 around the other point
    @test size(holes) == 24 - 5
    @test length(coordinate_grids(holes)[1]) == 18
    @test_throws ArgumentError TriSurfData(CartData(xyz_grid(0:4, 0:3, 0:2)))
end

@testset "coordinate transformations" begin
    proj = ProjectionPoint(; Lon = 10.5, Lat = 45.0)
    Lon, Lat, Depth = lonlatdepth_grid(10:0.5:11, 44.5:0.5:45.5, -5)
    grid = GeoData(Lon, Lat, Depth, (Z = Depth,))
    surf = TriSurfData(grid)
    # same as the transformations of the gridded data structures
    for (tri, ref) in ((convert2UTMzone(surf, proj), convert2UTMzone(grid, proj)), (convert2CartData(surf, proj), convert2CartData(grid, proj)))
        @test all(isapprox.(coordinate_grids(tri), vec.(coordinate_grids(ref)); rtol = 1.0e-10))
        @test tri.fields.Z == surf.fields.Z
    end
    back = convert(TriSurfData{:geo}, convert2UTMzone(convert2CartData(surf, proj), proj))
    @test all(isapprox.(coordinate_grids(back), coordinate_grids(surf); atol = 1.0e-8))
    lines = LineData{:geo}([([10.0, 11], [44.0, 45], -1)], (a = [1],))
    @test convert2CartData(lines, proj).fields.a == [1]
    polygons = PolygonData{:geo}([([10.0, 11, 11], [44.0, 45, 44], -1)], (a = [1],))
    @test convert(PolygonData{:geo}, convert2UTMzone(polygons, proj)).fields.a == [1]
    @test_throws ArgumentError convert2CartData(convert2UTMzone(surf, proj), ProjectionPoint(; Lon = 20, Lat = 45))

    fe = convert2FEData(surf)
    @test fe isa FEData{3, 3}
    @test TriSurfData{:geo}(fe).triangles == surf.triangles
end

@testset "location relative to surfaces" begin
    body = TriSurfData{:cart}(box((-2.5, 2.5), (-1.5, 3.5), (-8.5, -3.5))...)
    Grid = CartData(xyz_grid(-5:5, -5:5, -10:0))
    X, Y, Z = coordinate_grids(Grid)
    exact = @. abs(X) < 2.5 && -1.5 < Y < 3.5 && -8.5 < Z < -3.5
    @test inside_closed_surface(Grid, body) == exact
    # points of the grid on vertices and edges of the triangles
    body2 = TriSurfData{:cart}(box((-2, 2), (-2, 2), (-8.5, -3.5))...)
    @test count(inside_closed_surface(Grid, body2)) in (4 * 4 * 5, 5 * 5 * 5)
    cgrid = create_CartGrid(size = (11, 11, 11), x = (-5.0, 5.0), y = (-5.0, 5.0), z = (-10.0, 0.0))
    @test inside_closed_surface(cgrid, body) == exact
    @test size(inside_closed_surface(cgrid, body; cell = true)) == (10, 10, 10)
    lid = TriSurfData{:cart}([-6.0, 6, 0], [-6.0, -6, 9], [-3.5, -3.5, -3.5], [1; 2; 3;;])
    @test_logs (:warn, r"not closed") inside_closed_surface(Grid, lid)
    @test_throws ArgumentError inside_closed_surface(GeoData(lonlatdepth_grid(1:3, 1:3, -3:0)), body)

    # above and below agree with the gridded surface
    XS, YS, _ = xyz_grid(-6:6, -6:6, 0)
    S = CartData(XS, YS, -5.3 .+ 0.2 .* XS, (Z = XS,))
    @test above_surface(Grid, TriSurfData(S)) == above_surface(Grid, S)
    @test below_surface(Grid, TriSurfData(S)) == below_surface(Grid, S)
    # an overturned surface: a fold with 3 sheets for 0 < x < 2
    fold = TriSurfData{:cart}(
        repeat([-6.0, 2, 0, 6], 2), repeat([-6.0, 6]; inner = 4), repeat([-2.0, -2.5, -6.5, -7.5], 2),
        reduce(hcat, [[i i + 1; i + 1 i + 5; i + 4 i + 4] for i in 1:3])
    )
    above, below = above_surface(Grid, fold), below_surface(Grid, fold)
    @test above .+ below == ones(size(Grid))
    ix(x) = x + 6; iz(z) = z + 11
    @test above[ix(1), 6, iz.([-1, -3, -6, -9])] == [true, false, true, false]

    depth = surface_depthmap(fold, -5:5, -5:5)
    @test depth isa CartData
    @test depth.fields.NumberOfSheets[ix(1), 6, 1] == 3
    @test depth.fields.Bottom[ix(1), 6, 1] ≈ -6.5 - 1 / 6 atol = 1.0e-4
    @test depth.fields.Top[ix(-2), 6, 1] ≈ -2.25 atol = 1.0e-4
    @test isnan(surface_depthmap(fold, -10:10, -5:5).fields.Top[1])

    volume = CartData(X, Y, Z, (T = X .+ 2Z, V = (X, Y, Z)))
    onbody = interpolate_datafields(volume, body)
    x, y, z = coordinate_grids(onbody)
    @test onbody.fields.T ≈ x .+ 2z
    @test onbody.fields.V[3] ≈ z
end

@testset "cross-sections" begin
    body = box((-2, 2), (-2, 2), (-8, -4))
    surf = TriSurfData{:cart}(body..., NamedTuple(), (Name = fill("A", 12),))
    len(l) = sum(sum(hypot.(diff.(r)...)) for g in geometry_rings(l) for r in g)
    section = cross_section(surf; Depth_level = -5)
    @test size(section) == 1                    # one closed line
    ring = geometry_rings(section)[1][1]
    @test all(first(c) ≈ last(c) for c in ring) && len(section) ≈ 16
    @test all(ring[3] .≈ -5)
    @test len(cross_section(surf; Lon_level = 0.5)) ≈ 16
    @test len(cross_section(surf; Lat_level = 2.0 - 1.0e-9)) ≈ 16
    diagonal = cross_section(surf; Start = (-3, -3), End = (3, 3), split_by = :Name)
    @test len(diagonal) ≈ 8 + 8sqrt(2)
    @test diagonal.fields.Name == ["A"]
    # the profile ends within the body: only its top and bottom, and one side
    clipped = cross_section(surf; Start = (-3, 0.5), End = (0, 0.5))
    @test len(clipped) ≈ 4 + 2 * 2
    @test maximum(coordinate_grids(clipped)[1]) ≈ 0 atol = 1.0e-12
    within = cross_section(surf; Start = (-1, 0.5), End = (1, 0.5))
    @test size(within) == 2 && len(within) ≈ 4
    @test isnothing(cross_section(surf; Depth_level = -1))
    @test_throws ArgumentError cross_section(surf)
    @test_throws ArgumentError cross_section(surf; Start = (0, 0))

    # two bodies with different names
    x, y, z, t = body
    two = TriSurfData{:cart}([x; x .+ 10], [y; y], [z; z], [t t .+ 8], NamedTuple(), (Name = [fill("A", 12); fill("B", 12)],))
    @test sort(cross_section(two; Depth_level = -5, split_by = :Name).fields.Name) == ["A", "B"]
end

@testset "extract_subvolume" begin
    surf = TriSurfData(CartData(xyz_grid(0:10, 0:10, 0)))
    part = extract_subvolume(surf; X_level = (2, 5), Y_level = (0, 3))
    @test size(part) == 2 * 3 * 3
    @test extrema(part)[1] == (2, 5) && length(coordinate_grids(part)[1]) == 16
    line = LineData{:geo}([([0.0, 1, 2, 3, 4, 5], [0.0, 0, 5, 0, 0, 0], 0)], (Name = ["A"],))
    cut = extract_subvolume(line; Lat_level = (-1, 1), Lon_level = (0, 4))
    @test cut.fields.Name == ["A", "A"]
    @test [r[1][1] for r in geometry_rings(cut)] == [[0, 1], [3, 4]]
    polygons = PolygonData{:geo}([([0.0, 1, 1], [0.0, 0, 1], 0), ([5.0, 6, 6], [0.0, 0, 1], 0)], (a = [1, 2],))
    @test extract_subvolume(polygons; Lon_level = (5.5, 9)).fields.a == [2]
    @test_throws ArgumentError extract_subvolume(polygons; Lon_level = (50, 60))
    @test_throws ArgumentError extract_subvolume(polygons; X_level = (0, 6))
    @test extract_subvolume(polygons; Lon_level = (5.5, 9), Depth_level = (-100m, 100m)).fields.a == [2]
end

@testset "save and load" begin
    # columns with a mixture of number types, and with missing ones
    mixed = LineData{:geo}([([0.0, 1.0], [0.0, 1.0], z) for z in 0:2], (A = Union{Int64, Float64}[1, 2.5, 3], B = Any[1, missing, 2.5]))
    @test mixed.fields.A isa Vector{Float64}
    @test isequal(mixed.fields.B, [1.0, missing, 2.5]) && eltype(mixed.fields.B) == Union{Missing, Float64}
    @test isnothing(write_paraview(mixed, joinpath(mktempdir(), "mixed"), verbose = false))
    @test isequal(GeophysicalModelGenerator.vtk_values(Union{Int64, Float64}[1, 2.5]), [1.0, 2.5])

    # large amounts of text are written as numbers with a list of the values, as Paraview needs very long to read them otherwise
    dir, n = mktempdir(), 3000
    text = LineData{:geo}(fill(([0.0, 1.0], [0.0, 1.0], 0.0), n), (Long = [("AB"^100) * string(i % 3) for i in 1:n], Short = string.(1:n)))
    write_paraview(text, joinpath(dir, "text"), verbose = false)
    header = String(filter(isascii, map(Char, read(joinpath(dir, "text.vtu")))))
    @test occursin(r"type=\"Int64\" Name=\"Long  \[\]\"", header) && occursin("Long values", header)
    @test occursin(r"type=\"String\" Name=\"Short  \[\]\"", header) && !occursin("Short values", header)
    @test GeophysicalModelGenerator.number_strings(["b", "a", "b"]) == ([1, 2, 1], ["b", "a"])

    names = ["A", missing]
    surf = TriSurfData{:utm}([0.0, 1, 1, 0], [0.0, 0, 1, 1], zeros(4), [1 1; 2 3; 3 4], (V = (ones(4), ones(4), ones(4)), T = ones(4)K), (Name = names,), Dict("a" => 1); zone = 33, northern = false)
    lines = LineData{:geo}([(rand(3), rand(3), rand(3)), (rand(2), rand(2), 0)], (Name = names, a = [1, 2]))
    outline, hole = ([0, 10, 10, 0], [0, 0, 10, 10], 0), ([2, 4, 4, 2], [2, 2, 4, 4], 0)
    polygons = PolygonData{:cart}([[outline, hole], hole], (Name = names, a = [1, 2]))
    for data in (surf, lines, polygons), compress in (false, true)
        save_GMG("geometry", data; dir, compress)
        loaded = load_GMG("geometry", dir)
        @test typeof(loaded) == typeof(data)
        @test all(coordinate_grids(loaded) .≈ coordinate_grids(data))
        @test isequal(loaded.fields, data.fields)
        @test loaded.atts == data.atts
        if data isa TriSurfData
            @test loaded.triangles == data.triangles && isequal(loaded.cellfields.Name, names)
            @test (loaded.zone, loaded.northern) == (33, false)
        else
            @test length.(geometry_rings(loaded)) == length.(geometry_rings(data))
        end
    end
    fe = FEData(rand(3, 4), [1; 2; 3; 4;;], (T = rand(4),))
    save_GMG("fe", fe; dir)
    @test load_GMG("fe", dir).fields == fe.fields
    q1 = Q1Data(xyz_grid(0:2, 0:2, 0:2))
    save_GMG("q1", q1; dir)
    @test load_GMG("q1", dir) isa Q1Data
end

@testset "Paraview" begin
    Name = ["A", missing]
    surf = TriSurfData{:geo}([10.0, 11, 11, 10], [40.0, 40, 41, 41], [0.0, 0, -20, -20], [1 1; 2 3; 3 4], (V = (zeros(4), zeros(4), ones(4)),), (; Name, Slip = [1.0, 2.0]))
    @test isnothing(write_paraview(surf, "surf"; directory = dir, verbose = false))
    @test ncells("surf") == 2 && occursin("Name", vtu("surf"))
    @test surf.fields.V == (zeros(4), zeros(4), ones(4))     # not changed by the transformation of vectors
    # the points and vectors are those of GeoData
    X, Y, Z = map(x -> reshape(x, :, 1, 1), coordinate_grids(surf))
    ref = convert(ParaviewData, GeoData(X, Y, Z, (V = (zero(X), zero(X), one.(X)),)))
    @test all(GeophysicalModelGenerator.rotate_vectors(surf, surf.fields, coordinate_grids(surf)).V .≈ vec.(ref.fields.V))

    lines = LineData{:geo}([([10.0, 11, 12], [40.0, 40, 41], -1), ([1.0, 2], [1.0, 2], 0)], (; Name))
    write_paraview(lines, "lines"; directory = dir, verbose = false)
    @test ncells("lines") == 2 && occursin("Depth  [km]", vtu("lines"))

    outline, hole = ([0, 10, 10, 0], [0, 0, 10, 10]), ([2, 4, 4, 2], [2, 2, 4, 4])
    flat = PolygonData{:cart}([[(outline..., 0), (hole..., 0)], (hole..., 0)], (; Name))
    write_paraview(flat, "polygons"; directory = dir, verbose = false)
    @test ncells("polygons") == 3
    write_paraview(flat, "filled"; filled = true, directory = dir, verbose = false)
    @test ncells("filled") == 8 + 2
    # triangles cover the polygon without its hole, also if it is vertical
    area(t, u, v) = abs((u[t[2]] - u[t[1]]) * (v[t[3]] - v[t[1]]) - (u[t[3]] - u[t[1]]) * (v[t[2]] - v[t[1]])) / 2
    for rings in ([(outline..., zeros(4)), (hole..., zeros(4))], [(zeros(4), outline...), (zeros(4), hole...)])
        p = [reduce(vcat, getindex.(rings, k)) for k in 1:3]
        u, v = filter(c -> any(!=(0), c), p)
        @test sum(t -> area(t, u, v), GeophysicalModelGenerator.triangulate_rings(rings)) ≈ 96
    end

    # other elements of FEData
    for (n, dim, vtk_type) in ((2, 3, 3), (3, 3, 5), (4, 2, 9), (4, 3, 10), (6, 3, 13))
        write_paraview(FEData(rand(dim, n), collect(1:n)[:, :], (T = rand(n),)), "fe$n$dim"; directory = dir, verbose = false)
        @test ncells("fe$n$dim") == 1
    end
    @test_throws ErrorException write_paraview(FEData(rand(3, 5), collect(1:5)[:, :]), "fe"; directory = dir)
    @test_throws ArgumentError write_paraview(FEData(rand(3, 5), collect(1:5)[:, :]), "fe"; directory = dir, celltype = GeophysicalModelGenerator.VTKCellTypes.VTK_QUAD)

    write_paraview(create_CartGrid(size = (3, 4), x = (0.0, 1.0), z = (0.0, 1.0)), "grid"; directory = dir, verbose = false)
    @test isfile(joinpath(dir, "grid.vts"))
    points = GeoData([1.0, 2], [1.0, 2], [-1.0, -2], (a = [1, 2],))
    write_paraview(ProfileData(VolData = GeoData(lonlatdepth_grid(1:3, 1, -3:0)), PointData = (EQ = points,)), "profile"; directory = dir, verbose = false)
    @test isfile(joinpath(dir, "profile_Vol.vts")) && isfile(joinpath(dir, "profile_Point_EQ.vtu"))
end

@testset "screenshot on a profile with a kink" begin
    file = joinpath(pkgdir(GeophysicalModelGenerator), "test", "test.png")
    straight = redirect_stdout(() -> screenshot_to_CartData(file, (0.0, 0.0, -10.0), (7.0, 0.0, 0.0)), devnull)
    kinked = redirect_stdout(() -> screenshot_to_CartData(file, [(0, 0), (3, 0), (3, 4)], (-10, 0)), devnull)
    X, Y, Z = coordinate_grids(kinked)
    s = coordinate_grids(straight)[1]
    @test X ≈ min.(s, 3) && Y ≈ max.(s .- 3, 0) && Z ≈ coordinate_grids(straight)[3]
    @test kinked.fields.colors == straight.fields.colors
    geo = redirect_stdout(() -> screenshot_to_GeoData(file, [(5.0, 44.0), (6.0, 44.5), (6.5, 46.0)], (-80, 5)), devnull)
    @test geo isa GeoData && all(extrema(geo.lon.val) .≈ (5.0, 6.5)) && all(extrema(geo.lat.val) .≈ (44, 46))
    part = redirect_stdout(() -> screenshot_to_CartData(file, [(0, 0), (3, 0), (3, 4)], (-10, 0); Distance_extent = (1, 2)), devnull)
    @test all(extrema(part.x.val) .≈ (1, 2))
end
