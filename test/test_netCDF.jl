# Tests of saving GMG data structures as netCDF files
using Test, GeophysicalModelGenerator, NCDatasets, Dates

const GMG = GeophysicalModelGenerator
dir = mktempdir()

# equality of data structures, including the types of the values
same(a, b) = typeof(a) == typeof(b) && isequal(a, b)
same(a::Tuple, b::Tuple) = length(a) == length(b) && all(map(same, a, b))
same(a::NamedTuple, b::NamedTuple) = keys(a) == keys(b) && same(values(a), values(b))
same(a::AbstractArray, b::AbstractArray) = eltype(a) == eltype(b) && isequal(a, b)
same(a::AbstractDict, b::AbstractDict) = isequal(a, b)
const Structure = Union{GeoData, CartData, UTMData, Q1Data, CartGrid, FEData, GMG.AbstractGeometryData, ImplicitModelData, EGMSData, ProfileData}
function same(a::Structure, b::Structure)
    typeof(a) == typeof(b) || return false
    differing = filter(n -> !same(getfield(a, n), getfield(b, n)), fieldnames(typeof(a)))
    isempty(differing) || @info "$(nameof(typeof(a))) differs in $differing"
    return isempty(differing)
end
same(a::GMG.GeoUnit, b::GMG.GeoUnit) = same(collect(a.val), b.val) && a.unit == b.unit

function roundtrip(data; kwargs...)
    save_netCDF("data", data; dir, kwargs...)
    return load_netCDF("data", dir)
end
contents(f) = NCDataset(f, joinpath(dir, "data.nc"))

@testset "grids" begin
    X = lonlatdepth_grid(10:0.5:12, 40:43, (-20:5:-10)km)
    V = (rand(5, 4, 3), rand(5, 4, 3), rand(5, 4, 3))
    fields = (T = X[1] .* 1K, V, phase = rand(Int32, 5, 4, 3), depth = Float32.(rand(5, 4, 3)), var"rho/1 " = rand(5, 4, 3) .* 1kg / m^3)
    atts = Dict("author" => "A. Übel", "year" => 2020, "limits" => [1.5, 2.5], "Conventions" => "none", "units" => Dict("T" => "K", "sub" => Dict("a" => 1.5)), "none" => Dict())
    geo = GeoData(X..., fields, atts)
    for compress in (false, true, 9)
        loaded = roundtrip(geo; compress)
        @test same(loaded.fields, fields) && same(loaded.depth, geo.depth) && same(loaded.lon, geo.lon)
        @test loaded.atts == Dict("author" => "A. Übel", "year" => 2020, "limits" => [1.5, 2.5], "source_Conventions" => "none", "units" => Dict("T" => "K", "sub" => Dict("a" => 1.5)), "none" => Dict())
    end
    contents() do ds
        # axes instead of 3D arrays, as other software expects
        @test ds["lon"][:] == 10:0.5:12 && ds["depth"][:] == -20:5:-10 && dimnames(ds["T"]) == ("lon", "lat", "depth")
        @test ds["lat"].attrib["units"] == "degrees_north" && ds["T"].attrib["units"] == "K" && ds["rho_1"].attrib["units"] == "kg m^-3"
        @test ds["V_2"][:, :, :] == V[2] && haskey(ds, "depth_")
        @test ds["crs"].attrib["grid_mapping_name"] == "latitude_longitude"
    end

    # curved grids, surfaces with holes, profiles, points
    x, y, z = xyz_grid(0:4, 0:3, -2:0)
    curved = CartData(x, y, z .* (1 .+ x ./ 10), (; x))
    @test same(roundtrip(curved), curved)
    contents(ds -> @test dimnames(ds["x"]) == ("x",) && dimnames(ds["z"]) == ("x", "y", "nz") && ds["x_"].attrib["coordinates"] == "z")
    x, y, z = xyz_grid(0:4, 0:3, 0)
    z[2, 2, 1] = NaN
    surface = CartData(x, y, z, (; z))
    @test same(roundtrip(surface), surface)
    contents(ds -> @test ismissing(ds["z"][2, 2, 1]))       # missing data for other software
    profile = CartData(reshape(1.0:6, 3, 1, 2), reshape(2.0:7, 3, 1, 2), reshape(6.0:-1:1, 3, 1, 2), (a = rand(3, 1, 2),))
    @test same(roundtrip(profile).fields, profile.fields) && same(roundtrip(profile).y, profile.y)
    points = GeoData([1.0, 2, 3], [5.0, 5, 6], [-1.0, -2, -3], (Mag = [1.0, 2, 3], date = [DateTime(2020, 1, 2, 3, 4, 5, 6), DateTime(1800), DateTime(2100)]))
    @test same(roundtrip(points), points)
    contents(ds -> @test ds["date"][1] == DateTime(2020, 1, 2, 3, 4, 5, 6) && dimnames(ds["lon"]) == ("point",))
    single = GeoData([1.0], [2.0], [3.0], (a = [1],))
    @test same(roundtrip(single), single)

    utm = UTMData(xyz_grid((0:4) .+ 5.0e5, (0:3) .+ 5.0e6, -2:0)..., 33, false, (a = rand(5, 4, 3),))
    @test same(roundtrip(utm), utm)
    contents(ds -> @test ds["crs"].attrib["epsg_code"] == "EPSG:32733" && ds["crs"].attrib["longitude_of_central_meridian"] == 15)
    zones = UTMData([1.0, 2] .* 1.0e5, [3.0, 4] .* 1.0e5, [0.0, 0], [32, 33], [true, false], (a = [1, 2],))
    @test same(roundtrip(zones), zones)

    q1 = Q1Data(xyz_grid(0:4, 0:3, 0:2)..., (T = rand(5, 4, 3),), (phase = rand(1:3, 4, 3, 2), V = (rand(4, 3, 2), rand(4, 3, 2))))
    @test same(roundtrip(q1), q1)
    contents(ds -> @test ds["x_cell"][:] == 0.5:3.5 && dimnames(ds["phase"]) == ("x_cell", "y_cell", "z_cell"))
    q1 = Q1Data(xyz_grid(0:4, 0:3, 0:2))
    @test same(roundtrip(q1), q1)

    for grid in (create_CartGrid(size = 5, x = (0.0, 1.0)), create_CartGrid(size = (5, 6), x = (0.0, 1.0), z = (-3.0, 0.0)), create_CartGrid(size = (3, 4, 5), x = (0.0, 1.0), y = (2.0f0, 3.0f0), z = (-3.0, 0.0)))
        loaded = roundtrip(grid)
        @test typeof(loaded) == typeof(grid) && loaded.N == grid.N && all(loaded.coord1D .≈ grid.coord1D) && all(loaded.Δ .≈ grid.Δ)
    end
end

@testset "types of values" begin
    n = 4
    fields = (
        text = ["a", "", "ä/b", "missing"], with_missing = ["a", missing, "missing", "b"], int = [1, missing, 3, typemax(Int64)], float = [1.0, NaN, missing, Inf],
        logical = [true, false, true, true], maybe = [true, missing, false, true], day = [Date(2020, 1, i) for i in 1:n], small = UInt8[1, 2, 3, 255],
        quantity = [1.0, missing, 2.0, 3.0] .* 1K, empty = Union{Missing, Float64}[missing, missing, missing, missing],
    )
    lines = LineData{:geo}([([0.0, 1], [0.0, 1], i) for i in 1:n], fields)
    for compress in (false, true)
        loaded = roundtrip(lines; compress)
        for name in keys(fields)
            @test same(loaded.fields[name], lines.fields[name])
        end
    end
    # text on grids, and more of it than is written at once
    grid = CartData(xyz_grid(1:2, 1:3, 1:2)..., (name = reshape(["ä$i" for i in 1:12], 2, 3, 2), empty = fill("", 2, 3, 2)))
    @test same(roundtrip(grid; compress = true), grid)
    long = LineData{:cart}(fill(([0.0, 1], [0.0, 1], 0.0), 3000), (name = [i == 7 ? "x"^5000 : "ß$i" for i in 1:3000],))
    @test same(roundtrip(long; compress = true).fields, long.fields)
    @test filesize(joinpath(dir, "data.nc")) < 200_000
    # types that netCDF does not have
    data(a) = CartData([1.0, 2], [1.0, 2], [1.0, 2], (; a))
    @test same(roundtrip(data(1:2)).fields.a, [1, 2])
    @test same(roundtrip(data(Any[1, 2.5])).fields.a, [1.0, 2.5])
    @test same(roundtrip(data(Float16[1, 2])).fields.a, [1.0, 2.0])
    @test_throws "cannot hold" save_netCDF("other", data([1 + 2im, 3im]); dir)
    @test_throws DimensionMismatch save_netCDF("other", CartData([1.0, 2], [1.0, 2], [1.0, 2], (a = [1, 2], b = [1, 2, 3])); dir)
    @test_throws "ProjectionPoint" save_netCDF("other", ProjectionPoint(Lon = 10, Lat = 40); dir)
    @test_throws ArgumentError save_netCDF("other", data([1, 2]); dir, compress = 10)
    # an error leaves no files behind, and does not destroy an existing one
    @test readdir(dir) == ["data.nc"]
    before = read(joinpath(dir, "data.nc"))
    @test_throws "cannot hold" save_netCDF("data.nc", data([1im, 3im]); dir)
    @test read(joinpath(dir, "data.nc")) == before
    @test load_netCDF("data.nc", dir) isa CartData
    NCDataset(ds -> (ds.attrib["a"] = "b"), joinpath(dir, "foreign.nc"), "c")
    @test_throws "not written by save_netCDF" load_netCDF("foreign", dir)
    # unknown units
    NCDataset(joinpath(dir, "data.nc"), "a") do ds
        ds["a"].attrib["units"] = "furlong"
    end
    @test (@test_logs (:warn, r"furlong") load_netCDF("data", dir)).fields.a == [1.0, 2.0]
end

@testset "meshes and geometries" begin
    x, y, z = [10.0, 11, 11, 10], [40.0, 40, 41, 41], [0.0, 0, -20, -20]
    fields = (Slip = [1.0, 2, 3, 4], V = (x, y, z), node = [1, 2, 3, 4])
    for F in (:geo, :cart, :utm)
        zone = F == :utm ? (; zone = 33, northern = false) : (;)
        surf = TriSurfData{F}(x, y, z, [1 1; 2 3; 3 4], fields, (Name = ["A", missing],), Dict("a" => 1.5); zone...)
        @test same(roundtrip(surf), surf)
        lines = LineData{F}([(x, y, z), (x[1:2], y[1:2], 0)], (Name = ["A", missing], node_count = [1, 2]); zone...)
        @test same(roundtrip(lines), lines)
        outline, hole = ([0, 10, 10, 0], [0, 0, 10, 10], 0), ([2, 4, 4], [2, 2, 4], 0)
        polygons = PolygonData{F}([[outline, hole, hole], hole, [outline, hole]], (Unit = ["A", "B", "C"], V = ([1, 2, 3], [4, 5, 6])); zone...)
        @test same(roundtrip(polygons), polygons)
    end
    contents(ds -> @test ds["interior_ring"][:] == [0, 1, 1, 0, 0, 1] && ds["node_count"][:] == [10, 3, 7])
    save_netCDF("data", TriSurfData{:geo}(x, y, z, [1 1; 2 3; 3 4]); dir)
    contents(ds -> @test ds[ds["mesh"].attrib["face_node_connectivity"]][:, :] == [1 1; 2 3; 3 4])

    for (n, dim, element) in ((2, 3, "edge"), (3, 3, "face"), (4, 2, "face"), (4, 3, "volume"), (6, 3, "volume"), (8, 3, "volume"))
        fe = FEData(rand(dim, n), collect(1:n)[:, :], (T = rand(n), V = (rand(n), rand(n))), (region = [3],))
        @test same(roundtrip(fe), fe)
        contents(ds -> @test haskey(ds["mesh"].attrib, "$(element)_node_connectivity"))
    end
end

@testset "other data structures" begin
    model = ImplicitModelData([[0.0 50 100; 0 0 0; -30 -40 -32], [0.0 50; 50 50; -15 -19]], [0.0 100; 50 50; -30 -32], [0.15 -0.15; 0 0; 0.99 0.99], names = ["Moho", "Conrad"], drift = 0)
    @test same(roundtrip(model), model)

    dates = Date(2020, 1, 1) .+ Day.(0:6:18)
    egms = EGMSData([1.0, 2, 3], [4.0, 5, 6], [7.0, 8, 9], dates, rand(Float32, 4, 3), (mean_velocity = rand(3),))
    @test same(roundtrip(egms), egms)
    contents(ds -> @test ds["time"][:] == DateTime.(dates))

    volume, surface = GeoData(lonlatdepth_grid(1:3, 1, -3:0)), GeoData(lonlatdepth_grid(1:3, 1, 0))
    points = GeoData([1.0, 2], [1.0, 2], [-1.0, -2], (a = [1, 2],), Dict("source" => "ISC"))
    profile = ProfileData(start_lonlat = (1, 1), end_lonlat = (3, 1), VolData = volume, SurfData = (Moho = surface, var"Moho/2" = surface), PointData = (EQ = points,))
    @test same(roundtrip(profile), profile)
    contents(ds -> @test ds.group["PointData"].group["EQ"]["a"][:] == [1, 2])
    horizontal = ProfileData(depth = -10, VolData = volume)
    @test same(roundtrip(horizontal), horizontal)
end
