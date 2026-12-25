# Tests of the extensions for GeoIO.jl, and for Meshes.jl and GeoTables.jl, which are loaded together with it
using Test, GeophysicalModelGenerator, GeoIO
import Meshes, CoordRefSystems
using GeoTables: GeoTables, GeoTable

const ustrip = GeophysicalModelGenerator.ustrip
dir = mktempdir()

@testset "conversion to GeoTables" begin
    lon, lat, depth = [10.0, 11.0, 11.0, 10.0], [40.0, 40.0, 41.0, 41.0], [0.0, 0.0, -20.0, -20.0]
    names = ["A", missing]
    fields = (Slip = [0.0, 0.0, 1.0, 1.0], V = (lon, lat, depth))
    outline, hole = ([0, 10, 10, 0], [0, 0, 10, 10], 0), ([2, 4, 4, 2], [2, 2, 4, 4], 0)
    for data in (
            TriSurfData{:geo}(lon, lat, depth, [1 1; 2 3; 3 4], fields, (Name = names,)),
            TriSurfData{:cart}(lon, lat, depth, [1 1; 2 3; 3 4], fields),
            LineData{:geo}([(lon, lat, depth), (lon[1:2], lat[1:2], [-1.0, -2.0])], (Name = names, V = ([1, 2], [3, 4], [5, 6]))),
            LineData{:cart}([(lon, lat, depth)]),
            PolygonData{:geo}([[outline, hole], hole], (Name = names,)),
            PolygonData{:cart}([[outline, hole], hole], (Name = names,)),
        )
        back = import_geometries(GeoTable(data))
        @test typeof(back) == typeof(data)
        @test all(isapprox.(coordinate_grids(back), coordinate_grids(data); atol = 1.0e-10))
        for name in keys(data.fields)
            @test isequal(back.fields[name], data.fields[name])
        end
        if data isa TriSurfData
            @test back.triangles == data.triangles && isequal(back.cellfields, data.cellfields)
        else
            @test length.(geometry_rings(back)) == length.(geometry_rings(data)) && back.fields.Feature == 1:size(data)
        end
    end
    # UTM coordinates are Cartesian ones in m
    utm = TriSurfData{:utm}([0.0, 1000, 0], [0.0, 0, 1000], 0, [1; 2; 3;;]; zone = 33)
    @test import_geometries(GeoTable(utm)).x ≈ [0, 1, 0]
    # the area is that on the ellipsoid
    flat = TriSurfData{:geo}([10.0, 10.1, 10.1, 10.0], [0.0, 0.0, 0.1, 0.1], zeros(4), [1 1; 2 3; 3 4])
    @test ustrip(sum(Meshes.area, GeoTables.domain(GeoTable(flat)))) ≈ 11131.95 * 11057.43 rtol = 1.0e-3
end

@testset "import with GeoIO" begin
    # lines and polygons in geographic coordinates, with several parts per feature
    geojson = joinpath(dir, "features.geojson")
    feature(type, coordinates, name) = """{"type":"Feature","properties":{"name":"$name"},"geometry":{"type":"$type","coordinates":$coordinates}}"""
    collection(f...) = """{"type":"FeatureCollection","features":[$(join(f, ","))]}"""
    write(geojson, collection(feature("LineString", "[[10,40],[11,41]]", "A"), feature("MultiLineString", "[[[1,2],[3,4]],[[5,6],[7,8],[9,10]]]", "B")))
    lines = import_geometries(geojson; depth = [-1.0, -2.0])
    @test lines isa LineData{:geo}
    @test lines.fields.name == ["A", "B", "B"] && lines.fields.Feature == [1, 2, 2]
    @test all(geometry_rings(lines)[3][1] .≈ ([5, 7, 9], [6, 8, 10], [-2, -2, -2]))
    write(geojson, collection(feature("Polygon", "[[[0,0],[9,0],[9,9],[0,9],[0,0]],[[1,1],[1,2],[2,2],[2,1],[1,1]]]", "A"), feature("Polygon", "[[[0,0],[9,0],[9,9],[0,0]]]", "B")))
    polygons = import_geometries(geojson)
    @test polygons isa PolygonData{:geo}
    @test length.(geometry_rings(polygons)) == [2, 1]
    write(geojson, collection(feature("Point", "[0,0]", "A")))
    @test_throws ArgumentError import_geometries(geojson)

    # projected coordinates agree with those of Geodesy.jl, which GMG uses for its own transformations
    proj = ProjectionPoint(; Lon = 10.5, Lat = 45.0)
    utm = convert2UTMzone(lines, proj)
    projected = [Meshes.Rope([Meshes.Point(CoordRefSystems.utmnorth(proj.zone)(x * m, y * m)) for (x, y) in zip(l[1], l[2])]) for l in utm.lines]
    back = import_geometries(GeoTable(Meshes.GeometrySet(projected)); depth = -3000m)
    @test all(isapprox.(coordinate_grids(back)[1:2], coordinate_grids(lines)[1:2]; atol = 1.0e-8))
    @test all(==(-3), coordinate_grids(back)[3])

    # surfaces can be saved with GeoIO, which writes the numbers in the units of the surface
    T = Float64.(1:8)
    surf = TriSurfData{:cart}([-2.0, 2, -2, 2, -2, 2, -2, 2], [-2.0, -2, 2, 2, -2, -2, 2, 2], [-8.0, -8, -8, -8, -4, -4, -4, -4], [1 2 5 6; 3 3 6 8; 2 4 7 7], (; T))
    file = joinpath(dir, "surf.stl")
    GeoIO.save(file, GeoTable(surf); ascii = true)
    stl = import_geometries(file; lenunit = km)
    @test stl isa TriSurfData{:cart}
    area(d) = ustrip(sum(Meshes.area, GeoTables.domain(GeoTable(d))))
    @test area(surf) ≈ area(stl) ≈ 32
    @test all(extrema(stl) .== extrema(surf))
end
