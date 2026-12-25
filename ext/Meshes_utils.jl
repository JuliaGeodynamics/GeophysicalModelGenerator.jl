# Conversion between the geometries of GMG and the tables of GeoTables.jl with the geometries of Meshes.jl
module Meshes_utils

import Meshes, GeoTables, CoordRefSystems

using CoordRefSystems: Cartesian, Cartesian2D, Cartesian3D, LatLon, LatLonAlt, WGS84Latest

import GeophysicalModelGenerator: import_geometries
using GeophysicalModelGenerator: AbstractGeometryData, TriSurfData, LineData, PolygonData, geometry_rings, take_rows, strip_to, km, m

# ---- GMG -> GeoTable ----------------------------------------------------------------------------------------------------

"""
    GeoTable(data::Union{TriSurfData, LineData, PolygonData})

Converts geometries to a `GeoTable` of GeoTables.jl, in which triangles are a `Meshes.SimpleMesh`, lines are of type `Meshes.Rope` and polygons
of type `Meshes.Pgon`. Coordinates of type `:geo` are longitude, latitude and altitude on the WGS84 ellipsoid, and the others are Cartesian.
Vector fields become columns of tuples.
"""
function GeoTables.GeoTable(d::TriSurfData{F}) where {F}
    cells = [Meshes.connect((t[1], t[2], t[3]), Meshes.Triangle) for t in eachcol(d.triangles)]
    mesh = Meshes.SimpleMesh(make_points(F, (d.x, d.y, d.z)), cells)
    return GeoTables.GeoTable(mesh; vtable = to_table(d.fields), etable = to_table(d.cellfields))
end
GeoTables.GeoTable(d::LineData{F}) where {F} = make_geotable([Meshes.Rope(make_points(F, l)) for l in d.lines], d)
GeoTables.GeoTable(d::PolygonData{F}) where {F} = make_geotable([Meshes.Pgon([Meshes.Ring(make_points(F, r)) for r in rings]) for rings in d.polygons], d)

make_geotable(geometries, d) = GeoTables.GeoTable(Meshes.GeometrySet(geometries); etable = to_table(d.fields))

function make_points(F, X)
    F == :geo && return map((lon, lat, depth) -> Meshes.Point(LatLonAlt(lat, lon, depth * 1.0e3)), X...)
    u = F == :cart ? km : m
    return map((x, y, z) -> Meshes.Point(Cartesian(x * u, y * u, z * u)), X...)
end

# Vector fields are tuples of arrays in GMG, but one column of tuples in a table
to_table(fields) = isempty(fields) ? nothing : map(f -> f isa Tuple ? collect(zip(f...)) : f, fields)
from_column(c) = c
from_column(c::AbstractVector{<:NTuple{N, Number}}) where {N} = ntuple(i -> getindex.(c, i), N)

function columns_of(geotable, rank = nothing)
    table = values(geotable, rank)
    isnothing(table) && return NamedTuple()
    names = Tuple(propertynames(table))
    return NamedTuple{names}(map(n -> from_column(getproperty(table, n)), names))
end

# ---- GeoTable -> GMG ----------------------------------------------------------------------------------------------------

function import_geometries(geotable::GeoTables.GeoTable; depth = 0km, atts = nothing)
    domain = GeoTables.domain(geotable)
    if domain isa Meshes.SimpleMesh && all(e -> e isa Meshes.Triangle, domain)
        depth isa Number || throw(ArgumentError("`depth` must be a number for a triangulated surface"))
        F, coordinates = import_frame(Meshes.vertex(domain, 1))
        X = split_coordinates(p -> coordinates(p, depth), Meshes.vertices(domain))
        return TriSurfData{F}(X..., connectivity(domain), columns_of(geotable, 0), columns_of(geotable, 2), atts)
    end

    first(domain) isa Meshes.Point && throw(ArgumentError("points are not supported; they can be stored in GeoData or CartData"))
    F, coordinates = import_frame(Meshes.vertex(first(single_parts(first(domain))), 1))
    depth isa Number || length(depth) == Meshes.nelements(domain) || throw(DimensionMismatch("`depth` must have one value per geometry"))
    parts, row = Any[], Int[]
    for (i, g) in enumerate(domain), part in single_parts(g)
        push!(parts, convert_geometry(part, points -> split_coordinates(p -> coordinates(p, depth isa Number ? depth : depth[i]), points)))
        push!(row, i)
    end
    fields = merge(map(f -> take_rows(f, row), columns_of(geotable)), (Feature = row,))
    all(p -> p isa Tuple, parts) && return LineData{F}(identity.(parts), fields, atts)
    all(p -> p isa Vector, parts) && return PolygonData{F}(identity.(parts), fields, atts)
    throw(ArgumentError("the geometries must be all lines or all polygons"))
end

function connectivity(mesh)
    cells = Meshes.elements(Meshes.topology(mesh))
    triangles = Matrix{Int64}(undef, 3, length(cells))
    for (i, c) in enumerate(cells)
        triangles[:, i] .= Meshes.indices(c)
    end
    return triangles
end

function split_coordinates(f, points)
    c = map(f, collect(points))
    return ntuple(i -> getindex.(c, i), 3)
end

single_parts(g) = (g,)
single_parts(g::Meshes.Multi) = parent(g)

# Lines give a tuple of coordinates, and polygons a vector with one for each ring; `f` gives the coordinates of a list of points
convert_geometry(g::Union{Meshes.Segment, Meshes.Rope}, f) = f(Meshes.vertices(g))
convert_geometry(g::Meshes.Ring, f) = map(c -> [c; c[1]], f(collect(Meshes.vertices(g))))
convert_geometry(g::Meshes.Polygon, f) = [f(collect(Meshes.vertices(r))) for r in Meshes.rings(g)]
convert_geometry(g, f) = throw(ArgumentError("geometries of type $(nameof(typeof(g))) are not supported"))

# Type of the coordinates that correspond to those of the point `p`, and a function that gives them for such points in the units of GMG;
# `depth` is used if they have no vertical coordinate. The files may have any projection, which is why this uses CoordRefSystems.jl:
# Geodesy.jl, with which GMG transforms its own data, only has UTM and Web Mercator.
function import_frame(p)
    crs = Meshes.coords(p)
    if crs isa Cartesian3D
        return :cart, (p, depth) -> (c = Meshes.coords(p); (strip_to(c.x, km), strip_to(c.y, km), strip_to(c.z, km)))
    elseif crs isa Cartesian2D
        return :cart, (p, depth) -> (c = Meshes.coords(p); (strip_to(c.x, km), strip_to(c.y, km), strip_to(depth, km)))
    elseif crs isa LatLonAlt
        return :geo, (p, depth) -> (c = convert(LatLonAlt{WGS84Latest}, Meshes.coords(p)); (strip_to(c.lon, nothing), strip_to(c.lat, nothing), strip_to(c.alt, km)))
    end
    return :geo, (p, depth) -> (c = convert(LatLon{WGS84Latest}, Meshes.coords(p)); (strip_to(c.lon, nothing), strip_to(c.lat, nothing), strip_to(depth, km)))
end

end
