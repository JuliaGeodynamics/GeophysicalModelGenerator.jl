# Data structures for triangulated surfaces, lines and polygons, which do not fit on the logically rectangular arrays of
# `GeoData`, `CartData` and `UTMData`. They consist of plain arrays; the conversion from and to the tables of GeoTables.jl
# with the geometries of Meshes.jl is in the extension `Meshes_utils`.

export TriSurfData, LineData, PolygonData, geometry_rings, import_geometries

"""
    AbstractGeometryData{F}

Supertype of the data sets that consist of individual geometries: [`TriSurfData`](@ref), [`LineData`](@ref) and
[`PolygonData`](@ref). `F` is the type of the coordinates, which are those of the gridded data structures:

| `F`     | corresponds to | coordinates                                                |
|:--------|:---------------|:-----------------------------------------------------------|
| `:geo`  | `GeoData`      | longitude, latitude [°], depth [km, negative in the Earth]  |
| `:cart` | `CartData`     | x, y, z [km]                                               |
| `:utm`  | `UTMData`      | EW, NS, depth [m]                                          |
"""
abstract type AbstractGeometryData{F} end

const COORDINATE_NAMES = (geo = ("lon", "lat", "depth"), cart = ("x", "y", "z"), utm = ("EW", "NS", "depth"))
const COORDINATE_UNITS = (geo = (nothing, nothing, km), cart = (km, km, km), utm = (m, m, m))     # nothing: degrees

"""
    TriSurfData{F}(x, y, z, triangles, fields=NamedTuple(), cellfields=NamedTuple(), atts=nothing; zone=nothing, northern=true)

Data structure that holds a triangulated surface. As its topology is arbitrary, it can represent surfaces that are
overturned, closed (such as the boundary of a geological body), or that consist of several parts (such as a set of faults).

- `F` is the type of the coordinates `x`,`y`,`z`: `:geo` (lon, lat in degrees and depth in km), `:cart` (in km) or `:utm`
  (in m; this also requires the UTM `zone` and whether we are on the `northern` hemisphere). The coordinates are vectors
  and can have length units.
- `triangles` is a `3 x Ntriangles` matrix with the indices of the vertices of every triangle.
- `fields` is a NamedTuple with the data on the vertices, and `cellfields` one with the data on the triangles. Vector
  fields are given as tuple, `(Velocity=(Ve,Vn,Vz),)`, as in `GeoData`. Fields may contain strings.
- `atts` is a `Dict` with attributes.

These arrays are available as `surf.x`, `surf.y`, `surf.z`, `surf.triangles`, `surf.fields` and `surf.cellfields`. If the packages Meshes.jl and GeoTables.jl
are loaded, `GeoTable(surf)` converts the surface to a table that can be used with their functions and those of GeoIO.jl, such as
`Meshes.area.(GeoTable(surf).geometry)` or `GeoIO.save("surf.stl", GeoTable(surf))`.

# Example
```julia-repl
julia> lon, lat, depth = [10.0, 11.0, 11.0, 10.0], [40.0, 40.0, 41.0, 41.0], [0.0, 0.0, -20.0, -20.0];
julia> triangles = [1 1; 2 3; 3 4];
julia> Fault = TriSurfData{:geo}(lon, lat, depth, triangles, (Slip=[0.0, 0.0, 1.0, 1.0],), (Name=["A", "A"],))
TriSurfData{:geo}
  triangles : 2
  vertices  : 4
  lon       ϵ [ 10.0 : 11.0]
  lat       ϵ [ 40.0 : 41.0]
  depth     ϵ [ -20.0 : 0.0]
  fields    : (:Slip,)
  cellfields: (:Name,)
julia> write_paraview(Fault, "Fault")
Saved file: Fault.vtu
```
"""
struct TriSurfData{F} <: AbstractGeometryData{F}
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    triangles::Matrix{Int64}
    fields::NamedTuple
    cellfields::NamedTuple
    zone::Int64                 # UTM zone; only used if F == :utm
    northern::Bool
    atts::Dict

    function TriSurfData{F}(x, y, z, triangles::AbstractMatrix{<:Integer}, fields = NamedTuple(), cellfields = NamedTuple(), atts = nothing; zone = nothing, northern = true) where {F}
        zone = check_zone(F, zone)
        size(triangles, 1) == 3 && size(triangles, 2) > 0 || throw(DimensionMismatch("`triangles` must have size 3 x Ntriangles, got $(size(triangles))"))
        x, y, z = make_points(F, x, y, z)
        all(i -> 1 <= i <= length(x), triangles) || throw(BoundsError(x, extrema(triangles)))
        fields, cellfields = make_fields(fields, length(x), "vertices"), make_fields(cellfields, size(triangles, 2), "triangles")
        return new{F}(x, y, z, Matrix{Int64}(triangles), fields, cellfields, zone, northern, check_atts(atts))
    end
end

"""
    LineData{F}(lines, fields=NamedTuple(), atts=nothing; zone=nothing, northern=true)

Data structure that holds a collection of 3D lines, such as fault traces, depth contours or coastlines.

- `F` is the type of the coordinates: `:geo` (lon, lat, depth), `:cart` (x, y, z) or `:utm` (EW, NS, depth); see [`TriSurfData`](@ref).
- `lines` is a vector with one tuple `(x, y, z)` per line, which holds the coordinate vectors of its points. `z` can also be a number.
- `fields` is a NamedTuple with vectors that have one value (a number or a string) *per line*.
- `atts` is a `Dict` with attributes.

The coordinates are stored in `lines` as given above. If the packages Meshes.jl and GeoTables.jl are loaded, `GeoTable(data)` converts them to a table with a
`Meshes.Rope` per line.

# Example
```julia-repl
julia> trace1 = ([10.0, 10.5, 11.0], [40.0, 40.2, 40.1], 0.0);
julia> trace2 = ([12.0, 12.5], [40.0, 41.0], [-1.0, -2.0]);
julia> Faults = LineData{:geo}([trace1, trace2], (Name=["Fault A", "Fault B"], SlipRate=[1.0, 0.3]))
LineData{:geo}
  lines     : 2
  points    : 5
  lon       ϵ [ 10.0 : 12.5]
  lat       ϵ [ 40.0 : 41.0]
  depth     ϵ [ -2.0 : 0.0]
  fields    : (:Name, :SlipRate)
```
"""
struct LineData{F} <: AbstractGeometryData{F}
    lines::Vector{NTuple{3, Vector{Float64}}}
    fields::NamedTuple
    zone::Int64
    northern::Bool
    atts::Dict

    function LineData{F}(lines::AbstractVector{<:Tuple}, fields = NamedTuple(), atts = nothing; zone = nothing, northern = true) where {F}
        zone = check_zone(F, zone)
        isempty(lines) && throw(ArgumentError("there are no lines"))
        all(l -> length(l[1]) >= 2, lines) || throw(ArgumentError("every line needs at least 2 points"))
        return new{F}([make_points(F, l...) for l in lines], make_fields(fields, length(lines), "lines"), zone, northern, check_atts(atts))
    end
end

"""
    PolygonData{F}(polygons, fields=NamedTuple(), atts=nothing; zone=nothing, northern=true)

Data structure that holds a collection of polygons in 3D, which can have holes, such as the units of a geological map or
cross-section, or land areas.

- `F` is the type of the coordinates: `:geo` (lon, lat, depth), `:cart` (x, y, z) or `:utm` (EW, NS, depth); see [`TriSurfData`](@ref).
- `polygons` is a vector with one entry per polygon: either a tuple `(x, y, z)` with the coordinate vectors of its outline, or a
  vector of such tuples, of which the first is the outline and the others are holes. `z` can also be a number. The first
  point does not have to be repeated at the end.
- `fields` is a NamedTuple with vectors that have one value (a number or a string) *per polygon*.
- `atts` is a `Dict` with attributes.

The coordinates are stored in `polygons`, always as vectors of outlines and holes. If the packages Meshes.jl and GeoTables.jl are loaded, `GeoTable(data)`
converts them to a table with a `Meshes.Pgon` per polygon.

# Example
```julia-repl
julia> outline, hole = ([0, 10, 10, 0], [0, 0, 10, 10], 0), ([2, 4, 4, 2], [2, 2, 4, 4], 0);
julia> Units = PolygonData{:cart}([[outline, hole], hole], (Unit=["Granite", "Schist"],))
PolygonData{:cart}
  polygons  : 2
  points    : 12
  x         ϵ [ 0.0 : 10.0]
  y         ϵ [ 0.0 : 10.0]
  z         ϵ [ 0.0 : 0.0]
  fields    : (:Unit,)
julia> write_paraview(Units, "Units", filled=true)
Saved file: Units.vtu
```
"""
struct PolygonData{F} <: AbstractGeometryData{F}
    polygons::Vector{Vector{NTuple{3, Vector{Float64}}}}
    fields::NamedTuple
    zone::Int64
    northern::Bool
    atts::Dict

    function PolygonData{F}(polygons::AbstractVector, fields = NamedTuple(), atts = nothing; zone = nothing, northern = true) where {F}
        zone = check_zone(F, zone)
        isempty(polygons) && throw(ArgumentError("there are no polygons"))
        rings = [[make_ring(F, r...) for r in (p isa Tuple ? (p,) : p)] for p in polygons]
        return new{F}(rings, make_fields(fields, length(polygons), "polygons"), zone, northern, check_atts(atts))
    end
end

const FeatureData{F} = Union{LineData{F}, PolygonData{F}}    # one row of `fields` per geometry

# ---- Checks of the input -------------------------------------------------------------------------------------------------

function check_zone(F, zone)
    F in (:geo, :cart, :utm) || throw(ArgumentError("the type of the coordinates must be :geo, :cart or :utm, got $(repr(F))"))
    F == :utm && isnothing(zone) && throw(ArgumentError("UTM coordinates require the keyword `zone` (and `northern`)"))
    return something(zone, 0)
end

# `x` in the unit `u` of the coordinate as plain numbers; numbers without unit are taken to be in `u`
strip_to(x::Number, u) = Float64(unit(x) == NoUnits ? ustrip(x) : ustrip(uconvert(u, x)))
strip_to(x::Number, ::Nothing) = Float64(ustrip(x))

function make_points(F, x, y, z)
    z isa Number && (z = fill(z, length(x)))
    length(x) == length(y) == length(z) || throw(DimensionMismatch("the coordinates have different lengths: $(length(x)), $(length(y)) and $(length(z))"))
    points = map((c, u) -> Float64[strip_to(v, u) for v in vec(c)], (x, y, z), COORDINATE_UNITS[F])
    all(c -> all(isfinite, c), points) || throw(ArgumentError("the coordinates must be finite"))
    return points
end

function make_ring(F, x, y, z)
    points = make_points(F, x, y, z)
    n = length(points[1])
    n > 1 && all(c -> c[1] == c[n], points) && foreach(pop!, points)       # rings are closed implicitly
    length(points[1]) >= 3 || throw(ArgumentError("the outlines and holes of polygons need at least 3 points"))
    return points
end

function make_fields(fields, n, what)
    isnothing(fields) && return NamedTuple()
    fields isa NamedTuple || throw(ArgumentError("the fields must be given as NamedTuple, e.g. (Name=Data,)"))
    for (name, f) in pairs(fields), c in (f isa Tuple ? f : (f,))
        length(c) == n || throw(DimensionMismatch("the field $name has $(length(c)) values, but there are $n $what"))
    end
    return map(to_vector, fields)
end

to_vector(f::Tuple) = map(to_vector, f)
function to_vector(f)
    # files such as GeoJSON can mix integers and floating point numbers
    column = isconcretetype(nonmissingtype(eltype(f))) ? collect(vec(f)) : identity.(vec(f))
    T = nonmissingtype(eltype(column))
    (isconcretetype(T) || !(T <: Real) || T == Union{}) && return column
    P = mapreduce(typeof, promote_type, skipmissing(column))
    return convert(Vector{Missing <: eltype(column) ? Union{Missing, P} : P}, column)
end

# ---- Access ------------------------------------------------------------------------------------------------------------

size(d::TriSurfData) = size(d.triangles, 2)
size(d::LineData) = length(d.lines)
size(d::PolygonData) = length(d.polygons)
Base.length(d::AbstractGeometryData) = size(d)

"""
    X,Y,Z = coordinate_grids(Data::AbstractGeometryData)

Returns vectors with the coordinates of all points of a `TriSurfData`, `LineData` or `PolygonData` set, in the units of the
corresponding gridded data structure (lon, lat, depth in km for `:geo`; x, y, z in km for `:cart`; EW, NS, depth in m for `:utm`).
"""
coordinate_grids(d::AbstractGeometryData) = all_points(d)
all_points(d::TriSurfData) = (d.x, d.y, d.z)
all_points(d::FeatureData) = ntuple(i -> reduce(vcat, [r[i] for rings in geometry_rings(d) for r in rings]), 3)

"""
    rings = geometry_rings(Data::Union{LineData, PolygonData})

Returns the coordinates of every line or polygon as a vector of tuples `(x, y, z)`. A line has one such tuple, and a polygon one for
its outline, followed by those of its holes. The first point of these is not repeated at the end.
"""
geometry_rings(d::LineData) = [[l] for l in d.lines]
geometry_rings(d::PolygonData) = d.polygons

extrema(d::AbstractGeometryData) = [extrema(c) for c in coordinate_grids(d)]

function Base.show(io::IO, d::AbstractGeometryData{F}) where {F}
    println(io, "$(nameof(typeof(d))){:$F}")
    X = coordinate_grids(d)
    println(io, "  ", rpad(d isa TriSurfData ? "triangles" : d isa LineData ? "lines" : "polygons", 10), ": $(size(d))")
    println(io, "  ", rpad(d isa TriSurfData ? "vertices" : "points", 10), ": $(length(X[1]))")
    F == :utm && println(io, "  UTM zone  : $(d.zone) $(d.northern ? "North" : "South")")
    for (name, x) in zip(COORDINATE_NAMES[F], X)
        println(io, "  ", rpad(name, 10), "ϵ [ $(minimum(x)) : $(maximum(x))]")
    end
    println(io, "  fields    : $(keys(d.fields))")
    d isa TriSurfData && println(io, "  cellfields: $(keys(d.cellfields))")
    return show_atts(io, d.atts)
end

# ---- Conversion from and to other data structures ----------------------------------------------------------------------

frame_of(::GeoData) = :geo
frame_of(::CartData) = :cart
frame_of(::UTMData) = :utm

"""
    surf = TriSurfData(Surface::Union{GeoData, CartData, UTMData})

Triangulates a `Surface` with the size `(nx, ny, 1)`, or a vertical cross-section with one other dimension of size 1. Points
with a `NaN` depth are left out together with the triangles around them, so that surfaces that only exist in a part of the
grid, such as slabs, get their true outline. The fields are kept on the vertices.
"""
function TriSurfData(d::Union{GeoData, CartData, UTMData})
    F = frame_of(d)
    X, Y, Z = map(g -> ustrip.(g), coordinate_grids(d))
    ndims(X) == 3 && count(>(1), size(X)) == 2 || throw(ArgumentError("a surface with 2 dimensions larger than 1 is required, got the size $(size(X))"))
    n1, n2 = filter(>(1), size(X))
    valid = vec(isfinite.(X) .& isfinite.(Y) .& isfinite.(Z))
    number = cumsum(valid)
    triangles = NTuple{3, Int}[]
    for j in 1:(n2 - 1), i in 1:(n1 - 1)
        a = i + (j - 1) * n1
        b, c, e = a + 1, a + n1 + 1, a + n1            # corners of the cell: a b c e
        # a cell with one missing corner still gives one triangle; otherwise it is split along a-c
        for t in (valid[a] && valid[c] ? ((a, b, c), (a, c, e)) : ((a, b, e), (b, c, e)))
            all(i -> valid[i], t) && push!(triangles, map(i -> number[i], t))
        end
    end
    isempty(triangles) && throw(ArgumentError("the surface has no cell without NaN"))
    keep(f::Tuple) = map(keep, f)
    keep(f) = vec(f)[valid]
    utm = F == :utm ? (; zone = d.zone[1], northern = d.northern[1]) : (;)
    return TriSurfData{F}(keep(X), keep(Y), keep(Z), stack(triangles), map(keep, d.fields), NamedTuple(), d.atts; utm...)
end

"""
    surf = TriSurfData{F}(mesh::GeometryBasics.Mesh, atts=nothing; zone=nothing, northern=true)

Creates a triangulated surface from a mesh that was read with `load`, e.g. from an `*.stl` file.
"""
function TriSurfData{F}(mesh::Mesh, atts = nothing; kwargs...) where {F}
    # STL files repeat the vertices of every triangle
    number, vertices, triangles = Dict{NTuple{3, Float64}, Int}(), NTuple{3, Float64}[], Int[]
    for t in mesh, p in t.points
        c = (Float64(p[1]), Float64(p[2]), Float64(p[3]))
        push!(triangles, get!(() -> (push!(vertices, c); length(vertices)), number, c))
    end
    return TriSurfData{F}(getindex.(vertices, 1), getindex.(vertices, 2), getindex.(vertices, 3), reshape(triangles, 3, :), NamedTuple(), NamedTuple(), atts; kwargs...)
end

"""
    surf = TriSurfData{F}(fe::FEData, atts=nothing; zone=nothing, northern=true)

Creates a triangulated surface from a `FEData` mesh of triangles in 3D, the coordinates of which are of type `F`.
"""
function TriSurfData{F}(fe::FEData{3, 3}, atts = nothing; kwargs...) where {F}
    return TriSurfData{F}(eachrow(fe.vertices)..., fe.connectivity, fe.fields, fe.cellfields, atts; kwargs...)
end

"""
    fe_data::FEData = convert2FEData(surf::TriSurfData)

Creates a mesh of triangles from a triangulated surface, with the same coordinates.
"""
convert2FEData(d::TriSurfData) = FEData(permutedims(reduce(hcat, coordinate_grids(d))), d.triangles, d.fields, d.cellfields)

"""
    lines = LineData(polygons::PolygonData)

Returns the outlines and holes of `polygons` as closed lines. The field `Hole` is 1 for the holes and 0 for the outlines.
"""
function LineData(d::PolygonData{F}) where {F}
    lines = [map(c -> [c; c[1]], ring) for rings in d.polygons for ring in rings]
    row = [i for (i, rings) in enumerate(d.polygons) for _ in rings]
    hole = [Int(k > 1) for rings in d.polygons for k in eachindex(rings)]
    fields = merge(map(f -> take_rows(f, row), d.fields), (Hole = hole,))
    return LineData{F}(lines, fields, d.atts; d.zone, d.northern)
end

take_rows(f::Tuple, rows) = map(c -> c[rows], f)
take_rows(f, rows) = f[rows]

"""
    lines = LineData{F}(outlines, atts=nothing; z=0.0, zone=nothing, northern=true)

Creates lines at the height `z` from the `outlines` returned by [`read_outlines`](@ref). The names are stored in the field `Name`.
"""
function LineData{F}(outlines::Vector{Outline}, atts = nothing; z = 0.0, kwargs...) where {F}
    close(x, o) = o.closed ? [x; x[1]] : x
    return LineData{F}([(close(o.x, o), close(o.y, o), z) for o in outlines], (Name = [o.name for o in outlines],), atts; kwargs...)
end

"""
    polygons = PolygonData{F}(outlines, atts=nothing; z=0.0, zone=nothing, northern=true)

Creates polygons at the height `z` from the closed `outlines` returned by [`read_outlines`](@ref). The names are stored in the field `Name`.
"""
function PolygonData{F}(outlines::Vector{Outline}, atts = nothing; z = 0.0, kwargs...) where {F}
    closed = filter(o -> o.closed, outlines)
    return PolygonData{F}([(o.x, o.y, z) for o in closed], (Name = [o.name for o in closed],), atts; kwargs...)
end

# ---- Import with GeoIO.jl ------------------------------------------------------------------------------------------------

"""
    data = import_geometries(filename::String; depth=0km, atts=nothing, kwargs...)
    data = import_geometries(geotable::GeoTable; depth=0km, atts=nothing)

Reads a file with one of the many formats supported by GeoIO.jl, such as Shapefile (`.shp`), GeoJSON (`.geojson`), GeoPackage (`.gpkg`),
STL, OBJ, PLY, Gmsh (`.msh`) or VTK (`.vtu`, `.vtp`), and returns a [`TriSurfData`](@ref), [`LineData`](@ref) or [`PolygonData`](@ref)
set, depending on what the file contains. `kwargs` are passed on to `GeoIO.load`, e.g. `layer=2`. This requires loading the package `GeoIO`.

A `GeoTable` with triangles, lines or polygons can be converted in the same way, for which it is sufficient to load `Meshes` and `GeoTables`.

- Geographic and projected coordinates (such as UTM or Mercator) are converted to longitude and latitude on the WGS84
  ellipsoid, and give a data set of type `:geo`. Cartesian coordinates give one of type `:cart`. GeoIO assumes that the numbers
  in a file are in m; use `import_geometries(filename, lenunit=km)` if they are in km.
- Most file formats only store horizontal coordinates. The vertical one is then given by `depth`, in km and negative in the
  Earth: either a number, or a vector with one value per geometry. This also applies to projected coordinates.
- Geometries that consist of several parts are split. The field `Feature` gives the row of the table they belong to.
"""
function import_geometries end

# ---- Coordinate transformations ------------------------------------------------------------------------------------------

# Data set of type `T` with the points mapped by `f`, a function of the coordinates in the units of `d`
map_coordinates(f, d::TriSurfData, T; utm...) = T(map_points(f, (d.x, d.y, d.z))..., d.triangles, d.fields, d.cellfields, d.atts; utm...)
map_coordinates(f, d::LineData, T; utm...) = T([map_points(f, l) for l in d.lines], d.fields, d.atts; utm...)
map_coordinates(f, d::PolygonData, T; utm...) = T([[map_points(f, r) for r in rings] for rings in d.polygons], d.fields, d.atts; utm...)
function map_points(f, X)
    c = map(f, X...)
    return ntuple(i -> getindex.(c, i), 3)
end

for T in (:TriSurfData, :LineData, :PolygonData)
    @eval begin
        """
            convert2UTMzone(d::$($(string(T))){:geo}, proj::ProjectionPoint)
            convert2UTMzone(d::$($(string(T))){:cart}, proj::ProjectionPoint)

        Converts `d` to the UTM zone of the `ProjectionPoint`, as for `GeoData` and `CartData`.
        """
        function convert2UTMzone(d::$T{:geo}, proj::ProjectionPoint)
            trans = UTMfromLLA(proj.zone, proj.isnorth, wgs84)
            return map_coordinates(d, $T{:utm}; proj.zone, northern = proj.isnorth) do lon, lat, depth
                utm = trans(LLA(lat, lon, depth * 1.0e3))
                (utm.x, utm.y, depth * 1.0e3)
            end
        end
        convert2UTMzone(d::$T{:cart}, proj::ProjectionPoint) =
            map_coordinates((x, y, z) -> (x * 1.0e3 + proj.EW, y * 1.0e3 + proj.NS, z * 1.0e3), d, $T{:utm}; proj.zone, northern = proj.isnorth)

        """
            convert2CartData(d::$($(string(T))){:geo}, proj::ProjectionPoint)
            convert2CartData(d::$($(string(T))){:utm}, proj::ProjectionPoint)

        Converts `d` to Cartesian coordinates in km around the `ProjectionPoint`, as for `GeoData` and `UTMData`.
        """
        function convert2CartData(d::$T{:utm}, proj::ProjectionPoint)
            (d.zone, d.northern) == (proj.zone, proj.isnorth) || throw(ArgumentError("the data is in UTM zone $(d.zone), but the projection point in zone $(proj.zone)"))
            return map_coordinates((x, y, z) -> ((x - proj.EW) / 1.0e3, (y - proj.NS) / 1.0e3, z / 1.0e3), d, $T{:cart})
        end
        convert2CartData(d::$T{:geo}, proj::ProjectionPoint) = convert2CartData(convert2UTMzone(d, proj), proj)

        """
            convert($($(string(T))){:geo}, d::$($(string(T))){:utm})

        Converts UTM to geographic coordinates.
        """
        function Base.convert(::Type{$T{:geo}}, d::$T{:utm})
            trans = LLAfromUTM(d.zone, d.northern, wgs84)
            return map_coordinates(d, $T{:geo}) do x, y, z
                lla = trans(UTM(x, y, z))
                (lla.lon, lla.lat, z / 1.0e3)
            end
        end
    end
end

"""
    extract_subvolume(d::AbstractGeometryData; Lon_level=nothing, Lat_level=nothing, Depth_level=nothing)
    extract_subvolume(d::AbstractGeometryData; X_level=nothing, Y_level=nothing, Z_level=nothing)

Extracts the part of a `TriSurfData`, `LineData` or `PolygonData` set within the given limits `(min, max)`, in the units of its
coordinates; the first form is for the type `:geo` and the second for `:cart` and `:utm`.

- Triangles are kept if all their vertices are within the limits.
- Lines are cut, i.e. every section with consecutive points within the limits is a new line.
- Polygons are kept as a whole if their bounding box overlaps with the limits. Use `extract_subvolume(LineData(polygons))` to cut their outlines.

Throws an error if nothing is left.
"""
function extract_subvolume(d::AbstractGeometryData{F}; Lon_level = nothing, Lat_level = nothing, Depth_level = nothing, X_level = nothing, Y_level = nothing, Z_level = nothing) where {F}
    geo, cart = (Lon_level, Lat_level, Depth_level), (X_level, Y_level, Z_level)
    all(isnothing, F == :geo ? cart : geo) || throw(ArgumentError("limits must be given as $(F == :geo ? "Lon_level, Lat_level and Depth_level" : "X_level, Y_level and Z_level") for coordinates of type :$F"))
    limits = map((l, u) -> isnothing(l) ? (-Inf, Inf) : (strip_to(l[1], u), strip_to(l[2], u)), F == :geo ? geo : cart, COORDINATE_UNITS[F])
    all(l -> l[1] <= l[2], limits) || throw(ArgumentError("the limits have to be ordered (min, max)"))
    data = extract_within(d, limits)
    isnothing(data) && throw(ArgumentError("the data set has nothing within the limits $limits"))
    return data
end

inside_limits(X, limits) = [all(i -> limits[i][1] <= X[i][k] <= limits[i][2], 1:3) for k in eachindex(X[1])]

function extract_within(d::TriSurfData, limits)
    inside = inside_limits(coordinate_grids(d), limits)
    return select_triangles(d, [all(i -> inside[i], t) for t in eachcol(d.triangles)])
end

# The triangles for which `keep` is true, without the vertices that are no longer used
function select_triangles(d::TriSurfData{F}, keep) where {F}
    any(keep) || return nothing
    cells, rows = d.triangles[:, keep], findall(keep)
    used = sort!(unique(cells))
    number = zeros(Int, maximum(used))
    number[used] = eachindex(used)
    X = map(x -> x[used], coordinate_grids(d))
    return TriSurfData{F}(X..., number[cells], map(f -> take_rows(f, used), d.fields), map(f -> take_rows(f, rows), d.cellfields), d.atts; d.zone, d.northern)
end

function extract_within(d::LineData{F}, limits) where {F}
    lines, row = NTuple{3, Vector{Float64}}[], Int[]
    for (i, line) in enumerate(d.lines)
        inside = inside_limits(line, limits)
        first_in = findfirst(inside)
        while !isnothing(first_in)
            next_out = something(findnext(!, inside, first_in), length(inside) + 1)
            next_out - first_in > 1 && (push!(lines, map(c -> c[first_in:(next_out - 1)], line)); push!(row, i))
            first_in = next_out > length(inside) ? nothing : findnext(inside, next_out)
        end
    end
    isempty(lines) && return nothing
    return LineData{F}(lines, map(f -> take_rows(f, row), d.fields), d.atts; d.zone, d.northern)
end

function extract_within(d::PolygonData{F}, limits) where {F}
    rows = findall(d.polygons) do rings
        all(i -> minimum(rings[1][i]) <= limits[i][2] && maximum(rings[1][i]) >= limits[i][1], 1:3)
    end
    isempty(rows) && return nothing
    return PolygonData{F}(d.polygons[rows], map(f -> take_rows(f, rows), d.fields), d.atts; d.zone, d.northern)
end
