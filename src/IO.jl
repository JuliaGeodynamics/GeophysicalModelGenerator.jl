# This provides functions to load and save GeoData structs & friends to file
using JLD2, Downloads

# data structures that can be saved and loaded
const SavedData = Union{GeoData, CartData, UTMData, Q1Data, FEData, AbstractGeometryData, ImplicitModelData}

export save_GMG, load_GMG, download_data

"""
    save_GMG(filename::String, data; dir=pwd(), compress=false)
Saves the dataset `data` to a JLD2 `file` (name without extension) in the directory `dir`. `data` can be a `GeoData`, `CartData`, `UTMData`,
`Q1Data`, `FEData`, `TriSurfData`, `LineData`, `PolygonData` or `ImplicitModelData` structure.

Set `compress=true` to write a compressed file, which is smaller but takes longer to write. Instead of `true`, you can
also pass a compression filter of JLD2 (e.g., `JLD2.ZstdFilter()` with JLD2 0.6). Compressed files are loaded with
[`load_GMG`](@ref) in the same way as uncompressed ones. With JLD2 versions older than 0.6, compression requires that the
package `CodecZlib` is installed in your environment, both for saving and loading.

Example
====
```julia
julia> Lon3D,Lat3D,Depth3D = lonlatdepth_grid(1.0:3:10.0, 11.0:4:20.0, (-20:5:-10)*km);
julia> Data_set    =   GeophysicalModelGenerator.GeoData(Lon3D,Lat3D,Depth3D,(DataFieldName=Depth3D,))   
julia> save_GMG("test",Data_set)
julia> save_GMG("test_compressed",Data_set, compress=true)
```
"""
function save_GMG(filename::String, data::SavedData; dir = pwd(), compress = false)
    file_ext = joinpath(dir, filename * ".jld2")
    jldsave(file_ext, compress; data)

    return nothing
end

"""
    load_GMG(filename::String, dir=pwd(); maxattempts=5)

Loads a data set that was saved with [`save_GMG`](@ref) from the jld2 file `filename`
Note: the `filename` can also be a remote `url`, in which case the file is downloaded to a temporary file, loaded and the temporary file removed again.
We make `maxattempts` attempts to download it before giving up.

Example 1 - Load local file
====
```julia
julia> data = load_GMG("test")
GeoData 
  size      : (4, 3, 3)
  lon       ϵ [ 1.0 : 10.0]
  lat       ϵ [ 11.0 : 19.0]
  depth     ϵ [ -20.0 : -10.0]
  fields    : (:DataFieldName,)
  attributes: ["note"]
```

Example 2 - remote download
====
```julia
julia> url  = "https://seafile.rlp.net/f/10f867e410bb4d95b3fe/?dl=1"
julia> load_GMG(url)
GeoData 
  size      : (149, 242, 1)
  lon       ϵ [ -24.875 : 35.375]
  lat       ϵ [ 34.375 : 71.375]
  depth     ϵ [ -11.76 : -34.7]
  fields    : (:MohoDepth,)
  attributes: ["author", "year"]
```

"""
function load_GMG(filename::String, dir = pwd(); maxattempts = 5)
    if is_url(filename)
        tmp = tempname() * ".jld2"
        try
            download_data(filename, tmp; maxattempts)
            return load_object(tmp)
        finally
            rm(tmp; force = true)
        end
    end
    return load_object(joinpath(dir, filename * ".jld2"))
end

# The coordinates of geometries are stored in one array, as JLD2 needs long for many small ones (one or more per line).
# `parts` holds the triangles (3 x n), or the number of points of every line, or for every ring of a polygon the number of
# points and the polygon it belongs to (2 x n)
struct StoredGeometry
    coordinates::Matrix{Float64}
    parts::Matrix{Int64}
    fields::NamedTuple
    cellfields::NamedTuple
    zone::Int64
    northern::Bool
    atts::Dict
end

# Strings are not compressed by JLD2, and mostly repeat, so that every value is only stored once
struct StoredStrings
    values::Vector{String}
    number::Vector{Int32}       # 0 for missing values
end
function store_column(f::AbstractVector{T}) where {T}
    nonmissingtype(T) <: AbstractString || return f
    number, strings = Dict{String, Int32}(), String[]
    code(s) = ismissing(s) ? Int32(0) : get!(() -> (push!(strings, s); Int32(length(strings))), number, String(s))
    return StoredStrings(strings, Int32[code(s) for s in f])
end
store_column(f) = f
load_column(f::StoredStrings) = any(==(0), f.number) ? [n == 0 ? missing : f.values[n] for n in f.number] : f.values[f.number]
load_column(f) = f

function stored_parts(d::PolygonData)
    n = [(length(r[1]), i) for (i, rings) in enumerate(geometry_rings(d)) for r in rings]
    return stack(n)
end
stored_parts(d::LineData) = permutedims([length(only(r)[1]) for r in geometry_rings(d)])
stored_parts(d::TriSurfData) = d.triangles

for T in (:TriSurfData, :LineData, :PolygonData)
    @eval begin
        JLD2.writeas(::Type{$T{F}}) where {F} = StoredGeometry
        function JLD2.wconvert(::Type{StoredGeometry}, d::$T)
            coordinates = permutedims(reduce(hcat, coordinate_grids(d)))
            cellfields = d isa TriSurfData ? map(store_column, d.cellfields) : NamedTuple()
            return StoredGeometry(coordinates, stored_parts(d), map(store_column, d.fields), cellfields, d.zone, d.northern, d.atts)
        end
    end
end

function JLD2.rconvert(::Type{TriSurfData{F}}, s::StoredGeometry) where {F}
    return TriSurfData{F}(eachrow(s.coordinates)..., s.parts, map(load_column, s.fields), map(load_column, s.cellfields), s.atts; s.zone, s.northern)
end
function stored_rings(s::StoredGeometry)
    last_point = cumsum(s.parts[1, :])
    return [Tuple(collect.(eachrow(s.coordinates[:, (i - n + 1):i]))) for (i, n) in zip(last_point, s.parts[1, :])]
end
JLD2.rconvert(::Type{LineData{F}}, s::StoredGeometry) where {F} = LineData{F}(stored_rings(s), map(load_column, s.fields), s.atts; s.zone, s.northern)
function JLD2.rconvert(::Type{PolygonData{F}}, s::StoredGeometry) where {F}
    polygons = [NTuple{3, Vector{Float64}}[] for _ in 1:s.parts[2, end]]
    foreach((r, i) -> push!(polygons[i], r), stored_rings(s), s.parts[2, :])
    return PolygonData{F}(polygons, map(load_column, s.fields), s.atts; s.zone, s.northern)
end

is_url(name::AbstractString) = startswith(name, r"(https?|file)://")

# Rejects empty files and the HTML error pages that servers deliver with status 200. Bytes outside
# ASCII, which cannot start an HTML page, are replaced so that binary files can be compared as text.
function is_data_file(file::AbstractString)
    head = lowercase(String(map(b -> b < 0x80 ? b : UInt8('?'), open(io -> read(io, 15), file))))
    return !isempty(head) && !startswith(head, "<!doctype html") && !startswith(head, "<html")
end


"""
    download_data(url::String, local_filename="temp.dat"; dir=pwd(), maxattempts=5 )

Downloads a remote dataset with name `url` from a remote location and saves it to the current directory.
The destination is replaced only by a download that is not empty and not an HTML page.
If download fails, we make `maxattempts` attempts before giving up.

Example
====
```julia
julia> url  = "https://seafile.rlp.net/f/10f867e410bb4d95b3fe/?dl=1";
julia> download_data(url)
"/Users/kausb/.julia/dev/GeophysicalModelGenerator/temp.dat"
```

"""
function download_data(url::String, local_filename = "temp.dat"; dir = pwd(), maxattempts = 5)

    if !is_url(url)
        @warn "the url does not start with http(s):// or file://"
    end

    dest = joinpath(dir, local_filename)
    for attempt in 1:maxattempts
        try
            return download_validated(url, dest; valid = is_data_file)
        catch e
            e isa InterruptException && rethrow()
            @warn "Failed downloading $url on attempt $attempt/$maxattempts: $e"
            if attempt < maxattempts
                sleep(5 * attempt)  # back off progressively
            end
        end
    end
    error("Could not download data from $url after $maxattempts attempts")
end
