# Saves GMG data structures as netCDF files and loads them again. The files follow the CF conventions (https://cfconventions.org) for grids, points, lines and
# polygons, and the UGRID conventions (https://ugrid-conventions.github.io) for meshes, so that other software can read them. What these do
# not describe, but is required to restore the data structure, is stored in attributes that start with `gmg_`.

const CONVENTIONS = "CF-1.11 UGRID-1.0"
const RESERVED_ATTRIBUTES = ("Conventions", "featureType")

struct Output{D}
    ds::D               # file or group
    level::Int64        # compression level
end

function save_netCDF(filename::String, data; dir = pwd(), compress = false)
    level = compress isa Bool ? 4 * compress : Int64(compress)
    0 <= level <= 9 || throw(ArgumentError("`compress` must be true, false, or a level between 0 and 9, got $compress"))
    file = joinpath(dir, netCDF_name(filename))
    # an error leaves neither an incomplete file nor destroys an existing one
    temporary = tempname(dirname(abspath(file)); cleanup = false) * ".nc"
    try
        NCDataset(temporary, "c"; format = :netcdf4) do ds
            ds.attrib["Conventions"] = CONVENTIONS
            write_dataset(Output(ds, level), data)
        end
        mv(temporary, file; force = true)
    finally
        rm(temporary; force = true)
    end
    return nothing
end

function load_netCDF(filename::String, dir = pwd())
    return NCDataset(read_dataset, joinpath(dir, netCDF_name(filename)), "r")
end

netCDF_name(filename) = endswith(filename, ".nc") ? filename : filename * ".nc"

write_dataset(::Output, data) = throw(ArgumentError("data of type $(nameof(typeof(data))) cannot be saved as netCDF file"))

function read_dataset(ds)
    haskey(ds.attrib, "gmg_data_type") || throw(ArgumentError("the file was not written by save_netCDF; use NCDatasets directly, or tomo_2_GeoData or read_ASAGI, to read it"))
    return read_dataset(Val(Symbol(ds.attrib["gmg_data_type"])), ds)
end
read_dataset(::Val{T}, ds) where {T} = throw(ArgumentError("the file contains data of the unknown type $T"))

# ---- Names and attributes ------------------------------------------------------------------------------------------------

valid_name(name) = (n = strip(replace(string(name), '/' => '_')); isempty(n) ? "_" : String(n))

# A name that is not used by a variable or dimension yet: a field `lon` of `GeoData` becomes `lon_`
function unique_name(ds, name)
    name = valid_name(name)
    while name in keys(ds) || name in keys(ds.dim)
        name *= "_"
    end
    return name
end

const NativeNumber = Union{Int8, Int16, Int32, Int64, UInt8, UInt16, UInt32, UInt64, Float32, Float64}

attribute_value(v::AbstractString) = String(v)
attribute_value(v::Int64) = [v]                 # NCDatasets converts scalars to Int32
attribute_value(v::NativeNumber) = v
attribute_value(v::AbstractVector{<:NativeNumber}) = collect(v)
attribute_value(v::AbstractVector{<:AbstractString}) = isempty(v) ? "" : String.(v)
attribute_value(v) = string(v)

# The entries of a dictionary within the attributes are stored as `name.key`, and `gmg_nested` lists the names of the dictionaries
function write_attributes(ds, atts, prefix = "")
    for (key, value) in atts
        key == "note" && value == "No attributes were given to this dataset" && continue
        name = prefix * valid_name(key)
        if value isa AbstractDict
            ds.attrib["gmg_nested"] = [get(ds.attrib, "gmg_nested", String[]); name]
            write_attributes(ds, value, name * ".")
            continue
        end
        (name in RESERVED_ATTRIBUTES || startswith(name, "gmg_")) && (name = "source_" * name)
        while haskey(ds.attrib, name)
            name *= "_"
        end
        ds.attrib[name] = attribute_value(value)
    end
    return nothing
end

function read_attributes(ds)
    atts = Dict([n => ds.attrib[n] for n in keys(ds.attrib) if !(n in RESERVED_ATTRIBUTES || startswith(n, "gmg_"))])
    nested = get(ds.attrib, "gmg_nested", String[])
    for name in reverse(nested isa String ? [nested] : nested)      # the innermost dictionaries come last
        inside = filter(n -> startswith(n, name * "."), collect(keys(atts)))
        value = Dict([chopprefix(n, name * ".") |> String => atts[n] for n in inside])
        atts = merge(Dict{String, Any}(n => v for (n, v) in atts if !(n in inside)), Dict{String, Any}(name => value))
    end
    return isempty(atts) ? nothing : atts
end

# ---- Values ---------------------------------------------------------------------------------------------------------------

# `A` in one of the types of netCDF, with the fill value for missing data (`nothing` if there is none) and attributes that describe the values
function encode(name, A)
    A isa GeoUnit && (A = A.val * A.unit)
    Nothing <: eltype(A) && (A = replace(A, nothing => missing))
    isconcretetype(nonmissingtype(eltype(A))) || (A = identity.(A))
    attributes = Pair{String, Any}[]

    u = nonmissingtype(eltype(A)) <: Number ? field_unit(A) : NoUnits
    if u != NoUnits
        A = map(x -> ismissing(x) ? missing : ustrip(u, x), A)
        push!(attributes, "units" => replace(string(u), ".0" => ""))
    end

    T = nonmissingtype(eltype(A))
    if T == Union{}                     # only missing values
        T, code = Float64, identity
    elseif T <: AbstractString
        T, code = String, String
    elseif T == Bool
        T, code = Int8, Int8
        push!(attributes, "gmg_type" => "Bool")
    elseif T == Date
        T, code = Int64, x -> Dates.value(x - EPOCH)
        push!(attributes, "gmg_type" => "Date", "units" => "days since 1970-01-01", "calendar" => "proleptic_gregorian")
    elseif T == DateTime
        T, code = Int64, x -> Dates.value(x - DateTime(EPOCH))
        push!(attributes, "gmg_type" => "DateTime", "units" => "milliseconds since 1970-01-01 00:00:00", "calendar" => "proleptic_gregorian")
    elseif T <: NativeNumber && isconcretetype(T)
        code = identity
    elseif T <: Real
        P = isconcretetype(T) ? T : mapreduce(typeof, promote_type, skipmissing(A))
        T = P <: NativeNumber ? P : Float64
        code = T
    else
        throw(ArgumentError("the field $name has values of type $T, which netCDF files cannot hold"))
    end

    if Missing <: eltype(A)
        fill = unused_value(T, A, code)
        T == String && push!(attributes, "missing_value" => fill)
        return T[ismissing(x) ? fill : code(x) for x in A], T == String ? nothing : fill, attributes
    end
    values = T[code(x) for x in A]
    return values, T <: AbstractFloat && any(isnan, values) ? T(NaN) : nothing, attributes
end

const EPOCH = Date(1970, 1, 1)

# Value that stands for missing data, and does not occur otherwise
function unused_value(::Type{T}, A, code) where {T}
    used = Set{T}(code(x) for x in skipmissing(A))
    candidates = T == String ? ("missing" * "_"^i for i in 0:length(used)) : (NCDatasets.fillvalue(T), typemin(T), typemax(T))
    i = findfirst(!in(used), collect(candidates))
    isnothing(i) && throw(ArgumentError("there is no unused value of type $T that can represent missing data"))
    return collect(candidates)[i]
end

# The inverse of `encode`
function decode(var)
    values, attributes = read_values(var), var.attrib
    type = get(attributes, "gmg_type", "")
    code = type == "Bool" ? !iszero : type == "Date" ? (x -> EPOCH + Day(x)) : type == "DateTime" ? (x -> DateTime(EPOCH) + Millisecond(x)) : identity
    fill = get(attributes, eltype(values) == String ? "missing_value" : "_FillValue", nothing)
    if !isnothing(fill) && fill == fill         # NaN only marks missing data for other software
        T = Base.promote_op(code, eltype(values))
        values = Union{Missing, T}[x == fill ? missing : code(x) for x in values]
    elseif !isempty(type)
        values = map(code, values)
    end
    isempty(type) && haskey(attributes, "units") || return values

    u = try
        Unitful.uparse(replace(attributes["units"], " " => "*"))
    catch
        @warn "the unit $(attributes["units"]) of $(attributes["gmg_field"]) is not known; its values are returned without unit"
        return values
    end
    return map(x -> ismissing(x) ? missing : Unitful.Quantity(x, u), values)
end

# ---- Variables and fields --------------------------------------------------------------------------------------------------

# Dimensions are given as pairs `name => length`
function define_dimensions(ds, dims...)
    for (name, n) in dims
        n > 0 || throw(ArgumentError("the data set is empty"))
        defDim(ds, name, n)
    end
    return dims
end

function write_variable(out::Output, name, A, dims, attributes = Pair{String, Any}[])
    values, fillvalue, more = encode(name, A)
    out.level > 0 && eltype(values) == String && return write_text(out, name, values, dims, [more; attributes])
    compression = out.level > 0 ? (; deflatelevel = out.level, shuffle = true) : (;)
    var = defVar(out.ds, name, eltype(values), first.(dims); fillvalue, attrib = [more; attributes], compression...)
    var.var[ntuple(_ -> :, length(dims))...] = values
    return nothing
end
# Variables without values, of which only the attributes matter
write_container(out::Output, name, attributes) = (defVar(out.ds, name, Int32, (); attrib = attributes).var[] = Int32(0); nothing)

# Strings cannot be compressed, unlike arrays of characters, of which the first dimension is the length of the longest text. This is done in blocks, as
# such an array can be much larger than the text.
function write_text(out::Output, name, values, dims, attributes)
    n = max(1, maximum(ncodeunits, values))
    haskey(out.ds.dim, "string$n") || defDim(out.ds, "string$n", n)
    block = min(length(values), cld(MAX_TEXT_BLOCK, n))
    chunksizes = length(dims) == 1 ? (n, block) : nothing
    var = defVar(out.ds, name, Char, ("string$n", first.(dims)...); attrib = [attributes; "_Encoding" => "utf-8"], deflatelevel = out.level, chunksizes)
    characters(text) = (c = fill('\0', n); foreach((i, b) -> c[i] = Char(b), 1:n, codeunits(text)); c)
    if length(dims) > 1
        var.var[ntuple(_ -> :, length(dims) + 1)...] = reshape(mapreduce(characters, vcat, vec(values)), n, last.(dims)...)
    else
        for rows in Iterators.partition(eachindex(values), block)
            var.var[:, rows] = reduce(hcat, map(characters, values[rows]))
        end
    end
    return nothing
end
const MAX_TEXT_BLOCK = 4_000_000

function read_values(var)
    eltype(var) == Char || return Array(var)
    n, dims... = size(var)
    text(c) = String(UInt8.(view(c, 1:something(findlast(!=('\0'), c), 0))))
    length(dims) == 1 || return [text(c) for c in eachslice(Array(var); dims = Tuple(2:(length(dims) + 1)))]
    return mapreduce(rows -> map(text, eachcol(var[:, rows])), vcat, Iterators.partition(1:dims[1], cld(MAX_TEXT_BLOCK, n)))
end
read_variable(ds, name) = read_values(NCDatasets.variable(ds, name))

"""
    write_fields(out, fields, dims, attributes; cell=false)

Writes every field as variable on `dims`; the components of vector fields are separate variables `name_1`, `name_2`, ...
"""
function write_fields(out::Output, fields, dims, attributes = Pair{String, Any}[]; cell = false)
    for (name, field) in pairs(fields)
        components = field isa Tuple ? field : (field,)
        for (i, A) in enumerate(components)
            A isa Union{AbstractArray, GeoUnit} || throw(ArgumentError("the field $name is not an array, but a $(typeof(A))"))
            n = last.(dims)
            if size(A) != n
                length(dims) == 1 && length(A) == n[1] || throw(DimensionMismatch("the field $name has the size $(size(A)) instead of $n"))
                A = vec(A)
            end
            description = Pair{String, Any}["long_name" => string(name), "gmg_field" => string(name)]
            field isa Tuple && push!(description, "gmg_component" => Int32(i))
            cell && push!(description, "gmg_location" => "cell")
            write_variable(out, unique_name(out.ds, field isa Tuple ? "$(name)_$i" : name), A, dims, [description; attributes])
        end
    end
    return nothing
end

function read_fields(ds; cell = false)
    names, values = Symbol[], Any[]
    for key in keys(ds)
        var = NCDatasets.variable(ds, key)
        haskey(var.attrib, "gmg_field") && haskey(var.attrib, "gmg_location") == cell || continue
        name, value = Symbol(var.attrib["gmg_field"]), decode(var)
        if get(var.attrib, "gmg_component", 1) > 1
            values[end] = (values[end]..., value)
        else
            push!(names, name)
            push!(values, haskey(var.attrib, "gmg_component") ? (value,) : value)
        end
    end
    return NamedTuple{Tuple(names)}(Tuple(values))
end

# ---- Coordinates ------------------------------------------------------------------------------------------------------------

function coordinate_attributes(F)
    F == :geo && return (
        ["standard_name" => "longitude", "long_name" => "longitude", "units" => "degrees_east"],
        ["standard_name" => "latitude", "long_name" => "latitude", "units" => "degrees_north"],
        ["long_name" => "height, negative below the surface", "units" => "km", "positive" => "up"],
    )
    F == :utm && return (
        ["standard_name" => "projection_x_coordinate", "long_name" => "easting", "units" => "m"],
        ["standard_name" => "projection_y_coordinate", "long_name" => "northing", "units" => "m"],
        ["long_name" => "height, negative below the surface", "units" => "m", "positive" => "up"],
    )
    return (["long_name" => "x", "units" => "km"], ["long_name" => "y", "units" => "km"], ["long_name" => "z", "units" => "km", "positive" => "up"])
end

const WGS84_WKT = "GEOGCRS[\"WGS 84\",DATUM[\"World Geodetic System 1984\",ELLIPSOID[\"WGS 84\",6378137,298.257223563,LENGTHUNIT[\"metre\",1]]]," *
    "CS[ellipsoidal,2],AXIS[\"geodetic latitude (Lat)\",north],AXIS[\"geodetic longitude (Lon)\",east],ANGLEUNIT[\"degree\",0.0174532925199433],ID[\"EPSG\",4326]]"

# Writes the coordinate system, and returns the attribute with which variables refer to it
function write_crs(out::Output, F, zone = 0, northern = true)
    F == :cart && return Pair{String, Any}[]
    attributes = Pair{String, Any}["semi_major_axis" => 6378137.0, "inverse_flattening" => 298.257223563]
    if F == :geo
        push!(attributes, "grid_mapping_name" => "latitude_longitude", "epsg_code" => "EPSG:4326", "crs_wkt" => WGS84_WKT)
    else
        push!(
            attributes, "grid_mapping_name" => "transverse_mercator", "epsg_code" => "EPSG:$((northern ? 32600 : 32700) + zone)",
            "longitude_of_central_meridian" => 6.0 * zone - 183, "latitude_of_projection_origin" => 0.0,
            "scale_factor_at_central_meridian" => 0.9996, "false_easting" => 5.0e5, "false_northing" => northern ? 0.0 : 1.0e7
        )
        out.ds.attrib["gmg_zone"], out.ds.attrib["gmg_northern"] = Int32(zone), Int32(northern)
    end
    write_container(out, "crs", attributes)
    return Pair{String, Any}["grid_mapping" => "crs"]
end
read_zone(ds) = haskey(ds.attrib, "gmg_zone") ? (; zone = Int64(ds.attrib["gmg_zone"]), northern = ds.attrib["gmg_northern"] == 1) : (;)

# Values along dimension `k` if the coordinate `X` only changes in this direction and can be used as axis, and `nothing` otherwise
function axis_values(X, k)
    k <= ndims(X) || return nothing
    line = X[ntuple(i -> i == k ? Colon() : 1, ndims(X))...]
    all(isfinite, line) && (issorted(line; lt = <=) || issorted(line; lt = >=)) || return nothing
    return all(I -> X[I] == line[I[k]], CartesianIndices(X)) ? line : nothing
end

# Writes the coordinates of a grid or of points, and returns the dimensions, the axes, and the attributes of variables on them
function write_grid(out::Output, F, X)
    X = map(x -> collect(ustrip.(x)), X)
    names, attributes = COORDINATE_NAMES[F], coordinate_attributes(F)
    N = ndims(X[1])
    N <= 3 || throw(ArgumentError("grids can have at most 3 dimensions, but this has $N"))
    # points are not ordered along an axis, even if one of their coordinates increases
    axes = ntuple(k -> N == 1 ? nothing : axis_values(X[k], k), 3)
    dims = N == 1 ? ("point" => length(X[1]),) : ntuple(k -> (isnothing(axes[k]) ? "n" * names[k] : names[k]) => size(X[1], k), N)
    define_dimensions(out.ds, dims...)
    for k in 1:3
        if isnothing(axes[k])
            write_variable(out, names[k], X[k], dims, attributes[k])
        else
            write_variable(out, names[k], axes[k], (dims[k],), [attributes[k]; "axis" => ("X", "Y", "Z")[k]])
        end
    end
    auxiliary = [names[k] for k in 1:3 if isnothing(axes[k])]
    return dims, axes, isempty(auxiliary) ? Pair{String, Any}[] : Pair{String, Any}["coordinates" => join(auxiliary, " ")]
end

function read_grid(ds, F)
    X = map(name -> read_variable(ds, name), COORDINATE_NAMES[F])
    any(k -> ndims(X[k]) == 1, 1:3) || return X
    is_field(var) = haskey(var.attrib, "gmg_field") && !haskey(var.attrib, "gmg_location")
    var = first(Iterators.filter(is_field, NCDatasets.variable(ds, name) for name in keys(ds)))
    n = eltype(var) == Char ? size(var)[2:end] : size(var)
    length(n) == 1 && return X
    return ntuple(k -> ndims(X[k]) == 1 ? [X[k][I[k]] for I in CartesianIndices(n)] : X[k], 3)
end

# ---- Grids and points --------------------------------------------------------------------------------------------------------

function write_dataset(out::Output, d::GeoData)
    out.ds.attrib["gmg_data_type"] = "GeoData"
    write_attributes(out.ds, d.atts)
    dims, _, attributes = write_grid(out, :geo, (d.lon.val, d.lat.val, d.depth.val))
    return write_fields(out, d.fields, dims, [attributes; write_crs(out, :geo)])
end
read_dataset(::Val{:GeoData}, ds) = GeoData(read_grid(ds, :geo)..., read_fields(ds), read_attributes(ds))

function write_dataset(out::Output, d::CartData)
    out.ds.attrib["gmg_data_type"] = "CartData"
    write_attributes(out.ds, d.atts)
    dims, _, attributes = write_grid(out, :cart, (d.x.val, d.y.val, d.z.val))
    return write_fields(out, d.fields, dims, attributes)
end
read_dataset(::Val{:CartData}, ds) = CartData(read_grid(ds, :cart)..., read_fields(ds), read_attributes(ds))

function write_dataset(out::Output, d::UTMData)
    out.ds.attrib["gmg_data_type"] = "UTMData"
    write_attributes(out.ds, d.atts)
    dims, _, attributes = write_grid(out, :utm, (d.EW.val, d.NS.val, d.depth.val))
    if allequal(d.zone) && allequal(d.northern)
        append!(attributes, write_crs(out, :utm, Int64(first(d.zone)), Bool(first(d.northern))))
    else                                    # points in several zones do not have a common coordinate system
        write_variable(out, "zone", Int64.(d.zone), dims, ["long_name" => "UTM zone"])
        write_variable(out, "northern", Int8.(d.northern), dims, ["long_name" => "1 on the northern hemisphere, 0 on the southern one"])
    end
    return write_fields(out, d.fields, dims, attributes)
end
function read_dataset(::Val{:UTMData}, ds)
    zone, northern = haskey(ds.attrib, "gmg_zone") ? values(read_zone(ds)) : (read_variable(ds, "zone"), read_variable(ds, "northern") .== 1)
    return UTMData(read_grid(ds, :utm)..., zone, northern, read_fields(ds), read_attributes(ds))
end

function write_dataset(out::Output, d::Q1Data)
    out.ds.attrib["gmg_data_type"] = "Q1Data"
    write_attributes(out.ds, d.atts)
    dims, axes, attributes = write_grid(out, :cart, (d.x.val, d.y.val, d.z.val))
    write_fields(out, d.fields, dims, attributes)
    isempty(d.cellfields) && return nothing

    f = first(d.cellfields)
    n = size(f isa Tuple ? f[1] : f)
    length(n) == length(dims) || throw(DimensionMismatch("the cell fields must have $(length(dims)) dimensions, got the size $n"))
    celldims = define_dimensions(out.ds, ntuple(k -> COORDINATE_NAMES.cart[k] * "_cell" => n[k], length(n))...)
    for (k, (name, nk)) in enumerate(celldims)
        isnothing(axes[k]) || nk != length(axes[k]) - 1 || write_variable(out, name, (axes[k][1:(end - 1)] .+ axes[k][2:end]) ./ 2, (celldims[k],), [coordinate_attributes(:cart)[k]; "axis" => ("X", "Y", "Z")[k]])
    end
    return write_fields(out, d.cellfields, celldims; cell = true)
end
read_dataset(::Val{:Q1Data}, ds) = Q1Data(read_grid(ds, :cart)..., read_fields(ds), read_fields(ds; cell = true), read_attributes(ds))

# The grid itself does not have units, as it can be nondimensional
function write_dataset(out::Output, d::CartGrid)
    out.ds.attrib["gmg_data_type"] = "CartGrid"
    names = grid_axes(length(d.N))
    for (k, name) in enumerate(names)
        for (n, x) in ((string(name), d.coord1D[k]), ("$(name)_cell", d.coord1D_cen[k]))
            dims = define_dimensions(out.ds, n => length(x))
            write_variable(out, n, x, dims, ["long_name" => n == string(name) ? n : "$name of the cell centers", "axis" => uppercase(string(name))])
        end
    end
    return nothing
end
grid_axes(N) = N == 1 ? (:x,) : N == 2 ? (:x, :z) : (:x, :y, :z)
function read_dataset(::Val{:CartGrid}, ds)
    names = filter(n -> haskey(ds, string(n)), (:x, :y, :z))
    X = map(n -> read_variable(ds, string(n)), names)
    return create_CartGrid(; size = length.(X), NamedTuple{names}(map(x -> (first(x), last(x)), X))...)
end

# ---- Meshes -------------------------------------------------------------------------------------------------------------------

# `X` are the coordinates of the nodes and `cells` their numbers for each cell of the type "edge", "face" or "volume"
function write_mesh(out::Output, names, X, coordinates, cells, element, fields, cellfields, crs)
    nodes = define_dimensions(out.ds, "node" => length(X[1]))
    foreach((name, x, attributes) -> write_variable(out, name, x, nodes, [attributes; "mesh" => "mesh"; "location" => "node"]), names, X, coordinates)
    topology = Pair{String, Any}[
        "cf_role" => "mesh_topology", "topology_dimension" => Int32(findfirst(==(element), ("edge", "face", "volume"))),
        "node_coordinates" => join(names, " "), "$(element)_node_connectivity" => "$(element)_nodes",
    ]
    write_container(out, "mesh", topology)
    corners, elements = define_dimensions(out.ds, "corner" => size(cells, 1), element => size(cells, 2))
    write_variable(out, "$(element)_nodes", Int32.(cells), (corners, elements), ["cf_role" => "$(element)_node_connectivity", "start_index" => Int32(1)])
    write_fields(out, fields, nodes, ["mesh" => "mesh"; "location" => "node"; "coordinates" => join(names, " "); crs])
    return write_fields(out, cellfields, (elements,), ["mesh" => "mesh"; "location" => element; crs]; cell = true)
end

function write_dataset(out::Output, d::TriSurfData{F}) where {F}
    out.ds.attrib["gmg_data_type"], out.ds.attrib["gmg_coordinates"] = "TriSurfData", string(F)
    write_attributes(out.ds, d.atts)
    crs = write_crs(out, F, d.zone, d.northern)
    return write_mesh(out, COORDINATE_NAMES[F], (d.x, d.y, d.z), coordinate_attributes(F), d.triangles, "face", d.fields, d.cellfields, crs)
end
function read_dataset(::Val{:TriSurfData}, ds)
    F = Symbol(ds.attrib["gmg_coordinates"])
    X = map(name -> read_variable(ds, name), COORDINATE_NAMES[F])
    return TriSurfData{F}(X..., read_variable(ds, "face_nodes"), read_fields(ds), read_fields(ds; cell = true), read_attributes(ds); read_zone(ds)...)
end

function write_dataset(out::Output, d::FEData{dim, points_per_cell}) where {dim, points_per_cell}
    out.ds.attrib["gmg_data_type"] = "FEData"
    names = ("x", "y", "z")[1:dim]
    element = points_per_cell == 2 ? "edge" : dim == 2 || points_per_cell == 3 ? "face" : "volume"
    coordinates = map(n -> Pair{String, Any}["long_name" => n], names)
    return write_mesh(out, names, Tuple(eachrow(d.vertices)), coordinates, d.connectivity, element, d.fields, d.cellfields, Pair{String, Any}[])
end
function read_dataset(::Val{:FEData}, ds)
    vertices = [read_variable(ds, n) for n in ("x", "y", "z") if haskey(ds, n)]
    cells = only(n for n in ("edge_nodes", "face_nodes", "volume_nodes") if haskey(ds, n))
    return FEData(permutedims(stack(vertices)), read_variable(ds, cells), read_fields(ds), read_fields(ds; cell = true))
end

# ---- Lines and polygons ---------------------------------------------------------------------------------------------------------

function write_dataset(out::Output, d::Union{LineData{F}, PolygonData{F}}) where {F}
    type = d isa LineData ? "line" : "polygon"
    out.ds.attrib["gmg_data_type"], out.ds.attrib["gmg_coordinates"] = string(nameof(typeof(d))), string(F)
    write_attributes(out.ds, d.atts)
    crs = write_crs(out, F, d.zone, d.northern)
    names, X, rings = COORDINATE_NAMES[F], coordinate_grids(d), geometry_rings(d)

    dims = define_dimensions(out.ds, type => length(rings))
    nodes = define_dimensions(out.ds, "node" => length(X[1]))
    foreach((name, x, attributes, axis) -> write_variable(out, name, x, nodes, [attributes; "axis" => axis]), names, X, coordinate_attributes(F), ("X", "Y", "Z"))
    write_variable(out, "node_count", [Int32(sum(r -> length(r[1]), g)) for g in rings], dims, ["long_name" => "number of points of each $type"])
    geometry = Pair{String, Any}["geometry_type" => type, "node_count" => "node_count", "node_coordinates" => join(names, " ")]
    if d isa PolygonData
        parts = define_dimensions(out.ds, "part" => sum(length, rings))
        write_variable(out, "part_node_count", [Int32(length(r[1])) for g in rings for r in g], parts, ["long_name" => "number of points of each outline and hole"])
        write_variable(out, "interior_ring", [Int32(k > 1) for g in rings for k in eachindex(g)], parts, ["long_name" => "1 for holes, 0 for outlines"])
        push!(geometry, "part_node_count" => "part_node_count", "interior_ring" => "interior_ring")
    end
    write_container(out, "geometry", [geometry; crs])
    return write_fields(out, d.fields, dims, ["geometry" => "geometry"; crs])
end

function split_points(X, counts)
    last_point = cumsum(Int64.(counts))
    return [map(x -> x[(i - n + 1):i], X) for (i, n) in zip(last_point, counts)]
end

function read_dataset(::Union{Val{:LineData}, Val{:PolygonData}}, ds)
    F = Symbol(ds.attrib["gmg_coordinates"])
    X = map(name -> read_variable(ds, name), COORDINATE_NAMES[F])
    fields, atts = read_fields(ds), read_attributes(ds)
    ds.attrib["gmg_data_type"] == "LineData" && return LineData{F}(split_points(X, read_variable(ds, "node_count")), fields, atts; read_zone(ds)...)
    rings = split_points(X, read_variable(ds, "part_node_count"))
    first_ring = findall(==(0), read_variable(ds, "interior_ring"))
    polygons = [rings[i:(j - 1)] for (i, j) in zip(first_ring, [first_ring[2:end]; length(rings) + 1])]
    return PolygonData{F}(polygons, fields, atts; read_zone(ds)...)
end

# ---- Other data structures ---------------------------------------------------------------------------------------------------------

function write_dataset(out::Output, d::ImplicitModelData)
    out.ds.attrib["gmg_data_type"] = "ImplicitModelData"
    write_attributes(out.ds, d.atts)
    interfaces = define_dimensions(out.ds, "interface" => length(d.interfaces))
    points = define_dimensions(out.ds, "point" => sum(p -> size(p, 2), d.interfaces))
    orientations = define_dimensions(out.ds, "orientation" => size(d.orientations, 2))
    write_variable(out, "name", d.names, interfaces, ["long_name" => "name of the interface"])
    write_variable(out, "point_count", [Int32(size(p, 2)) for p in d.interfaces], interfaces, ["long_name" => "number of points on the interface", "sample_dimension" => "point"])
    P = reduce(hcat, d.interfaces)
    for (k, name) in enumerate(("x", "y", "z"))
        write_variable(out, name, P[k, :], points, coordinate_attributes(:cart)[k])
        write_variable(out, "orientation_$name", d.orientations[k, :], orientations, coordinate_attributes(:cart)[k])
        write_variable(out, "gradient_$name", d.gradients[k, :], orientations, ["long_name" => "$name-component of the gradient of the potential"])
    end
    for name in ("range", "nugget_potential", "nugget_gradient")
        out.ds.attrib["gmg_$name"] = getproperty(d, Symbol(name))
    end
    out.ds.attrib["gmg_drift"] = Int32(d.drift)
    return nothing
end
function read_dataset(::Val{:ImplicitModelData}, ds)
    columns(prefix) = permutedims(stack([read_variable(ds, prefix * n) for n in ("x", "y", "z")]))
    interfaces = map(X -> permutedims(stack(X)), split_points(Tuple(eachrow(columns(""))), read_variable(ds, "point_count")))
    parameters = (; range = ds.attrib["gmg_range"], nugget_potential = ds.attrib["gmg_nugget_potential"], nugget_gradient = ds.attrib["gmg_nugget_gradient"], drift = Int64(ds.attrib["gmg_drift"]))
    return ImplicitModelData(interfaces, columns("orientation_"), columns("gradient_"); names = read_variable(ds, "name"), parameters..., atts = read_attributes(ds))
end

function write_dataset(out::Output, d::EGMSData)
    out.ds.attrib["gmg_data_type"], out.ds.attrib["featureType"] = "EGMSData", "timeSeries"
    times, points = define_dimensions(out.ds, "time" => length(d.dates), "point" => length(d.lon))
    write_variable(out, "time", d.dates, (times,), ["standard_name" => "time", "axis" => "T"])
    write_variable(out, "lon", d.lon, (points,), coordinate_attributes(:geo)[1])
    write_variable(out, "lat", d.lat, (points,), coordinate_attributes(:geo)[2])
    write_variable(out, "height", d.height, (points,), ["long_name" => "height above the geoid", "units" => "m", "positive" => "up"])
    attributes = ["coordinates" => "lon lat height"; write_crs(out, :geo)]
    write_variable(out, "displacement", d.displacement, (times, points), ["long_name" => "displacement", "units" => "mm", attributes...])
    return write_fields(out, d.fields, (points,), attributes)
end
function read_dataset(::Val{:EGMSData}, ds)
    lon, lat, height, displacement = map(n -> read_variable(ds, n), ("lon", "lat", "height", "displacement"))
    return EGMSData(lon, lat, height, decode(NCDatasets.variable(ds, "time")), displacement, read_fields(ds))
end

# The data sets on the profile are stored in groups, which contain the same as a file with one data set
function write_dataset(out::Output, d::ProfileData)
    ds = out.ds
    ds.attrib["gmg_data_type"], ds.attrib["gmg_vertical"] = "ProfileData", Int32(d.vertical)
    for name in (:start_lonlat, :end_lonlat, :depth)
        value = getproperty(d, name)
        isnothing(value) || (ds.attrib["gmg_$name"] = Float64[value...])
    end
    isnothing(d.VolData) || write_dataset(Output(defGroup(ds, "VolData"), out.level), d.VolData)
    for name in (:SurfData, :TopoData, :PointData, :ScreenshotData)
        isnothing(getproperty(d, name)) && continue
        group = defGroup(ds, string(name))
        for (i, (key, data)) in enumerate(pairs(getproperty(d, name)))
            subgroup = defGroup(group, valid_name(key) in keys(group.group) ? "$(valid_name(key))_$i" : valid_name(key))
            subgroup.attrib["gmg_name"] = string(key)
            write_dataset(Output(subgroup, out.level), data)
        end
    end
    return nothing
end
function read_dataset(::Val{:ProfileData}, ds)
    d = ProfileData()
    for name in (:start_lonlat, :end_lonlat)
        haskey(ds.attrib, "gmg_$name") && setproperty!(d, name, Tuple(ds.attrib["gmg_$name"]))
    end
    haskey(ds.attrib, "gmg_depth") && (d.depth = only(ds.attrib["gmg_depth"]))
    d.vertical = ds.attrib["gmg_vertical"] == 1
    for name in keys(ds.group)
        group = ds.group[name]
        if name == "VolData"
            d.VolData = read_dataset(group)
        else
            sets = [Symbol(group.group[k].attrib["gmg_name"]) => read_dataset(group.group[k]) for k in keys(group.group)]
            setproperty!(d, Symbol(name), (; sets...))
        end
    end
    return d
end
