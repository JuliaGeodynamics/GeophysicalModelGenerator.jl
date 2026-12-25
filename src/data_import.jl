# This is data_import.jl
#
# This file contains functions to import different data types.
#
# Author: Marcel Thielmann, 05/2021

using LightXML

export screenshot_to_GeoData, screenshot_to_CartData, screenshot_to_UTMData, getlonlatdepthmag_QuakeML

"""
    Data = ReadCSV_LatLon(filename::AbstractString, DepthCon::AbstractString)

Reads a comma-separated file with a one-line header and returns it as `GeoData`. Lines
starting with `#` are comments. The columns whose header contains `lon`, `lat` and `depth`
give the coordinates; a unit may follow the name in brackets, e.g. `depth(km)`, and a depth
in `m` is converted to km. `DepthCon` states the sign convention of the depth column in the
file: `"positive"` (depth increases downward; it is negated, since `GeoData` depth is negative
below the surface) or `"negative"` (taken as is). Every other column becomes a field named
`name_unit` (`name_percentage` for a `%` unit, `name_none` without a unit).
"""
function ReadCSV_LatLon(filename::AbstractString, DepthCon::AbstractString)
    # import data from file with coordinates given in lat/lon/depth format and additional data given in additional columns
    # the idea here is to assign the data to a structure of the type GeoData which will then be used for further processing
    data, hdr = readdlm(filename, ',', Float64, '\n'; header = true, skipblanks = true, comments = true, comment_char = '#')

    # initialize array of structures to store the data
    # while doing so, separate the unit from the variable name
    ndata = size(data, 1) # number of entries
    nfields = size(data, 2) # number of fields

    DepthCon in ("positive", "negative") || error("DepthCon must be \"positive\" or \"negative\"")
    any(h -> occursin("depth", h), hdr) || error("CSV file has no depth column")

    # declare some variables as local, otherwise they are not known outside of the following for loop
    local LonData
    local LatData
    local DepthData
    local vals_range
    vals_range = zeros(Int64, nfields - 3)
    ivals = 1
    # get the fields for lon/lat/depth
    for ifield in 1:nfields
        if occursin("lon", hdr[ifield])
            lon_ind = ifield
            varname = GetVariableName(hdr[ifield]) # get variable name
            varunit = GetVariableUnit(hdr[ifield]) # get variable unit
            LonData = data[1:end, ifield]
        elseif occursin("lat", hdr[ifield])
            lat_ind = ifield
            varname = GetVariableName(hdr[ifield]) # get variable name
            varunit = GetVariableUnit(hdr[ifield]) # get variable unit
            LatData = data[1:end, ifield]
        elseif occursin("depth", hdr[ifield])
            # ISSUE: WE DEFINE DEPTH AS NEGATIVE, BUT HOW DO WE SET THAT?
            # WE COULD ADD A FLAG THAT INDICATES THE DEPTH CONVENTION AND
            # TREAT IT ACCORDINGLY
            depth_ind = ifield
            varname = GetVariableName(hdr[ifield]) # get variable name
            varunit = GetVariableUnit(hdr[ifield]) # get variable unit

            # take care of positive or negative convection for depth (here we use negative)
            if cmp(DepthCon, "positive") == 0 # if depth is given as positive values, convert to negative
                DepthData = -1 * data[1:end, ifield]
            else
                DepthData = data[1:end, ifield]
            end

            # if depth is given in m, convert to km
            if cmp(varunit, "m") == 0
                DepthData = DepthData ./ 1.0e3
            end

        else
            vals_range[ivals] = ifield
            ivals = ivals + 1
        end
    end


    # create named tuple for additional data
    tmp_hdr = hdr[vals_range]
    tmp_data = data[1:end, vals_range]

    nhdr = size(tmp_hdr, 1)
    tmp_vec = Vector{Vector{Float64}}(undef, nhdr) # this is used for later tuple creation, I haven't found a better way around

    for ihdr in 1:nhdr

        # take care of the header strings
        varname = GetVariableName(tmp_hdr[ihdr]) # get variable name
        varunit = GetVariableUnit(tmp_hdr[ihdr]) # get variable unit
        if cmp(varunit, "%") == 0
            tmp_hdr[ihdr] = string(varname, "_percentage")
        else
            tmp_hdr[ihdr] = string(varname, "_", varunit)
        end

        # take care of the matrix columns
        tmp_vec[ihdr] = tmp_data[1:end, ihdr]
    end

    hdr_tpl = Tuple(Symbol(x) for x in tmp_hdr) # convert header to tuple
    data_tpl = Tuple.(tmp_vec for i in size(tmp_vec, 1)) # convert data to tuple
    tmp = NamedTuple{hdr_tpl}(data_tpl)

    # initialize data structure
    importdata = GeoData(LonData, LatData, DepthData, tmp)

    # assign data to output
    return importdata

end

function GetVariableName(inputstring::SubString{String})
    # convert input to normal String
    inputstring = String(inputstring)
    # assume that if the string contains a unit, it is given in brackets (),[],{}
    indfirst = nothing
    iloop = 1
    str2find = ["(", "[", "{"]
    # find first occurrence of one of the brackets
    while isnothing(indfirst)
        indfirst = findfirst(str2find[iloop], inputstring)
        iloop = iloop + 1
        if iloop > length(str2find)
            break
        end
    end

    # either return the whole inputstring or only the part before the unit
    if isnothing(indfirst)
        return inputstring
    else
        indfirst = indfirst[1] - 1
        return inputstring[1:indfirst]
    end
end

function GetVariableUnit(inputstring::SubString{String})
    # convert input to normal String
    inputstring = String(inputstring)
    # assume that if the string contains a unit, it is given in brackets (),[],{}
    indfirst = nothing
    iloop = 1
    firststr2find = ["(", "[", "{"]
    laststr2find = [")", "]", "}"]
    while isnothing(indfirst)
        indfirst = findfirst(firststr2find[iloop], inputstring)
        iloop = iloop + 1
        if iloop > length(firststr2find)
            break
        end
    end

    if isnothing(indfirst)
        return "none"
    else
        indlast = findfirst(laststr2find[iloop - 1], inputstring)
        indfirst = indfirst[1] + 1
        indlast = indlast[1] - 1
        return inputstring[indfirst:indlast]
    end

end


"""
    screenshot_to_GeoData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight=nothing, Corner_UpperLeft=nothing, Cartesian=false, UTM=false, UTMzone, isnorth=true, fieldname::Symbol=:colors)

Take a screenshot of Georeferenced image either a `lat/lon`, `x,y` (if `Cartesian=true`) or in UTM coordinates (if `UTM=true`) at a given depth or along profile and converts it to a `GeoData`, `CartData` or `UTMData` struct, which can be saved to Paraview

The lower left and upper right coordinates of the image need to be specified in tuples of `(lon,lat,depth)` or `(UTM_ew, UTM_ns, depth)`, where `depth` is negative inside the Earth (and in km).

The lower right and upper left corners can be specified optionally (to take non-orthogonal images into account). If they are not specified, the image is considered orthogonal and the corners are computed from the other two.

*Note*: if your data is in `UTM` coordinates you also need to provide the `UTMzone` and whether we are on the northern hemisphere or not (`isnorth`).
"""
function screenshot_to_GeoData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight = nothing, Corner_UpperLeft = nothing, Cartesian = false, UTM = false, UTMzone = nothing, isnorth::Bool = true, fieldname::Symbol = :colors)

    img = load(filename)      # load image

    # Define lon/lat/depth of lower left corner

    # try to determine if this is a horizontal profile or not
    if abs(Corner_UpperRight[3] - Corner_LowerLeft[3]) > 0.0
        DepthProfile = true
    else
        DepthProfile = false
    end

    # We should be able to either define 4 corners or only 2 and reconstruct the other two from the
    if isnothing(Corner_LowerRight) || isnothing(Corner_UpperLeft)
        if DepthProfile
            Corner_LowerRight = (Corner_UpperRight[1], Corner_UpperRight[2], Corner_LowerLeft[3])
            Corner_UpperLeft = (Corner_LowerLeft[1], Corner_LowerLeft[2], Corner_UpperRight[3])
        else
            Corner_LowerRight = (Corner_UpperRight[1], Corner_LowerLeft[2], Corner_LowerLeft[3])
            Corner_UpperLeft = (Corner_LowerLeft[1], Corner_UpperRight[2], Corner_UpperRight[3])
        end
    end

    # Print overview of the 4 corners here:
    if Cartesian
        println("Extracting CartData from: $(filename)")
        println("           └ Corners:         x         y         z")
        println("              └ lower left  = ($(rpad(Corner_LowerLeft[1], 7)), $(rpad(Corner_LowerLeft[2], 7)),  $(rpad(Corner_LowerLeft[3], 7)))")
        println("              └ lower right = ($(rpad(Corner_LowerRight[1], 7)), $(rpad(Corner_LowerRight[2], 7)),  $(rpad(Corner_LowerRight[3], 7)))")
        println("              └ upper left  = ($(rpad(Corner_UpperLeft[1], 7)), $(rpad(Corner_UpperLeft[2], 7)),  $(rpad(Corner_UpperLeft[3], 7)))")
        println("              └ upper right = ($(rpad(Corner_UpperRight[1], 7)), $(rpad(Corner_UpperRight[2], 7)),  $(rpad(Corner_UpperRight[3], 7)))")
    end
    if UTM
        if isnothing(UTMzone)
            error("You need to specify UTMzone and isnorth if reading in UTM data.")
        end
        println("Extracting UTMData from: $(filename)")
        if isnorth
            println("       UTM Zone $(UTMzone) Northern Hemisphere")
        else
            println("       UTM Zone $(UTMzone) Southern Hemisphere")
        end
        println("           └ Corners:         E-W (x)  | N-S (y) | depth (z)")
        println("              └ lower left  = ($(rpad(Corner_LowerLeft[1], 7)), $(rpad(Corner_LowerLeft[2], 7)),  $(rpad(Corner_LowerLeft[3], 7)))")
        println("              └ lower right = ($(rpad(Corner_LowerRight[1], 7)), $(rpad(Corner_LowerRight[2], 7)),  $(rpad(Corner_LowerRight[3], 7)))")
        println("              └ upper left  = ($(rpad(Corner_UpperLeft[1], 7)), $(rpad(Corner_UpperLeft[2], 7)),  $(rpad(Corner_UpperLeft[3], 7)))")
        println("              └ upper right = ($(rpad(Corner_UpperRight[1], 7)), $(rpad(Corner_UpperRight[2], 7)),  $(rpad(Corner_UpperRight[3], 7)))")
    end
    if (!Cartesian) && (!UTM)
        println("Extracting GeoData from: $(filename)")
        println("           └ Corners:         lon       lat       depth")
        println("              └ lower left  = ($(rpad(Corner_LowerLeft[1], 7)), $(rpad(Corner_LowerLeft[2], 7)),  $(rpad(Corner_LowerLeft[3], 7)))")
        println("              └ lower right = ($(rpad(Corner_LowerRight[1], 7)), $(rpad(Corner_LowerRight[2], 7)),  $(rpad(Corner_LowerRight[3], 7)))")
        println("              └ upper left  = ($(rpad(Corner_UpperLeft[1], 7)), $(rpad(Corner_UpperLeft[2], 7)),  $(rpad(Corner_UpperLeft[3], 7)))")
        println("              └ upper right = ($(rpad(Corner_UpperRight[1], 7)), $(rpad(Corner_UpperRight[2], 7)),  $(rpad(Corner_UpperRight[3], 7)))")
    end

    # Reconstruct the 4 corners into a matrix
    i = 1; Corners_lon = [Corner_UpperLeft[i] Corner_UpperRight[i]; Corner_LowerLeft[i] Corner_LowerRight[i]; ]
    i = 2; Corners_lat = [Corner_UpperLeft[i] Corner_UpperRight[i]; Corner_LowerLeft[i] Corner_LowerRight[i]; ]
    i = 3; Corners_depth = [Corner_UpperLeft[i] Corner_UpperRight[i]; Corner_LowerLeft[i] Corner_LowerRight[i]; ]

    # i = 1; Corners_lon     = [Corner_LowerLeft[i] Corner_LowerRight[i]; Corner_UpperLeft[i] Corner_UpperRight[i];]
    # i = 2; Corners_lat     = [Corner_LowerLeft[i] Corner_LowerRight[i]; Corner_UpperLeft[i] Corner_UpperRight[i];]
    # i = 3; Corners_depth   = [Corner_LowerLeft[i] Corner_LowerRight[i]; Corner_UpperLeft[i] Corner_UpperRight[i];]


    # Extract the colors from the grid
    img_RGB = convert.(RGB, img)     # convert to  RGB data

    # extract the red-green-blue values from the image
    r = zeros(size(img_RGB))
    g = zeros(size(img_RGB))
    b = zeros(size(img_RGB))
    for i in eachindex(g)
        r[i] = Float64(img_RGB[i].r)
        g[i] = Float64(img_RGB[i].g)
        b[i] = Float64(img_RGB[i].b)
    end

    # Construct depth, lon and lat 2D grids from the corner points through linear interpolation
    grid_size = size(r)
    xs = [1, grid_size[1]]
    zs = [1, grid_size[2]]
    interp_linear_lon = linear_interpolation((xs, zs), Corners_lon)      # create interpolation object
    interp_linear_lat = linear_interpolation((xs, zs), Corners_lat)       # create interpolation object
    interp_linear_depth = linear_interpolation((xs, zs), Corners_depth)     # create interpolation object

    # Interpolate
    X_int, Y_int, Depth = xyz_grid(1:grid_size[1], 1:grid_size[2], 0)
    X = interp_linear_lon.(X_int, Y_int)
    Y = interp_linear_lat.(X_int, Y_int)
    Depth = interp_linear_depth.(X_int, Y_int)

    # Transfer to 3D arrays (check if needed or not; if yes, redo error message in struct routine)
    red = zeros(size(Depth)); red[:, :, 1] = r
    green = zeros(size(Depth)); green[:, :, 1] = g
    blue = zeros(size(Depth)); blue[:, :, 1] = b

    # Create GeoData structure - NOTE: RGB data must be 2D matrixes, not 3D!
    color_data = NamedTuple{(fieldname,)}(((red, green, blue),))

    if Cartesian
        data_Image = CartData(X, Y, Depth, color_data)
    end
    if UTM
        data_Image = UTMData(X, Y, Depth, UTMzone, isnorth, color_data)
    end
    if (!Cartesian) && (!UTM)
        data_Image = GeoData(X, Y, Depth, color_data)
    end
    return data_Image
end


"""
    Data = screenshot_to_CartData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight=nothing, Corner_UpperLeft=nothing)

Does the same as `screenshot_to_GeoData`, but returns a `CartData` structure
"""
function screenshot_to_CartData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight = nothing, Corner_UpperLeft = nothing, fieldname::Symbol = :colors)


    # first create a GeoData struct
    Data_Cart = screenshot_to_GeoData(filename, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight = Corner_LowerRight, Corner_UpperLeft = Corner_UpperLeft, Cartesian = true, fieldname = fieldname)

    return Data_Cart

end

"""
    Data = screenshot_to_UTMData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight=nothing, Corner_UpperLeft=nothing, UTMzone=nothing, isnorth::Bool=true, fieldname=:colors)

Does the same as `screenshot_to_GeoData`, but returns for UTM data
Note that you have to specify the `UTMzone` and `isnorth`
"""
function screenshot_to_UTMData(filename::String, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight = nothing, Corner_UpperLeft = nothing, UTMzone = nothing, isnorth::Bool = true, fieldname::Symbol = :colors)

    # first create a GeoData struct
    Data_UTM = screenshot_to_GeoData(filename, Corner_LowerLeft, Corner_UpperRight; Corner_LowerRight = Corner_LowerRight, Corner_UpperLeft = Corner_UpperLeft, Cartesian = false, UTM = true, UTMzone = UTMzone, isnorth = isnorth, fieldname = fieldname)
    return Data_UTM
end

"""
    Data = screenshot_to_GeoData(filename::String, Trace::AbstractVector, Depth_extent; Distance_extent=nothing, Cartesian=false, UTM=false, UTMzone=nothing, isnorth=true, fieldname=:colors)

Puts the image of a vertical cross-section on a profile that is not straight. `Trace` is a vector with the horizontal coordinates `(lon,lat)` (or `(x,y)`
if `Cartesian=true` or `UTM=true`) of the points of the profile, from the left to the right side of the image. `Depth_extent=(bottom, top)` are the vertical
coordinates of its lower and upper edge.

By default, the left and right edge of the image are at the ends of the trace, and the horizontal axis of the image is the distance along it. If the image only
covers a part of the profile, specify the distances of its edges from the first point with `Distance_extent=(left, right)`, in km (m if `UTM=true`).

# Example
```julia-repl
julia> Data = screenshot_to_GeoData("Section.png", [(5.0, 44.0), (6.0, 44.5), (6.5, 46.0)], (-80, 5));
```
"""
function screenshot_to_GeoData(filename::String, Trace::AbstractVector, Depth_extent; Distance_extent = nothing, Cartesian = false, UTM = false, UTMzone = nothing, isnorth::Bool = true, fieldname::Symbol = :colors)
    length(Trace) >= 2 || throw(ArgumentError("`Trace` needs at least 2 points"))
    UTM && isnothing(UTMzone) && error("You need to specify UTMzone and isnorth if reading in UTM data.")
    x, y = Float64.(first.(Trace)), Float64.(last.(Trace))
    X = Cartesian || UTM ? (x, y, zero(x)) : ecef_km(x, y, zero(x))
    distance = [0.0; cumsum(hypot.(diff.(X)...))]
    allunique(distance) || throw(ArgumentError("`Trace` contains the same point twice in a row"))
    left, right = something(Distance_extent, extrema(distance))

    # read the image on a plane with the distance along the profile as x
    image = screenshot_to_CartData(filename, (left, 0.0, Depth_extent[1]), (right, 0.0, Depth_extent[2]); fieldname)
    s, Z = NumValue(image.x), NumValue(image.z)
    along(c) = linear_interpolation(distance, c; extrapolation_bc = Line()).(s)

    Cartesian && return CartData(along(x), along(y), Z, image.fields)
    UTM && return UTMData(along(x), along(y), Z, UTMzone, isnorth, image.fields)
    return GeoData(along(x), along(y), Z, image.fields)
end

"""
    Data = screenshot_to_CartData(filename::String, Trace::AbstractVector, Depth_extent; Distance_extent=nothing, fieldname=:colors)

Puts the image of a cross-section on a profile with several segments, see `screenshot_to_GeoData`, and returns a `CartData` structure.
"""
screenshot_to_CartData(filename::String, Trace::AbstractVector, Depth_extent; kwargs...) = screenshot_to_GeoData(filename, Trace, Depth_extent; Cartesian = true, kwargs...)

# Float64 content of the <value> element inside `parent/tag`.
quakeml_value(parent, tag) = parse(Float64, content(get_elements_by_tagname(get_elements_by_tagname(parent, tag)[1], "value")[1]))

"""
    Data = getlonlatdepthmag_QuakeML(filename::String)

Extracts longitude, latitude, depth and magnitude from a QuakeML file that has been e.g. downloaded from ISC. The data is then returned in GeoData format.
"""
function getlonlatdepthmag_QuakeML(filename::String)
    # The QuakeML format consists of a tree with quite a lot of branches, so we have to traverse it to quite some extent to get the desired values
    # using LightXML: extension???
    xdoc = parse_file(filename)  # parse the whole file
    xroot = root(xdoc)
    catalogues = get_elements_by_tagname(xroot, "eventParameters")
    catalogue = catalogues[1]
    events = get_elements_by_tagname(catalogue, "event")  # now those are all events
    num_events = size(events, 1)

    # allocate, lat,lon,depth,magnitude
    lon = zeros(num_events, 1)
    lat = zeros(num_events, 1)
    depth = zeros(num_events, 1)
    mag = zeros(num_events, 1)

    # now loop over the events and assign the respective values
    for ievent in 1:num_events
        event = events[ievent]
        # the preferred origin/magnitude if the event names one, else the first
        function pick(tag, idtag)
            c = get_elements_by_tagname(event, tag)
            id = get_elements_by_tagname(event, idtag)
            isempty(id) && return c[1]
            want = strip(content(id[1]))
            i = findfirst(x -> attribute(x, "publicID") == want, c)
            isnothing(i) && error("QuakeML event $ievent names $idtag \"$want\", but has no <$tag> with that publicID")
            return c[i]
        end
        origin = pick("origin", "preferredOriginID")
        magnitude = pick("magnitude", "preferredMagnitudeID")
        lon[ievent] = quakeml_value(origin, "longitude")
        lat[ievent] = quakeml_value(origin, "latitude")
        depth[ievent] = quakeml_value(origin, "depth")
        mag[ievent] = quakeml_value(magnitude, "mag")
    end

    Data_ISC = GeoData(lon, lat, -1 * depth / 1.0e3, (Magnitude = mag, Depth = -1 * depth / 1.0e3 * km))
    return Data_ISC
end
