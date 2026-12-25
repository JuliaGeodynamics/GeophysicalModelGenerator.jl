# Write paraview (VTK/VTS) files for 3D volumes, cross-sections and lines
using WriteVTK
using GeometryBasics: Point, TriangleFace, earcut_triangulate

export write_paraview, movie_paraview


"""
    pvd = write_paraview(DataSet::ParaviewData, filename="test"; PointsData=false, pvd=nothing, time=nothing, directory=nothing, verbose=true)

Writes a structure with `Geodata` to a paraview (or VTK) file. If you have unstructured points (e.g., earthquake data), set `PointsData=true`.
In case you want to create a movie in Paraview, and this is a timestep of that movie you also have to pass `time` and `pvd`

# Example 1: Write a 3D volume 
```julia-repl
julia> Lon,Lat,Depth   =   lonlatdepth_grid(10:20,30:40,(-300:25:0)km);
julia> Data_set        =   GeoData(Lat,Lon,Depth,(Depthdata=Depth,LonData=Lon))  
julia> write_paraview(Data_set, "test_depth3D")
```

# Example 2: Horizontal slice @ given depth
```julia-repl
julia> Lon,Lat,Depth  =   lonlatdepth_grid(10:20,30:40,10km);
julia> Data_set       =   GeoData(Lat,Lon,Depth,(Topography=Depth,))  
julia> write_paraview(Data_set, "test")
```

# Example 3: Case with topography
```julia-repl
julia> Lon,Lat,Depth    =   lonlatdepth_grid(10:20,30:40,10km);
julia> Depth[2:4,2:4,1] .=  25km     
julia> Data_set         =   GeoData(Lat,Lon,Depth,(Topography=Depth,))  
julia> write_paraview(Data_set, "test2")
```

# Example 4: Profile
```julia-repl
julia> Lon,Lat,Depth  =   lonlatdepth_grid(10:20,35,(-300:25:0)km);
julia> Data_set       =   GeoData(Lat,Lon,Depth,(DataSet=Depth,Depth=Depth))  
julia> write_paraview(Data_set, "test")
```

# Example 5: Velocity vectors
```julia-repl
julia> Lon,Lat,Depth  =   lonlatdepth_grid(10:20,30:40,10km);
julia> Ve, Vn, Vz     =   ones(size(Depth)), ones(size(Depth))*0.5, zeros(size(Depth));
julia> Data_set       =   GeoData(Lat,Lon,Depth,(DataSet=Depth, Velocity=(Ve,Vn,Vz)))
GeoData 
  size  : (11, 11, 1)
  lon   ϵ [ 30.0 - 40.0]
  lat   ϵ [ 10.0 - 20.0]
  depth ϵ [ 10.0 km - 10.0 km]
  fields: (:DataSet, :Velocity)  
julia> write_paraview(Data_set, "test_Velocity")
```

# Example 6: Unconnected points (e.g., earthquake locations)
Note that these points should be 1D vectors.
```julia-repl
julia> Lon,Lat,Depth  =   lonlatdepth_grid(10:5:20,35:2:40,(-300:50:0)km);
julia> Lon=Lon[:]; Lat=Lat[:]; Depth=Depth[:];
julia> Data_set       =   GeoData(Lat,Lon,Depth,(DataSet=Depth[:],Depth=Depth*10));  
julia> write_paraview(Data_set, "test_Points", PointsData=true)
```

"""
write_paraview(DataSet::ParaviewData, filename = "test"; PointsData = false, pvd = nothing, time = nothing, directory = nothing, verbose = true) =
    write_vtk_grid(filename, DataSet.x.val, DataSet.y.val, DataSet.z.val, DataSet.fields; PointsData, pvd, time, directory, verbose)

# Writes the coordinate arrays `x`, `y`, `z` and `fields` to a VTK file; see `write_paraview`.
function write_vtk_grid(filename, x, y, z, fields; PointsData, pvd, time, directory, verbose)

    # Error checking
    if !(ndims(x) == ndims(y) == ndims(z))
        error("The X/Y/Z or Lon/Lat/Depth arrays should be 3 dimensional")
    end

    # Create directory if required
    if !isnothing(directory)
        mkpath(directory)
        filename = joinpath(directory, filename)    # add directory name to pathname
    end

    # Create VT* file
    if PointsData
        # in case we write a dataset with unconnected points (e.g., GPS data, EQ locations etc.)
        cells = [MeshCell(VTKCellTypes.VTK_VERTEX, (i,)) for i in 1:length(x)]
        vtkfile = vtk_grid(filename, vec(strip_units(x)), vec(strip_units(y)), vec(strip_units(z)), cells)
    else
        # for connected 3D grids, 2D planes or 1D lines
        vtkfile = vtk_grid(filename, strip_units(x), strip_units(y), strip_units(z))
    end

    # Add data fields to VT* file
    add_vtk_fields!(vtkfile, fields, PointsData ? VTKPointData() : nothing)
    outfiles = vtk_save(vtkfile)
    if verbose
        println("Saved file: $(outfiles[1])")
    end
    if !isnothing(pvd)
        # Write movie
        pvd[time] = vtkfile
    end

    return pvd
end

# The numbers of an array, without copying: arrays with units are reinterpreted, others returned as they are.
strip_units(A::AbstractArray{<:Quantity}) = ustrip(A)
strip_units(A) = A

# Unit of the values of a field, which may contain strings or missing values
field_unit(A) = (i = findfirst(x -> x isa Number, A); isnothing(i) ? NoUnits : unit(A[i]))

# The values of a field in a type that VTK supports: missing numbers are NaN, and everything other than numbers is a string
vtk_values(A::AbstractArray{<:Union{AbstractFloat, Integer}}) = isconcretetype(eltype(A)) ? A : Float64.(A)
vtk_values(A::AbstractArray{Bool}) = UInt8.(A)
vtk_values(A::AbstractArray{<:AbstractString}) = String.(A)
function vtk_values(A)
    is_empty(x) = ismissing(x) || isnothing(x)
    all(x -> is_empty(x) || x isa Number, A) && return [is_empty(x) ? NaN : Float64(ustrip(x)) for x in A]
    return [is_empty(x) ? "" : string(x) for x in A]
end

# The time that Paraview needs to read an array of strings increases with the square of the size of the text (1 s for 1 MB, but hours for 100 MB). If it
# is larger than this number of bytes, we write the number of every string in the list of different strings instead, and this list as field data.
const MAX_VTK_TEXT = 500_000
function number_strings(A)
    values = unique(A)
    number = Dict(s => i for (i, s) in enumerate(values))
    return [number[s] for s in A], values
end

# Adds `fields` to `vtkfile`, with the unit in each name. With `location = nothing` WriteVTK
# infers from the array size whether a field lives on points or cells; with `VTKPointData()`
# or `VTKCellData()` the field is written flattened at that location.
function add_vtk_fields!(vtkfile, fields, location = nothing)
    for (name, field) in pairs(fields)
        if field isa Tuple
            # vector fields are written without units
            unit(field[1][1]) != NoUnits && error("potential error as vector data fields have units; please save them with no units!")
            unit_name = ""
            Data = field
        else
            unit_name = field_unit(field)
            Data = vtk_values(strip_units(field))
            if eltype(Data) <: AbstractString && sum(ncodeunits, Data; init = 0) > MAX_VTK_TEXT
                Data, values = number_strings(Data)
                vtkfile["$name values", VTKFieldData()] = values
            end
        end
        name_with_units = "$name  [$unit_name]"
        if isnothing(location)
            vtkfile[name_with_units] = Data
        else
            vtkfile[name_with_units, location] = Data isa Tuple ? Data : vec(Data)
        end
    end
    return vtkfile
end

# Multiple dispatch such that we can also call the routine with GeoData input:
write_paraview(DataSet::GeoData, filename::Any; PointsData = false, pvd = nothing, time = nothing, directory = nothing, verbose = true) = write_paraview(convert(ParaviewData, DataSet), filename; PointsData, pvd, time, directory, verbose)

"""
    write_paraview(DataSet::UTMData, filename::Any; PointsData=false, pvd=nothing, time=nothing, directory=nothing, verbose=true) 

Writes a `UTMData` structure to paraview. Note that this data is *not* transformed into an Earth-like framework, but remains cartesian instead. 
"""
function write_paraview(DataSet::UTMData, filename::Any; PointsData = false, pvd = nothing, time = nothing, directory = nothing, verbose = true)

    return write_vtk_grid(filename, DataSet.EW.val, DataSet.NS.val, DataSet.depth.val, DataSet.fields; PointsData, pvd, time, directory, verbose)
end

"""
    write_paraview(DataSet::CartData, filename::Any; PointsData=false, pvd=nothing, time=nothing, directory=nothing, verbose=true) 

Writes a `CartData` structure to paraview. 
"""
function write_paraview(DataSet::CartData, filename::Any; PointsData = false, pvd = nothing, time = nothing, directory = nothing, verbose = true)

    return write_vtk_grid(filename, DataSet.x.val, DataSet.y.val, DataSet.z.val, DataSet.fields; PointsData, pvd, time, directory, verbose)
end


"""
    pvd = movie_paraview(; name="Movie", pvd=pvd, Finalize::Bool=false, Initialize::Bool=true)

If you want to make a movie of your data set, you can use this routine to initialize and to finalize the movie-file.
It will create a `*.pvd` file, which you can open in Paraview 

Individual timesteps are added to the movie by passing `pvd` and the time of the timestep to the `write_paraview` routine.

Example
=======

Usually this is used inside a `*.jl` script, as in this pseudo-example:
```julia
movie = movie_paraview(name="Movie", Initialize=true)
for itime=1:10
    name = "test"*string(itime)
    movie = write_paraview(Data, name, pvd=movie, time=itime)
end
movie_paraview(pvd=movie, Finalize=true)
```
"""
function movie_paraview(; name = "Movie", pvd = nothing, Finalize::Bool = false, Initialize::Bool = true)

    if (Initialize) & !(Finalize)
        pvd = paraview_collection(name)
    end
    if Finalize
        vtk_save(pvd)
        println("Saved PVD file")
    end

    return pvd
end


"""
    write_paraview(DataSet::Q1Data, filename="test"; directory=nothing, pvd=nothing, time=nothing, verbose=true)
Writes a `Q1Data` dataset to disk, which has cell and vertex field
"""
function write_paraview(DataSet::Q1Data, filename = "test"; directory = nothing, pvd = nothing, time = nothing, verbose = true)

    # Error checking
    if !(length(size(DataSet.x)) == length(size(DataSet.y)) == length(size(DataSet.z)))
        error("The X/Y/Z should be 3 dimensional")
    end

    # Create directory if required
    if !isnothing(directory)
        mkpath(directory)
        filename = joinpath(directory, filename)    # add directory name to pathname
    end

    # Create VT* file
    vtkfile = vtk_grid(filename, strip_units(DataSet.x.val), strip_units(DataSet.y.val), strip_units(DataSet.z.val))

    # Add vertex and cell data fields to VT* file
    add_vtk_fields!(vtkfile, DataSet.fields)
    add_vtk_fields!(vtkfile, DataSet.cellfields, VTKCellData())


    outfiles = vtk_save(vtkfile)
    if verbose
        println("Saved file: $(outfiles[1])")
    end
    if !isnothing(pvd)
        # Write movie
        pvd[time] = vtkfile
    end

    return pvd
end


"""
    write_paraview(DataSet::FEData, filename="test"; celltype=nothing, directory=nothing, pvd=nothing, time=nothing, verbose=true)
Writes a `FEData` dataset (general finite element) to disk, which has cell and vertex field.
The type of the elements follows from their number of points: lines (2), triangles (3), tetrahedra (4; quadrilaterals if the mesh is 2D), wedges (6) and
hexahedra (8). Specify `celltype` for others, for example `celltype=VTKCellTypes.VTK_QUAD` (which requires `using WriteVTK`) for quadrilaterals in 3D; the points
must then be ordered as in VTK.
"""
function write_paraview(DataSet::FEData, filename = "test"; celltype = nothing, directory = nothing, pvd = nothing, time = nothing, verbose = true)

    # Create directory if required
    if !isnothing(directory)
        mkpath(directory)
        filename = joinpath(directory, filename)    # add directory name to pathname
    end

    connectivity = DataSet.connectivity
    dim, points_per_cell = size(DataSet.vertices, 1), size(connectivity, 1)
    if !isnothing(celltype)
        celltype.nodes == points_per_cell || throw(ArgumentError("$(celltype.vtk_name) has $(celltype.nodes) points, but the elements have $points_per_cell"))

    elseif points_per_cell == 2
        celltype = VTKCellTypes.VTK_LINE

    elseif points_per_cell == 3
        celltype = VTKCellTypes.VTK_TRIANGLE

    elseif points_per_cell == 4
        celltype = dim == 2 ? VTKCellTypes.VTK_QUAD : VTKCellTypes.VTK_TETRA

    elseif points_per_cell == 6
        celltype = VTKCellTypes.VTK_WEDGE

    elseif points_per_cell == 8
        celltype = VTKCellTypes.VTK_HEXAHEDRON

        # we need to reorder this as pTatin uses a different ordering than VTK
        id_reorder = [1, 2, 4, 3, 5, 6, 8, 7]
        connectivity = connectivity[id_reorder, :]
    else
        error("This element is not yet implemented; use the keyword celltype to specify it")
    end

    # Create VTU file
    points = DataSet.vertices
    cells = MeshCell[]
    for i in 1:size(connectivity, 2)
        push!(cells, MeshCell(celltype, connectivity[:, i]))
    end

    vtkfile = vtk_grid(filename, points, cells)

    # Add vertex and cell data fields to VT* file
    add_vtk_fields!(vtkfile, DataSet.fields)
    add_vtk_fields!(vtkfile, DataSet.cellfields, VTKCellData())

    outfiles = vtk_save(vtkfile)
    if verbose
        println("Saved file: $(outfiles[1])")
    end
    if !isnothing(pvd)
        # Write movie
        pvd[time] = vtkfile
    end

    return pvd
end


"""
    write_paraview(surf::TriSurfData, filename="test"; directory=nothing, pvd=nothing, time=nothing, verbose=true)

Writes a triangulated surface with its vertex and cell fields to a `*.vtu` file. As for `GeoData`, a surface of type `:geo` is
transformed to Earth-centered coordinates, together with its vector fields.
"""
function write_paraview(surf::TriSurfData, filename = "test"; kwargs...)
    triangles = surf.triangles
    cells = [MeshCell(VTKCellTypes.VTK_TRIANGLE, (t[1], t[2], t[3])) for t in eachcol(triangles)]
    X = coordinate_grids(surf)
    centers = map(x -> [(x[t[1]] + x[t[2]] + x[t[3]]) / 3 for t in eachcol(triangles)], X)
    return write_vtk_cells(surf, filename, X, cells, rotate_vectors(surf, surf.fields, X), rotate_vectors(surf, surf.cellfields, centers); kwargs...)
end

"""
    write_paraview(lines::LineData, filename="test"; directory=nothing, pvd=nothing, time=nothing, verbose=true)

Writes a collection of lines, with one cell per line, to a `*.vtu` file. The vertical coordinate is added as a field on the points.
"""
function write_paraview(lines::LineData, filename = "test"; kwargs...)
    points, cells = NTuple{3, Vector{Float64}}[], MeshCell[]
    n = 0
    for line in geometry_rings(lines)
        push!(points, only(line))
        npoints = length(points[end][1])
        push!(cells, MeshCell(VTKCellTypes.VTK_POLY_LINE, collect((n + 1):(n + npoints))))
        n += npoints
    end
    X = ntuple(i -> reduce(vcat, getindex.(points, i)), 3)
    centers = ntuple(i -> [mean(p[i]) for p in points], 3)
    return write_vtk_cells(lines, filename, X, identity.(cells), vertical_field(lines, X), rotate_vectors(lines, lines.fields, centers); kwargs...)
end

"""
    write_paraview(polygons::PolygonData, filename="test"; filled=false, directory=nothing, pvd=nothing, time=nothing, verbose=true)

Writes a collection of polygons to a `*.vtu` file, by default as the lines around them and their holes. If `filled=true`, they are divided into
triangles, which carry the fields of the polygon.
"""
function write_paraview(polygons::PolygonData, filename = "test"; filled = false, kwargs...)
    filled || return write_paraview(LineData(polygons), filename; kwargs...)

    X, cells, row, n = (Float64[], Float64[], Float64[]), MeshCell[], Int[], 0
    for (i, rings) in enumerate(geometry_rings(polygons))
        p = ntuple(k -> reduce(vcat, getindex.(rings, k)), 3)
        foreach(append!, X, p)
        for t in triangulate_rings(rings)
            push!(cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, t .+ n))
            push!(row, i)
        end
        n += length(p[1])
    end
    fields = map(f -> take_rows(f, row), polygons.fields)
    centers = map(x -> [mean(x[collect(c.connectivity)]) for c in cells], X)
    return write_vtk_cells(polygons, filename, X, identity.(cells), vertical_field(polygons, X), rotate_vectors(polygons, fields, centers); kwargs...)
end

# Triangles of a polygon with holes, as indices of the points of all rings. The polygon is projected on the coordinate plane that is closest to
# its own plane, as it may be vertical.
function triangulate_rings(rings)
    normal = ntuple(3) do k
        a, b = rings[1][mod1(k + 1, 3)], rings[1][mod1(k + 2, 3)]
        abs(sum(a[i] * b[mod1(i + 1, length(b))] - a[mod1(i + 1, length(a))] * b[i] for i in eachindex(a)))
    end
    k = argmax(normal)
    a, b = mod1(k + 1, 3), mod1(k + 2, 3)
    polygon = [Point{2, Float64}.(r[a], r[b]) for r in rings]
    return [Tuple(TriangleFace{Int}(t)) for t in earcut_triangulate(polygon)]
end

vertical_field(::AbstractGeometryData{F}, X) where {F} = NamedTuple{(F == :cart ? :Z : :Depth,)}((X[3] .* (F == :utm ? m : km),))

# Vector fields given as (east, north, up) at the points `X` of geographic data are transformed to Earth-centered coordinates, see `GeoData`
rotate_vectors(::AbstractGeometryData, fields, X) = fields
function rotate_vectors(::AbstractGeometryData{:geo}, fields, X)
    names = keys(fields)
    return NamedTuple{names}(
        map(names) do name
            f = fields[name]
            f isa Tuple && length(f) == 3 && !occursin("color", string(name)) || return f
            V = map(c -> Float64.(c), f)
            rotate_velocity_to_cartesian!(X[1], X[2], V...)
            V
        end
    )
end

function write_vtk_cells(d::AbstractGeometryData{F}, filename, X, cells, fields, cellfields; directory = nothing, pvd = nothing, time = nothing, verbose = true) where {F}
    if !isnothing(directory)
        mkpath(directory)
        filename = joinpath(directory, filename)    # add directory name to pathname
    end
    F == :geo && (X = ecef_km(X...))

    vtkfile = vtk_grid(filename, X..., cells)
    add_vtk_fields!(vtkfile, fields, VTKPointData())
    add_vtk_fields!(vtkfile, cellfields, VTKCellData())
    outfiles = vtk_save(vtkfile)
    if verbose
        println("Saved file: $(outfiles[1])")
    end
    if !isnothing(pvd)
        # Write movie
        pvd[time] = vtkfile
    end

    return pvd
end

"""
    write_paraview(model::ImplicitModelData, filename="test"; directory=nothing, pvd=nothing, time=nothing, verbose=true)

Writes the data on which an implicit geological model is based as points, with the number of the interface (0 for orientations) and the
vector normal to it (`NaN` for the points on interfaces). Use [`potential`](@ref) to evaluate the model itself on a grid.
"""
function write_paraview(model::ImplicitModelData, filename = "test"; kwargs...)
    P = reduce(hcat, (model.orientations, model.interfaces...))
    interface = [zeros(Int64, size(model.orientations, 2)); reduce(vcat, (fill(i, size(p, 2)) for (i, p) in enumerate(model.interfaces)))]
    normal = fill(NaN, size(P))
    normal[:, 1:size(model.gradients, 2)] = model.gradients
    data = CartData(P[1, :], P[2, :], P[3, :], (Interface = interface, Normal = (normal[1, :], normal[2, :], normal[3, :])))
    return write_paraview(data, filename; PointsData = true, kwargs...)
end

"""
    write_paraview(Grid::CartGrid, filename="test"; fields=nothing, directory=nothing, pvd=nothing, time=nothing, verbose=true)

Writes a 2D or 3D `CartGrid`, with the NamedTuple `fields` defined on its vertices (default: the vertical coordinate).
"""
function write_paraview(Grid::CartGrid, filename = "test"; fields = nothing, kwargs...)
    data = isnothing(fields) ? CartData(coordinate_grids(Grid)) : CartData(Grid, fields)
    return write_paraview(data, filename; kwargs...)
end

"""
    write_paraview(Profile::ProfileData, filename="test"; directory=nothing, verbose=true)

Writes every data set of a profile to a separate file, with the name `filename_<type>_<name>`, where type is `Vol`, `Surf`, `Topo`, `Point` or `Screenshot`.
"""
function write_paraview(Profile::ProfileData, filename = "test"; kwargs...)
    isnothing(Profile.VolData) || write_paraview(Profile.VolData, filename * "_Vol"; kwargs...)
    for (type, sets) in (:Surf => Profile.SurfData, :Topo => Profile.TopoData, :Point => Profile.PointData, :Screenshot => Profile.ScreenshotData)
        isnothing(sets) && continue
        for (name, data) in pairs(sets)
            isnothing(data) || write_paraview(data, "$(filename)_$(type)_$(name)"; PointsData = type == :Point, kwargs...)
        end
    end
    return nothing
end
