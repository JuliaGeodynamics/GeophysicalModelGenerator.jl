```@meta
EditURL = "../../../tutorials/Tutorial_Geometries.jl"
```

# Faults, slabs, contours and polygons

### Aim
`GeoData` and `CartData` store data on (possibly curved) grids. Many geological data sets are not of that kind: the
fault planes of a fault database are triangulated surfaces, their traces are lines, a geological map consists of
polygons, and a slab can be overturned such that it has two depths at one location. This tutorial shows how to deal with such
data using the following data structures:

| data                                              | data structure      |
|:--------------------------------------------------|:--------------------|
| triangulated surfaces, bodies, sets of faults     | `TriSurfData`       |
| lines: fault traces, contours, coastlines         | `LineData`          |
| polygons with holes: geological units, land areas | `PolygonData`       |
| interfaces described by a potential field         | `ImplicitModelData` |

The first three have coordinates of the type `:geo` (longitude, latitude, depth in km, like `GeoData`), `:cart` (km, like
`CartData`) or `:utm` (m, like `UTMData`), which is a part of the type: `TriSurfData{:geo}`.

### 1. A fault as triangulated surface
A triangulated surface is given by the coordinates of its vertices and a matrix with the three vertices of every triangle. We
make a small set of two faults, with data on the vertices (`Slip`) and on the triangles (`Name`), which can also be text:

```julia
using GeophysicalModelGenerator

lon = [10.0, 11.0, 11.2, 10.2, 12.0, 12.5, 12.5]
lat = [45.0, 45.5, 45.3, 44.8, 45.0, 45.5, 45.4]
depth = [0.0, 0.0, -20.0, -20.0, 0.0, 0.0, -15.0]
triangles = [1 1 5; 2 3 6; 3 4 7]
Faults = TriSurfData{:geo}(lon, lat, depth, triangles, (Slip = [0.0, 0.5, 1.5, 1.0, 0.2, 0.3, 0.1],), (Name = ["Fault A", "Fault A", "Fault B"],))
```

Such data sets are saved and written to Paraview like any other. `compress=true` reduces the size of the `*.jld2` file:

```julia
write_paraview(Faults, "Faults")
save_GMG("Faults", Faults, compress = true)
Faults = load_GMG("Faults")
```

The usual functions to change the coordinates or to select a region also work:

```julia
proj = ProjectionPoint(Lon = 11.0, Lat = 45.0)
Faults_cart = convert2CartData(Faults, proj)
Fault_B = extract_subvolume(Faults, Lon_level = (11.9, 13.0))
```

A cross-section through a surface is a line. The keyword `split_by` keeps the faults apart:

```julia
Trace = cross_section(Faults, Depth_level = -5, split_by = :Name)
```

The coordinates of the points on each line are obtained with `geometry_rings`:

```julia
x, y, z = geometry_rings(Trace)[1][1]
```

### 2. An overturned slab
A gridded surface is converted with `TriSurfData(Surface)`, where points with a `NaN` depth are left out. The grid does not have to
be regular, such that we can describe an overturned slab. This one is given in Cartesian coordinates:

```julia
dip = range(0, 120, 60)                              # angle along the slab, larger than 90° where it is overturned
X = [200 * sind(d) for d in dip, y in -100:20:100, _ in 1:1]
Y = [Float64(y) for d in dip, y in -100:20:100, _ in 1:1]
Z = [200 * cosd(d) - 200 for d in dip, y in -100:20:100, _ in 1:1]
Slab = TriSurfData(CartData(X, Y, Z, (Dip = [d for d in dip, y in -100:20:100, _ in 1:1],)))
```

`surface_depthmap` converts it back to a regular grid. The field `NumberOfSheets` shows where the slab is overturned, and
`Top` and `Bottom` give the two depths there:

```julia
DepthMap = surface_depthmap(Slab, 0:5:220, -100:5:100)
maximum(DepthMap.fields.NumberOfSheets)
```

We can also interpolate a 3D data set, such as a tomography, on the slab:

```julia
X3, Y3, Z3 = xyz_grid(-50:10:250, -120:20:120, -400:10:0)
Tomography = CartData(X3, Y3, Z3, (dVp = @.(3 * exp(-((X3 - 200) / 50)^2)),))
Slab = interpolate_datafields(Tomography, Slab)
write_paraview(Slab, "Slab")
```

### 3. Set the phases of a model from geological bodies
Bodies from a geological modelling software usually come as closed triangulated surfaces. `inside_closed_surface` determines
which points of a grid are inside. As example we take a body with the shape of an octahedron:

```julia
Body = TriSurfData{:cart}(
    [30.0, -30, 0, 0, 0, 0], [0.0, 0, 30, -30, 0, 0], [-50.0, -50, -50, -50, -30, -70],
    [1 3 2 4 3 2 4 1; 3 2 4 1 1 3 2 4; 5 5 5 5 6 6 6 6]
)
X3, Y3, Z3 = xyz_grid(-50:2:50, -50:2:50, -100:2:0)
Phases = zeros(Int64, size(X3))
Model = CartData(X3, Y3, Z3, (; Phases))
Model.fields.Phases[inside_closed_surface(Model, Body)] .= 1
write_paraview(Model, "Model_bodies")
```

`above_surface` and `below_surface` do the same for surfaces that are not closed.

### 4. Lines and polygons
`LineData` and `PolygonData` hold collections of lines and polygons, with one value of every field per geometry. Lines are given by
their coordinates; a polygon by its outline, optionally followed by holes. The vertical coordinate can be a number:

```julia
Rivers = LineData{:geo}(
    [([10.0, 10.5, 11.0], [45.0, 45.2, 45.1], 0.0), ([11.0, 11.5], [45.1, 45.6], 0.0)],
    (Name = ["River A", "River B"], Discharge = [100.0, 250.0])
)

outline = ([10.0, 12.0, 12.0, 10.0], [44.0, 44.0, 46.0, 46.0], 0.0)
lake = ([10.8, 11.2, 11.0], [44.8, 44.8, 45.2], 0.0)
Units = PolygonData{:geo}([[outline, lake], lake], (Unit = ["Granite", "Lake"],))
```

In Paraview, polygons are shown as outlines, or as areas with `filled=true`:

```julia
write_paraview(Rivers, "Rivers")
write_paraview(Units, "Units", filled = true)
```

### 5. Read shapefiles, GeoJSON, GeoPackage and other files
If you load the package [GeoIO.jl](https://github.com/JuliaEarth/GeoIO.jl) (install it with `] add GeoIO`), `import_geometries` reads
many file formats, and converts projected coordinates to longitude and latitude:

```julia
using GeoIO
Faults = import_geometries("faults.shp")                    # lines at the surface
Units  = import_geometries("geological_map.gpkg", layer=2)
Depths = [-10.0, -20.0]                                     # one value per line
Slab   = import_geometries("contours.geojson", depth=Depths)
Body   = import_geometries("body.stl", lenunit=u"km")       # GeoIO assumes m otherwise; requires `using Unitful`
```

`GeoTable(Slab)` (after `using GeoTables, Meshes`) does the opposite: it converts the geometries to a table, on which you can use all functions of
[Meshes.jl](https://github.com/JuliaGeometry/Meshes.jl) and [GeoTables.jl](https://github.com/JuliaEarth/GeoTables.jl), and which you can write
in the formats that GeoIO supports with `GeoIO.save("Slab.stl", GeoTable(Slab))`.

### 6. Implicit geological models
Geological modelling software such as GeoModeller or GemPy describes interfaces as isosurfaces of a potential field, which is computed
from points on the interfaces and from orientation measurements. `ImplicitModelData` stores such a model and `potential` evaluates it
on any grid. The gradients are vectors normal to the layers, which here point upward:

```julia
Moho = [0.0 50 100 0 50 100; 0 0 0 100 100 100; -30 -40 -32 -31 -42 -33]
Conrad = [0.0 50 100; 50 50 50; -15 -19 -16]
orientations, gradients = [0.0 100; 50 50; -30 -32], [0.15 -0.15; 0 0; 0.99 0.99]
Implicit = ImplicitModelData([Moho, Conrad], orientations, gradients, names = ["Moho", "Conrad"])

Grid = potential(Implicit, CartData(xyz_grid(0:2:100, 0:2:100, -60:1:0)))
write_paraview(Grid, "Implicit_model")
write_paraview(Implicit, "Implicit_model_data")
```

The field `Unit` of `Grid` is the number of interfaces with a lower potential, i.e. 0 in the mantle, 1 in the lower crust and 2 in the
upper crust in this example. The second file has the input data. Contouring the field `Potential` in Paraview for the values
`Implicit.values` shows the interfaces.
