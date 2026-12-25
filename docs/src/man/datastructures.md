# Data structures

The main data structure used in GeophysicalModelGenerator.jl is `GeoData`, which contains info about the `longitude`,`latitude`, and `depth` of a data set, as well as several data sets itself.
We also provide a `UTMData`, which is essentially the same but with UTM coordinates, and a `CartData` structure, which has Cartesian coordinates in kilometers (as used in many geodynamic codes). If one wishes to transfer `GeoData` to `CartData`, one needs to provide a `ProjectionPoint`.
For plotting, we transfer this into the `ParaviewData` structure, which has Cartesian coordinates centered around the center of the Earth. We employ the `wgs84` reference ellipsoid as provided by the [Geodesy.jl](https://github.com/JuliaGeo/Geodesy.jl) package to perform this transformation. 

```@docs
GeoData
CartData
UTMData
Q1Data
FEData
ParaviewData
lonlatdepth_grid
xyz_grid
ProjectionPoint
```

## Triangulated surfaces, lines and polygons

The structures above have data on logically rectangular grids (or, for `FEData`, on one type of finite elements in Cartesian coordinates). Many geological data
sets do not fit on these: overturned or closed surfaces, sets of faults, contours, or geological units with holes. They are stored in the following structures:

| structure     | contains                                   | fields                                                      |
|:--------------|:-------------------------------------------|:------------------------------------------------------------|
| `TriSurfData` | triangulated surface(s)                    | on the vertices (`fields`) and the triangles (`cellfields`) |
| `LineData`    | lines, e.g. fault traces, contours, coasts | one value per line                                          |
| `PolygonData` | polygons that can have holes               | one value per polygon                                       |

Their coordinates are either of type `:geo`, `:cart` or `:utm`, in the units of `GeoData`, `CartData` and `UTMData`. The type is part of the name, e.g. `LineData{:geo}`, and is changed
with `convert2CartData`, `convert2UTMzone` and `convert(LineData{:geo}, data)`. `extract_subvolume`, `write_paraview`, `save_GMG` and `load_GMG` also work with these
structures. If the packages [Meshes.jl](https://github.com/JuliaGeometry/Meshes.jl) and [GeoTables.jl](https://github.com/JuliaEarth/GeoTables.jl) are loaded, `GeoTable(data)` converts
them to a table that works with the functions of these packages, and `import_geometries(geotable)` does the reverse. The tutorial [Faults, slabs, contours and polygons](Tutorial_Geometries.md) shows how to use them, and [Surfaces](surfaces.md) lists the functions for triangulated surfaces.

```@docs
GeophysicalModelGenerator.AbstractGeometryData
TriSurfData
LineData
PolygonData
coordinate_grids(::GeophysicalModelGenerator.AbstractGeometryData)
geometry_rings
```

## Implicit geological models

Interfaces can also be described as isosurfaces of a potential field that is computed from points on the interfaces and from orientation measurements, as in GeoModeller or GemPy:

```@docs
ImplicitModelData
potential
```
