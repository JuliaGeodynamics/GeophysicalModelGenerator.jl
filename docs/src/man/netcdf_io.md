# netCDF I/O

[netCDF](https://www.unidata.ucar.edu/software/netcdf) is a widely used format for gridded data, which can be read by many programs and programming languages, such as QGIS, GMT, Panoply, ParaView, Python (xarray) or Matlab.
If the package [NCDatasets.jl](https://github.com/Alexander-Barth/NCDatasets.jl) is loaded, you can save GMG data sets in this format, for example to share them with others or to publish them, and load them again:

```julia
using GeophysicalModelGenerator, NCDatasets
Topo = import_topo(lon = [4, 20], lat = [37, 49], res = "10m")
save_netCDF("Topography", Topo, compress = true)
Topo = load_netCDF("Topography")
```

The files follow the [CF conventions](https://cfconventions.org) and, for meshes, the [UGRID conventions](https://ugrid-conventions.github.io/ugrid-conventions):

| data                             | content of the file                                                                                                |
|:---------------------------------|:-------------------------------------------------------------------------------------------------------------------|
| `GeoData`, `CartData`, `UTMData` | a grid, or points if the coordinates are vectors                                                                   |
| `Q1Data`                         | a grid, with the cell fields on the additional dimensions `x_cell`, `y_cell` and `z_cell`                          |
| `CartGrid`                       | the coordinates of the vertices and cell centers                                                                   |
| `FEData`, `TriSurfData`          | an unstructured mesh (UGRID)                                                                                       |
| `LineData`, `PolygonData`        | CF geometries of the type `line` or `polygon`                                                                      |
| `ImplicitModelData`              | the points on the interfaces and the orientations                                                                  |
| `EGMSData`                       | time series of points                                                                                              |
| `ProfileData`                    | one group for every data set of the profile, e.g. `VolData` or `PointData/Earthquakes`                             |

A few things are useful to know if you read the files with other software:

- A coordinate is stored as vector if it only changes along its own direction, so that a regular grid has the axes `lon`, `lat` and `depth`. Otherwise, as for the depth of a topography, it is stored for every point.
- `depth` is positive upward, as everywhere in GMG, and is therefore negative in the Earth. This is indicated by the attribute `positive`.
- Vector fields are split in their components, e.g. `Velocity_1`, `Velocity_2` and `Velocity_3`. If the name of a field is that of a coordinate, `_` is added to it, and `/` is replaced by `_`.
- The points of polygons keep their order, whereas the CF conventions ask for counterclockwise outlines and clockwise holes. Holes are marked by the variable `interior_ring`.
- Units are stored in the attribute `units`. The coordinate system of geographic and UTM data is described by the variable `crs`.
- Dictionaries within the attributes are stored with a dot: `Dict("units" => Dict("Vp" => "km/s"))` gives the attribute `units.Vp`.
- `NaN` and missing values are marked by the attribute `_FillValue`, or `missing_value` for text.

The other data structures of GMG, such as `ParaviewData` or `LaMEM_grid`, are only used to exchange data with other software and cannot be saved. Data that is not yet in one of the structures above
can be read with `NCDatasets` directly, see the [tutorial](tutorial_loadregular3DSeismicData_netCDF.md).

```@docs
save_netCDF
load_netCDF
```
