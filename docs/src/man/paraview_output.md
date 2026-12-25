# Paraview output

We have one main routine to generate Paraview output for data that is either stored in a `GeoData` structure (that has lat/lon info), or `ParaviewData`, `CartData` (Cartesian).
If `GeoData` is supplied it is internally automatically converted to the right format. Vectors, such as velocity, are also converted accordingly.
You can also visualize time-dependent data, or combine existing paraview files into a `*.pvd` paraview collection (that can be used to show a movie)
```@docs
write_paraview
movie_paraview
make_paraview_collection
```

The Paraview files that are written depend on the data structure:

| data                                | file                                                                                      |
|:------------------------------------|:------------------------------------------------------------------------------------------|
| `GeoData`, `UTMData`, `CartData`    | `*.vts`; `*.vtu` with `PointsData=true`                                                   |
| `Q1Data`, `CartGrid`                | `*.vts`                                                                                   |
| `FEData`                            | `*.vtu` with lines, triangles, quadrilaterals, tetrahedra, wedges or hexahedra             |
| `TriSurfData`                       | `*.vtu` with triangles                                                                    |
| `LineData`                          | `*.vtu` with a polyline per line                                                          |
| `PolygonData`                       | `*.vtu` with the outlines, or with triangles that fill the polygons if `filled=true`      |
| `ImplicitModelData`                 | `*.vtu` with the input points and gradients                                               |
| `ProfileData`                       | one file per data set                                                                     |

Fields can also contain text, such as the names of faults. If there is a lot of it (more than 0.5 MB in a field), Paraview would need very long to open the file.
The numbers of the values in the list `<name> values`, which is part of the field data of the file, are written instead.

Data with geographic coordinates (`GeoData`, `TriSurfData{:geo}`, ...) and with UTM coordinates is written such that it can be shown together with other data of the same type.
