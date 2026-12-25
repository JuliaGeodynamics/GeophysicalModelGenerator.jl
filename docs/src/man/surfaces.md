# Surfaces

We have a number of functions to deal with horizontal surfaces, which are defined as `GeoData` or `CartData` structures that have 3 dimensional `flat` coordinate array. Flat implies that the resolution is `n` by `m` by `1`, which is required to correctly display them in paraview.
The most straightforward surface is the topography (which you can obtain with `import_topo`).
Surfaces can be added and subtracted.

```@docs
drape_on_topo
fit_surface_to_points
above_surface
below_surface
interpolate_data_surface
is_surface
remove_NaN_surface!
```

## Triangulated surfaces

Surfaces that are overturned, closed, or consist of several parts are stored as [`TriSurfData`](@ref). A gridded surface is converted with `TriSurfData(Surface)`.
`above_surface`, `below_surface`, `cross_section` (which returns [`LineData`](@ref)) and `interpolate_datafields` (which interpolates a 3D data set on the surface) also work
with them; see [Tools](tools.md). In addition, there are the following functions:

```@docs
inside_closed_surface
surface_depthmap
```
