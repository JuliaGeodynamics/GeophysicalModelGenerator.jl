# Operations on triangulated surfaces: location of points relative to a surface, depth maps and cross-sections

export inside_closed_surface, surface_depthmap

# Every vertical line through the grid point (x[i], y[j]) is intersected with the triangles of `surf`. Returns the sorted
# vertical coordinates of the intersections of each line. `x` and `y` must be ascending. The lines are shifted by a tiny
# fraction of the size of the grid, so that they do not hit an edge or vertex, which would count for several triangles.
function column_hits(surf::TriSurfData, x, y)
    issorted(x) && issorted(y) || throw(ArgumentError("the horizontal coordinates of the grid must be ascending"))
    X, Y, Z = coordinate_grids(surf)
    shift(v) = 1.37e-7 * max(last(v) - first(v), 1.0e-3 * maximum(abs, v), 1.0e-3)
    return column_hits(X, Y, Z, surf.triangles, x .+ shift(x), y .+ 1.61 * shift(y))
end

function column_hits(X, Y, Z, triangles, x, y)
    hits = [Float64[] for _ in x, _ in y]
    for t in axes(triangles, 2)
        a, b, c = triangles[1, t], triangles[2, t], triangles[3, t]
        xa, xb, xc, ya, yb, yc = X[a], X[b], X[c], Y[a], Y[b], Y[c]
        area = (yb - yc) * (xa - xc) + (xc - xb) * (ya - yc)
        area == 0 && continue                       # a vertical triangle is not hit by a vertical line
        for j in searchsortedfirst(y, min(ya, yb, yc)):searchsortedlast(y, max(ya, yb, yc)),
                i in searchsortedfirst(x, min(xa, xb, xc)):searchsortedlast(x, max(xa, xb, xc))
            wa = ((yb - yc) * (x[i] - xc) + (xc - xb) * (y[j] - yc)) / area
            wb = ((yc - ya) * (x[i] - xc) + (xa - xc) * (y[j] - yc)) / area
            wc = 1 - wa - wb
            wa >= 0 && wb >= 0 && wc >= 0 && push!(hits[i, j], wa * Z[a] + wb * Z[b] + wc * Z[c])
        end
    end
    foreach(sort!, hits)
    return hits
end

const VolumeData = Union{GeoData, CartData, UTMData, Q1Data}
frame_of(::Q1Data) = :cart

check_same_frame(d, ::AbstractGeometryData{F}) where {F} = frame_of(d) == F ||
    throw(ArgumentError("the coordinates of $(nameof(typeof(d))) and a geometry of type :$F differ; convert one of them first, e.g. with convert2CartData"))

# Evaluates `f(hits, z)` for every point of `Data`, where `hits` are the heights of `surf` on the vertical line through it
function compare_with_surface(f, Data::VolumeData, surf::TriSurfData; cell = false)
    check_same_frame(Data, surf)
    X, Y, Z = map(g -> ustrip.(g), coordinate_grids(Data; cell))
    x, y = X[:, 1, 1], Y[1, :, 1]
    all(I -> X[I] == x[I[1]] && Y[I] == y[I[2]], CartesianIndices(X)) ||
        throw(ArgumentError("the grid must be aligned with the horizontal coordinate axes"))
    hits = column_hits(surf, x, y)
    return [f(hits[I[1], I[2]], Z[I]) for I in CartesianIndices(Z)]
end

"""
    inside = inside_closed_surface(Data, surf::TriSurfData; cell=false)

Determines which points of the 3D grid `Data` (a `GeoData`, `CartData`, `UTMData`, `Q1Data` or `CartGrid`) are inside the closed surface
`surf`, and returns a boolean array of the size of the grid. This can be used to set the phases of a model setup from the
boundaries of geological bodies. If `cell=true`, the cell centers are used instead of the vertices.

A point is inside if an odd number of the intersections of the vertical line through it with `surf` is above it. All points of a
column are treated at once, which makes this much faster than `isinside_closed_STL`. The orientation of the triangles does not matter, and
vertical side faces may be missing. A warning is given if the surface is not closed otherwise.

# Example
```julia-repl
julia> Granite = TriSurfData{:cart}(load("granite.stl"));
julia> Grid    = CartData(xyz_grid(-10:0.1:10, -10:0.1:10, -20:0.1:0));
julia> Phases  = zeros(Int64, size(Grid));
julia> Phases[inside_closed_surface(Grid, Granite)] .= 1;
```
"""
function inside_closed_surface(Data::VolumeData, surf::TriSurfData; cell = false)
    X, Y, _ = map(g -> ustrip.(g), coordinate_grids(Data; cell))
    inside = compare_with_surface((h, z) -> isodd(length(h) - searchsortedlast(h, z)), Data, surf; cell)
    open_columns = count(h -> isodd(length(h)), column_hits(surf, X[:, 1, 1], Y[1, :, 1]))
    open_columns > 0 && @warn "the surface is not closed at $open_columns of $(size(X, 1) * size(X, 2)) columns of the grid"
    return inside
end
inside_closed_surface(Grid::CartGrid, surf::TriSurfData; cell = false) = inside_closed_surface(CartData(coordinate_grids(Grid; cell)), surf)

"""
    Above = above_surface(Data, surf::TriSurfData; above=true, cell=false)

Determines if the points of the 3D grid `Data` are above the triangulated surface `surf`, which, unlike a surface that is stored as
`GeoData` or `CartData`, can be overturned: a point is above it if an even number of the sheets of the surface is above the point.
Points for which there is no surface above or below them are neither above nor below it.
"""
function above_surface(Data::VolumeData, surf::TriSurfData; above = true, cell = false)
    return compare_with_surface(Data, surf; cell) do hits, z
        isempty(hits) && return false
        z in hits && return false
        iseven(length(hits) - searchsortedlast(hits, z)) == above
    end
end
above_surface(Grid::CartGrid, surf::TriSurfData; above = true, cell = false) = above_surface(CartData(coordinate_grids(Grid; cell)), surf; above)

"""
    Below = below_surface(Data, surf::TriSurfData; cell=false)

Determines if the points of the 3D grid `Data` are below the triangulated surface `surf`; see [`above_surface`](@ref).
"""
below_surface(Data::Union{VolumeData, CartGrid}, surf::TriSurfData; cell = false) = above_surface(Data, surf; above = false, cell)

"""
    Surface = surface_depthmap(surf::TriSurfData, x, y)

Interpolates a triangulated surface on the horizontal grid given by the vectors `x` and `y` (longitude and latitude for the type `:geo`), and
returns a `GeoData`, `CartData` or `UTMData` surface with the highest point of `surf` at every location. The fields are:

- `Top`, `Bottom`: height of the highest and lowest point of `surf` in the units of its vertical coordinate
- `NumberOfSheets`: how often a vertical line intersects `surf`; the surface is overturned where this is larger than 1

Everything is `NaN` where there is no surface.
"""
function surface_depthmap(surf::TriSurfData{F}, x::AbstractVector, y::AbstractVector) where {F}
    hits = column_hits(surf, float.(ustrip.(x)), float.(ustrip.(y)))
    X, Y, _ = xyz_grid(ustrip.(x), ustrip.(y), 0)
    as_surface(f) = reshape(map(f, hits), size(X))
    Top, Bottom = as_surface(h -> isempty(h) ? NaN : last(h)), as_surface(h -> isempty(h) ? NaN : first(h))
    fields = (; Top, Bottom, NumberOfSheets = as_surface(length))
    F == :geo && return GeoData(X, Y, Top, fields, surf.atts)
    F == :cart && return CartData(X, Y, Top, fields, surf.atts)
    return UTMData(X, Y, Top, surf.zone, surf.northern, fields, surf.atts)
end

"""
    surf_interp = interpolate_datafields(V::Union{GeoData, CartData, UTMData}, surf::TriSurfData)

Interpolates the fields of the 3D data set `V`, e.g. a seismic tomography, on the vertices of the triangulated surface `surf`, and adds them
to its fields. They are `NaN` outside `V`.
"""
function interpolate_datafields(V::Union{GeoData, CartData, UTMData}, surf::TriSurfData{F}) where {F}
    check_same_frame(V, surf)
    X, Y, Z = map(x -> reshape(x, :, 1, 1), coordinate_grids(surf))
    interpolated = interpolate_datafields(V, X, Y, Z).fields
    fields = map(f -> f isa Tuple ? map(vec, f) : vec(f), interpolated)
    return TriSurfData{F}(surf.x, surf.y, surf.z, surf.triangles, merge(surf.fields, fields), surf.cellfields, surf.atts; surf.zone, surf.northern)
end

"""
    lines = cross_section(surf::TriSurfData; Start=nothing, End=nothing, Depth_level=nothing, Lat_level=nothing, Lon_level=nothing, split_by=nothing)

Intersects a triangulated surface with a plane, and returns the intersection as [`LineData`](@ref).

- The plane is vertical if `Start=(lon,lat)` and `End=(lon,lat)` (or `(x,y)`) are given, or `Lon_level` or `Lat_level` (the constant `x` or `y` if
  the coordinates are not geographic), and horizontal if `Depth_level` is given. Vertical planes end at `Start` and `End`.
- `split_by` is the name of a field in `cellfields`, such as the name of the fault that a triangle belongs to. Parts of the surface with
  different values of it give separate lines, and the value is stored in the fields of the lines.

Returns `nothing` if the plane does not intersect the surface.
"""
function cross_section(surf::TriSurfData{F}; Start = nothing, End = nothing, Depth_level = nothing, Lat_level = nothing, Lon_level = nothing, split_by::Union{Nothing, Symbol} = nothing) where {F}
    isnothing(Start) == isnothing(End) || throw(ArgumentError("give both Start and End"))
    count(!isnothing, (Start, Depth_level, Lat_level, Lon_level)) == 1 ||
        throw(ArgumentError("give either Start and End, or one of Depth_level, Lat_level and Lon_level"))
    X = coordinate_grids(surf)
    along = nothing         # position along the profile, from 0 at Start to 1 at End
    if !isnothing(Start)
        Δx, Δy = End[1] - Start[1], End[2] - Start[2]
        Δx == Δy == 0 && throw(ArgumentError("Start and End are the same point"))
        distance = @. Δx * (X[2] - Start[2]) - Δy * (X[1] - Start[1])
        along = @. (Δx * (X[1] - Start[1]) + Δy * (X[2] - Start[2])) / (Δx^2 + Δy^2)
    elseif !isnothing(Depth_level)
        distance = X[3] .- strip_to(Depth_level, F == :utm ? m : km)
    else
        distance = isnothing(Lat_level) ? X[1] .- ustrip(Lon_level) : X[2] .- ustrip(Lat_level)
    end

    group = isnothing(split_by) ? ones(Int, size(surf)) : surf.cellfields[split_by]
    lines, line_group = plane_intersection(X, surf.triangles, distance, along, group)
    isempty(lines) && return nothing
    fields = isnothing(split_by) ? NamedTuple() : NamedTuple{(split_by,)}((line_group,))
    return LineData{F}(lines, fields, surf.atts; surf.zone, surf.northern)
end

# Lines on which the function with the values `distance` on the vertices is zero, within 0 <= along <= 1
function plane_intersection(X, triangles, distance, along, group)
    # Every triangle with vertices on both sides is cut at two of its edges. An edge is shared by neighboring triangles, so
    # that the cuts can be joined to lines without comparing coordinates. Zero counts as positive.
    positive = distance .>= 0
    Node = Tuple{Int, Int, Int}                      # edge (smaller and larger vertex) and group
    groups = unique(group)
    group_number = Dict(g => i for (i, g) in enumerate(groups))
    neighbors = Dict{Node, Vector{Node}}()
    order = Node[]
    for t in axes(triangles, 2)
        v = (triangles[1, t], triangles[2, t], triangles[3, t])
        g = group_number[group[t]]
        cut = [(minmax(v[i], v[mod1(i + 1, 3)])..., g) for i in 1:3 if positive[v[i]] != positive[v[mod1(i + 1, 3)]]]
        length(cut) == 2 || continue
        for (n1, n2) in (cut, reverse(cut))
            haskey(neighbors, n1) || push!(order, n1)
            push!(get!(neighbors, n1, Node[]), n2)
        end
    end

    lines, line_group = NTuple{3, Vector{Float64}}[], eltype(groups)[]
    # start at the ends of open lines first; what remains are closed loops. Lines also end where more than 2 parts meet.
    for start in [filter(n -> length(neighbors[n]) != 2, order); order]
        while !isempty(neighbors[start])
            nodes, node = [start], start
            while true
                next = popfirst!(neighbors[node])
                deleteat!(neighbors[next], findfirst(==(node), neighbors[next]))
                push!(nodes, next)
                node = next
                length(neighbors[node]) == 1 || break
            end
            weights = [distance[a] / (distance[a] - distance[b]) for (a, b, _) in nodes]
            value(f) = [f[n[1]] + w * (f[n[2]] - f[n[1]]) for (n, w) in zip(nodes, weights)]
            for line in clip_line(map(value, X), isnothing(along) ? nothing : value(along))
                push!(lines, line)
                push!(line_group, groups[start[3]])
            end
        end
    end
    return lines, line_group
end

# Sections of the line `X` for which the parameter `s` is between 0 and 1; new points are added at these values
function clip_line(X, s)
    isnothing(s) && return [X]
    pieces, current = NTuple{3, Vector{Float64}}[], (Float64[], Float64[], Float64[])
    finish!() = (length(current[1]) > 1 && push!(pieces, current); current = (Float64[], Float64[], Float64[]))
    for i in 1:(length(s) - 1)
        Δ = s[i + 1] - s[i]
        # part of the segment i:i+1 with 0 <= s <= 1, from w0 to w1
        w0, w1 = Δ == 0 ? (0 <= s[i] <= 1 ? (0.0, 1.0) : (1.0, 0.0)) : (max(0.0, min(-s[i] / Δ, (1 - s[i]) / Δ)), min(1.0, max(-s[i] / Δ, (1 - s[i]) / Δ)))
        w0 < w1 || (finish!(); continue)
        w0 > 0 && finish!()
        for w in (isempty(current[1]) ? (w0, w1) : (w1,))
            foreach((c, x) -> push!(c, x[i] + w * (x[i + 1] - x[i])), current, X)
        end
        w1 < 1 && finish!()
    end
    finish!()
    return pieces
end
