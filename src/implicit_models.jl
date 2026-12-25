# Implicit geological models, in which the interfaces between units are isosurfaces of a potential field
using LinearAlgebra

export ImplicitModelData, potential

"""
    ImplicitModelData(interfaces, orientations, gradients; names=nothing, range=nothing, nugget_potential=1e-6, nugget_gradient=0.01, drift=1, atts=nothing)

Implicit geological model, which describes one or several (nearly parallel) interfaces as isosurfaces of a continuous potential field.
The field is computed with cokriging from points on the interfaces and from orientation measurements, following the potential field
method of Lajaunie et al. (1997) that is used in GeoModeller and GemPy, with the isotropic cubic covariance function.

- `interfaces` is a vector with a `3 x N` matrix per interface that holds the coordinates of points on it (in km; e.g. x, y, z of `CartData`). At least one
  interface with 2 points is required.
- `orientations` is a `3 x M` matrix with the locations (in km) where the orientation is known; `gradients` is a `3 x M` matrix with
  vectors normal to the layers there, usually of length 1. They point to the side with the higher potential.
- `names` are the names of the interfaces.
- `range` is the range of the covariance function in km (default: the diagonal of the box around the data).
- `nugget_potential` and `nugget_gradient` are the variances of the errors of the data; larger values give smoother interfaces that fit the data
  less closely. They are relative to the variances of the potential and of its gradient. The defaults are those of GeoModeller.
- `drift` is the degree of the polynomial trend (0, 1 or 2).

The potential is evaluated with [`potential`](@ref). The interface `i` is where the potential is `model.values[i]`.

# Example
```julia-repl
julia> points = [0.0 10 20; 0 5 10; -5 -6 -7];
julia> model  = ImplicitModelData([points], [10.0; 5.0; -6.0;;], [0.1; 0.0; 0.995;;]; names=["Moho"]);
julia> Grid   = CartData(xyz_grid(0:20, 0:10, -15:0));
julia> Grid   = potential(model, Grid);
julia> write_paraview(Grid, "Model")
```

# References
- Lajaunie, C., Courrioux, G. & Manuel, L. (1997). Foliation fields and 3D cartography in geology: Principles of a method based on potential interpolation. Mathematical Geology 29, 571-584.
"""
struct ImplicitModelData
    interfaces::Vector{Matrix{Float64}}
    orientations::Matrix{Float64}
    gradients::Matrix{Float64}
    names::Vector{String}
    range::Float64
    nugget_potential::Float64
    nugget_gradient::Float64
    drift::Int64
    weights::Vector{Float64}    # solution of the cokriging system: gradients (3M), increments, drift
    values::Vector{Float64}     # potential of the interfaces
    center::Vector{Float64}     # origin and scale of the coordinates in the cokriging system
    scale::Float64
    atts::Dict
end

function ImplicitModelData(
        interfaces::AbstractVector{<:AbstractMatrix}, orientations::AbstractMatrix, gradients::AbstractMatrix;
        names = nothing, range = nothing, nugget_potential = 1.0e-6, nugget_gradient = 0.01, drift = 1, atts = nothing
    )
    all(p -> size(p, 1) == 3 && size(p, 2) >= 1, interfaces) && any(p -> size(p, 2) >= 2, interfaces) ||
        throw(ArgumentError("`interfaces` must hold 3 x N matrices, and at least one interface with 2 points"))
    size(orientations) == size(gradients) && size(gradients, 1) == 3 && size(gradients, 2) >= 1 ||
        throw(DimensionMismatch("`orientations` and `gradients` must both have size 3 x M, got $(size(orientations)) and $(size(gradients))"))
    drift in 0:2 || throw(ArgumentError("`drift` must be 0, 1 or 2, got $drift"))
    names = isnothing(names) ? ["Interface$i" for i in eachindex(interfaces)] : String.(names)
    length(names) == length(interfaces) || throw(DimensionMismatch("there are $(length(names)) names, but $(length(interfaces)) interfaces"))

    # the system is solved in coordinates that are scaled by the range, as it is badly conditioned otherwise
    data = reduce(hcat, (interfaces..., orientations))
    lo, hi = vec(minimum(data; dims = 2)), vec(maximum(data; dims = 2))
    range = Float64(something(range, norm(hi - lo)))
    range > 0 || throw(ArgumentError("`range` must be positive, got $range"))
    center = (lo + hi) / 2
    model = ImplicitModelData(
        Matrix{Float64}.(interfaces), Matrix{Float64}(orientations), Matrix{Float64}(gradients), names, range,
        nugget_potential, nugget_gradient, drift, Float64[], Float64[], center, range, check_atts(atts)
    )
    return solve_cokriging(model)
end

function Base.show(io::IO, d::ImplicitModelData)
    println(io, "ImplicitModelData")
    println(io, "  interfaces  : $(join(["$n ($(size(p, 2)) points)" for (n, p) in zip(d.names, d.interfaces)], ", "))")
    println(io, "  orientations: $(size(d.orientations, 2))")
    println(io, "  range       : $(d.range) km")
    println(io, "  drift       : $(d.drift)")
    return show_atts(io, d.atts)
end

# Cubic covariance with range 1: C(r), and the functions C'(r)/r and (C'(r)/r)'/r of its derivatives, which are finite at r = 0
# except for the last one, which is only used in products that vanish there
cubic(r) = r >= 1 ? 0.0 : 1 - 7r^2 + 35 / 4 * r^3 - 7 / 2 * r^5 + 3 / 4 * r^7
cubic_d1(r) = r >= 1 ? 0.0 : -14 + 105 / 4 * r - 35 / 2 * r^3 + 21 / 4 * r^5
cubic_d2(r) = r >= 1 || r == 0 ? 0.0 : (105 / 4 - 105 / 2 * r^2 + 105 / 4 * r^4) / r

# Monomials of the drift without the constant, which has no effect on increments and gradients, and their gradients
drift_terms(x, n) = (x[1], x[2], x[3], x[1]^2, x[2]^2, x[3]^2, x[1] * x[2], x[1] * x[3], x[2] * x[3])[1:n]
drift_gradient(x, i, n) = (
    (i == 1, i == 2, i == 3, 2x[1] * (i == 1), 2x[2] * (i == 2), 2x[3] * (i == 3), (i == 1) * x[2] + (i == 2) * x[1], (i == 1) * x[3] + (i == 3) * x[1], (i == 2) * x[3] + (i == 3) * x[2])
)[1:n]
number_of_drift_terms(degree) = (0, 3, 9)[degree + 1]

# Locations of the data in scaled coordinates: orientations, the points of the increments, and their reference points
function scaled_data(d::ImplicitModelData)
    scaled(p) = [SVector{3, Float64}((c .- d.center) ./ d.scale) for c in eachcol(p)]
    points = SVector{3, Float64}[]
    reference = SVector{3, Float64}[]
    for p in d.interfaces
        s = scaled(p)
        append!(points, s[2:end])
        append!(reference, fill(s[1], length(s) - 1))
    end
    return scaled(d.orientations), points, reference
end

function solve_cokriging(d::ImplicitModelData)
    xg, xp, x0 = scaled_data(d)
    M, N, K = length(xg), length(xp), number_of_drift_terms(d.drift)
    n = 3M + N
    A = zeros(n + K, n + K)
    b = zeros(n + K)
    index(i, k) = 3 * (k - 1) + i
    # cov(∂Z/∂x_i(x), ∂Z/∂x_j(y)) = -(δ_ij C'/r + h_i h_j (C'/r)'/r) and cov(∂Z/∂x_i(x), Z(y)) = h_i C'/r with h = x - y
    for k in 1:M, l in 1:M
        h = xg[k] - xg[l]
        r = norm(h)
        c1, c2 = cubic_d1(r), cubic_d2(r)
        for i in 1:3, j in 1:3
            A[index(i, k), index(j, l)] = -((i == j) * c1 + h[i] * h[j] * c2)
        end
    end
    for k in 1:N, l in 1:M
        h, h0 = xg[l] - xp[k], xg[l] - x0[k]
        c, c0 = cubic_d1(norm(h)), cubic_d1(norm(h0))
        for i in 1:3
            A[3M + k, index(i, l)] = A[index(i, l), 3M + k] = h[i] * c - h0[i] * c0
        end
    end
    for k in 1:N, l in 1:N
        A[3M + k, 3M + l] = cubic(norm(xp[k] - xp[l])) - cubic(norm(xp[k] - x0[l])) - cubic(norm(x0[k] - xp[l])) + cubic(norm(x0[k] - x0[l]))
    end
    for k in 1:M, i in 1:3
        A[index(i, k), index(i, k)] += 14 * d.nugget_gradient       # 14 is the variance of the gradient
        A[index(i, k), (n + 1):end] .= drift_gradient(xg[k], i, K)
        b[index(i, k)] = d.gradients[i, k]
    end
    for k in 1:N
        A[3M + k, 3M + k] += 2 * d.nugget_potential
        A[3M + k, (n + 1):end] .= drift_terms(xp[k], K) .- drift_terms(x0[k], K)
    end
    A[(n + 1):end, 1:n] .= A[1:n, (n + 1):end]'
    weights = Symmetric(A) \ b
    all(isfinite, weights) || error("the cokriging system is singular; check for points or orientations that are given twice")

    solved = ImplicitModelData(d.interfaces, d.orientations, d.gradients, d.names, d.range, d.nugget_potential, d.nugget_gradient, d.drift, weights, Float64[], d.center, d.scale, d.atts)
    append!(solved.values, [mean(potential(solved, p[1, :], p[2, :], p[3, :])) for p in d.interfaces])
    return solved
end

"""
    P = potential(model::ImplicitModelData, x, y, z)

Returns the potential of the implicit model at the points with the coordinates `x`,`y`,`z` (numbers or arrays, in km).
"""
function potential(d::ImplicitModelData, x::AbstractArray, y::AbstractArray, z::AbstractArray)
    data, w, K = scaled_data(d), d.weights, number_of_drift_terms(d.drift)
    P = Array{Float64}(undef, size(x))
    center = SVector{3}(d.center)
    Threads.@threads for i in eachindex(P, x, y, z)
        P[i] = potential_at((SVector{3, Float64}(ustrip(x[i]), ustrip(y[i]), ustrip(z[i])) - center) / d.scale, data..., w, K)
    end
    return P .* d.scale     # so that the gradient is per km
end
potential(d::ImplicitModelData, x::Number, y::Number, z::Number) = only(potential(d, [x], [y], [z]))

function potential_at(x, xg, xp, x0, w, K)
    M, N = length(xg), length(xp)
    P = 0.0
    for k in 1:M
        h = xg[k] - x
        P += cubic_d1(norm(h)) * (h[1] * w[3k - 2] + h[2] * w[3k - 1] + h[3] * w[3k])
    end
    for k in 1:N
        P += w[3M + k] * (cubic(norm(x - xp[k])) - cubic(norm(x - x0[k])))
    end
    for (i, f) in enumerate(drift_terms(x, K))
        P += w[3M + N + i] * f
    end
    return P
end

"""
    Data = potential(model::ImplicitModelData, Grid::CartData)

Evaluates the implicit model on `Grid`, and adds the fields `Potential` and `Unit` to it. `Unit` is the number of interfaces with a
potential that is below that of the point, i.e. 0 for points on the side of lower potential of all interfaces.
In Paraview, the interfaces can be shown with a contour filter at the values `model.values` of `Potential`.
"""
function potential(d::ImplicitModelData, Grid::CartData)
    P = potential(d, NumValue(Grid.x), NumValue(Grid.y), NumValue(Grid.z))
    return CartData(Grid.x.val, Grid.y.val, Grid.z.val, merge(Grid.fields, (Potential = P, Unit = [count(<(p), d.values) for p in P])), Grid.atts)
end
