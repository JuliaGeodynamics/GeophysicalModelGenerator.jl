# Tests for implicit geological models
using Test, GeophysicalModelGenerator, LinearAlgebra

# points on the plane z = -10 + 0.2x; its normal vector gives the orientation
plane(x, y) = -10 + 0.2x
x, y = [0.0, 20, 5, 18, 10], [0.0, 3, 17, 20, 9]
n = normalize([-0.2, 0.0, 1.0])
top, base = permutedims([x y plane.(x, y)]), permutedims([x y plane.(x, y) .- 4])
model = ImplicitModelData([top, base], [10.0 5; 10 5; plane(10, 10) plane(5, 5)], [n n]; names = ["Top", "Base"])
@test occursin("Top (5 points)", sprint(show, model))

# the potential of planar layers is linear, with a gradient of length 1, away from the data as well
P = potential(model, [3.0, 12.0], [11.0, 4.0], [plane(3, 11), plane(12, 4)])
@test P ≈ [model.values[1], model.values[1]] atol = 1.0e-2
@test model.values[1] - model.values[2] ≈ 4 * n[3] rtol = 1.0e-2

Grid = potential(model, CartData(xyz_grid(0:5:20, 0:5:20, -20:0)))
X, Y, Z = coordinate_grids(Grid)
exact = (Z .> plane.(X, Y)) .+ (Z .> plane.(X, Y) .- 4)
off = @. abs(Z - plane(X, Y)) > 0.1 && abs(Z - plane(X, Y) + 4) > 0.1       # not on an interface
@test Grid.fields.Unit[off] == exact[off]

# a dome: the interface goes through the points, and the gradients are honored
r = [hypot(a - 10, b - 10) for a in 0:5:20 for b in 0:5:20]
xd, yd = [a for a in 0.0:5:20 for b in 0:5:20], [b for a in 0:5:20 for b in 0.0:5:20]
dome = permutedims([xd yd -5 .- 0.03 .* r .^ 2])
for drift in 0:2
    m = ImplicitModelData([dome], [10.0 15; 10 10; -5 -5.75], [0 normalize([0.3, 1.0])[1]; 0 0; 1 normalize([0.3, 1.0])[2]]; drift, nugget_gradient = 1.0e-6)
    Pd = potential(m, dome[1, :], dome[2, :], dome[3, :])
    @test maximum(abs, Pd .- m.values[1]) < 0.02
    h = 1.0e-4
    gradient = [(potential(m, 15 + h * (i == 1), 10 + h * (i == 2), -5.75 + h * (i == 3)) - potential(m, 15 - h * (i == 1), 10 - h * (i == 2), -5.75 - h * (i == 3))) / 2h for i in 1:3]
    @test gradient ≈ [normalize([0.3, 1.0])[1], 0, normalize([0.3, 1.0])[2]] atol = 1.0e-2
end

dir = mktempdir()
save_GMG("model", model; dir)
@test load_GMG("model", dir).weights == model.weights
write_paraview(model, "model"; directory = dir, verbose = false)
@test isfile(joinpath(dir, "model.vtu"))

@test_throws ArgumentError ImplicitModelData([top[:, 1:1]], top, top)
@test_throws DimensionMismatch ImplicitModelData([top], top, top[:, 1:2])
@test_throws ArgumentError ImplicitModelData([top], top, top; drift = 3)
