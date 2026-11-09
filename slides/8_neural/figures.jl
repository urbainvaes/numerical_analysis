# Data for the figures of the slides on neural networks (neural.typ).
# Run from this directory with `julia figures.jl` (requires Flux, Polynomials and Plots);
# it writes CSV files to data/, which the slides plot with cetz-plot,
# and the image data/spirals.png.

using DelimitedFiles
using Flux
using Plots
using Polynomials
using Random

mkpath("data")
save(name, columns...) = writedlm(joinpath("data", name), hcat(columns...), ',')

# Training loop shared by all the examples: full-batch, mean squared error
function train!(model, x, y; opt=Adam(1e-2), nsteps=2000)
    state = Flux.setup(opt, model)
    losses = Float64[]
    for k in 1:nsteps
        loss, grads = Flux.withgradient(m -> Flux.mse(m(x), y), model)
        Flux.update!(state, model, grads[1])
        push!(losses, loss)
    end
    return losses
end

row(v) = reshape(Float32.(collect(v)), 1, :)   # data as a 1 × n matrix, as Flux expects
xfine = LinRange(-1, 1, 401)

# ── 1. Runge function: polynomial interpolation vs neural network ────────────
runge(x) = 1 / (1 + 25x^2)
xs = LinRange(-1, 1, 15)
p = fit(xs, runge.(xs))                         # interpolating polynomial of degree 14
Random.seed!(1)
model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
train!(model, row(xs), row(runge.(xs)); nsteps=5000)
save("runge.csv", xfine, runge.(xfine), p.(xfine), vec(model(row(xfine))))
save("runge_data.csv", xs, runge.(xs))

# ── 2. Learning the breakpoints: ReLU network vs uniform piecewise linear ───
bump(x) = exp(-100x^2)
m = 8
nodes = LinRange(-1, 1, m + 1)                  # uniform piecewise linear interpolation
uniform(x) = begin
    j = clamp(searchsortedlast(nodes, x), 1, m)
    t = (x - nodes[j]) / (nodes[j+1] - nodes[j])
    (1 - t) * bump(nodes[j]) + t * bump(nodes[j+1])
end
xtrain = LinRange(-1, 1, 200)
best = nothing
for seed in 1:20                                # keep the best of a few random initializations
    Random.seed!(seed)
    local model = Chain(Dense(1 => m, relu), Dense(m => 1))
    # Initial breakpoints -b/w spread uniformly in [-1, 1]
    model[1].weight .= rand([-1f0, 1f0], m, 1)
    model[1].bias .= -model[1].weight[:, 1] .* Float32.(LinRange(-0.9, 0.9, m))
    losses = train!(model, row(xtrain), row(bump.(xtrain)); nsteps=8000, opt=Adam(5e-3))
    if best === nothing || losses[end] < best[2]
        global best = (model, losses[end])
    end
end
model = best[1]
breaks = sort(filter(b -> -1 < b < 1, -model[1].bias ./ model[1].weight[:, 1]))
save("breakpoints.csv", xfine, bump.(xfine), uniform.(xfine), vec(model(row(xfine))))
save("breakpoints_nodes.csv", breaks, vec(model(row(breaks))))
save("breakpoints_uniform.csv", nodes, bump.(nodes))
println("max error: uniform $(maximum(abs, bump.(xfine) - uniform.(xfine))), ",
        "network $(maximum(abs, bump.(xfine) - vec(model(row(xfine)))))")

# ── 3. Learning rate: gradient descent on the Runge example ─────────────────
curves = []
for λ in (0.05, 0.2, 0.5, 0.7)
    Random.seed!(1)
    local model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
    losses = train!(model, row(xs), row(runge.(xs)); opt=Descent(λ), nsteps=2000)
    push!(curves, map(l -> isfinite(l) ? min(l, 10.0) : 10.0, losses))
end
save("learning_rate.csv", 1:2000, curves...)

# ── 4. Overfitting: noisy data ───────────────────────────────────────────────
smooth(x) = sin(π * x)
Random.seed!(3)
xn = sort(2rand(20) .- 1)
yn = smooth.(xn) .+ 0.15randn(20)
xtest = LinRange(-1, 1, 200)
fits = []
for (sizes, nsteps) in (((1, 64, 64, 1), 20000), ((1, 4, 1), 3000))
    Random.seed!(4)
    layers = [Dense(sizes[i] => sizes[i+1], i < length(sizes) - 1 ? tanh : identity)
              for i in 1:length(sizes)-1]
    local model = Chain(layers...)
    train!(model, row(xn), row(yn); nsteps, opt=Adam(1e-2))
    push!(fits, vec(model(row(xfine))))
    println("$sizes: train error $(Flux.mse(model(row(xn)), row(yn))), ",
            "test error $(Flux.mse(model(row(xtest)), row(smooth.(xtest))))")
end
save("overfitting.csv", xfine, smooth.(xfine), fits...)
save("overfitting_data.csv", xn, yn)

# ── 5. Two spirals: classification in 2D ────────────────────────────────────
function spirals(n; noise=0.1, rng=MersenneTwister(1))
    X, Y = zeros(Float32, 2, 2n), zeros(Float32, 1, 2n)
    for i in 1:n, (j, s) in enumerate((1, -1))
        t = sqrt(rand(rng)) * 3π
        X[:, 2(i-1)+j] = s * t * [cos(t), sin(t)] / 3π + noise / 3π * randn(rng, 2)
        Y[1, 2(i-1)+j] = s
    end
    return X, Y
end
X, Y = spirals(300)
Random.seed!(2)
model = Chain(Dense(2 => 32, tanh), Dense(32 => 32, tanh), Dense(32 => 1))
train!(model, X, Y; nsteps=3000)
println("spirals: accuracy $(sum(sign.(model(X)) .== Y) / length(Y))")
grid = LinRange(-1.2, 1.2, 300)
Z = [model(Float32[x, y])[1] for y in grid, x in grid]
heatmap(grid, grid, clamp.(Z, -1.5, 1.5), c=:coolwarm, colorbar=false, clims=(-1.5, 1.5))
contour!(grid, grid, Z, levels=[0], c=:black, lw=2)
scatter!(X[1, :], X[2, :], zcolor=vec(Y), c=:coolwarm, ms=3, msw=0.5, label=nothing)
plot!(aspect_ratio=:equal, axis=false, grid=false, ticks=false, size=(600, 600),
      xlims=extrema(grid), ylims=extrema(grid), margin=0Plots.mm)
savefig("data/spirals.png")
