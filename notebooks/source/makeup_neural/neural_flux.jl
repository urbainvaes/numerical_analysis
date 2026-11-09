# -*- coding: utf-8 -*-
# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .jl
#       format_name: light
#       format_version: '1.5'
#       jupytext_version: 1.19.6
#   kernelspec:
#     display_name: Julia 1.12
#     language: julia
#     name: julia-1.12
# ---

# ## Neural networks: an interpolation viewpoint
#
# In this lab, we see neural networks as a natural extension of piecewise linear interpolation,
# and we train them with the [Flux](https://fluxml.ai) package.
#
# | Part | Topic | Suggested time |
# |------|-------|----------------|
# | 1 | Piecewise linear interpolation with ReLU functions | 25 min |
# | 2 | Learning the breakpoints with Flux | 30 min |
# | 3 | The learning rate, and the Runge function | 20 min |
# | 4 | Overfitting | 20 min |
# | 5 | Classifying points in the plane | 25 min |
#
# **On using AI assistants.**
# You are welcome to use an AI assistant for the "plumbing" (plotting, Julia syntax).
# However, you should write the core of each exercise yourself, and be able to explain every line of it.
#
# If Flux is not installed, run `import Pkg; Pkg.add("Flux")` once (this takes a few minutes).

# +
using Flux
using LaTeXStrings
using Plots
using Polynomials
using Random
# -

# ### <font color='orange'>[Exercise 1]</font> Piecewise linear interpolation with ReLU functions
#
# The *rectified linear unit* (ReLU) is the function $σ(x) = \max(0, x)$.
# In this exercise, we show that piecewise linear functions are combinations of ReLU functions,
# and we compute such combinations by least squares, as in the chapter on approximation.
#
# 1. Complete the function `hat` below so that it returns
#    $$
#    φ(x) = σ(x + 1) - 2σ(x) + σ(x - 1),
#    $$
#    and plot it on the interval $[-2, 2]$. What do you recognize?

# + nbgrader={"grade": false, "grade_id": "hat", "locked": false, "schema_version": 3, "solution": true, "task": false}
σ(x) = max(0, x)

function hat(x)
    ### BEGIN SOLUTION
    return σ(x + 1) - 2σ(x) + σ(x - 1)
    ### END SOLUTION
end

### BEGIN SOLUTION
plot(hat, -2, 2, label=L"\varphi", aspect_ratio=:equal)
### END SOLUTION
# -

# +
@assert hat(0) == 1
@assert hat(0.5) == 0.5
@assert hat(1.5) == 0
# -

# 2. More generally, any continuous piecewise linear function with breakpoints $t_1 < \dots < t_m$
#    can be written, for $x \geq t_1$, as
#    $$
#    \hat u(x) = c + \sum_{j=1}^{m} a_j σ(x - t_j).
#    $$
#    We approximate the Runge function $u(x) = 1/(1 + 25x^2)$ by such a function,
#    with $m = 9$ breakpoints equally spaced in $[-1, 1)$.
#    The coefficients $(c, a_1, \dots, a_m)$ are obtained by least squares from $n = 50$ data points $(x_i, u(x_i))$.
#
#    Complete the function `relu_lsq(m, xs)`, which
#    constructs the matrix $\mathsf A \in \mathbb R^{n \times (m+1)}$ such that $\mathsf A_{i1} = 1$ and $\mathsf A_{i,j+1} = σ(x_i - t_j)$,
#    solves the least squares problem with `A \ b`, and returns the approximation $\hat u$ as a function.
#    Then plot $\hat u$ together with $u$.

# + nbgrader={"grade": false, "grade_id": "relu-lsq", "locked": false, "schema_version": 3, "solution": true, "task": false}
u(x) = 1 / (1 + 25x^2)
xs = LinRange(-1, 1, 50)

function relu_lsq(m, xs)
    t = LinRange(-1, 1, m + 1)[1:m]
    ### BEGIN SOLUTION
    A = [j == 0 ? 1.0 : σ(x - t[j]) for x in xs, j in 0:m]
    α = A \ u.(xs)
    ### END SOLUTION
    return x -> α[1] + sum(α[j+1] * σ(x - t[j]) for j in 1:m)
end

### BEGIN SOLUTION
û = relu_lsq(9, xs)
plot(u, -1, 1, label=L"u")
plot!(û, -1, 1, label="Sum of ReLUs")
### END SOLUTION
# -

# 3. Repeat the previous item for $m \in \{4, 8, 16, 32, 64\}$, with $n = 4m$ data points, and plot the maximum error
#    $\max_{x \in [-1, 1]} \lvert u(x) - \hat u(x) \rvert$ as a function of $m$ on a log-log scale.
#    How does the error decrease? Compare with what you know about piecewise linear interpolation.

# + nbgrader={"grade": false, "grade_id": "relu-convergence", "locked": false, "schema_version": 3, "solution": true, "task": false}
xfine = LinRange(-1, 1, 1000)

### BEGIN SOLUTION
ms = [4, 8, 16, 32, 64]
errors = [maximum(abs.(u.(xfine) - relu_lsq(m, LinRange(-1, 1, 4m)).(xfine))) for m in ms]
plot(ms, errors, xscale=:log10, yscale=:log10, marker=:o, label="Error", xlabel=L"m")
plot!(ms, 1 ./ ms.^2, label=L"1/m^2", linestyle=:dash)
### END SOLUTION
# -

# ### <font color='orange'>[Exercise 2]</font> Learning the breakpoints with Flux
#
# In Exercise 1, the breakpoints $t_j$ were fixed, so that the problem was *linear* in the unknowns.
# A *neural network* with one hidden layer of width $m$ also learns the breakpoints:
# $$
# N_θ(x) = c + \sum_{j=1}^{m} a_j σ(w_j x + b_j),
# $$
# where the parameters are $θ = (w_j, b_j, a_j, c)$.
# The breakpoints are then at $x = -b_j / w_j$.
#
# With Flux, this network is written `Chain(Dense(1 => m, σ), Dense(m => 1))`:
#
# - `Dense(1 => m, σ)` is the function $x \mapsto σ.(\mathbf w x + \mathbf b)$, with $\mathbf w, \mathbf b \in \mathbb R^m$;
# - `Dense(m => 1)` is the function $\mathbf y \mapsto \mathbf a^T \mathbf y + c$;
# - `Chain` composes the two.
#
# Flux works with *batches* of data: the inputs are stored in a $1 \times n$ matrix, one column per data point.
# The function `row` below converts a vector to this format.

# +
row(v) = reshape(Float32.(collect(v)), 1, :)

Random.seed!(0)
model = Chain(Dense(1 => 8, relu), Dense(8 => 1))
x = row(LinRange(-1, 1, 5))
@show model(x)           # A 1 × 5 matrix
@show model[1].weight    # The vector w (as an 8 × 1 matrix)
@show model[1].bias;     # The vector b
# -

# Training the network means minimizing the *mean squared error*
# $$
# J(θ) = \frac{1}{n} \sum_{i=1}^{n} \bigl(N_θ(x_i) - u_i\bigr)^2,
# $$
# which is no longer a quadratic function of $θ$.
# We use an iterative method: *gradient descent* $θ_{k+1} = θ_k - λ \nabla J(θ_k)$, or an improved version of it.
# Flux computes the gradient $\nabla J$ for us, by *backpropagation*.
#
# 1. Complete the function `train!` below, which performs `nsteps` iterations of an optimization method `opt`
#    and returns the vector of the values $J(θ_k)$.
#    <details>
#        <summary>
#            <em><font color='gray'>Hint (click to display)</font></em>
#        </summary>
#
#    - `loss, grads = Flux.withgradient(m -> Flux.mse(m(x), y), model)` computes $J$ and its gradient;
#    - `Flux.update!(state, model, grads[1])` performs one step of the method.
#    </details>

# + nbgrader={"grade": false, "grade_id": "train", "locked": false, "schema_version": 3, "solution": true, "task": false}
function train!(model, x, y; opt=Adam(0.01), nsteps=1000)
    state = Flux.setup(opt, model)
    losses = Float64[]
    for k in 1:nsteps
        ### BEGIN SOLUTION
        loss, grads = Flux.withgradient(m -> Flux.mse(m(x), y), model)
        Flux.update!(state, model, grads[1])
        push!(losses, loss)
        ### END SOLUTION
    end
    return losses
end
# -

# 2. We approximate the function $u(x) = e^{-100x^2}$ with $m = 8$ neurons.
#    Train the network below on the data `x`, `y` with `Adam(0.005)` and 5000 iterations,
#    and plot the loss as a function of the iteration number, with a logarithmic scale for the y-axis.
#    The function `init_breakpoints!` spreads the initial breakpoints uniformly in $[-1, 1]$.

# + nbgrader={"grade": false, "grade_id": "train-bump", "locked": false, "schema_version": 3, "solution": true, "task": false}
bump(x) = exp(-100x^2)
xtrain = LinRange(-1, 1, 200)
x, y = row(xtrain), row(bump.(xtrain))

function init_breakpoints!(model)
    m = length(model[1].bias)
    model[1].weight .= rand([-1f0, 1f0], m, 1)
    model[1].bias .= -model[1].weight[:, 1] .* Float32.(LinRange(-0.9, 0.9, m))
    return model
end

Random.seed!(1)
model = init_breakpoints!(Chain(Dense(1 => 8, relu), Dense(8 => 1)))

### BEGIN SOLUTION
losses = train!(model, x, y; opt=Adam(0.005), nsteps=5000)
plot(losses, yscale=:log10, xlabel=L"k", ylabel=L"J(\theta_k)", label=nothing)
### END SOLUTION
# -

# 3. Plot the function $u$, the trained network, and the breakpoints $-b_j / w_j$ of the network.
#    Compare with the piecewise linear interpolant with 8 pieces of equal length.
#    Where are the breakpoints of the network?

# + nbgrader={"grade": false, "grade_id": "breakpoints", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
w, b = model[1].weight[:, 1], model[1].bias
breaks = filter(z -> -1 < z < 1, -b ./ w)
nodes = LinRange(-1, 1, 9)
plot(xfine, bump.(xfine), label=L"u")
plot!(nodes, bump.(nodes), marker=:o, label="Uniform piecewise linear")
plot!(xfine, vec(model(row(xfine))), label="Network")
scatter!(breaks, vec(model(row(breaks))), label="Breakpoints of the network")
### END SOLUTION
# -

# ### <font color='orange'>[Exercise 3]</font> The learning rate, and the Runge function
#
# We now use the activation function $\tanh$ instead of the ReLU, and we fit the Runge function from 15 equally spaced points.
#
# 1. Train the network `Chain(Dense(1 => 20, tanh), Dense(20 => 1))` with gradient descent, `opt = Descent(λ)`,
#    for 2000 iterations and $λ \in \{0.05, 0.2, 0.5, 0.7\}$, always starting from the same initial parameters.
#    Plot the four loss curves on the same graph. What do you observe?
#    Relate your observations to the convergence of Richardson's iteration for linear systems.

# + nbgrader={"grade": false, "grade_id": "learning-rate", "locked": false, "schema_version": 3, "solution": true, "task": false}
xs = LinRange(-1, 1, 15)
x, y = row(xs), row(u.(xs))

### BEGIN SOLUTION
plot(yscale=:log10, xlabel=L"k", ylabel=L"J(\theta_k)", ylims=(1e-3, 10))
for λ in (0.05, 0.2, 0.5, 0.7)
    Random.seed!(1)
    local model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
    local losses = train!(model, x, y; opt=Descent(λ), nsteps=2000)
    plot!(filter(isfinite, losses), label="λ = $λ")
end
plot!()
### END SOLUTION
# -

# 2. Train the same network with `Adam(0.01)` and 5000 iterations.
#    Plot it together with the Runge function and the polynomial interpolating the data.
#    Which approximation is better? Is the comparison fair?
#    <details>
#        <summary>
#            <em><font color='gray'>Hint (click to display)</font></em>
#        </summary>
#
#    The interpolating polynomial can be computed with `fit(xs, u.(xs))`, from the `Polynomials` package.
#    </details>

# + nbgrader={"grade": false, "grade_id": "runge", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
Random.seed!(1)
model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
train!(model, x, y; opt=Adam(0.01), nsteps=5000)
p = fit(xs, u.(xs))
plot(xfine, u.(xfine), label=L"u", ylims=(-0.5, 1.5))
plot!(xfine, p.(xfine), label="Interpolating polynomial")
plot!(xfine, vec(model(row(xfine))), label="Network")
scatter!(xs, u.(xs), label="Data")
### END SOLUTION
# -

# ### <font color='orange'>[Exercise 4]</font> Overfitting
#
# In practice, data are noisy. Below, we sample $n = 20$ noisy values of $u(x) = \sin(\pi x)$,
# and we keep 200 additional noiseless points to evaluate the networks: the *test set*.

# +
Random.seed!(3)
xn = sort(2rand(20) .- 1)
yn = sin.(π * xn) + 0.15randn(20)
xtest = LinRange(-1, 1, 200)
x, y = row(xn), row(yn)
x_test, y_test = row(xtest), row(sin.(π * xtest))
scatter(xn, yn, label="Noisy data")
plot!(x -> sin(π * x), -1, 1, label=L"\sin(\pi x)")
# -

# 1. Train a large network `Chain(Dense(1 => 64, tanh), Dense(64 => 64, tanh), Dense(64 => 1))` for 20000 iterations,
#    and a small network `Chain(Dense(1 => 4, tanh), Dense(4 => 1))` for 3000 iterations, both with `Adam(0.01)`.
#    For each network, compute the number of parameters (with `sum(length, Flux.trainables(model))`),
#    the error on the training data, and the error on the test set (with `Flux.mse`).
#    Plot both networks. Which one is better?

# + nbgrader={"grade": false, "grade_id": "overfitting", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
Random.seed!(4)
large = Chain(Dense(1 => 64, tanh), Dense(64 => 64, tanh), Dense(64 => 1))
small = Chain(Dense(1 => 4, tanh), Dense(4 => 1))
train!(large, x, y; nsteps=20000)
train!(small, x, y; nsteps=3000)
for (name, model) in (("Large", large), ("Small", small))
    println("$name: $(sum(length, Flux.trainables(model))) parameters, ",
            "training error $(Flux.mse(model(x), y)), test error $(Flux.mse(model(x_test), y_test))")
end
scatter(xn, yn, label="Noisy data")
plot!(xtest, vec(large(x_test)), label="Large network")
plot!(xtest, vec(small(x_test)), label="Small network")
### END SOLUTION
# -

# 2. Train a new large network for 20000 iterations, and record both the training error and the test error
#    every 100 iterations. Plot both curves. When should the training have been stopped?

# + nbgrader={"grade": false, "grade_id": "early-stopping", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
Random.seed!(4)
large = Chain(Dense(1 => 64, tanh), Dense(64 => 64, tanh), Dense(64 => 1))
state = Flux.setup(Adam(0.01), large)
iterations, train_errors, test_errors = Int[], Float64[], Float64[]
for k in 1:20000
    grads = Flux.gradient(m -> Flux.mse(m(x), y), large)
    Flux.update!(state, large, grads[1])
    if k % 100 == 0
        push!(iterations, k)
        push!(train_errors, Flux.mse(large(x), y))
        push!(test_errors, Flux.mse(large(x_test), y_test))
    end
end
plot(iterations, train_errors, label="Training error", yscale=:log10, xlabel="Iteration")
plot!(iterations, test_errors, label="Test error")
### END SOLUTION
# -

# ### <font color='orange'>[Exercise 5]</font> Classifying points in the plane
#
# Networks also work in several dimensions.
# Here, each point of the plane belongs to one of two intertwined spirals, labelled $+1$ and $-1$.
# We train a network $N_θ\colon \mathbb R^2 \to \mathbb R$ to fit the labels,
# and we predict the label of a point by the sign of $N_θ$.

# +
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
scatter(X[1, :], X[2, :], zcolor=vec(Y), c=:coolwarm, aspect_ratio=:equal, label=nothing, colorbar=false)
# -

# 1. Train a network with two hidden layers of 32 neurons and the activation function $\tanh$
#    for 3000 iterations, with `Adam(0.01)`.
#    Compute the fraction of correctly classified points.

# + nbgrader={"grade": false, "grade_id": "spirals-train", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
Random.seed!(2)
model = Chain(Dense(2 => 32, tanh), Dense(32 => 32, tanh), Dense(32 => 1))
losses = train!(model, X, Y; nsteps=3000)
accuracy = sum(sign.(model(X)) .== Y) / length(Y)
println("Accuracy: $accuracy")
plot(losses, yscale=:log10, xlabel=L"k", label="Loss")
### END SOLUTION
# -

# 2. Plot the *decision boundary*, i.e. the curve where $N_θ = 0$, together with the data.
#    <details>
#        <summary>
#            <em><font color='gray'>Hint (click to display)</font></em>
#        </summary>
#
#    Evaluate the network on a grid, e.g. `Z = [model([x, y])[1] for y in grid, x in grid]`,
#    and use `contourf(grid, grid, Z)` and `contour!(grid, grid, Z, levels=[0])`.
#    </details>

# + nbgrader={"grade": false, "grade_id": "spirals-boundary", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
grid = LinRange(-1.2, 1.2, 200)
Z = [model(Float32[x, y])[1] for y in grid, x in grid]
contourf(grid, grid, clamp.(Z, -1.5, 1.5), c=:coolwarm, levels=20, colorbar=false)
contour!(grid, grid, Z, levels=[0], c=:black, lw=2)
scatter!(X[1, :], X[2, :], zcolor=vec(Y), c=:coolwarm, ms=3, label=nothing)
plot!(aspect_ratio=:equal, xlims=extrema(grid), ylims=extrema(grid))
### END SOLUTION
# -

# 3. Try a network with a single hidden layer of 32 neurons, and one with three hidden layers of 8 neurons.
#    Compare their numbers of parameters and their accuracies.

# + nbgrader={"grade": false, "grade_id": "spirals-architectures", "locked": false, "schema_version": 3, "solution": true, "task": false}
### BEGIN SOLUTION
architectures = (
    Chain(Dense(2 => 32, tanh), Dense(32 => 1)),
    Chain(Dense(2 => 8, tanh), Dense(8 => 8, tanh), Dense(8 => 8, tanh), Dense(8 => 1)),
    Chain(Dense(2 => 32, tanh), Dense(32 => 32, tanh), Dense(32 => 1)),
)
for model in architectures
    Random.seed!(2)
    train!(model, X, Y; nsteps=3000)
    local accuracy = sum(sign.(model(X)) .== Y) / length(Y)
    println("$(sum(length, Flux.trainables(model))) parameters: accuracy $accuracy")
end
### END SOLUTION
# -

# ### Going further
#
# If you finish early, here are a few ideas.
#
# - **Depth.** The tent function $g(x) = 2σ(x) - 4σ(x - 1/2)$ uses two neurons.
#   Plot $g \circ g \circ \dots \circ g$ ($k$ times) on $[0, 1]$, and count its linear pieces.
#   How many neurons would a network with one hidden layer need to represent it?
# - **Painting with a network.** An image is a function $(x, y) \mapsto$ gray level.
#   Train a network $\mathbb R^2 \to \mathbb R$ on the pixels of a picture of your choice. Is the result sharp?
#   Look up *Fourier features* to improve it.
# - **Handwritten digits.** Download the MNIST dataset with the `MLDatasets` package,
#   and train a network `Chain(Dense(784 => 64, relu), Dense(64 => 10))` to recognize digits.
#   Draw a digit yourself, and check whether your network recognizes it.
# - **Under the hood.** How does Flux compute gradients? Read about *reverse-mode automatic differentiation*,
#   and compare with the dual numbers seen in class.
