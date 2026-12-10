# Videos of the training of the networks, for the slides on neural networks (neural.typ).
# Run from this directory with `julia videos.jl` (requires Flux, Plots, Polynomials and ffmpeg),
# or `julia videos.jl runge spirals` to render only some of the videos
# (breakpoints, runge, overfitting, spirals, pinn2d);
# it writes videos/NAME.webm (VP9, played by pdfpc) and videos/NAME.png (the last frame,
# used as poster in the PDF).
#
# The settings are those of figures.jl, so that the last frames match the static figures.

using Flux
using Plots
using Polynomials
using Random
using Statistics

mkpath("videos")
const selected = isempty(ARGS) ? ["breakpoints", "runge", "overfitting", "spirals", "pinn2d"] : ARGS
gr()
default(fontfamily="Computer Modern", linewidth=3, framestyle=:box, grid=false,
        tickfontsize=14, legendfontsize=14, titlefontsize=18, guidefontsize=16)

const accent = RGB(0x1f / 255, 0x5f / 255, 0x8b / 255)
const hl = RGB(0xd1 / 255, 0x49 / 255, 0x5b / 255)
const orange = RGB(0xe9 / 255, 0xa2 / 255, 0x3b / 255)
const green = RGB(0x2a / 255, 0x9d / 255, 0x8f / 255)

row(v) = reshape(Float32.(collect(v)), 1, :)
xfine = LinRange(-1, 1, 401)

# Encode the frames of `anim` with VP9, and save the last frame as poster
function encode(anim, name; fps=20)
    run(`ffmpeg -y -loglevel error -framerate $fps -i $(anim.dir)/%06d.png
         -c:v libvpx-vp9 -b:v 0 -crf 32 -row-mt 1 -pix_fmt yuv420p videos/$name.webm`)
    cp(joinpath(anim.dir, anim.frames[end]), "videos/$name.png"; force=true)
    println("videos/$name.webm: $(length(anim.frames)) frames")
end

# Iterations at which frames are recorded: dense at the beginning, when the network changes fast
frames(nsteps, nframes) = unique(round.(Int, exp.(LinRange(0, log(nsteps), nframes))))

# Train `model` with full-batch gradient steps, calling `frame(k)` at the iterations `ks`
function train_frames!(model, x, y, ks, frame; opt=Adam(1e-2))
    state = Flux.setup(opt, model)
    for k in 1:maximum(ks)
        grads = Flux.gradient(m -> Flux.mse(m(x), y), model)
        Flux.update!(state, model, grads[1])
        k in ks && frame(k)
    end
end

# ── 1. Learning the breakpoints: ReLU network on exp(-100x²) ─────────────────
if "breakpoints" in selected
    bump(x) = exp(-100x^2)
    m = 8
    xtrain = LinRange(-1, 1, 200)
    function relu_model(seed)
        Random.seed!(seed)
        model = Chain(Dense(1 => m, relu), Dense(m => 1))
        model[1].weight .= rand([-1f0, 1f0], m, 1)
        model[1].bias .= -model[1].weight[:, 1] .* Float32.(LinRange(-0.9, 0.9, m))
        return model
    end
    # Same choice of initialization as in figures.jl: the best of 20 random seeds
    best = argmin(1:20) do seed
        model = relu_model(seed)
        state = Flux.setup(Adam(5e-3), model)
        for k in 1:8000
            grads = Flux.gradient(m -> Flux.mse(m(row(xtrain)), row(bump.(xtrain))), model)
            Flux.update!(state, model, grads[1])
        end
        Flux.mse(model(row(xtrain)), row(bump.(xtrain)))
    end
    model = relu_model(best)
    nodes = LinRange(-1, 1, m + 1)                  # uniform piecewise linear interpolation
    anim = Animation()
    train_frames!(model, row(xtrain), row(bump.(xtrain)), frames(8000, 200), k -> begin
        breaks = sort(filter(b -> -1 < b < 1, -model[1].bias ./ model[1].weight[:, 1]))
        plot(xfine, bump.(xfine), c=accent, label="u", size=(1000, 620), legend=:topright,
             ylims=(-0.15, 1.15), xlims=(-1, 1), title="Iteration $k", left_margin=3Plots.mm)
        plot!(nodes, bump.(nodes), c=orange, marker=:circle, ms=6, msw=0, label="Uniform")
        plot!(xfine, vec(model(row(xfine))), c=hl, label="Network")
        scatter!(breaks, vec(model(row(breaks))), c=hl, ms=7, msw=0, label="Breakpoints")
        frame(anim)
    end; opt=Adam(5e-3))
    encode(anim, "breakpoints")
end

# ── 2. Runge function: network with 20 tanh neurons ──────────────────────────
if "runge" in selected
    runge(x) = 1 / (1 + 25x^2)
    xs = LinRange(-1, 1, 15)
    p = fit(xs, runge.(xs))                          # interpolating polynomial of degree 14
    Random.seed!(1)
    model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
    anim = Animation()
    train_frames!(model, row(xs), row(runge.(xs)), frames(5000, 200), k -> begin
        plot(xfine, runge.(xfine), c=accent, label="u", size=(1000, 620), legend=:topright,
             ylims=(-0.6, 1.3), xlims=(-1, 1), title="Iteration $k", left_margin=3Plots.mm)
        plot!(xfine, p.(xfine), c=hl, lw=2, label="Polynomial")   # clipped to the axes by GR
        plot!(xfine, vec(model(row(xfine))), c=green, label="Network")
        scatter!(xs, runge.(xs), c=:black, ms=6, label=nothing)
        frame(anim)
    end)
    encode(anim, "runge")
end

# ── Overfitting: large and small networks on 20 noisy samples of sin(πx) ────
if "overfitting" in selected
    smooth(x) = sin(π * x)
    Random.seed!(3)
    xn = sort(2rand(20) .- 1)
    yn = smooth.(xn) .+ 0.15randn(20)
    xtest = LinRange(-1, 1, 200)
    function network(sizes)
        Random.seed!(4)
        Chain([Dense(sizes[i] => sizes[i+1], i < length(sizes) - 1 ? tanh : identity)
               for i in 1:length(sizes)-1]...)
    end
    # As in figures.jl: 20 000 iterations for the large network, 3 000 for the small one
    large, small = network((1, 64, 64, 1)), network((1, 4, 1))
    states = Flux.setup(Adam(1e-2), large), Flux.setup(Adam(1e-2), small)
    loss(m) = Flux.mse(m(row(xn)), row(yn))
    test(m) = round(Flux.mse(m(row(xtest)), row(smooth.(xtest))), sigdigits=2)
    ks = frames(20000, 200)
    anim = Animation()
    for k in 1:20000
        Flux.update!(states[1], large, Flux.gradient(loss, large)[1])
        k <= 3000 && Flux.update!(states[2], small, Flux.gradient(loss, small)[1])
        k in ks || continue
        plot(xfine, smooth.(xfine), c=accent, ls=:dash, label="sin(πx)", size=(1000, 620),
             legend=:topleft, ylims=(-3.2, 2.2), yticks=-3:1:2, xlims=(-1, 1), left_margin=3Plots.mm,
             title="Iteration $k.  Test error: large $(test(large)), small $(test(small))")
        plot!(xfine, vec(large(row(xfine))), c=hl, label="Large (4 353 parameters)")
        plot!(xfine, vec(small(row(xfine))), c=green, label="Small (13 parameters)")
        scatter!(xn, yn, c=:black, ms=6, label=nothing)
        frame(anim)
    end
    encode(anim, "overfitting")
end

# ── 3. Two spirals: classification in 2D ─────────────────────────────────────
if "spirals" in selected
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
    grid = LinRange(-1.2, 1.2, 200)
    G = reduce(hcat, [Float32[x, y] for y in grid for x in grid])
    anim = Animation()
    train_frames!(model, X, Y, frames(3000, 200), k -> begin
        Z = reshape(model(G), length(grid), length(grid))'
        accuracy = round(Int, 100 * sum(sign.(model(X)) .== Y) / length(Y))
        heatmap(grid, grid, clamp.(Z, -1.5, 1.5), c=:coolwarm, colorbar=false, clims=(-1.5, 1.5),
                title="Iteration $k, accuracy $accuracy %")
        if minimum(Z) < 0 < maximum(Z)
            contour!(grid, grid, Z, levels=[0], c=:black, lw=2)
        end
        scatter!(X[1, :], X[2, :], c=[y > 0 ? hl : accent for y in vec(Y)], ms=4.5, msw=0.6, msc=:white,
                 label=nothing)
        plot!(aspect_ratio=:equal, axis=false, ticks=false, size=(700, 700), framestyle=:none,
              xlims=extrema(grid), ylims=extrema(grid))
        frame(anim)
    end)
    encode(anim, "spirals")
end

# ── 4. PINN for -Δu = f in (0, 1)², u = 0 on the boundary ───────────────────
if "pinn2d" in selected
    uexact(x, y) = sin(π * x) * sin(π * y)
    f(x, y) = 2π^2 * sin(π * x) * sin(π * y)
    Random.seed!(1)
    mp = 40
    θ = (W = 3randn(mp, 2), b = 2randn(mp), a = randn(mp) / mp, c = [0.0])
    N(θ, X) = vec(θ.a' * tanh.(θ.W * X .+ θ.b)) .+ θ.c[1]
    function ΔN(θ, X)
        t = tanh.(θ.W * X .+ θ.b)
        return vec((θ.a .* sum(abs2, θ.W, dims=2))' * (-2 .* t .* (1 .- t .^ 2)))
    end
    points(xs, ys) = reduce(hcat, [[x, y] for x in xs for y in ys])
    g = LinRange(0, 1, 22)[2:end-1]
    Xc = points(g, g)
    s = LinRange(0, 1, 21)
    B = hcat(points(s, [0, 1]), points([0, 1], s))
    fX = f.(Xc[1, :], Xc[2, :])
    pinn_loss(θ) = mean((-ΔN(θ, Xc) .- fX) .^ 2) + 100 * mean(N(θ, B) .^ 2)
    gf = LinRange(0, 1, 101)
    P = points(gf, gf)
    Uexact = [uexact(x, y) for y in gf, x in gf]
    state = Flux.setup(Adam(1e-2), θ)
    ks = frames(20000, 200)
    losses = Float64[]
    anim = Animation()
    for k in 1:20000
        l, grads = Flux.withgradient(pinn_loss, θ)
        Flux.update!(state, θ, grads[1])
        push!(losses, l)
        k in ks || continue
        U = reshape(N(θ, P), length(gf), length(gf))'
        err = maximum(abs, U - Uexact)
        p1 = heatmap(gf, gf, clamp.(U, -0.1, 1.1), c=:viridis, clims=(-0.1, 1.1), aspect_ratio=:equal,
                     xlims=(0, 1), ylims=(0, 1), xticks=0:0.5:1, yticks=0:0.5:1,
                     title="Network, iteration $k")
        p2 = plot(1:k, losses, xscale=:log10, yscale=:log10, c=accent, lw=2, label=nothing,
                  xlims=(1, 20000), ylims=(1e-4, 1e4), xlabel="Iteration", yticks=10.0 .^ (-4:2:4),
                  title="Loss, max error $(round(err, sigdigits=2))")
        plot(p1, p2, layout=(1, 2), size=(1300, 580), margin=6Plots.mm, bottom_margin=10Plots.mm)
        frame(anim)
    end
    encode(anim, "pinn2d")
end
