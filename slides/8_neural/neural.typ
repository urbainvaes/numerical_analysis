// Neural networks: an interpolation viewpoint — lecture for undergraduates (about 75 min).
// Compile with: typst compile neural.typ
// The figures that require training a network read data/*.csv, written by `julia figures.jl`.
// Timing for each part is given in the comments above each section.

#import "@preview/cetz:0.4.2"
#import "@preview/cetz-plot:0.1.3": plot
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge

#let accent = rgb("#1f5f8b")
#let soft = accent.lighten(88%)
#let hl-color = rgb("#d1495b")
#let orange = rgb("#e9a23b")
#let green = rgb("#2a9d8f")

#set page(
  paper: "presentation-16-9",
  margin: (x: 1.6cm, top: 1.3cm, bottom: 1.3cm),
  footer: context {
    set text(size: 12pt, fill: luma(130))
    [Neural networks: an interpolation viewpoint #h(1fr) #counter(page).display()]
  },
)
#set text(size: 22pt)
#set par(justify: false)
#set list(spacing: 0.7em)
#set enum(spacing: 0.7em)
#show raw: set text(size: 0.85em)
#show heading.where(level: 1): it => block(below: 0.9em, text(fill: accent, size: 30pt, weight: "bold", it.body))

#let slide(title, body) = {
  pagebreak(weak: true)
  heading(level: 1, title)
  body
}

#let mat(x) = math.upright(math.sans(x))   // matrices, as in the lecture notes
#let comp = math.class("binary", sym.circle.small)   // composition
#let callout(body) = block(fill: soft, inset: 14pt, radius: 6pt, width: 100%, body)
#let hl(x) = text(fill: hl-color, weight: "bold", x)
#let note(x) = text(size: 16pt, fill: luma(110), x)

// --- Plots -----------------------------------------------------------------
#let relu(x) = calc.max(0, x)
#let sigmoid(x) = 1 / (1 + calc.exp(-x))
#let data(name) = csv("data/" + name).map(r => r.map(float))
#let column(rows, j) = rows.map(r => (r.at(0), r.at(j)))
#let line-style(color, thickness: 2pt, dash: none) = (stroke: (paint: color, thickness: thickness, dash: dash))

#let fig(size: (12, 6.5), ..options, body) = {
  set text(size: 15pt)
  cetz.canvas({
    cetz.draw.set-style(legend: (stroke: none, fill: white.transparentize(15%), padding: 0.2))
    plot.plot(size: size, axis-style: "left", legend: "inner-north-east", ..options, body)
  })
}

// --- A one-hidden-layer network ---------------------------------------------
#let network(m: 4, hidden: $sigma$, output: $N(x)$) = {
  set text(size: 18pt)
  let mid = (m - 1) / 2
  diagram(
    spacing: (3cm, 0.45cm), node-stroke: 1pt + accent, node-fill: soft,
    node((0, mid), $x$, shape: circle, width: 1.1cm),
    ..range(m).map(j => node((1, j), hidden, shape: circle, width: 1.1cm)),
    node((2, mid), output, shape: rect, inset: 8pt),
    ..range(m).map(j => edge((0, mid), (1, j), "-|>", stroke: 0.8pt + luma(90))),
    ..range(m).map(j => edge((1, j), (2, mid), "-|>", stroke: 0.8pt + luma(90))),
  )
}

// =========================================================================
// Title
// =========================================================================
#{
  set page(footer: none)
  align(center + horizon)[
    #text(size: 42pt, weight: "bold", fill: accent)[Neural networks]
    #v(0.2em)
    #text(size: 24pt)[An interpolation viewpoint]
    #v(0.8em)
    #network(m: 5)
    #v(0.6em)
    #text(size: 18pt, fill: luma(110))[Numerical Analysis · Urbain Vaes]
  ]
}

// =========================================================================
// 0. Hook — 3 min
// =========================================================================
#slide[What is a neural network?][
  Neural networks recognize faces, translate texts, play chess, write essays...

  #v(0.4em)
  But mathematically, a neural network is simply a *function*
  $ x quad |-> quad N_theta (x) $
  depending on *parameters* $theta$, which are adjusted to fit data.

  #v(1fr)
  #callout[
    *Today:* building and training a neural network is an *approximation problem*.
    You already know most of the ingredients!
  ]
]

// =========================================================================
// 1. Reminder: approximation with a fixed basis — 10 min
// =========================================================================
#slide[Reminder: approximating a function][
  Given data $(x_0, u_0), dots, (x_n, u_n)$, we look for
  $ hat(u)(x) = sum_(j=0)^m alpha_j phi_j (x), $
  where the basis functions $phi_0, dots, phi_m$ are *chosen in advance*.

  - $m = n$: *interpolation*, $hat(u)(x_i) = u_i$ for all $i$.
  - $m < n$: *least squares*, minimize $J(alpha) = sum_(i=0)^n (hat(u)(x_i) - u_i)^2$.

  #v(1fr)
  #callout[
    $hat(u)$ is *linear* in $alpha$, so $alpha$ solves a *linear system*
    (the normal equations): in Julia, `α = A \ b`.
  ]
]

#slide[The choice of basis matters][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Polynomial interpolation of the Runge function $u(x) = 1 / (1 + 25 x^2)$
      at 15 equally spaced points:

      #v(0.3em)
      large oscillations near the edges: the *Runge phenomenon*.

      #v(0.5em)
      #note[Remedies seen in class: Chebyshev nodes, or piecewise interpolation.]
    ],
    {
      let r = data("runge.csv")
      fig(size: (12, 7.5), x-tick-step: 0.5, y-tick-step: 0.5, y-min: -0.6, y-max: 1.3, {
        plot.add(column(r, 1), style: line-style(accent), label: [$u$])
        plot.add(column(r, 2).filter(p => calc.abs(p.at(1)) < 1.3), style: line-style(hl-color), label: [Polynomial])
        plot.add(data("runge_data.csv").map(r => (r.at(0), r.at(1))), mark: "o", mark-size: 0.18,
                 style: (stroke: none), mark-style: (fill: black, stroke: none))
      })
    },
  )
]

#slide[Piecewise linear interpolation][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Join the data points by *straight lines*.

      #v(0.3em)
      In terms of *hat functions*:
      $ hat(u)(x) = sum_(j=0)^n u_j phi_j (x). $

      #v(0.3em)
      Error $<= C h^2$: it converges for every smooth $u$, but slowly.
    ],
    {
      let nodes = range(9).map(j => -1 + j / 4)
      let hat(j, x) = calc.max(0, 1 - calc.abs(x - nodes.at(j)) * 4)
      fig(size: (12, 7.5), x-tick-step: 0.5, y-tick-step: 0.5, y-min: -0.1, y-max: 1.15, legend: none, {
        plot.add(domain: (-1, 1), samples: 200, x => 1 / (1 + 25 * x * x), style: line-style(accent))
        plot.add(nodes.map(x => (x, 1 / (1 + 25 * x * x))), style: line-style(orange), mark: "o",
                 mark-size: 0.18, mark-style: (fill: black, stroke: none))
        for j in (3, 4, 5) {
          plot.add(domain: (-1, 1), sample-at: nodes, samples: 2, x => 0.35 * hat(j, x),
                   style: line-style(luma(120), thickness: 1.2pt, dash: "dashed"))
        }
      })
    },
  )
]

// =========================================================================
// 2. From hat functions to neural networks — 15 min
// =========================================================================
#slide[A new building block: the ReLU function][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      The *rectified linear unit*:
      $ sigma(x) = max(0, x). $

      A hat function is a combination of *three* shifted ReLUs!
    ],
    fig(size: (11, 6), x-tick-step: 1, y-tick-step: 1, y-min: -2.2, y-max: 2.2, x-min: -1.5, x-max: 2.5, {
      plot.add(domain: (-1.5, 2.5), sample-at: (-1, 0, 1), samples: 2, x => relu(x + 1),
               style: line-style(green, thickness: 1.5pt, dash: "dashed"), label: [$sigma(x+1)$])
      plot.add(domain: (-1.5, 2.5), sample-at: (-1, 0, 1), samples: 2, x => -2 * relu(x),
               style: line-style(orange, thickness: 1.5pt, dash: "dashed"), label: [$-2 sigma(x)$])
      plot.add(domain: (-1.5, 2.5), sample-at: (-1, 0, 1), samples: 2, x => relu(x - 1),
               style: line-style(luma(110), thickness: 1.5pt, dash: "dashed"), label: [$sigma(x-1)$])
      plot.add(domain: (-1.5, 2.5), sample-at: (-1, 0, 1), samples: 2,
               x => relu(x + 1) - 2 * relu(x) + relu(x - 1), style: line-style(hl-color, thickness: 3pt), label: [Sum])
    }),
  )
  #callout[
    $ phi_j (x) = 1/h (sigma(x - x_(j-1)) - 2 sigma(x - x_j) + sigma(x - x_(j+1))) $
  ]
]

#slide[Piecewise linear functions are sums of ReLUs][
  Any continuous piecewise linear function with breakpoints $x_0 < x_1 < dots < x_(n-1)$
  can be written, for $x >= x_0$,
  $ hat(u)(x) = c + sum_(j=0)^(n-1) a_j sigma(x - x_j), $
  where $a_j$ is the *change of slope* at $x_j$.

  #v(1fr)
  #callout[
    Piecewise linear interpolation $=$ a combination of ReLUs with *fixed* breakpoints $x_j$.
    #h(0.3em) Only the coefficients $a_j$ and $c$ are computed (a linear system).
  ]
]

#slide[A neural network: learn the breakpoints too][
  #grid(
    columns: (1fr, auto), column-gutter: 1cm, align: horizon,
    [
      A network with *one hidden layer* of width $m$:
      $ N_theta (x) = c + sum_(j=1)^m a_j sigma(w_j x + b_j). $

      - Breakpoints at $x = -b_j \/ w_j$: they are *learned*.
      - Parameters: $theta = (w_j, b_j, a_j, c)$, in total $3m + 1$.
      - Each $sigma(w_j x + b_j)$ is a *neuron*.
    ],
    network(),
  )
]

#slide[Fixed basis vs neural network][
  #align(center, {
    set text(size: 20pt)
    table(
      columns: 3, inset: 12pt, align: (left, center, center), stroke: 0.5pt + luma(180),
      fill: (x, y) => if y == 0 { soft },
      [], [*Interpolation / least squares*], [*Neural network*],
      [Basis], [chosen in advance], [learned from the data],
      [Unknowns], [coefficients $alpha_j$], [$a_j$, $c$, and $w_j$, $b_j$],
      [Problem], [linear], [nonlinear],
      [Method], [`A \ b`], [iterative (gradient descent)],
    )
  })

  #v(1fr)
  #callout[A neural network is an approximation in a *basis adapted to the function*.]
]

#slide[Why learn the breakpoints?][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Approximate $u(x) = e^(-100 x^2)$ with *8 linear pieces*.

      - #text(fill: orange)[*Uniform*] breakpoints: the bump is missed. \ Maximum error: 0.30.
      - #text(fill: hl-color)[*Network*] with 8 neurons: the breakpoints move to the bump. \ Maximum error: 0.03.
    ],
    {
      let b = data("breakpoints.csv")
      fig(size: (12.5, 7.5), x-tick-step: 0.5, y-tick-step: 0.5, y-min: -0.15, y-max: 1.15, {
        plot.add(column(b, 1), style: line-style(accent, thickness: 1.5pt), label: [$u$])
        plot.add(column(b, 2), style: line-style(orange), label: [Uniform])
        plot.add(column(b, 3), style: line-style(hl-color), label: [Network])
        plot.add(data("breakpoints_uniform.csv").map(r => (r.at(0), r.at(1))), mark: "o", mark-size: 0.16,
                 style: (stroke: none), mark-style: (fill: orange, stroke: none))
        plot.add(data("breakpoints_nodes.csv").map(r => (r.at(0), r.at(1))), mark: "o", mark-size: 0.16,
                 style: (stroke: none), mark-style: (fill: hl-color, stroke: none))
      })
    },
  )
]

#slide[Universal approximation][
  #callout[
    *Theorem (informal).* For any continuous function $u$ on $[a, b]$ and any $epsilon > 0$,
    there is a network with one hidden layer such that
    $ max_(x in [a, b]) abs(u(x) - N_theta (x)) <= epsilon. $
  ]

  #v(0.4em)
  *Proof idea:* piecewise linear interpolation converges as $h -> 0$,
  and it is a ReLU network.

  #v(1fr)
  #note[Also true for other activation functions $sigma$ (Cybenko 1989, Hornik 1991).
  The theorem says nothing about *how many* neurons are needed, or how to *find* $theta$.]
]

#slide[Other activation functions][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Any nonlinear function $sigma$ can be used:

      - #text(fill: hl-color)[ReLU] $max(0, x)$: piecewise linear;
      - #text(fill: accent)[$tanh(x)$]: smooth;
      - #text(fill: green)[Sigmoid] $1 / (1 + e^(-x))$.

      #v(0.3em)
      With a smooth $sigma$, the network is a *smooth* function.
    ],
    fig(size: (11, 7), x-tick-step: 2, y-tick-step: 1, y-min: -1.5, y-max: 3, {
      plot.add(domain: (-4, 3), sample-at: (0,), samples: 2, relu, style: line-style(hl-color), label: [ReLU])
      plot.add(domain: (-4, 3), samples: 100, x => calc.tanh(x), style: line-style(accent), label: [$tanh$])
      plot.add(domain: (-4, 3), samples: 100, sigmoid, style: line-style(green), label: [Sigmoid])
    }),
  )
]

// =========================================================================
// 3. Training — 15 min
// =========================================================================
#slide[Training a network][
  Given data $(x_i, u_i)_(1 <= i <= n)$, minimize the *mean squared error*
  $ J(theta) = 1/n sum_(i=1)^n (N_theta (x_i) - u_i)^2. $

  - If the breakpoints are fixed: least squares, a *linear* system.
  - If they are learned: $J$ is *not* quadratic in $theta$, no formula for the minimizer.

  #v(1fr)
  #callout[
    *Steepest descent* (or *gradient descent*): start from a random $theta_0$, and iterate
    $ theta_(k+1) = theta_k - lambda nabla J(theta_k). $
    The step $lambda$ is called the *learning rate*.
  ]
]

#slide[A familiar iteration][
  When $J(theta) = 1/2 theta^T mat(A) theta - b^T theta$ is quadratic, with $mat(A)$ symmetric positive definite:
  $ theta_(k+1) = theta_k - lambda (mat(A) theta_k - b) $
  is *Richardson's iteration* for $mat(A) theta = b$, which converges if and only if
  $ 0 < lambda < 2 / mu_max, wide mu_max = "largest eigenvalue of" mat(A). $

  #v(1fr)
  #callout[
    Close to a minimizer, $J$ is approximately quadratic:
    the learning rate must not be *too large*... nor too small.
  ]
]

#slide[Choosing the learning rate][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Gradient descent, Runge example: loss over 2000 iterations.

      - Small $lambda$: slow.
      - Larger $lambda$: faster, but with spikes...
      - Too large ($lambda = 0.7$): divergence!

      #note[In practice, methods such as *Adam* adapt the step automatically.]
    ],
    {
      let l = data("learning_rate.csv")
      let colors = (green, accent, orange, hl-color)
      let rates = ("0.05", "0.2", "0.5", "0.7")
      fig(size: (12.5, 7.5), x-label: none, y-label: [$J(theta_k)$],
          x-tick-step: 500, y-tick-step: 1, y-format: y => $10^#int(y)$, y-min: -3, y-max: 1, {
        for j in range(4) {
          plot.add(l.filter(r => calc.rem(int(r.at(0)), 5) == 0)
                    .map(r => (r.at(0), calc.log(calc.max(r.at(j + 1), 1e-3), base: 10))),
                   style: line-style(colors.at(j)), label: [$lambda = #rates.at(j)$])
        }
      })
    },
  )
]

#slide[Computing the gradient][
  Large networks have *billions* of parameters. How to compute $nabla J(theta)$?

  - By hand: error-prone.
  - Finite differences or dual numbers: one evaluation of $J$ *per parameter*. Far too slow!

  #v(0.4em)
  *Backpropagation:* apply the chain rule *backwards*, from the output to the input.
  The full gradient costs about as much as *a few evaluations* of $J$.

  #v(1fr)
  #callout[Libraries do this automatically (*automatic differentiation*): in Julia, the package *Flux*.]
]

#slide[Neural networks in Julia with Flux][
  #grid(
    columns: (1.25fr, 1fr), column-gutter: 0.8cm, align: horizon,
    {
      set text(size: 17pt)
      ```julia
      using Flux

      x = reshape(xs, 1, :)    # data as 1 × n matrices
      u = reshape(us, 1, :)

      model = Chain(Dense(1 => 20, tanh), Dense(20 => 1))
      loss(m) = Flux.mse(m(x), u)   # mean squared error

      state = Flux.setup(Adam(0.01), model)
      for k in 1:5000
          g = Flux.gradient(loss, model)[1]
          Flux.update!(state, model, g)
      end
      model(x)                 # evaluate the network
      ```
    },
    [
      - `Dense(1 => 20, tanh)`: \ $x |-> tanh(w x + b)$, \ with $w, b in RR^20$.
      - `Chain`: composition.
      - `Flux.gradient`: backpropagation.
      - `Adam`: gradient descent with adaptive steps.
    ],
  )
]

#slide[Back to the Runge function][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      Same 15 data points:

      - #text(fill: hl-color)[*polynomial*] of degree 14;
      - #text(fill: green)[*network*] with 20 $tanh$ neurons.

      #v(0.3em)
      No Runge phenomenon: the basis adapts to the data.

      #v(0.3em)
      #note[But the network has 61 parameters for 15 data points!]
    ],
    {
      let r = data("runge.csv")
      fig(size: (12, 7.5), x-tick-step: 0.5, y-tick-step: 0.5, y-min: -0.6, y-max: 1.3, {
        plot.add(column(r, 1), style: line-style(accent, thickness: 1.5pt), label: [$u$])
        plot.add(column(r, 2).filter(p => calc.abs(p.at(1)) < 1.3), style: line-style(hl-color), label: [Polynomial])
        plot.add(column(r, 3), style: line-style(green, thickness: 2.5pt), label: [Network])
        plot.add(data("runge_data.csv").map(r => (r.at(0), r.at(1))), mark: "o", mark-size: 0.18,
                 style: (stroke: none), mark-style: (fill: black, stroke: none))
      })
    },
  )
]

// =========================================================================
// 4. Interpolation vs approximation: overfitting — 8 min
// =========================================================================
#slide[Too many parameters: overfitting][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      20 *noisy* samples of $sin(pi x)$.

      - #text(fill: hl-color)[*Large network*] (4 353 parameters): fits the noise, the error between the points is large.
      - #text(fill: green)[*Small network*] (13 parameters): smoother, better *between* the points.
    ],
    {
      let o = data("overfitting.csv")
      fig(size: (12.5, 7.5), x-tick-step: 0.5, y-tick-step: 0.5, y-min: -1.6, y-max: 1.6, legend: "inner-north-west", {
        plot.add(column(o, 1), style: line-style(accent, thickness: 1.5pt, dash: "dashed"), label: [$sin(pi x)$])
        plot.add(column(o, 2), style: line-style(hl-color), label: [Large])
        plot.add(column(o, 3), style: line-style(green), label: [Small])
        plot.add(data("overfitting_data.csv").map(r => (r.at(0), r.at(1))), mark: "o", mark-size: 0.18,
                 style: (stroke: none), mark-style: (fill: black, stroke: none))
      })
    },
  )
]

#slide[Interpolation vs approximation, again][
  The same dilemma as with polynomials:

  - *Interpolating* noisy data is a bad idea (compare: high-degree polynomials).
  - With fewer parameters (least squares), the approximation is better *between* the data points.

  #v(0.4em)
  In practice, keep some data aside (the *test set*), and check the error there.

  #v(1fr)
  #callout[A good network is judged on *new* data, not on the training data.]
]

// =========================================================================
// 5. Deep networks and higher dimensions — 12 min
// =========================================================================
#let tent(x) = 2 * relu(x) - 4 * relu(x - 0.5)
#let compose(k, x) = if k == 0 { x } else { tent(compose(k - 1, x)) }

#slide[Going deep: composing layers][
  #grid(
    columns: (1fr, auto), column-gutter: 0.8cm, align: horizon,
    [
      A *deep* network composes layers:
      $ N = f_L comp dots.c comp f_2 comp f_1. $

      The "tent" $g(x) = 2 sigma(x) - 4 sigma(x - 1/2)$ uses 2 neurons.

      $g comp g comp dots.c comp g$ ($k$ times) has $2^k$ linear pieces with only $2k$ neurons!

      #note[With one hidden layer, $2^k - 1$ neurons would be needed.]
    ],
    fig(size: (11, 7), x-tick-step: 0.5, y-tick-step: 0.5, y-min: 0, y-max: 1.45, legend: "inner-north", {
      for (k, color) in ((1, accent), (2, orange), (4, hl-color)) {
        plot.add(range(int(calc.pow(2, k + 1)) + 1).map(j => j / calc.pow(2, k + 1)).map(x => (x, compose(k, x))),
                 style: line-style(color, thickness: if k == 4 { 1.5pt } else { 2.5pt }), label: [$k = #k$])
      }
    }),
  )
]

#slide[Functions of several variables][
  Interpolation on a grid with 10 points per direction, in dimension $d$: $10^d$ points.

  #align(center, table(
    columns: 4, inset: 10pt, align: center, stroke: 0.5pt + luma(180),
    [*Dimension* $d$], [1], [3], [$28 times 28 = 784$ (a small image)],
    [*Grid points*], [10], [1 000], [$10^784$],
  ))

  This is the *curse of dimensionality*.
  Neurons $sigma(w dot x + b)$, with $w, x in RR^d$, are not tied to a grid:
  networks are used successfully in very high dimension.

  #v(1fr)
  #note[Why they work so well in high dimension is still an active research question!]
]

#slide[Example: classifying points in the plane][
  #grid(
    columns: (1fr, auto), column-gutter: 1cm, align: horizon,
    [
      Points of two intertwined spirals, labelled $+1$ and $-1$.

      #v(0.3em)
      Train a network $N_theta colon RR^2 -> RR$ with 2 hidden layers of 32 neurons,
      to fit the labels.

      #v(0.3em)
      Prediction: the *sign* of $N_theta (x)$.
      The black curve, where $N_theta = 0$, separates the two classes.
    ],
    image("data/spirals.png", height: 11cm),
  )
]

// =========================================================================
// Wrap-up — 5 min
// =========================================================================
#slide[What we learned][
  + A neural network is an *approximation with a learned basis*.
  + ReLU networks contain *piecewise linear interpolation*.
  + Training $=$ *nonlinear least squares*, solved by *gradient descent*.
  + Gradients are computed by *backpropagation* (automatic differentiation).
  + Same pitfalls as polynomials: too many parameters *overfit* noisy data.

  #v(1fr)
  #align(center, text(size: 26pt, fill: accent, weight: "bold")[Lab: train your own networks with Flux!])
]

#slide[To go further][
  - *Play* with a network in your browser: \
    #link("https://playground.tensorflow.org", text(fill: accent, raw("https://playground.tensorflow.org")))
  - *3Blue1Brown*, "But what is a neural network?": \
    #link("https://www.youtube.com/watch?v=aircAruvnKk", text(fill: accent, raw("https://www.youtube.com/watch?v=aircAruvnKk")))
  - *Flux* documentation: #link("https://fluxml.ai", text(fill: accent, raw("https://fluxml.ai")))

  #v(1fr)
  #note[Questions for later: why does gradient descent find good parameters, although $J$ is not convex?
  Why do huge networks not always overfit? Nobody fully knows yet!]
]
