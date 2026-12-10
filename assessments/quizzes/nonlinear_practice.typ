// Practice quiz on nonlinear equations (beginning of the chapter), with the same template as linear_graded4.typ.
// Compile with `typst compile nonlinear_practice.typ build/nonlinear_practice.pdf`,
// and the version with solutions with
// `typst compile --input solutions=true nonlinear_practice.typ build/nonlinear_practice_solutions.pdf`.
// Fonts: Latin Modern Roman/Math, Fira Sans, Fira Mono (system fonts, see notes/README.md).

#import "@preview/codly:1.3.0": *
#import "@preview/codly-languages:0.1.10": *
#import "@preview/fontawesome:0.6.0": fa-icon

// ─── Colors and fonts ─────────────────────────────────────────────────────────
#let violet = rgb("#57068c")       // NYU violet
#let light-violet = rgb("#eee6f3")
#let rule-gray = luma(170)
#let sans = "Fira Sans"
#let green = rgb("#2e7d4f")
#let light-green = rgb("#e9f5ee")

// Version with solutions: `--input solutions=true`
#let solutions = sys.inputs.at("solutions", default: "false") == "true"

// ─── Math macros (as in notes/template.typ) ───────────────────────────────────
#let vect(x) = math.bold(x)
#let mat(x) = math.upright(math.sans(x))
#let real = math.upright(math.bold("R"))
#let ip(..args) = $lr(chevron.l #args.pos().join($,$) chevron.r)$

// ─── Exercise heading, as in the midterm ─────────────────────────────────────
#let marks-badge(n) = box(
  fill: violet, radius: 0.7em, inset: (x: 0.6em, y: 0.25em),
  text(font: sans, size: 0.8em, weight: "bold", fill: white)[#n marks],
)
#let question(topic, marks, body) = {
  block(
    width: 100%, inset: (left: 0.8em, y: 0.45em), below: 1.1em,
    stroke: (left: 3pt + violet), fill: light-violet,
    grid(
      columns: (1fr, auto), align: horizon,
      text(font: sans, size: 1.05em)[
        #text(fill: violet)[#fa-icon("gears", solid: true)]
        #h(0.3em)
        *True or false?* #h(0.4em) #text(fill: luma(35%))[#topic]
      ],
      pad(right: 0.6em, marks-badge(marks)),
    ),
  )
  body
}

// ─── Solutions ───────────────────────────────────────────────────────────────
// Shown only in the version with solutions
#let solution(body) = if solutions {
  block(
    width: 100%, above: 0.8em, below: 1.2em, inset: 0.8em, radius: 3pt,
    stroke: (left: 3pt + green), fill: light-green,
    [#text(font: sans, weight: "bold", fill: green)[Solution.] #body],
  )
}

// ─── Answer spaces ───────────────────────────────────────────────────────────
// Optional `body`: content shown at the top of the box, e.g. starter code
// and `bottom`: content pinned to the bottom of the box, e.g. the `end` of a function.
// In the version with solutions, the box is replaced by `solution`, if given.
#let answer(height, label: "Justification", body: none, bottom: none, solution: none) = {
  if solutions and solution != none {
    std.block(
      width: 100%, above: 0.8em, below: 1.2em, inset: 0.8em, radius: 3pt,
      stroke: (left: 3pt + green), fill: light-green,
      [#text(font: sans, weight: "bold", fill: green)[Solution.] #solution],
    )
  } else {
    block(
      width: 100%, height: height, above: 0.8em, below: 1.2em,
      stroke: 0.5pt + rule-gray, radius: 3pt, inset: 0.5em,
      {
        if label != none { text(font: sans, size: 0.75em, fill: luma(45%), style: "italic", label) }
        if body != none { no-codly(body) }
        if bottom != none { v(1fr); no-codly(bottom) }
      },
    )
  }
}
#let check = box(width: 0.8em, height: 0.8em, stroke: 0.6pt + black, baseline: 0.05em)
#let checked = box(width: 0.8em, height: 0.8em, stroke: 0.6pt + black, fill: green, baseline: 0.05em)
// Answer grid for true/false questions.
// `answers`: the correct answers (true/false), ticked in the version with solutions.
#let answer-grid(labels, answers: none) = align(center, table(
  columns: (auto,) + (2em,) * labels.len(),
  align: center + horizon,
  inset: (x: 0.4em, y: 0.55em),
  stroke: 0.5pt + rule-gray,
  fill: (x, y) => if y == 0 { light-violet },
  table.header(text(font: sans, weight: "bold", fill: violet)[Answer grid], ..labels.map(l => text(font: sans, weight: "bold")[#l])),
  text(font: sans)[True], ..labels.enumerate().map(((i, _)) => if solutions and answers != none and answers.at(i) { checked } else { check }),
  text(font: sans)[False], ..labels.enumerate().map(((i, _)) => if solutions and answers != none and not answers.at(i) { checked } else { check }),
))
#let topic(name) = text(font: sans, weight: "bold", fill: violet)[#name.]
// Numbered display equation, for equations that are referenced
#let numbered(body) = math.equation(block: true, numbering: "(1)", body)

// ─── Document setup ──────────────────────────────────────────────────────────
#set document(title: "Numerical Analysis: Practice quiz, Nonlinear equations" + if solutions { " (solutions)" }, author: "Urbain Vaes")
#set text(font: "Latin Modern Roman", size: 11pt, lang: "en")
#show math.equation: set text(font: "Latin Modern Math")
#set par(justify: true, leading: 0.7em, spacing: 1.1em)
#set enum(numbering: n => text(font: sans, weight: "bold", fill: violet)[#n.], spacing: 1.1em)
#set list(marker: text(fill: violet)[▸], spacing: 1.3em)
#set raw(lang: "julia")
#show raw: set text(font: "Fira Mono", size: 0.9em)
// References to equations displayed as "(1)", in violet
#show ref: it => {
  let el = it.element
  if el != none and el.func() == math.equation {
    link(el.location(), text(fill: violet, numbering(el.numbering, ..counter(math.equation).at(el.location()))))
  } else { it }
}
#show: codly-init
#codly(
  languages: codly-languages,
  display-name: false,
  display-icon: false,
  zebra-fill: none,
  stroke: 0.5pt + rule-gray,
  number-format: none,
  inset: 0.2em,
)

#set page(
  paper: "a4",
  margin: (x: 2cm, top: 1.5cm, bottom: 1.3cm),
)

// ─── Header ──────────────────────────────────────────────────────────────────
#grid(
  columns: (auto, auto, 1fr), column-gutter: 0.9em, align: horizon,
  image("nyu_paris_logo.jpg", height: 0.75cm),
  text(font: sans, size: 1.25em, fill: violet)[Practice quiz --- Nonlinear equations#if solutions [ (solutions)]],
  text(font: sans, weight: "bold")[Name:],
)
#v(0.3em)


// ─── Questions ───────────────────────────────────────────────────────────────
#question("Nonlinear equations", 15)[
  True or false? Answer in the grid below.
  Unless stated otherwise, $f: real -> real$ is a function,
  and we look for a solution of the equation $f(x) = 0$.
  #if solutions [_Questions 1--15: 1 mark for a correct answer, 0 otherwise._]

  #answer-grid(
    range(1, 16).map(str),
    answers: (true, false, true, true, false, true, true, true, false, false, false, true, false, false, true),
  )

  + #topic[Bisection]
    Consider the following implementation of the bisection method:
    ```julia
    function bisection(f, a, b, ε = 1e-10)
        @assert f(a) * f(b) ≤ 0
        while abs(b - a) ≥ ε
            x = (a + b) / 2
            a, b = f(a) * f(x) ≤ 0 ? [a, x] : [x, b]
        end
        return (a + b) / 2
    end
    ```
    If $f$ is continuous and $f(0) f(1) < 0$, then `bisection(f, 0, 1)` performs fewer than 40 iterations of the `while` loop.
    #solution[
      *True.* After $i$ iterations, $abs(b - a) = 2^(-i)$,
      and $2^(-34) approx 5.8 times 10^(-11) < 10^(-10) <= 2^(-33)$,
      so the loop stops after 34 iterations.
    ]

  + #topic[Bisection]
    If $f$ is continuous and has several roots in $[a, b]$, with $f(a) f(b) < 0$,
    then `bisection(f, a, b)` returns an approximation of the root closest to the midpoint $(a + b) \/ 2$.
    #solution[
      *False.* Let $f(x) = (x + 0.9)(x - 0.6)(x - 1.9)$, with $a = -1$ and $b = 2$.
      The root closest to the midpoint $0.5$ is~$0.6$.
      But $f(-1) < 0$ and $f(0.5) > 0$, so the first iteration keeps the interval $[-1, 0.5]$,
      which contains only the root~$-0.9$, and the method converges to~$-0.9$.
    ]

  + #topic[Bisection]
    If $f(a) f(b) < 0$ but $f$ is not continuous,
    then the endpoints $a_i$ and~$b_i$ of the intervals of the bisection method still converge to a common limit~$x_*$,
    but $f(x_*)$ is not necessarily zero.
    #solution[
      *True.* The sequence $(a_i)$ is nondecreasing, $(b_i)$ is nonincreasing, both are bounded,
      and $abs(b_i - a_i) = 2^(-i) abs(b - a) -> 0$, so they converge to a common limit.
      But, for example, if $f(x) = -1$ for $x < 1\/3$ and $f(x) = 1$ for $x >= 1\/3$,
      then the method on $[0, 1]$ converges to $x_* = 1\/3$, and $f$ has no root.
    ]

  + #topic[Convergence speed]
    The sequence $x_k = 2^(-k)$ converges linearly to~$0$.
    #solution[
      *True.* The ratio $abs(x_(k+1)) \/ abs(x_k) = 1\/2$ converges to $1\/2 in (0, 1)$.
    ]

  + #topic[Convergence speed]
    The sequence $x_k = 1 \/ k$ converges linearly to~$0$.
    #solution[
      *False.* The ratio $abs(x_(k+1)) \/ abs(x_k) = k \/ (k + 1)$ converges to~$1$, which is not in $(0, 1)$:
      the convergence is sublinear.
    ]

  + #topic[Convergence speed]
    The sequence $x_k = 2^(-2^k)$ converges quadratically to~$0$.
    #solution[
      *True.* It holds that $x_(k+1) = 2^(-2^(k+1)) = x_k^2$, so $abs(x_(k+1)) \/ abs(x_k)^2 = 1 in (0, infinity)$.
    ]

  + #topic[Convergence speed]
    If a sequence converges with order~$q$, for some $q > 1$, then it converges superlinearly.
    #solution[
      *True.* If $norm(vect(x)_(k+1) - vect(x)_*) \/ norm(vect(x)_k - vect(x)_*)^q -> C in (0, infinity)$, then
      $ norm(vect(x)_(k+1) - vect(x)_*) / norm(vect(x)_k - vect(x)_*)
        = norm(vect(x)_(k+1) - vect(x)_*) / norm(vect(x)_k - vect(x)_*)^q norm(vect(x)_k - vect(x)_*)^(q-1)
        -> C times 0 = 0, $
      since $vect(x)_k -> vect(x)_*$ and $q - 1 > 0$.
      The converse is false: $x_k = 1 \/ k!$ converges superlinearly to~$0$,
      but $x_(k+1) \/ x_k^q = (k!)^(q-1) \/ (k + 1) -> infinity$ for every $q > 1$.
    ]

  + #topic[Dual numbers]
    Consider the following Julia code, where `D(a, b)` represents the dual number $a + b epsilon$:
    ```julia
    struct D
        a::Float64
        b::Float64
    end
    Base.:+(x::D, y::D) = D(x.a + y.a, x.b + y.b)
    Base.:*(x::D, y::D) = D(x.a * y.a, x.a * y.b + x.b * y.a)
    f(x) = x * x * x + x
    f(D(2, 1))
    ```
    The output is `D(10.0, 13.0)`.
    #solution[
      *True.* With $f(x) = x^3 + x$, it holds that $f(2 + epsilon) = f(2) + f'(2) epsilon$,
      with $f(2) = 10$ and $f'(2) = 3 times 2^2 + 1 = 13$.
      One can also check directly:
      `x * x` is `D(4, 4)`, then `x * x * x` is `D(8, 12)`, and adding `x` gives `D(10, 13)`.
    ]

  + #topic[Dual numbers]
    It holds that $(2 + epsilon)^(-1) = 1\/2 + epsilon \/ 4$.
    #solution[
      *False.* It holds that $(2 + epsilon)(1\/2 - epsilon\/4) = 1 - epsilon\/2 + epsilon\/2 - epsilon^2\/4 = 1$,
      so $(2 + epsilon)^(-1) = 1\/2 - epsilon\/4$.
      This agrees with the derivative of $x |-> 1\/x$ at $x = 2$, which is $-1\/4$.
    ]

  + #topic[Dual numbers]
    Like finite differences, automatic differentiation with dual numbers gives only an approximation of~$f'(a)$,
    with an error proportional to a small parameter~$h$.
    #solution[
      *False.* There is no parameter~$h$: since $epsilon^2 = 0$, the $epsilon$-part of $f(a + epsilon)$ is exactly $f'(a)$,
      up to round-off errors in the arithmetic operations.
    ]

  + #topic[Fixed-point iterations]
    If $F: real^n -> real^n$ is Lipschitz continuous with constant $L = 1$, that is
    $ forall vect(x), vect(y) in real^n, quad norm(F(vect(x)) - F(vect(y))) <= norm(vect(x) - vect(y)), $
    then $F$ has a unique fixed point.
    #solution[
      *False.* The function $F(x) = x + 1$ is Lipschitz continuous with constant~$1$ and has no fixed point,
      and $F(x) = x$ has infinitely many.
      The assumption $L < 1$ is needed.
    ]

  + #topic[Fixed-point iterations]
    For $f(x) = 3 x$, the chord method
    $ x_(k+1) = x_k - f(x_k) / alpha $
    with $alpha = 2$ converges to the root $x_* = 0$ for any initial guess~$x_0$.
    #solution[
      *True.* The iteration reads $x_(k+1) = x_k - 3 x_k \/ 2 = -x_k \/ 2$,
      so $x_k = (-1\/2)^k x_0 -> 0$.
      (With $alpha = 1$, instead, $x_(k+1) = -2 x_k$ and the method diverges for $x_0 != 0$.)
    ]

  + #topic[Fixed-point iterations]
    The point $x_* = 1$ is a fixed point of $F(x) = x^2$,
    and the iteration $x_(k+1) = F(x_k)$ converges to~$1$ for all $x_0$ sufficiently close to~$1$.
    #solution[
      *False.* Since $F'(1) = 2 > 1$, the fixed point is repulsive:
      for $x_0 = 1 + delta$ with $delta > 0$, it holds that $x_k = (1 + delta)^(2^k) -> infinity$,
      and for $x_0 = 1 - delta$ with $0 < delta < 1$, it holds that $x_k -> 0$.
    ]

  + #topic[Fixed-point iterations]
    Let $F(vect(x)) = mat(M) vect(x)$, with $mat(M) = std.math.mat(delim: "(", 0, 2; 0, 0)$.
    Since $norm(mat(M))_2 = 2 > 1$, there are initial guesses~$vect(x)_0$ for which
    the iteration $vect(x)_(k+1) = F(vect(x)_k)$ does not converge to the fixed point~$vect(0)$.
    #solution[
      *False.* It holds that $mat(M)^2 = mat(0)$, so $vect(x)_k = vect(0)$ for all $k >= 2$, whatever~$vect(x)_0$.
      The relevant quantity is the spectral radius $rho(mat(M)) = 0 < 1$, not the norm:
      the condition $norm(mat(J)_F (vect(x)_*)) < 1$ is sufficient for local convergence, but not necessary.
    ]

  + #topic[Fixed-point iterations]
    For every $x_0 in (0, 1)$, the iteration $x_(k+1) = x_k^2$ converges superlinearly to the fixed point $x_* = 0$.
    #solution[
      *True.* The iterates $x_k = x_0^(2^k)$ converge to~$0$, and $x_(k+1) \/ x_k = x_k -> 0$.
      This agrees with the result of the course, since $F'(0) = 0$ for $F(x) = x^2$.
      In fact, the convergence is quadratic.
    ]
]
