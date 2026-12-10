// Final exam, Fall 2026, with the same formatting as ../midterms/2026-fall.typ.
// Compile with `typst compile 2026-fall.typ build/2026-fall.pdf`, and the version with solutions with
// `typst compile --input solutions=true 2026-fall.typ build/2026-fall_solutions.pdf`.
// Fonts: Latin Modern Roman/Math, Fira Sans, Fira Mono (system fonts, see notes/README.md).

#import "@preview/codly:1.3.0": *
#import "@preview/codly-languages:0.1.10": *
#import "@preview/fontawesome:0.6.0": fa-icon
#import "@preview/cetz:0.4.2"
#import "@preview/fletcher:0.5.8": diagram, node, edge

// ─── Colors and fonts ─────────────────────────────────────────────────────────
#let violet = rgb("#57068c")       // NYU violet
#let light-violet = rgb("#eee6f3")
#let rule-gray = luma(170)
#let sans = "Fira Sans"
#let green = rgb("#2e7d4f")
#let light-green = rgb("#e9f5ee")
#let orange = rgb("#c05a00")       // bonus exercises
#let light-orange = rgb("#fbeee2")
// Color of the current exercise (orange for bonus exercises)
#let accent = state("accent", violet)

// Version with solutions: `--input solutions=true`
#let solutions = sys.inputs.at("solutions", default: "false") == "true"

// ─── Math macros (as in notes/template.typ) ───────────────────────────────────
#let vect(x) = math.bold(x)
#let mat(x) = math.upright(math.sans(x))
#let real = math.upright(math.bold("R"))
#let floating = math.upright(math.bold("F"))
#let placeholder = math.class("normal", text(fill: luma(66%), $bullet$))
#let mtimes = math.class("binary", math.hat(sym.ast))
#let ee = math.upright("e")
#let poly = math.cal("P")

// ─── Exercises: numbering, headings and metadata for the score table ─────────
#let kinds = (
  question: (name: "Question", icon: "gears"),
  implementation: (name: "Implementation exercise", icon: "laptop-code"),
)
#let marks-badge(n, bonus: false) = box(
  fill: if bonus { orange } else { violet }, radius: 0.7em, inset: (x: 0.6em, y: 0.25em),
  text(font: sans, size: 0.8em, weight: "bold", fill: white)[#n #if bonus [bonus] marks],
)

// `bonus: true`: the marks are not counted in the total of the exam
#let exercise(kind, topic, marks, body, bonus: false) = {
  let c = counter("exercise-" + kind)
  c.step()
  counter("claim").update(0)
  accent.update(if bonus { orange } else { violet })
  context {
    let n = c.get().first()
    [#metadata((kind: kind, number: n, topic: topic, marks: marks, bonus: bonus)) <exercise>]
    block(
      width: 100%, inset: (left: 0.8em, y: 0.45em), below: 1.1em,
      stroke: (left: 3pt + if bonus { orange } else { violet }), fill: if bonus { light-orange } else { light-violet },
      grid(
        columns: (1fr, auto), align: horizon,
        text(font: sans, size: 1.05em)[
          #text(fill: if bonus { orange } else { violet })[#fa-icon(kinds.at(kind).icon, solid: true)]
          #h(0.3em)
          *#kinds.at(kind).name #n#if bonus [ (bonus)]* #h(0.4em) #text(fill: luma(35%))[#topic]
        ],
        pad(right: 0.6em, marks-badge(marks, bonus: bonus)),
      ),
    )
  }
  body
}
#let question = exercise.with("question")
#let implementation = exercise.with("implementation")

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
// Answer grid for true/false questions, as in the quizzes.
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
// Item with a topic label, outside of a list so that answer boxes can use fractional heights
#let task(name, body) = block(above: 1.2em, below: 0.6em, grid(
  columns: (1.2em, 1fr),
  text(fill: violet)[▸], [#topic(name) #body],
))
// Numbered statement, outside of a list (numbering restarts in each exercise)
#let claim-counter = counter("claim")
#let claim(body) = {
  claim-counter.step()
  block(above: 1.2em, below: 0.6em, grid(
    columns: (1.5em, 1fr),
    context text(font: sans, weight: "bold", fill: violet)[#claim-counter.get().first().],
    body,
  ))
}
// Same, with the marks of the item instead of a topic
#let step(marks, body) = block(above: 1.2em, below: 0.6em, grid(
  columns: (1.2em, 1fr),
  context text(fill: accent.get())[▸], [(*#marks #if marks == 1 [mark] else [marks]*) #body],
))

// ─── Document setup ──────────────────────────────────────────────────────────
#set document(title: "Numerical Analysis: Final exam, Fall 2026" + if solutions { " (solutions)" }, author: "Urbain Vaes")
#set text(font: "Latin Modern Roman", size: 11pt, lang: "en")
#show math.equation: set text(font: "Latin Modern Math")
#show math.equation.where(block: false): box
#show math.equation: it => { show sym.gt.eq: sym.gt.eq.slant; show sym.lt.eq: sym.lt.eq.slant; it }
#set par(justify: true, leading: 0.7em, spacing: 1.1em)
#set enum(numbering: n => text(font: sans, weight: "bold", fill: violet)[#n.], spacing: 1.3em)
#set list(marker: text(fill: violet)[▸], spacing: 1.3em)
#set raw(lang: "julia")
#show raw: set text(font: "Fira Mono", size: 0.9em)
#show: codly-init
#codly(
  languages: codly-languages,
  display-name: false,
  display-icon: false,
  zebra-fill: none,
  stroke: 0.5pt + rule-gray,
  number-format: n => text(fill: luma(60%), size: 0.8em, str(n)),
)

#set page(
  paper: "a4",
  margin: (x: 2.2cm, y: 2.2cm),
  footer: context {
    set text(font: sans, size: 0.85em, fill: luma(35%))
    align(center)[Page #counter(page).display() / #counter(page).final().first()]
  },
)

// ─── Cover page ──────────────────────────────────────────────────────────────
#image("nyu_paris_logo.jpg", height: 1.1cm)
#v(1.2em)
#line(length: 100%, stroke: 1.2pt + violet)
#v(0.8em)
#{
  set text(font: sans)
  text(size: 1.1em, fill: luma(35%))[MATH-UA 9252 · Numerical Analysis]
  v(0.1em)
  text(size: 2em, weight: "light", fill: violet)[Final exam#if solutions [ --- Solutions]]
  v(0.1em)
  text(size: 1.1em, fill: luma(35%))[Fall $("7EA")_(16)$ #h(0.5em) · #h(0.5em) Urbain Vaes]
}

#v(1.5em)
#grid(
  columns: (auto, 1fr), column-gutter: 0.8em, align: bottom,
  text(font: sans, weight: "bold")[Name:], line(length: 100%, stroke: 0.6pt),
)

#v(1.5em)
#block(
  width: 100%, inset: 1em, radius: 3pt, stroke: (left: 3pt + violet), fill: light-violet,
)[
  #text(font: sans, weight: "bold", fill: violet)[Pledge of academic integrity] \
  _I pledge that I will complete this exam on my own,
  without giving or receiving help from anyone,
  and without using any notes, devices or other materials not explicitly allowed._

  #v(1.2em)
  #grid(
    columns: (auto, 1fr), column-gutter: 0.8em, align: bottom,
    text(font: sans, weight: "bold")[Signature:], line(length: 60%, stroke: 0.6pt),
  )
]

#v(1.5em)
#context {
  let exs = query(<exercise>).map(m => m.value)
  let total = exs.filter(e => not e.bonus).map(e => e.marks).sum()
  let head(x) = text(font: sans, weight: "bold", fill: white, x)
  set text(font: sans, size: 0.95em)
  table(
    columns: (auto, 1fr, auto, 2.8cm),
    align: (left + horizon, left + horizon, center + horizon, center),
    inset: (x: 0.7em, y: 0.6em),
    stroke: (x, y) => (bottom: 0.5pt + rule-gray),
    fill: (x, y) => if y == 0 { violet } else if calc.even(y) { light-violet },
    head[Exercise], head[Topic], head[Marks], head[Score],
    ..exs.map(e => (
      [#text(fill: violet)[#fa-icon(kinds.at(e.kind).icon, solid: true)] #h(0.2em) #kinds.at(e.kind).name #e.number#if e.bonus [ (bonus)]],
      e.topic, if e.bonus [+#e.marks] else [#e.marks], [],
    )).flatten(),
    table.cell(colspan: 2, align: right)[*Total*], [*#total*], [],
  )
}

#pagebreak()

// ─── Question 1 ──────────────────────────────────────────────────────────────
#question("Floating point arithmetic and Julia", 10)[
  True or false? Answer in the grid below.
  Unless otherwise stated, all numbers are of type `Float64` or `Int64`, the default types in Julia.

  #answer-grid(
    range(1, 16).map(str),
    answers: (true, true, false, true, true, false, true, true, false, false, true, false, false, false, false),
  )

  + Let $(placeholder)_2$ denote binary representation. Then $(0.101)_2 times (100)_2 = (10.1)_2$.

  + The number with infinite binary expansion $(0.overline(011))_2 = (0.011011011 dots)_2$ is equal to~$3/7$.

  + In Julia, the expression `1 + eps()/4 > 1` evaluates to `true`.

  + In Julia, the expression `0.5 + 0.25 == 0.75` evaluates to `true`.

  + In Julia, the expression `nextfloat(0.3) - 0.3 == eps()/4` evaluates to `true`.

  + The machine epsilon `eps()` is the smallest positive number that can be represented exactly in the `Float64` format.

  + The interval~$[1, 2)$ contains as many `Float64` numbers as the interval~$[2, 4)$.

  + In Julia, the expression `10 / 2` evaluates to a number of type `Float64`.

  + In Julia, the expression `(1e16 + 1) - 1e16` evaluates to `1.0`.

  + In Julia, the expression `sqrt(9 + 10eps()) == 3` evaluates to `true`.

  + In Julia, the expression `cos(1e-15) == 1` evaluates to `true`.

  + With `A = [1 2; 3 4]`, the expression `A.^2 == A^2` evaluates to `true`.

  + The following code runs without error.
    ```julia
    x = [1, 2, 3]
    x[0] = 5
    ```

  + With `A = [1 2; 3 4]`, the expression `A[2, :] == [1, 3]` evaluates to `true`.

  + In Julia, the expression `[1, 2, 3] .* [4 5 6] == [4, 10, 18]` evaluates to `true`.

  #solution[
    Below, $epsilon = 2^(-52)$ denotes the machine epsilon of `Float64`.
    + *True:* $(0.101)_2 times (100)_2 = 5/8 times 4 = 5/2 = (10.1)_2$.
    + *True:* let $x = (0.overline(011))_2$. Shifting the binary point by three places gives $8 x = (11.overline(011))_2 = 3 + x$, so $x = 3/7$.
    + *False:* the floating point number following~$1$ is $1 + epsilon$,
      and $1 + epsilon slash 4$ is closer to~$1$ than to $1 + epsilon$, so `1 + eps()/4` evaluates to `1.0`,
      and `1.0 > 1` evaluates to `false`.
    + *True:* the numbers $0.5 = (0.1)_2$, $0.25 = (0.01)_2$ and $0.75 = (0.11)_2$ are exactly representable,
      and so the floating point sum is exact.
    + *True:* `0.3` denotes the floating point number closest to $0.3$, which lies in~$[1/4, 1/2)$.
      The spacing between `Float64` numbers in this interval is $epsilon slash 4$,
      so `nextfloat(0.3)` is `0.3` plus $epsilon slash 4$, and the subtraction is exact.
    + *False:* $epsilon = 2^(-52)$ is the distance between~$1$ and the next floating point number,
      not the smallest positive one. Much smaller numbers are representable:
      `floatmin()` $= 2^(-1022)$ is the smallest positive normalized number,
      and `nextfloat(0.0)` $= 2^(-1074)$ is the smallest positive subnormal number.
    + *True:* each interval contains $2^(52)$ numbers, one for each value of the 52 bits of the mantissa;
      only the spacing differs, $epsilon$ in~$[1, 2)$ and $2 epsilon$ in~$[2, 4)$.
    + *True:* the operator `/` always returns a floating point number, here `5.0`, even when both arguments are integers.
      Integer division is written `div(10, 2)` or `10 ÷ 2`, which gives the `Int64` number `5`.
    + *False:* since $2^(53) < 10^(16) < 2^(54)$, the spacing between `Float64` numbers near $10^(16)$ is~$2$.
      The number $10^(16) + 1$ lies halfway between two floating point numbers
      and is rounded to the one with an even last bit, which is $10^(16)$; the result is `0.0`.
    + *False:* the spacing between `Float64` numbers in~$[8, 16)$ is $8 epsilon$,
      so `9 + 10eps()` is rounded to the nearest floating point number, $9 + 8 epsilon$.
      Then $sqrt(9 + 8 epsilon) = 3 sqrt(1 + 8 epsilon slash 9) approx 3 + 4/3 epsilon$.
      The spacing in~$[2, 4)$ is $2 epsilon$, and $3 + 4/3 epsilon$ is closer to $3 + 2 epsilon$ than to~$3$,
      so the square root is rounded to $3 + 2 epsilon != 3$.
    + *True:* $cos(10^(-15)) = 1 - 5 times 10^(-31) + cal(O)(10^(-60))$,
      and the spacing of floating point numbers just below~$1$ is $epsilon slash 2 approx 1.1 times 10^(-16)$,
      so the result is rounded to~$1$.
    + *False:* `A.^2` squares each entry and gives `[1 4; 9 16]`, whereas `A^2` is the matrix product `A * A`, which is `[7 10; 15 22]`.
    + *False:* arrays are indexed from~$1$ in Julia, so `x[0]` does not exist and Julia throws a `BoundsError`.
      The first entry is `x[1]` and the last one is `x[end]`, here `x[3]`.
    + *False:* the first index is the row index, so `A[2, :]` is the second row of~`A`, which is `[3, 4]`.
      The vector `[1, 3]` is the first column, `A[:, 1]`.
    + *False:* `[4 5 6]` is a $1 times 3$ row matrix, not a vector.
      Broadcasting expands the $3$-vector and the $1 times 3$ matrix to $3 times 3$ arrays,
      so the result is the $3 times 3$ matrix `[4 5 6; 8 10 12; 12 15 18]`, with entries $x_i y_j$.
      The expression `[1, 2, 3] .* [4, 5, 6]` would give `[4, 10, 18]`.
  ]
]

#pagebreak()

// ─── Question: interpolation ─────────────────────────────────────────────────
#question("Interpolation", 10)[
  Are the following statements true or false? Prove or disprove each of them.
  Each statement is worth two marks.
  Recall that~$poly_n$ denotes the set of polynomials of degree at most~$n$.

  #claim[
    For $n in NN$, let $p_n in poly_n$ denote the polynomial interpolating the function $f(x) = cos(2 x)$
    at the $n + 1$ nodes $x_i = 2^(-i)$, for $i in {0, dots, n}$, that is, at $1, 1/2, 1/4, dots, 1 / (2^n)$. Then
    $ lim_(n -> infinity) max_(x in [0, 1]) abs(f(x) - p_n (x)) = 0. $

    _Hint: recall that, for every $x in [0, 1]$, there exists $xi in [0, 1]$ such that_
    $ f(x) - p_n (x) = (f^((n+1))(xi)) / ((n+1)!) (x - x_0) (x - x_1) dots.c (x - x_n). $
  ]
  #answer(1fr, solution: [
    *True.*
    The derivatives of~$f$ satisfy $abs(f^((k))(x)) <= 2^k$,
    and $abs(x - x_i) <= 1$ for all $x in [0, 1]$ since $x_i in [0, 1]$.
    By the interpolation error formula,
    $ max_(x in [0, 1]) abs(f(x) - p_n (x)) <= 2^(n+1) / ((n+1)!) -> 0. $
    Although the nodes accumulate at~$0$, the factorial in the denominator ensures convergence.
  ])

  #claim[
    Let $p in poly_2$ denote the polynomial interpolating $f(x) = abs(x)$ at the nodes $-1, 0, 1$. Then
    $ max_(x in [-1, 1]) abs(f(x) - p(x)) = 1/4. $
  ]
  #answer(1fr, solution: [
    *True.*
    The polynomial $p(x) = x^2$ satisfies $p(-1) = 1$, $p(0) = 0$ and $p(1) = 1$, so it is the interpolant.
    The error $abs(x) - x^2$ is even, and on~$[0, 1]$ the function $x - x^2$ is maximal at $x = 1/2$, where it equals $1/4$.
  ])

  #claim[
    For every continuous function $f: [-1, 1] -> real$,
    the polynomial $f_n in poly_n$ interpolating~$f$ at $n + 1$ equally spaced nodes in~$[-1, 1]$ satisfies
    $ lim_(n -> infinity) max_(x in [-1, 1]) abs(f(x) - f_n (x)) = 0. $
  ]
  #answer(1fr, solution: [
    *False.*
    For the Runge function $f(x) = 1 slash (1 + 25 x^2)$, the interpolation error with equally spaced nodes
    diverges as $n -> infinity$ (Runge phenomenon).
  ])

  #pagebreak()

  #claim[
    The function
    $ F(x_0, dots, x_n) := max_(z in [-1, 1]) abs((z - x_0) (z - x_1) dots.c (z - x_n)) $
    is minimized, over all choices of $n + 1$ points in~$[-1, 1]$, when the points are equally spaced.
  ]
  #answer(1fr, solution: [
    *False.*
    The minimum is attained at the Chebyshev nodes $x_i = cos lr(((2 i + 1) pi) / (2 n + 2), size: #120%)$,
    the roots of the Chebyshev polynomial~$T_(n+1)$,
    for which $(z - x_0) dots.c (z - x_n) = 2^(-n) T_(n+1)(z)$ and $F = 2^(-n)$.
    For example, for $n = 5$, $F = 2^(-5) approx 0.031$ at the Chebyshev nodes, whereas $F approx 0.069$ for equally spaced nodes.
  ])

  #claim[
    Let $f(x) = sqrt(x)$, and let $f_n$ denote the _piecewise linear_ interpolant of~$f$
    on the uniform mesh of~$[0, 1]$ with $n$ cells, of size $h = 1 slash n$.
    Then there exists a constant~$C$ such that
    $ forall n >= 1, quad max_(x in [0, 1]) abs(f(x) - f_n (x)) <= C / n^2. $

    _Hint: calculate explicitly the maximum of the error on the first cell~$[0, h]$._
  ]
  #answer(1fr, solution: [
    *False.*
    The bound $C h^2$ with $C = max abs(f'') slash 8$ requires $f in C^2 [0, 1]$, but $f''$ is unbounded near~$0$.
    On the first cell, $f_n (x) = x slash sqrt(h)$, and at $x = h slash 4$,
    $ f(x) - f_n (x) = sqrt(h) / 2 - sqrt(h) / 4 = sqrt(h) / 4 = 1 / (4 sqrt(n)). $
    Since $1 slash (4 sqrt(n)) > C slash n^2$ for $n$ large enough, no such constant exists.
    The convergence is only of order $n^(-1 slash 2)$, which is in fact the exact maximum error.
  ])
]

#pagebreak()

// ─── Question: numerical integration ─────────────────────────────────────────
#question("Numerical integration", 10)[
  We wish to derive and implement _Simpson's 3/8 rule_ for numerical integration,
  a Newton--Cotes quadrature rule based on four equally spaced points in the interval~$[-1, 1]$:
  $ I[u] := integral_(-1)^1 u(x) dif x
    approx w_0 u(-1) + w_1 u lr((-1/3), size: #120%) + w_2 u lr((1/3), size: #120%) + w_3 u(1) =: hat(I)_4 [u]. $

  #step(4)[
    Calculate the weights $w_0, w_1, w_2, w_3$ so that the rule $hat(I)_4$ is exact for all polynomials in~$poly_d$,
    with $d$ as large as possible. Include the details of your calculation.

    _Hint: by symmetry, you can expect that $w_0 = w_3$ and $w_1 = w_2$._
  ]
  #answer(1.4fr, label: none, solution: [
    By symmetry, odd monomials are integrated exactly provided that $w_0 = w_3$ and $w_1 = w_2$.
    Requiring that the rule be exact for $1$ and~$x^2$ gives
    $ 2 w_0 + 2 w_1 = 2, quad 2 w_0 + 2/9 w_1 = 2/3. $
    Subtracting the second equation from the first gives $16/9 w_1 = 4/3$, so $w_1 = 3/4$ and $w_0 = 1/4$:
    $ (w_0, w_1, w_2, w_3) = 1/4 (1, 3, 3, 1). $
  ])

  #step(1)[
    What is the degree of precision of this rule? Justify your answer.
  ]
  #answer(0.7fr, label: none, solution: [
    The rule is exact for polynomials of degree~2 by construction, and for $x^3$ by symmetry.
    For $x^4$, it gives $2 times 1/4 + 2 times 3/4 times 1/81 = 14/27 != 2/5$.
    The degree of precision is therefore~3.
  ])

  #step(3)[
    Write a function `simpson38(u, a, b)` that returns an approximation of $integral_a^b u(x) dif x$
    using Simpson's 3/8 rule, appropriately adapted to the interval~$[a, b]$.
  ]
  #answer(1fr, label: none, body: ```julia
  function simpson38(u, a, b)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    The change of variables $x = (a + b) slash 2 + (b - a) t slash 2$ maps the nodes to $a, a + h, a + 2 h, b$ with $h = (b - a) slash 3$,
    and multiplies the weights by $(b - a) slash 2$:
    ```julia
    function simpson38(u, a, b)
        h = (b - a) / 3
        return (b - a) / 8 * (u(a) + 3u(a + h) + 3u(a + 2h) + u(b))
    end
    ```
  ])

  #step(2)[
    Write a function `composite_simpson38(u, a, b, N)` that partitions $[a, b]$ into $N$ cells of equal size
    and applies Simpson's 3/8 rule within each cell, by calling the function `simpson38`.
  ]
  #answer(1fr, label: none, body: ```julia
  function composite_simpson38(u, a, b, N)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    ```julia
    function composite_simpson38(u, a, b, N)
        x = range(a, b, length = N + 1)
        return sum(simpson38(u, x[i], x[i+1]) for i in 1:N)
    end
    ```
    For $u = exp$ on~$[0, 1]$, the error is about $2.7 times 10^(-8)$ for $N = 10$ and $1.7 times 10^(-9)$ for $N = 20$:
    it is divided by~16 when $N$ is doubled, consistently with the degree of precision~3.
  ])
]

#pagebreak()

// ─── Question: Gaussian quadrature (open-ended) ──────────────────────────────
#question("Gaussian quadrature (open-ended)", 5)[
  Explain the main ideas behind Gauss--Legendre quadrature for approximating $integral_(-1)^1 u(x) dif x$.
  For example, discuss how the nodes and weights are chosen, the degree of precision of the rule with $n$ nodes,
  and the advantages and disadvantages of this approach compared to Newton--Cotes rules such as Simpson's rule. \
  _Illustrate your answer with an example of your choice, but go beyond merely stating formulas._

  #answer(1fr, label: none, solution: [
    A good answer contains elements such as the following.
    - _Idea:_ in a rule $sum_(i=1)^n w_i u(x_i)$, both the nodes and the weights are free parameters ($2 n$ in total),
      so one can hope to integrate exactly all polynomials of degree up to $2 n - 1$,
      whereas a Newton--Cotes rule with $n$ fixed nodes has degree of precision $n - 1$, or $n$ for odd~$n$ by symmetry.
    - _Nodes and weights:_ the nodes are the roots of the Legendre polynomial of degree~$n$,
      which is orthogonal to $poly_(n-1)$ in $L^2(-1, 1)$,
      and the weights are the integrals of the associated Lagrange basis polynomials; they are all positive.
      The degree of precision is exactly $2 n - 1$: the rule is not exact for $product_i (x - x_i)^2 in poly_(2 n)$.
    - _Example:_ for $n = 2$, the nodes are $plus.minus 1 slash sqrt(3)$ and the weights are~$1$;
      the rule integrates exactly $1, x, x^2, x^3$, for instance $integral_(-1)^1 x^2 dif x = 2/3 = 2 times 1/3$.
    - _Advantages:_ maximal degree of precision for a given number of function evaluations,
      positive weights, hence good stability, and convergence for every continuous function as $n -> infinity$,
      unlike Newton--Cotes rules with many equally spaced nodes.
    - _Disadvantages:_ the nodes are irrational and change completely with~$n$,
      so function evaluations cannot be reused when increasing~$n$, and $u$ must be available at arbitrary points
      (not only on a grid of measured data).
      In practice, one often uses composite Gauss rules on subintervals.
  ])
]

#pagebreak()

// ─── Implementation exercise 1 ───────────────────────────────────────────────
#implementation("Iterative methods for linear systems", 10)[
  Let $mat(A) in real^(n times n)$ be a symmetric positive definite matrix, and $vect(b) in real^n$.
  We write $mat(A) = mat(L) + mat(D) + mat(U)$,
  where $mat(L)$, $mat(D)$ and $mat(U)$ are the strictly lower triangular, diagonal and strictly upper triangular parts of~$mat(A)$.
  In the functions below, `x0` is the initial guess, and the iteration stops as soon as the residual satisfies:
  $ norm(vect(r)_k) <= upright("tol") norm(vect(b)), quad vect(r)_k := mat(A) vect(x)_k - vect(b), $
  or after `maxiter` iterations.
  The functions return the last iterate~$vect(x)_k$ and the number of iterations~$k$.

  #step(4)[
    The Gauss--Seidel method reads
    $ (mat(L) + mat(D)) vect(x)_(k+1) = vect(b) - mat(U) vect(x)_k. $
    Write a function `gauss_seidel(A, b, x0; tol=1e-8, maxiter=10^4)` implementing this method.
    Do not use the backslash operator `\`: solve the lower triangular system by forward substitution.
  ]
  #answer(1fr, label: none, body: ```julia
  function gauss_seidel(A, b, x0; tol=1e-8, maxiter=10^4)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    ```julia
    function gauss_seidel(A, b, x0; tol=1e-8, maxiter=10^4)
        n = length(b)
        x = float(copy(x0))
        for k in 1:maxiter
            for i in 1:n
                # Entries 1:i-1 of x already contain x_{k+1}
                x[i] = (b[i] - A[i, 1:i-1]' * x[1:i-1] - A[i, i+1:n]' * x[i+1:n]) / A[i, i]
            end
            if norm(A * x - b) <= tol * norm(b)
                return x, k
            end
        end
        return x, maxiter
    end
    ```
    Row~$i$ of the system reads
    $ sum_(j <= i) a_(i j) (vect(x)_(k+1))_j = b_i - sum_(j > i) a_(i j) (vect(x)_k)_j. $
    Forward substitution computes the entries of $vect(x)_(k+1)$ in increasing order of~$i$,
    so it suffices to update `x` in place:
    when computing `x[i]`, the entries `x[j]` with $j < i$ already contain $vect(x)_(k+1)$,
    and those with $j > i$ still contain $vect(x)_k$.
  ])

  #pagebreak()

  #step(4)[
    The steepest descent method with optimal step reads
    $ vect(x)_(k+1) = vect(x)_k - omega_k vect(r)_k, quad
      omega_k := (vect(r)_k^T vect(r)_k) / (vect(r)_k^T mat(A) vect(r)_k), quad
      vect(r)_k := mat(A) vect(x)_k - vect(b). $
    Write a function `steepest_descent(A, b, x0; tol=1e-8, maxiter=10^4)` implementing this method.
  ]
  #answer(1fr, label: none, body: ```julia
  function steepest_descent(A, b, x0; tol=1e-8, maxiter=10^4)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    ```julia
    function steepest_descent(A, b, x0; tol=1e-8, maxiter=10^4)
        x = float(copy(x0))
        for k in 1:maxiter
            r = A * x - b
            ω = (r' * r) / (r' * A * r)
            x -= ω * r
            if norm(A * x - b) <= tol * norm(b)
                return x, k
            end
        end
        return x, maxiter
    end
    ```
  ])

  #step(2)[
    Let $f(vect(x)) := 1/2 vect(x)^T mat(A) vect(x) - vect(b)^T vect(x)$.
    Prove that, if $vect(r)_k != vect(0)$, the step~$omega_k$ above is the unique minimizer of the function
    $omega |-> f(vect(x)_k - omega vect(r)_k)$ over~$real$.
  ]
  #answer(1fr, label: none, solution: [
    Since $mat(A)$ is symmetric, expanding the quadratic form gives
    $ f(vect(x)_k - omega vect(r)_k) = f(vect(x)_k) - omega vect(r)_k^T (mat(A) vect(x)_k - vect(b)) + omega^2 / 2 vect(r)_k^T mat(A) vect(r)_k
      = f(vect(x)_k) - omega vect(r)_k^T vect(r)_k + omega^2 / 2 vect(r)_k^T mat(A) vect(r)_k. $
    This is a polynomial of degree~2 in~$omega$, whose leading coefficient $vect(r)_k^T mat(A) vect(r)_k slash 2$ is positive
    because $mat(A)$ is positive definite and $vect(r)_k != vect(0)$.
    Its unique minimizer is the root of its derivative $- vect(r)_k^T vect(r)_k + omega vect(r)_k^T mat(A) vect(r)_k$,
    which is $omega_k$.
  ])
]

#pagebreak()

// ─── Question 2 ──────────────────────────────────────────────────────────────
#question("Iterative methods for linear systems", 10)[
  Let $mat(A) in real^(n times n)$ be a nonsingular matrix, and $vect(b) in real^n$.
  We wish to solve the linear system
  $ mat(A) vect(x) = vect(b) $
  using an iterative method where each iteration is of the form
  $ mat(M) vect(x)_(k+1) = mat(N) vect(x)_k + vect(b). $
  Here $mat(A) = mat(M) - mat(N)$ is a splitting of~$mat(A)$ such that $mat(M)$ is nonsingular,
  and $vect(x)_k in real^n$ denotes the $k$-th iterate of the numerical scheme.

  #step(2)[
    Let $vect(e)_k := vect(x)_k - vect(x)_*$, where $vect(x)_*$ is the exact solution of the linear system.
    Prove that the error satisfies the recurrence relation
    $ vect(e)_(k+1) = mat(M)^(-1) mat(N) vect(e)_k. $
  ]
  #answer(1fr, label: none, solution: [
    Since $mat(A) vect(x)_* = vect(b)$, the exact solution satisfies $mat(M) vect(x)_* = mat(N) vect(x)_* + vect(b)$.
    Subtracting this equation from the iteration, we obtain $mat(M) vect(e)_(k+1) = mat(N) vect(e)_k$,
    and so $vect(e)_(k+1) = mat(M)^(-1) mat(N) vect(e)_k$ since $mat(M)$ is nonsingular.
  ])

  #step(2)[
    Let $L = norm(mat(M)^(-1) mat(N))_infinity$. Prove that
    $ forall k in NN, quad norm(vect(e)_k)_infinity <= L^k norm(vect(e)_0)_infinity. $
  ]
  #answer(1fr, label: none, solution: [
    By definition of the subordinate matrix norm $norm(placeholder)_infinity$,
    $ norm(vect(e)_(k+1))_infinity = norm(mat(M)^(-1) mat(N) vect(e)_k)_infinity
      <= norm(mat(M)^(-1) mat(N))_infinity norm(vect(e)_k)_infinity = L norm(vect(e)_k)_infinity. $
    The inequality follows by induction, since it holds trivially for $k = 0$.
  ])

  #step(1)[
    In general, is the condition $norm(mat(M)^(-1) mat(N))_infinity < 1$ sufficient for convergence,
    that is, does it ensure that $vect(x)_k -> vect(x)_*$ for every~$vect(x)_0$?
    Briefly justify your answer.
  ]
  #answer(0.6fr, label: none, solution: [
    *Yes:* if $L < 1$, then $L^k -> 0$, so $norm(vect(e)_k)_infinity -> 0$ by the previous item for every~$vect(x)_0$.
  ])

  #pagebreak()

  #step(2)[
    Assume that $L < 1$. Prove that, for all $k in NN$,
    $ norm(vect(e)_k)_infinity <= 1 / (1 - L) norm(vect(x)_(k+1) - vect(x)_k)_infinity. $
    What does this inequality suggest as a stopping criterion for the iteration?
  ]
  #answer(1fr, label: none, solution: [
    Since $vect(e)_k - vect(e)_(k+1) = vect(x)_k - vect(x)_(k+1)$, the triangle inequality and the bound $norm(vect(e)_(k+1))_infinity <= L norm(vect(e)_k)_infinity$ give
    $ norm(vect(e)_k)_infinity <= norm(vect(x)_(k+1) - vect(x)_k)_infinity + norm(vect(e)_(k+1))_infinity
      <= norm(vect(x)_(k+1) - vect(x)_k)_infinity + L norm(vect(e)_k)_infinity, $
    and the result follows by rearranging, since $1 - L > 0$.
    This suggests stopping as soon as $norm(vect(x)_(k+1) - vect(x)_k)_infinity <= (1 - L) epsilon$,
    which guarantees that $norm(vect(e)_k)_infinity <= epsilon$.
    The increment alone is not a reliable criterion when $L$ is close to~$1$.
  ])

  #step(1)[
    In general, is the condition $norm(mat(M)^(-1) mat(N))_infinity < 1$ necessary for convergence?
    Briefly justify your answer.
  ]
  #answer(0.8fr, label: none, solution: [
    *No:* the method converges for every~$vect(x)_0$ if and only if the spectral radius $rho(mat(M)^(-1) mat(N))$ is less than~$1$,
    and $rho(mat(M)^(-1) mat(N)) <= norm(mat(M)^(-1) mat(N))_infinity$, with strict inequality in general.
    For example, if $mat(M)^(-1) mat(N) = std.math.mat(delim: "(", 0, 2; 0, 0)$,
    then $norm(mat(M)^(-1) mat(N))_infinity = 2$,
    but $(mat(M)^(-1) mat(N))^2 = 0$, so $vect(e)_k = vect(0)$ for all $k >= 2$.
  ])

  #step(2)[
    Jacobi's method corresponds to the splitting $mat(M) = mat(D)$ and $mat(N) = -(mat(L) + mat(U))$,
    where $mat(L)$, $mat(D)$ and $mat(U)$ are the strictly lower triangular, diagonal and strictly upper triangular parts of~$mat(A)$.
    Using the previous results, prove that Jacobi's method converges for every initial guess~$vect(x)_0$
    if $mat(A)$ is strictly diagonally dominant by rows:
    $ forall i in {1, dots, n}, quad abs(a_(i i)) > sum_(j != i) abs(a_(i j)). $
    Recall that the $infinity$-norm of a matrix $mat(B) in real^(n times n)$ is given by
    $ norm(mat(B))_infinity = max_(1 <= i <= n) sum_(j=1)^n abs(b_(i j)). $
  ]
  #answer(1.8fr, label: none, solution: [
    The diagonal entries of~$mat(A)$ are nonzero, so $mat(M) = mat(D)$ is nonsingular.
    The entries of $mat(M)^(-1) mat(N) = - mat(D)^(-1) (mat(L) + mat(U))$ are $-a_(i j) slash a_(i i)$ for $j != i$, and $0$ on the diagonal. Therefore
    $ norm(mat(M)^(-1) mat(N))_infinity = max_(1 <= i <= n) 1 / abs(a_(i i)) sum_(j != i) abs(a_(i j)) < 1, $
    and the method converges for every~$vect(x)_0$ by the third item.
  ])
]

#pagebreak()

// ─── Question 3 ──────────────────────────────────────────────────────────────
#question("Nonlinear equations", 10)[
  Let $f: real -> real$ be a smooth function.
  The Newton--Raphson method for solving $f(x) = 0$ reads~$x_(k+1) = F(x_k)$, with
  $ F(x) = x - f(x) / (f'(x)). $

  #step(1)[
    Let $(x_k)_(k >= 0)$ be a sequence of real numbers with $x_k != x_*$ for all~$k$.
    State the definition of convergence of $(x_k)_(k >= 0)$ to~$x_*$ with order $q >= 1$.
  ]
  #answer(0.6fr, label: none, solution: [
    The sequence converges to~$x_*$ with order~$q$ if $x_k -> x_*$ and
    $ lim_(k -> infinity) abs(x_(k+1) - x_*) / abs(x_k - x_*)^q in (0, infinity). $
    The convergence is called quadratic if $q = 2$.
  ])

  #step(2)[
    Assume that $f(x_*) = 0$, $f'(x_*) != 0$ and $f''(x_*) != 0$,
    and that the sequence $(x_k)_(k >= 0)$ converges to~$x_*$, with $x_k != x_*$ for all~$k$.
    Prove that the convergence is quadratic.
  ]
  #answer(1fr, label: none, solution: [
    By Taylor's theorem, there is $xi_k$ between $x_k$ and~$x_*$ such that
    $ 0 = f(x_*) = f(x_k) + f'(x_k) (x_* - x_k) + 1/2 f''(xi_k) (x_* - x_k)^2. $
    For $k$ large enough, $f'(x_k) != 0$ by continuity, and dividing by $f'(x_k)$ gives, by definition of~$x_(k+1)$,
    $ x_(k+1) - x_* = (f''(xi_k)) / (2 f'(x_k)) (x_k - x_*)^2. $
    Since $x_k -> x_*$ and $xi_k -> x_*$, we deduce
    $ lim_(k -> infinity) abs(x_(k+1) - x_*) / abs(x_k - x_*)^2 = abs(f''(x_*)) / (2 abs(f'(x_*))) in (0, infinity). $
  ])

  #step(2)[
    Let $f(x) = x^m$ for an integer $m >= 2$, so that $x_* = 0$ is a root with $f'(x_*) = 0$.
    Calculate $x_k$ as a function of $x_0$, and determine the order of convergence of the method.
    Explain why this result does not contradict the previous item.
  ]
  #answer(1fr, label: none, solution: [
    Here $F(x) = x - x^m / (m x^(m-1)) = (1 - 1/m) x$, so $x_k = (1 - 1/m)^k x_0$.
    The convergence is only linear, with rate $1 - 1 slash m$.
    This does not contradict the previous item, which assumes that $f'(x_*) != 0$, i.e. that $x_*$ is a simple root.
    Here $x_* = 0$ is a root of multiplicity~$m$:
    near~$x_*$, both $f$ and~$f'$ are small, and $F'(x) = 1 - 1 slash m != 0$, so the fixed point iteration only converges linearly.
  ])

  #pagebreak()

  #step(3)[
    Let $a > 0$. Write the Newton--Raphson iteration for the function $f(x) = x^2 - a$,
    and prove that, for all $k in NN$,
    $ x_(k+1) - sqrt(a) = (x_k - sqrt(a))^2 / (2 x_k). $
    Deduce that $x_k >= sqrt(a)$ for all $k >= 1$ if $x_0 > 0$.
    Assuming that $x_k -> sqrt(a)$ with $x_k != sqrt(a)$ for all~$k$, what is the order of convergence?
  ]
  #answer(1fr, label: none, solution: [
    Since $f'(x) = 2 x$, the iteration reads
    $ x_(k+1) = x_k - (x_k^2 - a) / (2 x_k) = 1/2 (x_k + a / x_k). $
    Therefore
    $ x_(k+1) - sqrt(a) = (x_k^2 - 2 sqrt(a) x_k + a) / (2 x_k) = (x_k - sqrt(a))^2 / (2 x_k). $
    If $x_k > 0$, then the right-hand side is nonnegative, so $x_(k+1) >= sqrt(a) > 0$,
    and the claim follows by induction.
    Finally, the identity gives
    $ abs(x_(k+1) - sqrt(a)) / abs(x_k - sqrt(a))^2 = 1 / (2 x_k) -> 1 / (2 sqrt(a)) in (0, infinity), $
    so the convergence is quadratic, consistently with the second item since $f'(sqrt(a)) = 2 sqrt(a) != 0$ and $f'' = 2 != 0$.
  ])

  #step(2)[
    For $a = 2$ and $x_0 = 3$, illustrate graphically the first two iterations of the Newton--Raphson method
    for the function $f(x) = x^2 - a$ of the previous item.
  ]
  #answer(1.5fr, label: none, solution: [
    The iterate $x_(k+1)$ is the point where the tangent to the graph of~$f$ at $(x_k, f(x_k))$ crosses the horizontal axis.
    We obtain $x_1 = 11/6 approx 1.833$ and $x_2 = 193/132 approx 1.462$, whereas $sqrt(2) approx 1.414$.
    #align(center, cetz.canvas(length: 2.4cm, {
      import cetz.draw: *
      let f(x) = x * x - 2
      let sy = 0.22  // vertical scale
      let xs = (3, 11 / 6, 193 / 132)
      line((0.9, 0), (3.4, 0), mark: (end: ">"), stroke: 0.6pt)
      line((1, -0.3), (1, 7.6 * sy), mark: (end: ">"), stroke: 0.6pt)
      line(..range(0, 101).map(i => { let x = 1 + 2.25 * i / 100; (x, sy * f(x)) }), stroke: 1pt + blue)
      for k in range(2) {
        let (x, y) = (xs.at(k), sy * f(xs.at(k)))
        line((x, 0), (x, y), stroke: (dash: "dashed", paint: gray))
        line((x, y), (xs.at(k + 1), 0), stroke: 0.9pt + red)
        circle((x, y), radius: 0.025, fill: black)
        content((x, -0.12), $x_#k$)
      }
      content((xs.at(2) + 0.03, -0.12), $x_2$)
      content((3.3, sy * f(3.25)), text(fill: blue, $f$), anchor: "west")
    }))
  ])
]

#pagebreak()

// ─── Implementation exercise 2 ───────────────────────────────────────────────
#implementation("Nonlinear equations", 5)[
  We wish to compute a root~$x_*$ of a function $f: real -> real$ using the secant method
  $ x_(k+1) = x_k - f(x_k) (x_k - x_(k-1)) / (f(x_k) - f(x_(k-1))). $

  #step(3)[
    Write a function `secant(f, x0, x1; tol=1e-12, maxiter=100)` implementing the secant method.
    The function should return the vector of all the iterates $(x_0, x_1, dots, x_k)$,
    stop as soon as $abs(x_k - x_(k-1)) <= upright("tol")$,
    and throw an error if this does not happen within `maxiter` iterations.
  ]
  #answer(1fr, label: none, body: ```julia
  function secant(f, x0, x1; tol=1e-12, maxiter=100)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    ```julia
    function secant(f, x0, x1; tol=1e-12, maxiter=100)
        xs = [x0, x1]
        for k in 1:maxiter
            a, b = xs[end-1], xs[end]
            push!(xs, b - f(b) * (b - a) / (f(b) - f(a)))
            if abs(xs[end] - xs[end-1]) <= tol
                return xs
            end
        end
        error("The secant method did not converge")
    end
    ```
  ])

  #step(2)[
    Write code that calls the function `secant` you wrote in the previous item for the function $f(x) = x - cos(x)$, with $x_0 = 0$ and $x_1 = 1$,
    and plots the error $abs(x_k - x_*)$ as a function of~$k$, with a logarithmic scale on the vertical axis.
    Since $x_*$ is unknown, you may use the last iterate as an approximation of~$x_*$.
    What behavior do you expect to observe?
  ]
  #answer(1fr, label: none, body: ```julia
  using Plots
  ```, solution: [
    ```julia
    using Plots
    f(x) = x - cos(x)
    xs = secant(f, 0.0, 1.0)
    errors = abs.(xs[1:end-1] .- xs[end])
    plot(0:length(errors)-1, errors, yscale=:log10, marker=:circle, xlabel="k", ylabel="error", label=false)
    ```
    The errors are approximately $0.74$, $0.26$, $5.4 times 10^(-2)$, $2.8 times 10^(-3)$, $3.4 times 10^(-5)$, $2.1 times 10^(-8)$ and $1.6 times 10^(-13)$.
    The convergence is superlinear, with order equal to the golden ratio $(1 + sqrt(5)) slash 2 approx 1.618$ for a simple root:
    the curve bends downward on a logarithmic scale, but less steeply than for the Newton--Raphson method,
    since the number of correct digits is multiplied by about~$1.6$ at each iteration, rather than doubled.
  ])
]

#pagebreak()

// ─── Question 4 ──────────────────────────────────────────────────────────────
#question("Eigenvalue problems", 10)[
  Let $mat(A) in real^(n times n)$ be a symmetric positive definite matrix with eigenvalues $lambda_1 > lambda_2 >= dots >= lambda_n > 0$
  and associated orthonormal eigenvectors $vect(v)_1, dots, vect(v)_n$.
  The power iteration reads
  $ vect(x)_(k+1) = (mat(A) vect(x)_k) / norm(mat(A) vect(x)_k), $
  where $norm(dot)$ is the Euclidean norm.

  #step(3)[
    Let $vect(x)_0 in real^n$ be a unit vector, and assume that $mat(A) vect(x)_k != vect(0)$ for all~$k$.
    Prove by induction that, for all $k in NN$,
    $ vect(x)_k = (mat(A)^k vect(x)_0) / norm(mat(A)^k vect(x)_0). $
  ]
  #answer(1fr, label: none, solution: [
    The formula holds for $k = 0$, since $norm(vect(x)_0) = 1$.
    If the formula holds for some~$k$, then $mat(A) vect(x)_k = mat(A)^(k+1) vect(x)_0 slash norm(mat(A)^k vect(x)_0)$,
    which is a positive multiple of $mat(A)^(k+1) vect(x)_0$. Normalizing gives
    $ vect(x)_(k+1) = (mat(A) vect(x)_k) / norm(mat(A) vect(x)_k) = (mat(A)^(k+1) vect(x)_0) / norm(mat(A)^(k+1) vect(x)_0). $
  ])

  #step(4)[
    Assume that $vect(x)_0 = sum_(i=1)^n alpha_i vect(v)_i$ with $alpha_1 != 0$. Prove that
    $ mat(A)^k vect(x)_0 = lambda_1^k (alpha_1 vect(v)_1 + sum_(i=2)^n alpha_i (lambda_i / lambda_1)^k vect(v)_i). $
    Deduce, using the previous item, the behavior of~$vect(x)_k$ as $k -> infinity$,
    and the rate at which the error decreases.
  ]
  #answer(1.2fr, label: none, solution: [
    The formula follows from $mat(A)^k vect(v)_i = lambda_i^k vect(v)_i$.
    Since $0 <= lambda_i slash lambda_1 <= lambda_2 slash lambda_1 < 1$ for $i >= 2$, the sum is of order $(lambda_2 slash lambda_1)^k$,
    and by the previous item, since $lambda_1^k > 0$,
    $ vect(x)_k = op("sign")(alpha_1) vect(v)_1 + cal(O) lr(((lambda_2 / lambda_1)^k), size: #120%). $
    The sequence therefore converges to $op("sign")(alpha_1) vect(v)_1$, with an error decreasing geometrically at rate $lambda_2 slash lambda_1$.
  ])
  #pagebreak()

  #step(3)[
    _Open-ended question._
    Propose a method to approximate _all_ the eigenvalues of~$mat(A)$,
    assuming for simplicity that they are distinct.
    Describe briefly the method and its algorithmic implementation.
  ]
  #answer(1fr, label: none, solution: [
    Several answers are possible; a good answer describes one method precisely. For example:
    - _Simultaneous iteration._ Start from $mat(X)_0 in real^(n times n)$ with orthonormal columns
      and iterate $mat(X)_(k+1) mat(R)_(k+1) = mat(A) mat(X)_k$,
      where $mat(X)_(k+1) mat(R)_(k+1)$ is the QR decomposition of $mat(A) mat(X)_k$
      (Gram--Schmidt orthonormalization of the columns).
      The $j$-th column converges to $plus.minus vect(v)_j$, at a rate governed by
      $max {lambda_(j+1) slash lambda_j, lambda_j slash lambda_(j-1)}$,
      and the diagonal entries of $mat(X)_k^T mat(A) mat(X)_k$ converge to the eigenvalues.
      This is essentially the QR algorithm used in practice.
    - _Deflation._ Compute $(lambda_1, vect(v)_1)$ by the power iteration,
      then apply it to $mat(A) - lambda_1 vect(v)_1 vect(v)_1^T$, whose dominant eigenvalue is~$lambda_2$, and so on.
      Simple, but errors accumulate from one eigenvalue to the next.
    - _Inverse iteration with shifts._ If rough approximations of the eigenvalues are known,
      apply the inverse iteration with a shift~$mu$ close to each eigenvalue; the rate is
      $abs(lambda_J - mu) slash abs(lambda_K - mu)$, which is fast for good shifts.
    For all these methods, the convergence is slow when eigenvalues are close.
    Computing the roots of the characteristic polynomial is not a good approach in practice,
    because the roots are very sensitive to perturbations of the coefficients.
  ])
]

#pagebreak()

// ─── Implementation exercise 3 ───────────────────────────────────────────────
#implementation("Eigenvalue problems", 10)[
  We continue with the setting of the previous question.
  In the numerical experiments, we use the following symmetric positive definite matrix:
  ```julia
  using LinearAlgebra
  A = [4.0 1.0 0.0 0.0
       1.0 3.0 1.0 0.0
       0.0 1.0 2.0 1.0
       0.0 0.0 1.0 1.0]
  ```

  #step(5)[
    Write a function `power_iteration(A, x0, niter)` that performs `niter` iterations of the power iteration starting from `x0`,
    and returns approximations of the dominant eigenvalue of~`A` and of an associated eigenvector.
  ]
  #answer(1fr, label: none, body: ```julia
  function power_iteration(A, x0, niter)
      # Write your code here
  ```, bottom: ```julia
      return λ, x
  end
  ```, solution: [
    ```julia
    function power_iteration(A, x0, niter)
        x = x0 / norm(x0)
        for _ in 1:niter
            y = A * x
            x = y / norm(y)
        end
        λ = x' * A * x
        return λ, x
    end
    ```
    Here the eigenvalue is approximated by the Rayleigh quotient $vect(x)^T mat(A) vect(x)$,
    whose error is of order $(lambda_2 slash lambda_1)^(2 k)$.
    Other reasonable choices, such as $norm(mat(A) vect(x))$ for a unit vector~$vect(x)$, are also acceptable.
  ])

  #step(5)[
    Write code to approximate the _smallest_ eigenvalue~$lambda_n$ of~$mat(A)$. Justify your approach.
    You may use the backslash operator `\` to solve linear systems, but you should not compute the inverse of~$mat(A)$ explicitly.
  ]
  #answer(1fr, label: none, solution: [
    The eigenvalues of $mat(A)^(-1)$ are $1 slash lambda_i$, the largest of which is $1 slash lambda_n$,
    with the same eigenvectors as~$mat(A)$.
    We therefore apply the power iteration to $mat(A)^(-1)$ (inverse iteration with zero shift),
    computing the LU decomposition of~$mat(A)$ only once, and return the Rayleigh quotient of~$mat(A)$:
    ```julia
    function smallest_eigenvalue(A, x0, niter)
        F = lu(A)
        x = x0 / norm(x0)
        for _ in 1:niter
            y = F \ x
            x = y / norm(y)
        end
        return x' * A * x
    end
    println(smallest_eigenvalue(A, rand(4), 30))   # 0.2547...
    ```
    The convergence rate for the eigenvector is $lambda_4 slash lambda_3 approx 0.14$, so 30 iterations suffice.
    Writing `y = A \ x` in the loop is also correct, but it recomputes a factorization of~$mat(A)$ at each iteration.
  ])
]

#pagebreak()

// ─── Bonus question: neural networks ─────────────────────────────────────────
#question("Neural networks", 5, bonus: true)[
  Let $sigma(x) = max(0, x)$ denote the ReLU function.
  A neural network with one hidden layer of $m$ neurons is a function of the form
  $ N(x) = c + sum_(j=1)^m a_j sigma(w_j x + b_j), $
  with real parameters $c$ and $a_j, w_j, b_j$ for $j in {1, dots, m}$.
  Such a network is usually represented by the diagram below.
  The diagram is only a visual representation of the formula above, and contains no additional information:

  #align(center, diagram(
    spacing: (2.6cm, 0.55cm), node-stroke: 0.8pt + orange, node-fill: light-orange,
    node((0, 1.5), $x$, shape: circle, width: 0.9cm, fill: white),
    node((1, 0), $sigma$, shape: circle, width: 0.9cm),
    node((1, 1), $sigma$, shape: circle, width: 0.9cm),
    node((1, 2), $dots.v$, stroke: none, fill: none),
    node((1, 3), $sigma$, shape: circle, width: 0.9cm),
    node((2, 1.5), $N(x)$, shape: rect, inset: 6pt, fill: white),
    edge((0, 1.5), (1, 0), "-|>", label: $w_1, b_1$, label-side: left),
    edge((0, 1.5), (1, 1), "-|>"),
    edge((0, 1.5), (1, 3), "-|>", label: $w_m, b_m$, label-side: right),
    edge((1, 0), (2, 1.5), "-|>", label: $a_1$, label-side: left),
    edge((1, 1), (2, 1.5), "-|>"),
    edge((1, 3), (2, 1.5), "-|>", label: $a_m$, label-side: right),
  ))

  #step(2)[
    Can the function $f(x) = x$ be represented exactly on~$real$ by such a network?
    If so, give a network with as few neurons as possible.
  ]
  #answer(0.8fr, label: none, solution: [
    *Yes:* $x = sigma(x) - sigma(-x)$ for all $x in real$, with $m = 2$.
    One neuron is not enough, since $c + a_1 sigma(w_1 x + b_1)$ is constant on one side of its breakpoint
    (or everywhere if $w_1 = 0$).
  ])

  #step(3)[
    Can the piecewise linear function~$g$ below, defined on~$[0, 5]$ and with four breakpoints, be represented exactly on~$[0, 5]$
    by such a network? If so, give the parameters of a network.

    #align(center, cetz.canvas(length: 0.9cm, {
      import cetz.draw: *
      let pts = ((0, 0), (1, 2), (2, 1), (3, 1), (4, 3), (5, 2))
      grid((0, 0), (5, 3), step: 1, stroke: 0.4pt + luma(85%))
      line((-0.2, 0), (5.5, 0), mark: (end: ">"), stroke: 0.6pt)
      line((0, -0.2), (0, 3.5), mark: (end: ">"), stroke: 0.6pt)
      for x in range(1, 6) { content((x, -0.35), $#x$) }
      for y in range(1, 4) { content((-0.35, y), $#y$) }
      content((5.7, -0.05), $x$)
      line(..pts, stroke: 1.3pt + orange)
      for p in pts { circle(p, radius: 0.06, fill: orange, stroke: none) }
      content((5.3, 2.05), text(fill: orange, $g$))
    }))

    _Hint: look for a network of the form $N(x) = sum_(j=1)^m a_j sigma(x + b_j)$,
    i.e. with $c = 0$ and $w_j = 1$._
  ]
  #answer(1fr, label: none, solution: [
    *Yes.* The slopes of~$g$ on the successive intervals are $2, -1, 0, 2, -1$,
    so the slope changes by $-3$, $+1$, $+2$ and $-3$ at the breakpoints $1, 2, 3, 4$. Therefore, for $x in [0, 5]$,
    $ g(x) = 2 sigma(x) - 3 sigma(x - 1) + sigma(x - 2) + 2 sigma(x - 3) - 3 sigma(x - 4), $
    a network with $m = 5$ neurons, $c = 0$, $w_j = 1$, and $b_j = 0, -1, -2, -3, -4$.
    One can check, e.g., that the right-hand side equals $3$ at $x = 4$.
  ])
]
