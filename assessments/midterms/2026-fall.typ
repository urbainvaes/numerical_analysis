// Typst version of 2026-fall.tex. Compile with `typst compile 2026-fall.typ`,
// and the version with solutions with `typst compile --input solutions=true 2026-fall.typ 2026-fall_solutions.pdf`.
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
  fill: violet, radius: 0.7em, inset: (x: 0.6em, y: 0.25em),
  text(font: sans, size: 0.8em, weight: "bold", fill: white)[#n #if bonus [bonus] marks],
)

// `bonus: true`: the marks are not counted in the total of the exam
#let exercise(kind, topic, marks, body, bonus: false) = {
  let c = counter("exercise-" + kind)
  c.step()
  counter("claim").update(0)
  context {
    let n = c.get().first()
    [#metadata((kind: kind, number: n, topic: topic, marks: marks, bonus: bonus)) <exercise>]
    block(
      width: 100%, inset: (left: 0.8em, y: 0.45em), below: 1.1em,
      stroke: (left: 3pt + violet), fill: light-violet,
      grid(
        columns: (1fr, auto), align: horizon,
        text(font: sans, size: 1.05em)[
          #text(fill: violet)[#fa-icon(kinds.at(kind).icon, solid: true)]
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
  text(fill: violet)[▸], [(*#marks marks*) #body],
))

// ─── Document setup ──────────────────────────────────────────────────────────
#set document(title: "Numerical Analysis: Midterm exam, Fall 2026" + if solutions { " (solutions)" }, author: "Urbain Vaes")
#set text(font: "Latin Modern Roman", size: 11pt, lang: "en")
#show math.equation: set text(font: "Latin Modern Math")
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
  text(size: 2em, weight: "light", fill: violet)[Midterm exam#if solutions [ --- Solutions]]
  v(0.1em)
  text(size: 1.1em, fill: luma(35%))[Fall $(11111101010)_2$ #h(0.5em) · #h(0.5em) Urbain Vaes]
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
#question("Floating point arithmetic", 15)[
  // Bonus items labelled B1, B2
  #set enum(numbering: n => text(font: sans, weight: "bold", fill: violet)[#if n > 15 [B#(n - 15)] else [#n].])
  True or false? Answer in the grid below.

  #answer-grid(
    ("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "B1", "B2"),
    answers: (true, true, false, true, false, true, true, true, false, true, true, false, false, true, true, true, false),
  )

  + Let $(placeholder)_2$ denote binary representation. Then $(0.0111)_2 + (0.1001)_2 = (1.0)_2$.

  + Let $epsilon_32$ denote the machine epsilon for the `Float32` format, i.e. `eps(Float32)`.
    Then the number~4 is representable exactly in this format,
    and the next representable number is $4 + 4 epsilon_32$.

  + It holds that $(100)_2 times (0.0110)_2 = (11)_2$.

  + In Julia, `Float64(.75) == Float32(.75)` evaluates to `true`.

  + In Julia, the expression `0.1 + 0.2 == 0.3` evaluates to `true`.

  + It holds that $(0.overline(011))_2 = 3/7$.

  + Machine multiplication~$mtimes$ is a _commutative_ operation:
    for any two numbers $x, y in floating_64$, it holds that $x mtimes y = y mtimes x$.

  + There are exactly as many `Float64` numbers in the interval $[1, 2)$ as in the interval $[2, 4)$.

  + Let $epsilon$ denote the machine epsilon of a binary floating point format.
    Then the spacing between successive floating point numbers in the interval $[1/2, 1)$ is equal to $2 epsilon$.

  + In Julia, the expression `1 + eps()/4 == 1` evaluates to `true`.

  + It holds that $(101.101)_2 = 5.625$.

  + A real number has a finite representation in base 2 if and only if it is a rational number.

  + The machine epsilon of a floating point format is the smallest strictly positive number
    that can be represented exactly in the format.

  + If `x` is a `Float16` number and `y` is a `Float64` number,
    then the result of `x + y` is a `Float64` number.

  + In Julia, the expression `eps()/3 + eps()/3 + 1 > 1` evaluates to `true`.

  + *Bonus.* In Julia, the expression `sqrt(1 + 4eps()) == 1 + 2eps()` evaluates to `true`.
    #answer(2cm, label: "Explain briefly", solution: [
      *True.* With $epsilon = 2^(-52)$, the number $1 + 4 epsilon$ is representable, and
      $sqrt(1 + 4 epsilon) = 1 + 2 epsilon - 2 epsilon^2 + cal(O)(epsilon^3)$.
      This is much closer to the representable number $1 + 2 epsilon$ than half the spacing $epsilon slash 2$,
      and `sqrt` is correctly rounded, so the result is exactly $1 + 2 epsilon$.
    ])

  + *Bonus.* In Julia, the expression `(1 + 2eps()/3) - 1 == 2eps()/3` evaluates to `true`.
    #answer(2cm, label: "Explain briefly", solution: [
      *False.* The number $1 + 2 epsilon slash 3$ is closer to $1 + epsilon$ than to $1$,
      so the addition is rounded to $1 + epsilon$.
      The subtraction is then exact and gives $epsilon != 2 epsilon slash 3$.
    ])

  #solution[
    Below, $epsilon = 2^(-52)$ denotes the machine epsilon of `Float64`.
    + *True:* $(0.0111)_2 + (0.1001)_2 = 7/16 + 9/16 = 1$.
    + *True:* $4 = 2^2 times (1.0)_2$ is representable,
      and the spacing between successive `Float32` numbers in $[4, 8)$ is $2^2 epsilon_32$.
    + *False:* $(100)_2 times (0.0110)_2 = 4 times 3/8 = 3/2 = (1.1)_2$.
    + *True:* $0.75 = (0.11)_2$ is exactly representable in both formats.
    + *False:* $0.1$, $0.2$ and $0.3$ are not exactly representable,
      and `0.1 + 0.2` evaluates to `0.30000000000000004`.
    + *True:* if $x = (0.overline(011))_2$, then $2^3 x = 3 + x$, so $x = 3/7$.
    + *True:* $x mtimes y$ is the rounding of $x y = y x$.
    + *True:* each interval $[2^e, 2^(e+1))$ contains $2^52$ numbers $2^e (1 + k epsilon)$, $k in {0, dots, 2^52 - 1}$.
    + *False:* the spacing in $[1, 2)$ is $epsilon$, so the spacing in $[1/2, 1)$ is $epsilon slash 2$.
    + *True:* $1 + epsilon slash 4$ is closer to $1$ than to $1 + epsilon$, so it is rounded to $1$.
    + *True:* $(101.101)_2 = 4 + 1 + 1/2 + 1/8 = 5.625$.
    + *False:* the expansion is finite if and only if the number is of the form $m slash 2^k$;
      for example, $1/3 = (0.overline(01))_2$.
    + *False:* the machine epsilon is the distance between $1$ and the next representable number;
      much smaller positive numbers, such as $2^(-1074)$ in `Float64`, are representable.
    + *True:* `x` is promoted to `Float64` before the addition.
    + *True:* the sum is evaluated from left to right; `eps()/3 + eps()/3` is approximately $2 epsilon slash 3$,
      which is larger than $epsilon slash 2$, so adding~$1$ rounds to $1 + epsilon > 1$.
  ]
]

#pagebreak()

// ─── Implementation exercise 1 ───────────────────────────────────────────────
#implementation("Julia basics", 10)[
  Let $f(x) = ee^(-x) cos(pi x)$.
  Write Julia code performing the following tasks, _without using any loop_
  (comprehensions are allowed).
  You may assume that the `Plots` library is loaded.

  #task[Functions][
  Define a Julia function `f` that returns $f(x)$ for a number~`x`.
  ]
  #answer(1fr, label: none, solution: [
  ```julia
  f(x) = exp(-x) * cos(pi * x)
  ```
  ])

  #task[Broadcasting][
  Let `x = LinRange(0, 2, 101)`.
  Using the function `f`, construct the vector `y` containing the values of~$f$ at the points of~`x`.
  ]
  #answer(1fr, label: none, solution: [
  ```julia
  y = f.(x)
  ```
  ])

  #task[Slicing][
  Using `x` and `y`,
  construct the vector of the 100 finite difference approximations
  $(y_(i+1) - y_i) / (x_(i+1) - x_i)$ of the derivative~$f'$.
  ]
  #answer(1fr, label: none, solution: [
  ```julia
  d = (y[2:end] - y[1:end-1]) ./ (x[2:end] - x[1:end-1])
  ```
  Alternatively, `d = diff(y) ./ diff(x)`.
  ])

  #task[Matrices][
  Let `z = [0, 0.5, 1.5, 2]`.
  Construct the matrix $mat(V) in real^(4 times 4)$ whose entry on the $i$-th row and $j$-th column is $V_(i j) = z_i^(j-1)$.
  ]
  #answer(1fr, label: none, solution: [
  ```julia
  V = z .^ (0:3)'   # or [zi^(j-1) for zi in z, j in 1:4]
  ```
  ])

  #task[Plotting][
  Plot on the same graph, over the interval~$[0, 2]$,
  the function~$f$ together with the function $g(x) = ee^(-x)$,
  ideally with a legend indicating which curve is which.
  ]
  #answer(1fr, label: none, solution: [
  ```julia
  plot(f, 0, 2, label="f")
  plot!(x -> exp(-x), 0, 2, label="g")
  ```
  ])
]

#pagebreak()

// ─── Question 2 ──────────────────────────────────────────────────────────────
#question("Interpolation", 10)[
  Are the following statements true or false? Justify your answers.
  Recall that~$poly_d$ denotes the set of polynomials of degree at most~$d$.

  #claim[
    Assume that $x_0 < x_1 < x_2$ and $y_0, y_1, y_2$ are given real numbers.
    Then there exists a _unique_ polynomial~$p in poly_3$ such that
    $p(x_i) = y_i$ for all $i in {0, 1, 2}$.
    Prove or disprove from first principles,
    i.e. without merely invoking a theorem from class.
  ]
  #answer(1fr, solution: [
    *False.*
    _Existence:_ the polynomial
    $ p(x) = y_0 ((x - x_1)(x - x_2))/((x_0 - x_1)(x_0 - x_2)) + y_1 ((x - x_0)(x - x_2))/((x_1 - x_0)(x_1 - x_2)) + y_2 ((x - x_0)(x - x_1))/((x_2 - x_0)(x_2 - x_1)) $
    belongs to $poly_2 subset poly_3$, and $p(x_i) = y_i$ because each fraction equals 1 at one node and 0 at the other two.
    _Non-uniqueness:_ for any $c in real$,
    the polynomial $p(x) + c (x - x_0)(x - x_1)(x - x_2) in poly_3$ takes the same values at the nodes.
    Uniqueness only holds in $poly_2$.
  ])

  #claim[
    Assume that $x_0 < x_1 < dots.c < x_n$,
    and let $ell_0, dots, ell_n in poly_n$ denote the associated Lagrange basis polynomials,
    so that $ell_i (x_j) = 1$ if $i = j$ and $ell_i (x_j) = 0$ otherwise.
    Then it holds that
    $ forall x in real, quad sum_(i=0)^n ell_i (x) = 1. $
  ]
  #answer(1fr, solution: [
    *True.*
    The polynomial $q = sum_(i=0)^n ell_i - 1$ belongs to $poly_n$ and satisfies
    $q(x_j) = sum_(i=0)^n ell_i (x_j) - 1 = 1 - 1 = 0$ for all $j in {0, dots, n}$.
    A nonzero polynomial of degree at most~$n$ has at most~$n$ roots,
    so $q$, which has $n+1$ distinct roots, is the zero polynomial.
  ])

  #claim[
    Let $p in poly_d$ be a polynomial of degree $d >= 2$,
    and let $q colon real -> real$ be given by
    $ q(x) = p(x+2) - 2 p(x+1) + p(x). $
    Then it holds that~$q in poly_(d-2)$.
  
    _Hint: it may be useful to express~$q$ using the difference operator $Delta f(x) := f(x+1) - f(x)$._
  ]
  #answer(1fr, solution: [
    *True.*
    By definition, $Delta (Delta p)(x) = Delta p(x+1) - Delta p(x) = p(x+2) - 2 p(x+1) + p(x)$, so $q = Delta^2 p$.
    If $p(x) = c x^k + r(x)$ with $c != 0$, $k >= 1$ and $r in poly_(k-1)$, then
    $ Delta p(x) = c ((x+1)^k - x^k) + Delta r(x) = c k x^(k-1) + (text("terms of degree") <= k - 2), $
    so $Delta$ lowers the degree by exactly one (and maps constants to 0).
    Applying $Delta$ twice gives $q = Delta^2 p in poly_(d-2)$, and in fact $q$ has degree exactly $d - 2$.
  ])

  #claim[
    Let $f in C^infinity [a, b]$,
    and let $f_n$ denote the _piecewise linear_ interpolant of~$f$
    on a uniform mesh of~$[a, b]$ with $n$ cells, of size $h_n = (b-a)/n$.
    Then it holds that
    $ lim_(n -> infinity) n (max_(x in [a, b]) lr(|f(x) - f_n (x)|)) = 0. $
  ]
  #answer(1fr, solution: [
    *True.*
    Let $x_i = a + i h_n$ denote the mesh points, and fix $x in [x_i, x_(i+1)]$.
    By the interpolation error formula, there exists $xi in [x_i, x_(i+1)]$ such that
    $ f(x) - f_n (x) = (f''(xi))/2 (x - x_i) (x - x_(i+1)). $
    Since $|(x - x_i)(x - x_(i+1))| <= h_n^2 slash 4$, it follows that
    $ max_(x in [a, b]) |f(x) - f_n (x)| <= h_n^2 / 8 max_(x in [a, b]) |f''(x)| = ((b-a)^2)/(8 n^2) max_(x in [a, b]) |f''(x)|, $
    so $n max_(x in [a, b]) |f(x) - f_n (x)| <= C slash n -> 0$.
    (The statement would be false with $n^2$ instead of $n$: for $f(x) = x^2$, the error is exactly $h_n^2 slash 4$.)
  ])
]

#pagebreak()

// ─── Question 3 ──────────────────────────────────────────────────────────────
#question("Interpolation (open-ended)", 5)[
  A continuous function $f colon [a, b] -> real$ can be approximated
  either by a single polynomial of degree~$n$ interpolating~$f$ at $n+1$ nodes,
  or by a piecewise polynomial of fixed low degree (for example, piecewise linear)
  interpolating~$f$ on a mesh of $[a, b]$ with $n$ cells.
  Compare these two approaches.
  For example, how does the interpolation error behave as $n$ increases in each case,
  and on which properties of~$f$ and of the nodes does this behavior depend?
  In which situations would you prefer one approach over the other? \
  _Illustrate your answer with examples of your choice, but go beyond merely stating formulas._

  #answer(1fr, label: none, solution: [
    Many answers are possible; a good answer contains elements such as the following.
    - _Global interpolation._ The error is
      $f(x) - p_n (x) = f^((n+1)) (xi) / (n+1)! product_(i=0)^n (x - x_i)$,
      so it depends both on the growth of the derivatives of~$f$ and on the nodes.
      For equidistant nodes, the interpolant may diverge as $n -> infinity$ even for smooth~$f$
      (Runge phenomenon, e.g. $f(x) = 1 slash (1 + 25 x^2)$ on $[-1, 1]$).
      With Chebyshev nodes, which minimize $max |product_i (x - x_i)|$,
      convergence is very fast (exponential) for analytic functions.
    - _Piecewise interpolation._ The error is local: for piecewise linear interpolation and $f in C^2$,
      it is bounded by $h^2 / 8 max |f''|$ with $h = (b-a) slash n$,
      so the interpolant converges for any choice of $n$, at a rate set by the local degree.
      It also converges (more slowly) for merely continuous~$f$,
      and an irregular behavior of~$f$ in one region only affects nearby cells.
    - _Comparison._ Global interpolation can be very accurate with few nodes for smooth (analytic) functions,
      provided the nodes are chosen well, and gives a single smooth formula.
      Piecewise interpolation is more robust: it works with equidistant data,
      for functions of limited smoothness, and for large~$n$,
      but converges only algebraically and its derivatives are discontinuous.
  ])
]

#pagebreak()

// ─── Implementation exercise 2 ───────────────────────────────────────────────
#implementation("Approximation", 5)[
  Write Julia code that computes and plots the polynomial~$p in poly_2$
  that best approximates the following data in the least squares sense,
  i.e. that minimizes
  $ sum_i lr(|p(x_i) - y_i|)^2, $
  for the following data:
  #align(center, table(
    columns: 7, stroke: (x, y) => if x == 0 { (right: 0.6pt) },
    inset: (x: 0.8em, y: 0.5em), align: center,
    table.hline(y: 1, stroke: 0.6pt),
    $x_i$, $0$, $1$, $2$, $3$, $4$, $5$,
    $y_i$, $1.1$, $1.9$, $5.2$, $9.8$, $17.1$, $26.0$,
  ))
  The plot should display both the data points and the graph of the polynomial over an appropriate range.
  Do not use any other library than the ones already imported.

  #answer(1fr, label: none, body: ```julia
  using LinearAlgebra
  using Plots
  # Write your code here
  ```, solution: [
    The coefficients $alpha$ of $p(x) = alpha_0 + alpha_1 x + alpha_2 x^2$ solve the normal equations $mat(A)^T mat(A) alpha = mat(A)^T y$:
    ```julia
    using LinearAlgebra
    using Plots
    x = [0, 1, 2, 3, 4, 5]
    y = [1.1, 1.9, 5.2, 9.8, 17.1, 26.0]
    A = [xi^j for xi in x, j in 0:2]
    α = (A' * A) \ (A' * y)   # or A \ y
    p(t) = α[1] + α[2] * t + α[3] * t^2
    scatter(x, y, label="Data")
    plot!(p, -0.5, 5.5, label="Least squares approximation")
    ```
    This gives $p(x) approx 1.068 - 0.053 x + 1.009 x^2$.
  ])
]

#pagebreak()

// ─── Question 4 ──────────────────────────────────────────────────────────────
#question("Numerical integration", 10)[
  Are the following statements true or false?
  Justify your answers.

  #claim[
    The degree of precision of the following quadrature rule is 2:
    $ integral_(-1)^1 u(x) dif x approx 1/3 u(-1) + 4/3 u(0) + 1/3 u(1). $
  ]
  #answer(1fr, solution: [
    *False.*
    The rule is exact for $1$ (it gives $2$) and $x^2$ (it gives $2/3$),
    and by symmetry for $x$ and $x^3$, for which both sides vanish.
    For $x^4$, it gives $2/3 != 2/5$.
    The degree of precision is therefore~3, not~2.
  ])

  #claim[
    The degree of precision of the following quadrature rule is 5:
    $ integral_0^1 u(x) dif x approx u(1/2) + 1/24 u''(1/2). $
  ]
  #answer(1fr, solution: [
    *False.*
    Write $u$ in terms of $t = x - 1/2$, so that the integral is over $t in [-1/2, 1/2]$ and the nodes are at $t = 0$.
    The rule is exact for $1$, for $t$ and $t^3$ (both sides vanish),
    and for $t^2$: $integral_(-1/2)^(1/2) t^2 dif t = 1/12 = 1/24 times 2$.
    For $t^4$, the rule gives $0$ whereas $integral_(-1/2)^(1/2) t^4 dif t = 1/80$.
    The degree of precision is therefore~3, not~5.
  ])

  #claim[
    Let $x_1 < dots.c < x_n$ be distinct nodes in $[-1, 1]$.
    If the quadrature rule
    $ integral_(-1)^1 u(x) dif x approx sum_(i=1)^n w_i u(x_i) $
    has a degree of precision at least~$n - 1$, then its weights are given by
    $ w_i = integral_(-1)^1 ell_i (x) dif x, wide ell_i (x) = product_(j != i) (x - x_j)/(x_i - x_j), wide i = 1, dots, n. $
  ]
  #answer(1fr, solution: [
    *True.*
    Each $ell_i$ belongs to $poly_(n-1)$, so the rule integrates it exactly.
    Since $ell_i (x_j) = 1$ if $i = j$ and $0$ otherwise,
    $ integral_(-1)^1 ell_i (x) dif x = sum_(j=1)^n w_j ell_i (x_j) = w_i. $
  ])

  #pagebreak()
  #claim[
    Let $x_1, dots, x_n$ and $w_1, dots, w_n$ denote the nodes and weights of the $n$-point Gauss--Legendre rule on~$[-1, 1]$.
    Then the $n$-point Gauss--Legendre rule on a general interval~$[a, b]$ is given by
    $ integral_a^b u(x) dif x approx sum_(i=1)^n w_i u(a + (b-a)/2 (x_i + 1)). $
  ]
  #answer(1fr, solution: [
    *False.*
    The nodes are mapped correctly, but the change of variables $x = a + (b-a)/2 (t + 1)$
    has Jacobian $(b-a)/2$, by which the weights must be multiplied.
    For example, with $u = 1$ the formula gives $sum_i w_i = 2$ instead of $b - a$.
  ])

  #claim[
    There exist nodes $x_1, x_2 in [-1, 1]$ and weights $w_1, w_2 in real$ such that the following quadrature rule has a degree of precision equal to~4:
    $ integral_(-1)^1 u(x) dif x approx w_1 u(x_1) + w_2 u(x_2). $
  ]
  #answer(1fr, solution: [
    *False.*
    For any nodes $x_1, x_2$, the polynomial $u(x) = (x - x_1)^2 (x - x_2)^2$ belongs to $poly_4$,
    is nonnegative and not identically zero, so $integral_(-1)^1 u(x) dif x > 0$,
    whereas the rule gives $w_1 u(x_1) + w_2 u(x_2) = 0$.
    With two nodes, the highest possible degree of precision is~3
    (two-point Gauss--Legendre rule, with nodes $plus.minus 1 slash sqrt(3)$ and weights 1).
  ])
]

#pagebreak()

// ─── Question 5 ──────────────────────────────────────────────────────────────
#question("Numerical integration (open-ended)", 5)[
  Composite quadrature rules are obtained by partitioning the integration interval into~$N$ cells of size~$h$
  and applying a simple quadrature rule within each cell.
  Discuss how the error of a composite rule behaves as $h -> 0$,
  and how this behavior is related to the degree of precision of the underlying simple rule. \
  _Illustrate your answer with Simpson's rule, considering both the simple rule and its composite version,
  but go beyond merely stating formulas._

  #answer(1fr, label: none, solution: [
    A good answer contains the following elements.
    - If the simple rule has degree of precision~$d$, then on a cell of size~$h$
      it integrates exactly the Taylor polynomial of degree~$d$ of~$u$ at the center of the cell.
      The error on the cell is therefore bounded by the integral of the Taylor remainder,
      which is of order $h^(d+1)$ times the length~$h$ of the cell, i.e. $cal(O)(h^(d+2))$, for $u in C^(d+1)$.
    - Summing over the $N = (b-a) slash h$ cells, the error of the composite rule is $cal(O)(h^(d+1))$.
    - Simpson's rule is built on three points, so it is exact for $poly_2$ by construction,
      and also for $x^3$ by symmetry, but not for $x^4$: its degree of precision is $d = 3$.
      The error is $cal(O)(h^5)$ per cell and $cal(O)(h^4)$ for the composite rule, provided $u in C^4$:
      doubling~$N$ divides the error by about~16.
    - For less regular functions, the convergence is slower than predicted.
  ])
]

#pagebreak()

// ─── Implementation exercise 3 ───────────────────────────────────────────────
#implementation("Numerical integration", 10)[
  Consider the following quadrature rule:
  $ integral_(-1)^1 u(x) dif x approx 1/12 (11 u(-3/5) + u(-1/5) + u(1/5) + 11 u(3/5)). $

  #step(2)[
    Write a function `simple_rule(u)` that returns the approximation of $integral_(-1)^1 u(x) dif x$ given by this quadrature rule.
  ]
  #answer(1fr, label: none, body: ```julia
  function simple_rule(u)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    ```julia
    function simple_rule(u)
        return (11u(-3/5) + u(-1/5) + u(1/5) + 11u(3/5)) / 12
    end
    ```
  ])

  #step(3)[
    Use the function `simple_rule` to determine numerically the degree of precision of the rule,
    by applying it to the monomials $u(x) = x^d$ for $d in {0, 1, 2, dots}$.
    What is the degree of precision?
  ]
  #answer(1fr, label: none, body: ```julia
  # Write your code here
  ```, solution: [
    ```julia
    for d in 0:5
        exact = iseven(d) ? 2 / (d + 1) : 0.0
        println("d = $d: error = ", simple_rule(x -> x^d) - exact)
    end
    ```
    The error is zero for $d <= 3$ but not for $d = 4$ (it is about $-0.162$),
    so the degree of precision is~3.
  ])

  #pagebreak()
  #step(5)[
    Write a function `composite_rule(u, a, b, N)`
    that returns an approximation of the integral
    $ integral_a^b u(x) dif x, $
    obtained by partitioning the integration interval $[a, b]$ into $N$ cells,
    and applying the quadrature rule within each cell.
    Your function should call the function `simple_rule` you wrote in the previous item.
  ]
  #answer(1fr, label: none, body: ```julia
  function composite_rule(u, a, b, N)
      # Write your code here
  ```, bottom: ```julia
  end
  ```, solution: [
    On the cell with center~$m$ and size~$h$, the change of variables $x = m + h/2 t$ gives
    $integral_(m - h slash 2)^(m + h slash 2) u(x) dif x = h/2 integral_(-1)^1 u(m + h/2 t) dif t$:
    ```julia
    function composite_rule(u, a, b, N)
        h = (b - a) / N
        result = 0.0
        for i in 0:N-1
            m = a + (i + 1/2) * h
            result += h/2 * simple_rule(t -> u(m + h/2 * t))
        end
        return result
    end
    ```
  ])
]

#pagebreak()

// ─── Question 6 (bonus) ──────────────────────────────────────────────────────
#question("Numerical integration (open-ended)", 5, bonus: true)[
  Let $hat(I)(h)$ denote the approximation of an integral~$I$ given by a composite quadrature rule with step size~$h$,
  and assume that
  $ hat(I)(h) = I + C h^p + cal(O)(h^q), $
  for some constant~$C != 0$ independent of~$h$ and some exponents~$q > p > 0$.
  Explain how Richardson extrapolation can be used to obtain a more accurate approximation
  from the two approximations~$hat(I)(h)$ and~$hat(I)(2h)$. \
  _Illustrate your answer with the composite trapezoidal rule, but go beyond merely stating formulas._

  #answer(1fr, label: none, solution: [
    By assumption, $hat(I)(h) = I + C h^p + cal(O)(h^q)$ and $hat(I)(2h) = I + 2^p C h^p + cal(O)(h^q)$.
    Eliminating $C h^p$ between these two equations gives
    $ (2^p hat(I)(h) - hat(I)(2h)) / (2^p - 1) = I + cal(O)(h^q), $
    which is more accurate than $hat(I)(h)$ since $q > p$.
    The same idea gives an estimate of the error of $hat(I)(h)$ that does not require~$I$:
    $I - hat(I)(h) approx (hat(I)(h) - hat(I)(2h)) / (2^p - 1)$.

    For the composite trapezoidal rule~$T(h)$ and a smooth integrand, $p = 2$ and $q = 4$, so
    $ (4 T(h) - T(2h)) / 3 = I + cal(O)(h^4). $
    This combination coincides with the composite Simpson rule.
    Applying the idea repeatedly to eliminate higher-order terms leads to Romberg's method.
    The method relies on the error expansion,
    which requires the integrand to be smooth enough; otherwise there is no gain.
  ])
]
