// Typst version of linear_graded4.tex, with the same styling as ../midterms/2026-fall.typ.
// Compile with `typst compile linear_graded4.typ build/linear_graded4-typst.pdf`,
// and the version with solutions with
// `typst compile --input solutions=true linear_graded4.typ build/linear_graded4_solutions-typst.pdf`.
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
#set document(title: "Numerical Analysis: Graded quiz 6, Linear systems" + if solutions { " (solutions)" }, author: "Urbain Vaes")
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
  text(font: sans, size: 1.25em, fill: violet)[Graded quiz 6 --- Linear systems#if solutions [ (solutions)]],
  text(font: sans, weight: "bold")[Name:],
)
#v(0.3em)

// ─── Questions ───────────────────────────────────────────────────────────────
#question("Linear systems", 15)[
  // Bonus item labelled B
  #set enum(numbering: n => text(font: sans, weight: "bold", fill: violet)[#if n > 15 [B] else [#n].])
  True or false? Answer in the grid below.
  In this quiz, $mat(A) = mat(L) + mat(D) + mat(U)$ denotes the decomposition of~$mat(A)$
  into its strictly lower triangular, diagonal and strictly upper triangular parts.
  #if solutions [_Questions 1--15: 1 mark for a correct answer, 0 otherwise._]

  #answer-grid(
    range(1, 16).map(str),
    answers: (false, true, true, true, true, false, false, true, true, true, false, false, false, true, true),
  )

  + #topic[Direct methods]
    The computational cost of the LU decomposition of a dense $n times n$ matrix scales as~$cal(O)(n^2)$.
    #solution[
      *False.* Gaussian elimination requires approximately $2/3 n^3$ floating point operations,
      so its cost scales as~$cal(O)(n^3)$.
      It is the forward and backward substitutions that cost~$cal(O)(n^2)$.
    ]

  + #topic[Direct methods]
    Assume that a lower triangular matrix~$mat(C)$ with positive diagonal entries
    such that $mat(A) = mat(C) mat(C)^T$ has already been calculated.
    Then the linear system $mat(A) vect(x) = vect(b)$ can be solved by one forward substitution
    followed by one backward substitution.
    #solution[
      *True.* Solve $mat(C) vect(y) = vect(b)$ by forward substitution,
      and then $mat(C)^T vect(x) = vect(y)$ by backward substitution, since $mat(C)^T$ is upper triangular.
    ]

  + #topic[Direct methods]
    The following Julia function correctly solves the linear system $mat(L) vect(x) = vect(b)$
    by forward substitution, for every invertible lower triangular matrix~`L`:
    ```julia
    function forward(L, b)
        n = length(b)
        x = zeros(n)
        for i in 1:n
            x[i] = b[i]
            for j in 1:i-1
                x[i] -= L[i, j] * x[j]
            end
            x[i] /= L[i, i]
        end
        return x
    end
    ```
    #solution[
      *True.* The code computes $x_1, x_2, dots, x_n$ in this order, using the formula
      $x_i = 1/ell_(i i) (b_i - sum_(j=1)^(i-1) ell_(i j) x_j)$,
      in which $x_1, dots, x_(i-1)$ have already been calculated.
    ]

  + #topic[Conditioning]
    For every invertible matrix~$mat(A)$, it holds that $kappa_2(mat(A)^(-1)) = kappa_2(mat(A))$.
    #solution[
      *True.* $kappa_2(mat(A)^(-1)) = norm(mat(A)^(-1))_2 norm((mat(A)^(-1))^(-1))_2 = norm(mat(A)^(-1))_2 norm(mat(A))_2 = kappa_2(mat(A))$.
    ]

  + #topic[Conditioning]
    If $mat(A)$ is symmetric positive definite with smallest and largest eigenvalues $lambda_min$ and~$lambda_max$,
    then $kappa_2(mat(A)) = lambda_max \/ lambda_min$.
    #solution[
      *True.* For a symmetric positive definite matrix, $norm(mat(A))_2 = lambda_max$
      and $norm(mat(A)^(-1))_2 = 1 \/ lambda_min$.
    ]

  + #topic[Splitting methods]
    Consider Jacobi's iteration for a dense matrix $mat(A) in real^(n times n)$:
    #numbered($ mat(D) vect(x)^((k+1)) = - (mat(L) + mat(U)) vect(x)^((k)) + vect(b). $) <eq-jacobi>
    The computational cost of one iteration scales as~$cal(O)(n^3)$.
    #solution[
      *False.* One iteration requires a matrix-vector product with $mat(L) + mat(U)$, which costs $cal(O)(n^2)$,
      and a division by the diagonal entries, which costs $cal(O)(n)$.
    ]

  + #topic[Splitting methods]
    The following Julia code, where `x` is an initial guess,
    implements Jacobi's iteration~@eq-jacobi:
    ```julia
    for k in 1:100
        for i in 1:n
            s = b[i]
            for j in 1:n
                if j != i
                    s -= A[i, j] * x[j]
                end
            end
            x[i] = s / A[i, i]
        end
    end
    ```
    #solution[
      *False.* The vector `x` is updated in place,
      so when computing `x[i]`, the new values of `x[1]`, ..., `x[i-1]` are already used.
      This is an implementation of the Gauss--Seidel method $(mat(D) + mat(L)) vect(x)^((k+1)) = - mat(U) vect(x)^((k)) + vect(b)$.
      To implement Jacobi's method, the new iterate should be stored in a separate vector,
      and copied into `x` only at the end of the iteration.
    ]

  + #topic[Splitting methods]
    One iteration of the Gauss--Seidel method $(mat(D) + mat(L)) vect(x)^((k+1)) = - mat(U) vect(x)^((k)) + vect(b)$
    can be performed by forward substitution, without computing the inverse of $mat(D) + mat(L)$.
    #solution[
      *True.* The matrix $mat(D) + mat(L)$ is lower triangular,
      so $vect(x)^((k+1))$ is obtained by forward substitution with right-hand side $vect(b) - mat(U) vect(x)^((k))$.
    ]

  + #block(breakable: false)[#topic[Splitting methods]
    Jacobi's method for the linear system
    $ std.math.mat(10, 1, 2; 1, 10, 3; 2, 1, 10) vect(x) = vect(b) $
    converges to the solution for every initial guess $vect(x)^((0))$ and every $vect(b) in real^3$.
    #solution[
      *True.* The matrix is strictly row diagonally dominant ($10 > 1 + 2$, $10 > 1 + 3$ and $10 > 2 + 1$),
      which is a sufficient condition for the convergence of Jacobi's method.
    ]]

  + #topic[Richardson's method]
    Consider Richardson's iteration for solving $mat(A) vect(x) = vect(b)$:
    #numbered($ vect(x)^((k+1)) = vect(x)^((k)) + omega (vect(b) - mat(A) vect(x)^((k))). $) <eq-richardson>
    If $mat(A) = 2 mat(I)$ and $omega = 1/2$,
    then the iteration~@eq-richardson converges to the solution for every initial guess.
    #solution[
      *True.* Here $mat(I) - omega mat(A) = mat(0)$, whose spectral radius is~$0 < 1$.
      In fact, the iteration reads $vect(x)^((k+1)) = vect(b) \/ 2$,
      so the exact solution is obtained after one iteration, whatever the initial guess.
    ]

  + #topic[Optimization]
    Let $mat(A) in real^(n times n)$ be symmetric and invertible, and let $vect(b) in real^n$.
    Then $vect(x)_*$ is the solution of $mat(A) vect(x) = vect(b)$ if and only if
    $vect(x)_*$ is the minimizer of the function
    $ f(vect(x)) = 1/2 vect(x)^T mat(A) vect(x) - vect(b)^T vect(x). $
    #solution[
      *False.* The gradient of~$f$ is $nabla f(vect(x)) = mat(A) vect(x) - vect(b)$,
      so the solution~$vect(x)_*$ is always a critical point of~$f$,
      but it is a minimizer only if $mat(A)$ is positive definite.
      For example, if $n = 1$ and $mat(A) = -1$, then $f(x) = -x^2/2 - b x$ is not bounded from below and has no minimizer.
    ]

  + #topic[Steepest descent]
    If $mat(A) in real^(n times n)$ is symmetric positive definite,
    then the steepest descent method with optimal step finds the exact solution
    (in exact arithmetic) after at most $n$ iterations.
    #solution[
      *False.* This property holds for the conjugate gradient method, not for steepest descent,
      whose iterates can zigzag towards the solution without ever reaching it
      (see the illustration in the slides).
    ]

  + #topic[Steepest descent]
    Consider the following implementation of the steepest descent method with optimal step,
    for a dense symmetric positive definite matrix `A` of size $n times n$ and a vector `b` of size~$n$:
    ```julia
    x = zeros(n)
    for k in 1:100
        d = A*x - b
        ω = (d'd) / (d'*A*d)
        x = x - ω*d
    end
    ```
    The computational cost of one iteration of the loop scales as~$cal(O)(n)$.
    #solution[
      *False.* Each iteration requires the matrix-vector products `A*x` and `A*d`,
      each of which costs $cal(O)(n^2)$ operations for a dense matrix.
      The other operations (dot products and vector updates) cost only $cal(O)(n)$,
      so the cost of one iteration scales as~$cal(O)(n^2)$.
    ]

  + #topic[Conjugate gradient]
    If $mat(A) in real^(n times n)$ is symmetric positive definite,
    then the conjugate gradient method finds the exact solution (in exact arithmetic) after at most $n$ iterations.
    #solution[
      *True.* The method generates conjugate directions $vect(d)_0, vect(d)_1, dots$,
      and $vect(x)^((k))$ minimizes $f$ over $vect(x)^((0)) + op("Span"){vect(d)_0, dots, vect(d)_(k-1)}$,
      which is the whole space~$real^n$ when $k = n$.
    ]

  + #topic[Conjugate directions]
    Let $mat(A) in real^(n times n)$ be symmetric positive definite,
    and consider the associated inner product $ip(vect(x), vect(y))_mat(A) = vect(x)^T mat(A) vect(y)$.
    Assume that $vect(e)_1, dots, vect(e)_n$ form an orthonormal basis of~$real^n$ for this inner product.
    Then the solution to the linear system $mat(A) vect(x) = vect(b)$ is given by
    $ vect(x)_* = (vect(b)^T vect(e)_1) vect(e)_1 + dots.c + (vect(b)^T vect(e)_n) vect(e)_n. $
    #solution[
      *True.* Expanding $vect(x)_*$ in the orthonormal basis gives
      $vect(x)_* = sum_(i=1)^n ip(vect(e)_i, vect(x)_*)_mat(A) vect(e)_i$,
      and $ip(vect(e)_i, vect(x)_*)_mat(A) = vect(e)_i^T mat(A) vect(x)_* = vect(e)_i^T vect(b) = vect(b)^T vect(e)_i$.
      This is the idea behind the conjugate directions method.
    ]

  + #block(breakable: false)[*Bonus.*
    Complete the following Julia function,
    which solves the linear system $mat(U) vect(x) = vect(b)$ by backward substitution,
    for an invertible upper triangular matrix~`U` and a vector~`b`.
    Recall that the unknowns are computed in the order $x_n, x_(n-1), dots, x_1$, using the formula
    $ x_i = 1/u_(i i) (b_i - sum_(j = i+1)^n u_(i j) x_j). $
    #answer(6cm, label: none, body: ```julia
    function backward(U, b)
        # U is an invertible upper triangular matrix
        n = length(b)
        x = zeros(n)
    ```, bottom: ```julia
        return x
    end
    ```, solution: [
      For example:
      ```julia
      function backward(U, b)
          # U is an invertible upper triangular matrix
          n = length(b)
          x = zeros(n)
          for i in n:-1:1
              x[i] = b[i]
              for j in i+1:n
                  x[i] -= U[i, j] * x[j]
              end
              x[i] /= U[i, i]
          end
          return x
      end
      ```
    ])]
]
