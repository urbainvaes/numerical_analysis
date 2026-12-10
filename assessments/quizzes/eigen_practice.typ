// Practice quiz on eigenvalue problems, with the same template as linear_graded4.typ.
// Compile with `typst compile eigen_practice.typ build/eigen_practice.pdf`,
// and the version with solutions with
// `typst compile --input solutions=true eigen_practice.typ build/eigen_practice_solutions.pdf`.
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
#set document(title: "Numerical Analysis: Practice quiz, Eigenvalue problems" + if solutions { " (solutions)" }, author: "Urbain Vaes")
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
  text(font: sans, size: 1.25em, fill: violet)[Practice quiz --- Eigenvalue problems#if solutions [ (solutions)]],
  text(font: sans, weight: "bold")[Name:],
)
#v(0.3em)


// ─── Questions ───────────────────────────────────────────────────────────────
#question("Eigenvalue problems", 15)[
  True or false? Answer in the grid below.
  In this quiz, $mat(A) in real^(n times n)$ denotes a square matrix,
  and $norm(dot)$ is the Euclidean norm.
  When $mat(A)$ is symmetric, its eigenvalues are denoted by $lambda_1, dots, lambda_n$,
  ordered so that $abs(lambda_1) >= abs(lambda_2) >= dots >= abs(lambda_n)$,
  and $vect(v)_1, dots, vect(v)_n$ denote associated eigenvectors forming an orthonormal basis of~$real^n$.
  #if solutions [_Questions 1--15: 1 mark for a correct answer, 0 otherwise._]

  #answer-grid(
    range(1, 16).map(str),
    answers: (true, true, false, true, false, true, false, true, false, true, true, false, false, false, false),
  )

  + #topic[Symmetric matrices]
    If $mat(A)$ is symmetric, then all its eigenvalues are real,
    and there exists an orthonormal basis of~$real^n$ made of eigenvectors of~$mat(A)$.
    #solution[
      *True.* This is the spectral theorem: $mat(A) = mat(Q) mat(D) mat(Q)^T$
      with $mat(Q)$ orthogonal and $mat(D)$ real diagonal.
      The columns of~$mat(Q)$ are the orthonormal eigenvectors.
      This is the setting of the convergence results for the power iteration in this quiz.
    ]

  + #topic[Power iteration]
    Consider the power iteration
    #numbered($ vect(x)_(k+1) = (mat(A) vect(x)_k) / norm(mat(A) vect(x)_k). $) <eq-power>
    Assume that $mat(A)$ is symmetric with eigenvalues $3, 2, 1$,
    and that $vect(x)_0$ is not orthogonal to~$vect(v)_1$.
    Then the Rayleigh quotient $vect(x)_k^T mat(A) vect(x)_k$ converges to~$3$ as $k -> infinity$.
    #solution[
      *True.* The iterate $vect(x)_k$ converges to $plus.minus vect(v)_1$, where $lambda_1 = 3$,
      so $vect(x)_k^T mat(A) vect(x)_k -> vect(v)_1^T mat(A) vect(v)_1 = 3$.
    ]

  + #topic[Power iteration]
    Assume that $mat(A)$ is symmetric, with largest eigenvalue in modulus equal to~$-1$.
    Then the power iteration~@eq-power converges _in the usual sense_ to an eigenvector of~$mat(A)$ for every initial guess $vect(x)_0$.
    _Hint: consider a $1 times 1$ matrix._
    #solution[
      *False.* For the $1 times 1$ matrix $mat(A) = (-1)$ and $vect(x)_0 = 1$,
      the iterates are $vect(x)_k = (-1)^k$, which do not converge.
      In general, if the dominant eigenvalue is negative, the iterates alternate in sign, $vect(x)_k approx (-1)^k vect(v)_1$,
      so they converge only up to sign.
      The Rayleigh quotient $vect(x)_k^T mat(A) vect(x)_k$, however, converges to the dominant eigenvalue.
    ]

  + #topic[Power iteration]
    Assume that $mat(A)$ is symmetric with $lambda_1 > abs(lambda_2)$,
    and that $vect(x)_0$ is not orthogonal to~$vect(v)_1$.
    Then there is a constant $C$ such that the iterates of~@eq-power satisfy, for all $k$,
    $ min(norm(vect(x)_k - vect(v)_1), norm(vect(x)_k + vect(v)_1)) <= C abs(lambda_2 / lambda_1)^k. $
    #solution[
      *True.* This is the convergence result for the power iteration:
      the error decreases geometrically, at a rate given by the ratio $abs(lambda_2 \/ lambda_1)$.
    ]

  + #topic[Power iteration]
    Assume that $mat(A)$ is symmetric with eigenvalues $3, 2, 1$.
    If $vect(x)_0 = vect(v)_2$, then, in exact arithmetic, the power iteration~@eq-power converges _essentially_ to~$vect(v)_1$.
    #solution[
      *False.* Since $vect(v)_2$ is an eigenvector, $mat(A) vect(x)_0 = 2 vect(v)_2$,
      so in exact arithmetic $vect(x)_k = vect(v)_2$ for all~$k$:
      the iteration stays at~$vect(v)_2$, which is orthogonal to~$vect(v)_1$.
      (In floating point arithmetic, round-off errors usually introduce a small component along~$vect(v)_1$,
      which eventually dominates.)
    ]

  + #topic[Inverse iteration]
    For every $mu in real$, the matrices $mat(A)$ and $mat(A) - mu mat(I)$ have the same eigenvectors,
    and $lambda$ is an eigenvalue of $mat(A)$ if and only if $lambda - mu$ is an eigenvalue of $mat(A) - mu mat(I)$.
    #solution[
      *True.* $mat(A) vect(v) = lambda vect(v)$ if and only if $(mat(A) - mu mat(I)) vect(v) = (lambda - mu) vect(v)$.
    ]

  + #topic[Inverse iteration]
    Consider the inverse iteration with shift~$mu in real$, that is the power iteration applied to $(mat(A) - mu mat(I))^(-1)$:
    #numbered($ vect(x)_(k+1) = ((mat(A) - mu mat(I))^(-1) vect(x)_k) / norm((mat(A) - mu mat(I))^(-1) vect(x)_k). $) <eq-inverse>
    This iteration converges in general to an eigenvector associated with the eigenvalue of~$mat(A)$ that is _farthest_ from~$mu$.
    #solution[
      *False.* The eigenvalues of $(mat(A) - mu mat(I))^(-1)$ are the numbers $1 \/ (lambda_i - mu)$,
      whose modulus is largest for the eigenvalue $lambda_i$ _closest_ to~$mu$.
    ]

  + #topic[Inverse iteration]
    In the inverse iteration~@eq-inverse, if the LU decomposition of $mat(A) - mu mat(I)$ is calculated once before the first iteration,
    then each iteration costs $cal(O)(n^2)$ floating point operations.
    #solution[
      *True.* Each iteration requires solving $(mat(A) - mu mat(I)) vect(y) = vect(x)_k$,
      which costs $cal(O)(n^2)$ operations by forward and backward substitution once the LU decomposition is known.
    ]

  + #topic[Inverse iteration]
    Assume that $mat(A)$ is symmetric with eigenvalues $1, 2, 4$.
    Then the inverse iteration~@eq-inverse with shift $mu = 5$ converges, for _any_ initial guess,
    to an eigenvector associated with the eigenvalue~$4$.
    #solution[
      *False.* The eigenvalue closest to~$mu = 5$ is indeed $lambda_1 = 4$,
      but the convergence fails for some initial guesses.
      For example, if $vect(x)_0 = vect(v)_2$, then $vect(x)_k = plus.minus vect(v)_2$ for all~$k$.
      Moreover, the dominant eigenvalue of $(mat(A) - 5 mat(I))^(-1)$ is $1 \/ (4 - 5) = -1$, which is negative,
      so even when $vect(x)_0$ is not orthogonal to~$vect(v)_1$,
      the iterates behave as $(-1)^k vect(v)_1$ and converge only essentially, that is up to sign (see Question~3).
    ]

  + #topic[Inverse iteration]
    Assume that $mat(A)$ is symmetric with eigenvalues $1, 2, 4$.
    Then the inverse iteration~@eq-inverse with shift $mu = 0$ converges, for a generic initial guess,
    to an eigenvector associated with the eigenvalue~$1$, and the error decreases as $cal(O)(2^(-k))$.
    #solution[
      *True.* The eigenvalues of $mat(A)^(-1)$ are $1, 1\/2, 1\/4$,
      so the power iteration applied to $mat(A)^(-1)$ converges with rate $(1\/2) \/ 1 = 1\/2$.
    ]

  + #topic[Rayleigh quotient iteration]
    For a symmetric matrix~$mat(A)$, the Rayleigh quotient iteration,
    which is the inverse iteration~@eq-inverse with the shift~$mu$ replaced at each iteration by $mu_k = vect(x)_k^T mat(A) vect(x)_k$ (assuming~$vect(x)_k$ is normalized),
    has the following property:
    if the shifts $mu_k$ converge to an eigenvalue~$lambda_i$ of~$mat(A)$, then there is a constant~$C$ such that, for all~$k$,
    $ abs(mu_(k+1) - lambda_i) <= C abs(mu_k - lambda_i)^3. $
    #solution[
      *True.* This is the cubic convergence of the Rayleigh quotient iteration:
      the number of correct digits of the eigenvalue roughly triples at each iteration.
      It relies on the fact that, for symmetric matrices, the Rayleigh quotient is a second-order accurate approximation of the eigenvalue.
    ]

  + #topic[Rayleigh quotient iteration]
    For a symmetric matrix~$mat(A)$, the Rayleigh quotient iteration started from~$vect(x)_0$,
    when it converges, always converges to the eigenvalue of~$mat(A)$ closest to the initial shift~#box($mu_0 = vect(x)_0^T mat(A) vect(x)_0$).
    #solution[
      *False.* Unlike the inverse iteration with a fixed shift, the shift changes at each iteration,
      and the limit depends on~$vect(x)_0$.
      For example, let $mat(A) = op("diag")(1, 2, 10)$ and $vect(x)_0 = (2, 0, 1)^T \/ sqrt(5)$.
      Then $mu_0 = (4 + 10) \/ 5 = 2.8$, which is closest to the eigenvalue~$2$.
      But $vect(x)_0$ has no component along the eigenvector $vect(e)_2$,
      and neither do the next iterates,
      so the iteration cannot converge to the eigenvalue~$2$.
      In fact, the shifts are $mu_1 approx 1.14$, $mu_2 approx 1.00003$, ..., converging to the eigenvalue~$1$.
    ]

  + #topic[Deflation]
    Let `power_iteration(A, x0, niter)` be a function which applies `niter` steps of the power iteration~@eq-power
    to the matrix `A`, starting from `x0`,
    and returns the Rayleigh quotient $vect(x)^T mat(A) vect(x)$ and the vector $vect(x)$ obtained at the last iteration.
    Consider the following function:
    ```julia
    function deflation(A, x0, niter)
        λ, v = power_iteration(A, x0, niter)
        B = A - λ * v * v'
        μ, w = power_iteration(B, x0, niter)
        return λ, μ
    end
    ```
    Assume that $mat(A)$ is symmetric with eigenvalues $5, 1, -4$, and that `x0` is a generic initial guess.
    Then, for large `niter`, the outputs `λ` and `μ` of `deflation(A, x0, niter)` are close to $5$ and~$1$,
    the two largest eigenvalues of~$mat(A)$.
    #solution[
      *False.* For large `niter`, $lambda approx lambda_1 = 5$ and $vect(v) approx plus.minus vect(v)_1$,
      so $mat(B) approx mat(A) - 5 vect(v)_1 vect(v)_1^T$,
      which has the same eigenvectors as~$mat(A)$ and eigenvalues $0, 1, -4$.
      The power iteration applied to~$mat(B)$ finds the eigenvalue of largest _modulus_,
      so `λ` is close to~$5$ but `μ` is close to $lambda_2 = -4$, not to~$1$.
      (The iterates alternate in sign since $-4 < 0$, but the Rayleigh quotient converges.)
    ]

  + #topic[Sparse matrices]
    In the coordinate (COO) format, a sparse matrix $mat(A) in real^(n times n)$ with $m$ nonzero entries
    is stored as three vectors `rows`, `cols` and `vals` of length~$m$,
    such that the nonzero entries are $a_(i j)$ with $i = $ `rows[k]`, $j = $ `cols[k]` and $a_(i j) = $ `vals[k]`, for $k = 1, dots, m$.
    The following function computes the matrix-vector product $mat(A) vect(x)$:
    ```julia
    function coo_matvec(rows, cols, vals, x)
        y = zeros(length(x))
        for k in 1:length(vals)
            y[rows[k]] += vals[k] * x[cols[k]]
        end
        return y
    end
    ```
    The number of floating point operations of `coo_matvec` scales as $cal(O)(n^2)$,
    whatever the number $m$ of nonzero entries.
    #solution[
      *False.* The loop has $m$ iterations, each with one multiplication and one addition,
      so `coo_matvec` requires $2 m$ floating point operations, which can be much smaller than~$n^2$.
      For example, if each row has at most 3 nonzero entries, then $m <= 3 n$ and the cost is $cal(O)(n)$.
      With this function, one step of the power iteration~@eq-power costs $cal(O)(m + n)$ operations,
      which is what makes the power iteration efficient for large sparse matrices,
      such as the transition matrix of a random walk on a graph.
    ]

  + #topic[Power iteration]
    Consider the following function, which applies the power iteration~@eq-power to the matrix $mat(A)^2$:
    ```julia
    function power_squared(A, x0, niter)
        x = x0 / norm(x0)
        λ = 0.0
        for k in 1:niter
            y = A * (A * x)
            x = y / norm(y)
            λ = x' * A * x
        end
        return λ
    end
    ```
    Assume that $mat(A)$ is symmetric with eigenvalues $-3, 2, 1$, and that `x0` is a generic initial guess.
    Then, as `niter` increases, the output `λ` converges to~$9$, the largest eigenvalue of~$mat(A)^2$.
    #solution[
      *False.* The matrix $mat(A)^2$ has the same eigenvectors as~$mat(A)$ and eigenvalues $9, 4, 1$,
      so the iterates converge essentially to the eigenvector $vect(v)_1$ of~$mat(A)$ associated with $lambda_1 = -3$.
      But `λ` is the Rayleigh quotient for~$mat(A)$, not for~$mat(A)^2$,
      so it converges to $vect(v)_1^T mat(A) vect(v)_1 = -3$, and not to~$9$.
      (Since the eigenvalue~$9$ of~$mat(A)^2$ is positive, the iterates converge in the usual sense,
      unlike the power iteration applied to~$mat(A)$, whose iterates alternate in sign.)
    ]
]
