# osqp.mbt

[中文说明：README_zh.md](README_zh.md)

A pure MoonBit port of **OSQP**, the operator-splitting solver for sparse convex quadratic programs.

## Quick start for reviewers / 评审快速上手

1. Install [MoonBit](https://www.moonbitlang.com/download) and run `moon version --all`.
   Tested with `moonc v1.0.0-rc2` and `v1.0.0-rc3`.
   安装 MoonBit 后核对编译器版本，参赛要求为 `moonc v1.0.0-rc1` 或更高。
2. Clone the repository, enter its root and fetch the package index. / 克隆仓库，进入根目录，获取包索引。

   ```bash
   git clone https://github.com/Quietcatalpa/osqp.mbt.git
   cd osqp.mbt
   moon update
   ```

3. Run `bash examples/quickstart/run.sh` or `.\examples\quickstart\run.ps1` in PowerShell.
   在 Bash 或 PowerShell 中运行对应脚本。输出 `OK: output matches expected_output.txt` 即验收通过。
   [Request, inputs, and expected output / 需求、输入与预期输出](examples/quickstart/REQUEST.md)

### Check a changed input

Check weights and variance independently, increase the return floor to 6.5%, then try an infeasible 9% floor. The infeasible report must omit weights.

With MoonBit, Python 3.9+ and Node.js 22+ on PATH, run
`python scripts/review.py` from the repository root. No pip or npm dependencies
are needed. The [review script](scripts/review.py) checks formatting, warnings,
the exact fixture output and process exit codes. It builds the [in-memory
example](examples/browser/browser.mbt) for JS and runs [the additional
checks](scripts/review.mjs) against that build. Three PASS lines indicate success.
The regular MoonBit test suite is separate.

The CLI prints `error:` and exits with code 2 on invalid requests. Help and
successful requests exit with code 0.
Solver status is separate. Read the status before using an iterate.

## Install

From your MoonBit project root, add the module from Mooncakes.

```bash
moon add Quietcatalpa/osqp
```

In the package that calls the solver, add the imports to `moon.pkg`.
For the Quick start, use `cmd/main/moon.pkg` and save the program as
`cmd/main/main.mbt`. Use its `fn main` as the package entry point.
Merge the imports into the existing `import` block if present and keep any
existing executable declaration.

```moonbit
import {
  "Quietcatalpa/osqp" @osqp,
  "Quietcatalpa/osqp/csc" @csc,
}

pkgtype(kind: "executable")
```

### Use a local checkout

With MoonBit 0.1.20261207, list the checkout in your project's `moon.work`.
In `moon.mod`, declare `"Quietcatalpa/osqp@0.1.3"` in the `import` block.
From your project root, run `moon work init` if you do not have a
`moon.work`, then add both modules. The `.` member selects your project.

```bash
moon work use . "/path/to/osqp.mbt"
```

For an offline build, include a local copy of the checkout's `moonbitlang/x@0.5.10`
dependency as a workspace member if your workspace cache does not already have
it. For example, if the checkout already has it cached, run
`moon work use "/path/to/osqp.mbt/.mooncakes/moonbitlang/x"`.
Use the same `moon.pkg` imports and run commands as for the registry dependency.

## Quick start

Solve the standard OSQP documentation problem `minimize ½ xᵀPx + qᵀx`
subject to `l ≤ Ax ≤ u`. The arguments to `setup` are `P`, `q`, `A`,
`l` and `u` in that order. Use `triu()` to extract the upper triangle of
the symmetric Hessian `P` from the full matrix below. Each row of
`A` has a lower bound and an upper bound. Equal bounds make the first row
an equality. Use `-@osqp.infty` or `@osqp.infty` for an open side.

```moonbit
///|
fn main {
  try {
    let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]]).triu()
    let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
    let solver = @osqp.Solver::setup(p, [1.0, 1.0], a, [1.0, 0.0, 0.0], [
      1.0, 0.7, 0.7,
    ])
    solver.solve()
    if solver.info.status is (Solved | SolvedInaccurate) {
      let x = solver.solution.x
      println(
        "\{solver.info.status.message()} after \{solver.info.iter} iterations, objective \{solver.info.obj_val}",
      )
      println("x = \{x[0]}, \{x[1]}")
    } else {
      println(solver.info.status.message())
    }
  } catch {
    error => println("error: \{error}")
  }
}
```

Run `moon run cmd/main` from your project root.

```text
solved after 25 iterations, objective 1.8796620463400857
x = 0.30137570387082474, 0.6983956863817343
```

The iteration count, objective and solution match OSQP 1.1.3.

## Contents

- [Feature overview](#feature-overview)
- [Why](#why)
- [Detailed usage](#detailed-usage)
  - [Updating data and warm starting](#updating-data-and-warm-starting)
  - [Iteration history](#iteration-history)
  - [Reading QPS from code](#reading-qps-from-code)
  - [Command line (QPS files)](#command-line-qps-files)
- [Examples](#examples)
  - [Efficient frontier](#efficient-frontier)
  - [Index tracking with a turnover limit](#index-tracking-with-a-turnover-limit)
  - [Lasso regression](#lasso-regression)
  - [Linear soft-margin SVM](#linear-soft-margin-svm)
  - [Model predictive control for a one-dimensional cart](#model-predictive-control-for-a-one-dimensional-cart)
- [API at a glance](#api-at-a-glance)
- [How it works](#how-it-works)
- [How it is verified](#how-it-is-verified)
  - [Random differential tests](#random-differential-tests)
  - [Fresh problems against the C solver](#fresh-problems-against-the-c-solver)
  - [Tested backends](#tested-backends)
  - [Maros–Mészáros results](#marosmészáros-results)
  - [What the comparison found in OSQP itself](#what-the-comparison-found-in-osqp-itself)
- [Performance](#performance)
- [Not in scope](#not-in-scope)
- [Known limitations](#known-limitations)
- [Development notes](#development-notes)
- [References](#references)
- [License](#license)
  - [Third-party code and data](#third-party-code-and-data)

## Feature overview

| Area | Package / Path | Capabilities |
|---|---|---|
| Core QP solver | `Quietcatalpa/osqp` | ADMM with Ruiz scaling, adaptive `rho`, primal/dual infeasibility certificates, solution polishing, warm/cold starts, in-place vector/matrix/rho updates, optional iteration history |
| Sparse matrices | `Quietcatalpa/osqp/csc` | CSC storage (`new`, `unchecked`, `from_dense`, `from_triplets`), `triu`, `transpose`, `symperm`, `vstack`, `submatrix_by_rows`, diagonal scaling, norms, products |
| Sparse `LDLᵀ` | `Quietcatalpa/osqp/qdldl` | Symbolic elimination tree (`etree`), numeric factorisation (`LdlFactorization::new`), pattern-preserving `refactor`, in-place triangular solves |
| Ordering | `Quietcatalpa/osqp/amd` | SuiteSparse approximate minimum degree ordering (`valid`, `order`) for symmetric patterns |
| QPS & CLI | `Quietcatalpa/osqp/qps`, `cli`, `cmd/main` | Free-MPS + `QUADOBJ`/`QMATRIX` reader, `to_osqp()`, CLI solver for `.QPS` files |
| Examples | `examples/{frontier,tracking,lasso,svm,mpc}` | Portfolio efficient frontier, index tracking, Lasso path, soft-margin SVM, 1D cart MPC |
| Verification | `tools/gen_golden.py`, `tools/fuzz_osqp.py`, `tools/bench_solver.py`, `tools/qps_parse_bench` | Bit-for-bit golden checks against OSQP 1.1.3 & QDLDL 0.1.9.post1, the same comparison on fresh random problems, independent SciPy/Python checks, solver & parser benchmarks |

## Why

OSQP solves problems of the form

```
minimize    1/2 x'Px + q'x
subject to  l <= Ax <= u          (P positive semidefinite)
```

The port includes its sparse LDLᵀ factorisation (QDLDL) and fill-reducing ordering (AMD).
The wasm-gc, JavaScript and wasm backends run the same MoonBit implementation and pass the golden
comparisons against the original C solver, including iterations, objective, x and y.

Quadratic programs sit underneath portfolio optimisation (mean-variance, minimum variance, index
tracking with turnover limits), model predictive control, support vector machines, Lasso and many
other problems.

This package is a statement-by-statement port of the reference solver and is tested as one: the
same input gives the same bits as OSQP 1.1.3, down to the iteration count, and
[a script](#fresh-problems-against-the-c-solver) repeats that comparison on fresh random problems.
Results can therefore be cross-checked against OSQP in Python, R or C, and its documentation and
tuning advice apply directly.

Other packages on mooncakes.io (checked 2026-12-22) make different choices.
`niceworkkiimm-ai/moon_osqp` and `NingMeiWang/moonqp` are independent implementations of the same
ADMM method with features beyond OSQP, such as nonlinear SQP, a modelling layer or ready-made MPC
and portfolio models. `moonbitstack/moonopt` collects many kinds of optimisers, and
`Freon793/moonopt` solves linear and mixed-integer programs.

> Status: all features below are implemented and tested (MoonBit Hackathon 2026, December round).

## Detailed usage

### Updating data and warm starting

The solver from [Quick start](#quick-start) reuses its previous iterates by
default. To supply your own starting point, use `solver.warm_start(x=..., y=...)`
with primal or dual values in the original problem units. Call
`solver.cold_start()` to clear the iterates before the next solve.

To update the off-diagonal Hessian entry, use `px_idx=[1]`. The upper
triangle of this `P` has the stored values `[4.0, 1.0, 2.0]` in column
order. Indices address the zero-based positions in `p.x`, so a coordinate
must already have a stored entry. `from_dense` skips zeros.
Copy `solution.x` if you need it after the next solve.

Keep the imports, setup and `catch` block from Quick start. Replace the
code from `solver.solve()` through the end of its enclosing `try` body
with the following, then run `moon run cmd/main` again.

```moonbit
solver.solve()
if solver.info.status is (Solved | SolvedInaccurate) {
  let previous_x = solver.solution.x.copy()
  solver.update_data_mat(px=[1.35], px_idx=[1])
  solver.solve()
  if solver.info.status is (Solved | SolvedInaccurate) {
    let x = solver.solution.x
    println(
      "\{solver.info.status.message()} after \{solver.info.iter} iterations, objective \{solver.info.obj_val}",
    )
    println("x = \{x[0]}, \{x[1]}")
    println("previous x = \{previous_x[0]}, \{previous_x[1]}")
  } else {
    println(solver.info.status.message())
  }
} else {
  println(solver.info.status.message())
}
```

```text
solved after 50 iterations, objective 1.9533858219602305
x = 0.2996658497486443, 0.7003338824690873
previous x = 0.30137570387082474, 0.6983956863817343
```

### Iteration history

To print convergence history, keep the Quick start imports, `p`, `a`
and `catch` block. Replace the code from `let solver =` through the end
of the `try` body with the following. Set the options before calling
`setup`, which copies the settings. Each line shows the iteration, primal
residual, dual residual, current base ρ and duality gap.

```moonbit
let settings = @osqp.Settings::new()
settings.record_history = true
settings.check_termination = 5
let solver = @osqp.Solver::setup(
  p,
  [1.0, 1.0],
  a,
  [1.0, 0.0, 0.0],
  [1.0, 0.7, 0.7],
  settings~,
)
solver.solve()
if solver.info.iteration_history is Some(history) {
  for point in history {
    println(
      "\{point.iter}  \{point.prim_res}  \{point.dual_res}  \{point.rho}  \{point.duality_gap}",
    )
  }
}
```

```text
5  1.4423685058986986  25.93248132975288  0.1  -26.061360761617074
10  0.22588166599056195  2.016505906873064  0.1  2.6864013621784735
15  0.02647682633715484  0.15680298272210047  0.1  -0.21817487804987173
20  0.002495428317951858  0.012192944201184566  0.1  0.01881556343001822
25  0.0016043136182657125  0.0009481181311084053  0.1  -0.0012160808764325457
```

History is off by default. Each solve with history enabled starts a new array
and records one point per iteration checked for termination, including a final
check outside the regular interval or with `check_termination = 0`. If
polishing succeeds, an additional entry with `polished = true` records the
refined result at the same iteration. The last entry matches the final
iteration, residuals and gap in `info`.

### Reading QPS from code

To solve QPS input in your application, keep the `@osqp` import in
`cmd/main/moon.pkg` and use `"Quietcatalpa/osqp/qps" @qps` in place of the
`@csc` import. The parser takes the file contents as a `String`. Call
`to_osqp()` for the five solver inputs, including the variable-bound rows,
and add `problem.c0` when reporting the original objective.

Save this program to `cmd/main/main.mbt` and run `moon run cmd/main`.
The QPS data below represents `minimize x² + x + 3` with `x ≥ 2`.

```moonbit
///|
fn main {
  let text =
    #|NAME TOY
    #|ROWS
    #| N obj
    #| G c1
    #|COLUMNS
    #| x obj 1.0 c1 1.0
    #|RHS
    #| rhs c1 2.0 obj -3.0
    #|QUADOBJ
    #| x x 2.0
    #|ENDATA
  try {
    let problem = @qps.parse(text)
    let (p, q, a, l, u) = problem.to_osqp()
    let settings = @osqp.Settings::new()
    settings.polishing = true
    let solver = @osqp.Solver::setup(p, q, a, l, u, settings~)
    solver.solve()
    println("\{problem.name}: \{solver.info.status.message()}")
    if solver.info.status is (Solved | SolvedInaccurate) {
      println("\{problem.var_names[0]} = \{solver.solution.x[0]}")
      println("objective = \{solver.info.obj_val + problem.c0}")
    }
  } catch {
    error => println("error: \{error}")
  }
}
```

```text
TOY: solved
x = 2.0000000000000004
objective = 9
```

### Command line (QPS files)

Solve any free-MPS QPS file directly from the command line:

```bash
moon run cmd/main -- testdata/maros_meszaros/HS52.QPS --polish --eps 1e-6
```

```
problem     HS52 (5 variables, 3 constraints)
status      solved
iterations  50 (rho updated 0 times, polished)
objective   5.32665e+00
residuals   primal 9.81308e-17, dual 5.28114e-16
```

(The published optimum of HS52 is 5.32664756.) On the reviewer quickstart problem
`examples/quickstart/problem.qps` (`--polish --eps 1e-6 --show-x`), the CLI solves
in 75 iterations and reports an objective of `4.92874e+00` with weights for all three
assets ([expected output](examples/quickstart/expected_output.txt)).

## Examples

### Efficient frontier

`moon run examples/frontier` builds a long-only mean-variance portfolio of eight asset classes
(fully invested, 40% position caps) once, then sweeps the required return, changing only one bound
and warm-starting each solve:

```
target  status                 return    risk    iters   largest weights
3.0%    solved                 3.1%      2.4%    100     Gov bonds 40.0%  Cash 40.0%  Credit 11.9%
4.0%    solved                 4.0%      3.6%    100     Gov bonds 40.0%  Cash 27.9%  Credit 12.0%
5.0%    solved                 5.0%      5.4%    100     Gov bonds 40.0%  Credit 26.1%  US equity 16.8%
6.0%    solved                 6.0%      7.5%    175     Credit 37.5%  US equity 24.5%  Gov bonds 16.8%
7.0%    solved                 7.0%      9.9%    100     Credit 37.3%  US equity 34.6%  Gold 14.8%
8.0%    solved                 8.0%      13.0%   50      US equity 40.0%  CN small cap 24.9%  Credit 19.2%
9.0%    solved                 9.0%      16.7%   2150    CN small cap 40.0%  US equity 40.0%  Gold 20.0%
10.0%   primal infeasible      (no long-only portfolio with 40% caps earns this much)
12.0%   primal infeasible      (no long-only portfolio with 40% caps earns this much)
```

The best return the caps allow is 0.4 × 11% + 0.4 × 9% + 0.2 × 8% = 9.6%, so 10% is reported as
primal infeasible, with a certificate. Two frontier points are checked against SciPy's SLSQP.

### Index tracking with a turnover limit

The example tracks a benchmark built from four assets with 12 periods of synthetic returns.
The sample uses seed `20261211`. Let `S` be the sample covariance matrix of the asset returns,
`b` the benchmark weights and `w0` the current weights. The objective `(w - b)ᵀ S (w - b)`
is the sample variance of the difference between the portfolio and benchmark returns. The portfolio must
remain fully invested and long-only, with total turnover `Σ|wᵢ - w0ᵢ| ≤ 0.30`.
Turnover counts both purchases and sales.

Give each asset an auxiliary variable `tᵢ` and use linear constraints for the absolute values.

```text
Σ wᵢ = 1                 wᵢ ≥ 0
wᵢ - tᵢ ≤ w0ᵢ            -wᵢ - tᵢ ≤ -w0ᵢ
Σ tᵢ ≤ 0.30
```

The two inequalities involving `tᵢ` imply `tᵢ ≥ |wᵢ - w0ᵢ|`. Conversely, any weights
within the turnover limit satisfy the new constraints with `tᵢ = |wᵢ - w0ᵢ|`.
For `x = (w, t)`, OSQP receives the upper triangle of the block-diagonal matrix
`P = diag(2S, 0)` and the linear term `q = (-2Sb, 0)`. The constant `bᵀ S b` can be
dropped for the solve. The example evaluates the full variance at the resulting weights
and reports its square root as tracking error.

`moon run examples/tracking` prints the following result:

```text
status              solved
iterations          125
turnover            30% (limit 30%)
tracking variance   0.039237983703588344 percentage points squared
tracking error      0.198086% per period
asset    current    benchmark    optimized
1        40%        10%          25%
2        30%        20%          30%
3        20%        30%          21.492157%
4        10%        40%          23.507843%
```

OSQP 1.1.3 returns the same solver results bit for bit. SciPy SLSQP minimizes the
variance of the sample active returns directly under an equivalent set of constraints
on `w` and returns `0.03923798370358832` percentage points squared.

### Lasso regression

The example fits 16 synthetic observations with six features, generated with
seed `20261211`. Lasso minimizes `½‖Ax − b‖₂² + λ‖x‖₁` for `λ > 0`.
Larger penalties encourage more coefficients to be zero.

Use one absolute-value bound `tᵢ` per coefficient and write the residual as
`r = Ax − b`. With `z = (x, t, r)`, the QP is

```text
minimize    ½ rᵀr + λ Σ tᵢ
subject to  Ax − r = b
            x − t ≤ 0
           −x − t ≤ 0
```

The inequalities leave each coefficient signed and imply `tᵢ ≥ |xᵢ|`.
Since `λ > 0`, minimizing the cost makes each bound tight. The residual
variables keep `P = diag(0, 0, I)` diagonal and avoid forming `AᵀA`.
Only the linear cost depends on the penalty, with `λ` on the `t` block
and zeros elsewhere. The example sets up the solver
once, calls `update_data_vec` for each new `q`, and calls `warm_start` with
the previous primal and dual solutions.

Run `moon run examples/lasso` from the repository root.
The output counts coefficients with `|xᵢ| > 1e-7` and evaluates the
original Lasso objective at the fitted coefficients.

```text
lambda=16  nonzero=0  objective=23.70556640628812  iterations=75
lambda=8  nonzero=2  objective=19.190311353191593  iterations=75
lambda=4  nonzero=2  objective=12.059265891275913  iterations=75
lambda=2  nonzero=3  objective=7.0286741827945285  iterations=50
lambda=0.5  nonzero=3  objective=1.9916406731398444  iterations=50
lambda=0.125  nonzero=3  objective=0.5469400374496979  iterations=50
lambda=0.025  nonzero=4  objective=0.1465761595571278  iterations=75
```

### Linear soft-margin SVM

The example trains a binary classifier on 12 overlapping two-dimensional
points, six per class, generated with seed `20261211`. The linear kernel is
`K(xᵢ, xⱼ) = xᵢᵀxⱼ`, and the soft-margin penalty is `C = 0.5`.
For class labels `yᵢ ∈ {−1, +1}`, the dual maximizes
`Σ αᵢ − ½ αᵀPα`. OSQP solves the equivalent minimization.

```text
minimize    ½ αᵀPα − Σ αᵢ
subject to  0 ≤ αᵢ ≤ C
            Σ αᵢyᵢ = 0
```

OSQP receives the upper triangle of `Pᵢⱼ = yᵢyⱼ K(xᵢ, xⱼ)` in CSC format,
`q = −1` in every entry, `A = [I; yᵀ]`, `l = (0, …, 0, 0)` and
`u = (C, …, C, 0)`. The classifier uses `w = Σ αᵢyᵢxᵢ` and averages
`yᵢ − wᵀxᵢ` over support vectors with `0 < αᵢ < C` to recover `b`.
The example uses a `1e-7` tolerance for comparisons to the bounds,
and predicts the positive class when `wᵀx + b ≥ 0`.

Run `moon run examples/svm` from the repository root.

```text
support vectors: 8
training accuracy: 75%
w = (0.7665782493368698, 0.3395225464190981)
b = 0.23474801061007944
```

The dual solve matches OSQP 1.1.3 bit for bit. SciPy's `trust-constr`
independently solves the primal in `(w, b, ξ)`, minimizing
`½‖w‖² + C Σ ξᵢ` subject to `yᵢ(wᵀxᵢ + b) ≥ 1 − ξᵢ` and `ξᵢ ≥ 0`.
The largest absolute difference in `w` and `b` is about `8.05e-9`.
The largest checked KKT residual is about `2.78e-16`.

### Model predictive control for a one-dimensional cart

The cart starts at `p = -2 m` with zero velocity and must come to rest at
the origin. The controller predicts `N = 8` intervals of `Δt = 0.25 s`
and repeats the solve for 30 steps. With acceleration held constant over
each interval, the predicted states obey

```text
p[k+1] = p[k] + Δt v[k] + (Δt²/2) a[k]
v[k+1] = v[k] + Δt a[k]
|v[k+1]| ≤ 1.25 m/s
|a[k]|   ≤ 1 m/s²
```

The decision vector is `z = (p[0], v[0], …, p[N], v[N], a[0], …, a[N-1])`.
The QP minimizes `½ Σₖ₌₀ᴺ (4 p[k]² + v[k]²) + ½ Σₖ₌₀ᴺ⁻¹ 0.25 a[k]²`.
Thus `P` is diagonal with weights `(4, 1)` for each state and `0.25` for
each input, and `q = 0`. The rows of `A` fix `(p[0], v[0])` to the measured
state, enforce the zero-residual dynamics, and bound each predicted velocity
and acceleration. Position is free within the dynamics and penalized by
the cost, including at the end of the horizon.

The cold and warm solvers each factor the QP once. On each new measurement,
`update_data_vec` changes only the first two entries of both bound vectors.
The constraint types and fixed `ρ = 0.5` preserve the KKT factorization.
The warm solver retains its previous ADMM iterates. The cold solver clears
its iterates on the same measured states. Only the warm solver's first
acceleration drives the simulation, clamped to the actuator limit to account
for solve tolerance. Each output row reports the measured state before applying it.

Run `moon run examples/mpc`. Selected lines from the run follow.

```text
step  position (m)  velocity (m/s)  acceleration (m/s^2)  warm iters  cold iters
1  -2  0  1  70  70
2  -1.96875  0.25  0.999999732809508  65  125
6  -1.2187500866339958  1.2499998802032513  -0.11735752583564148  45  45
30  -0.00003575229881481433  0.000022962515242492177  0.000032543838098477835  25  30
Final state: position=-0.000028994675063613852 m, velocity=0.00003109847476711164 m/s
Total iterations: warm=1210, cold=1500, saved=290
```

Warm starting saved 290 iterations (19.3%) over this trajectory. The
OSQP 1.1.3 golden test checks all 30 measured states, both first inputs,
the applied acceleration, the iteration counts and the final state bit for bit.

## API at a glance

### Solver and input

| Call | What it does |
|---|---|
| `@csc.CscMatrix::from_dense(rows)`, `from_triplets(m, n, rows, cols, vals)` | build canonical CSC, sorting row indices and summing duplicate triplets |
| `@osqp.Solver::setup(p, q, a, l, u, settings~)` | copy the input, prepare the problem and factorise the KKT matrix |
| `solver.solve()` | run ADMM and return `Unit`. Read the status and diagnostics in `solver.info` and the solution or certificates in `solver.solution`. |
| `solver.warm_start(x~, y~)`, `solver.cold_start()` | supply unscaled starting iterates or reset them to zero |
| `solver.update_data_vec(q~, l~, u~)` | replace the linear cost or bounds in original units |
| `solver.update_data_mat(px~, ax~, px_idx~, ax_idx~)` | replace stored P or A values in original units on the existing sparsity pattern |
| `solver.update_rho(rho_new)` | change the ADMM step size and refactorise the KKT matrix |
| `Settings::new()` + fields | `eps_abs`, `eps_rel`, `max_iter`, `polishing`, `scaling`, `rho`, `alpha`, `adaptive_rho`, ... (OSQP 1.x defaults) |
| `settings.record_history`, `info.iteration_history` | opt in to an `Array[IterationInfo]` for the latest solve (`None` by default) |
| `info.status` | `Solved`, `SolvedInaccurate`, `PrimalInfeasible`, `PrimalInfeasibleInaccurate`, `DualInfeasible`, `DualInfeasibleInaccurate`, `MaxIterReached`, `NonConvex`, `Unsolved` |
| `@qps.parse(text)`, `problem.to_osqp()` | parse QPS text and return `(P, q, A, l, u)` for setup, including variable-bound rows. The separate objective constant is `problem.c0`. |

The labelled arguments shown with `~` are optional. Use `name=value` for
an explicit argument, or `name~` to pass a variable of the same name.
Omitting `settings` uses `Settings::new()`.

Supply P as square CSC containing only its upper triangle, with strictly
increasing row indices within each column. For a full symmetric matrix,
use `CscMatrix::from_dense(rows).triu()` or take `triu()` after
`from_triplets`. The triplet constructor also accepts upper-triangular
entries directly. `CscMatrix::new(m, n, p, i, x)` validates and shares raw
arrays in their input order, so its row indices must already be sorted if
the result is used as P. Use IEEE infinities or `-@osqp.infty` and
`@osqp.infty` for missing lower and upper bounds.

The solver reuses the arrays in `solution`, including `x`, `y` and the
infeasibility certificates. Copy each array you need to retain across solves.

`px_idx` and `ax_idx` are zero-based offsets into the CSC value arrays for the upper triangle of P
and for A, respectively. Supply one new value per index. Omitting the index array replaces all
stored values of the corresponding matrix when its value array is supplied.

`info.status_polish` uses the following `Int32` codes.

| Code | CLI label | Meaning |
|---:|---|---|
| `0` | `not polished` | Polishing has not run. |
| `1` | `polished` | The refined result was accepted. |
| `-1` | `polishing rejected` | The refined result was rejected. |
| `2` | `no active set to polish` | No active constraints were found. |
| `-2` | `polishing failed` | The reduced KKT factorisation failed. |

A solve that skips polishing can retain the previous polishing status.

### Lower-level interfaces

| Call | What it does |
|---|---|
| `CscMatrix::new(m, n, p, i, x)`, `matrix.triu()`, `matrix.transpose()` | wrap raw CSC or derive sparse matrices |
| `@qdldl.LdlFactorization::new(a)`, `@amd.order(n, ap, ai, dense~, aggressive~)` | sparse LDLᵀ factorisation and fill-reducing ordering |
| `@cli.run(argv, read_file)` | return the CLI report, including the iterate for solved or iteration-limited problems when `--show-x` is supplied |

### Error handling

Setup and updates require finite stored entries of P and A, finite q and
finite warm-start iterates x and y. Invalid values raise `InvalidData` before
the operation changes solver state. The infinity convention for l and u is unchanged.

Solver calls raise `OsqpError`. `InvalidData` and `InvalidSettings` carry a
message naming the offending input. Every error type of this module prints its
reason, for example `l[0] = 1 > u[0] = 0` or `line 5: unknown name c9`, so
`"\{error}"` is enough for a message, as in [Quick start](#quick-start). Match
the variant to react to one cause. Infeasibility and iteration limits are not
errors and are reported through `info.status`.

| Call | Checks that raise `InvalidData` |
|---|---|
| `setup` | At least one variable, a nonnegative number of constraints, a square P, A with the same number of columns as P, `q` with one entry per variable, and `l` and `u` with one entry per constraint. P must store only its upper triangle with strictly increasing row indices in each column. Each bound must be a number or infinity, and the clamped lower bound must be at most the clamped upper bound. |
| `warm_start` | A supplied `x` has one entry per variable and a supplied `y` has one entry per constraint. Both lengths are checked before changing the iterates or enabling warm starting. |
| `update_data_vec` | A supplied `q` has one entry per variable, and each supplied bound has one entry per constraint with no NaNs. After clamping and scaling, each lower bound must be at most its paired upper bound, including when the other bound comes from the solver's current data. Validation occurs before changing data or solve status. |
| `update_data_mat` | For each matrix, a full replacement has exactly as many values as stored entries. An indexed replacement supplies values and indices together, with equal lengths, at most as many indices as stored entries, and each zero-based index in range. Both matrices are checked before either is changed. |

Use a checked CSC constructor for raw input. `CscMatrix::new` raises
`CscError` for negative dimensions, incompatible array lengths, column
pointers that start away from zero or decrease, and row indices outside the
matrix or repeated within a column. Raw arrays passed to `CscMatrix::unchecked`
must already meet those requirements. Keep a borrowed sparsity pattern fixed.

| Check at `setup` | Required range |
|---|---|
| `rho`, `sigma`, `adaptive_rho_fraction`, `max_iter`, `eps_prim_inf`, `eps_dual_inf`, `delta` | Greater than zero |
| `alpha` | Strictly between zero and two |
| `adaptive_rho_tolerance` | At least one |
| `scaling`, `adaptive_rho_interval`, `check_termination`, `polish_refine_iter` | Nonnegative |
| `eps_abs`, `eps_rel` | Both nonnegative and at least one positive |

Settings outside these ranges raise `InvalidSettings`, including NaN for
floating-point settings. `update_rho` also requires a positive `rho`.
MoonBit types enforce the Boolean switches and supported `AdaptiveRho` modes.
The API takes actual matrices and vectors and derives the problem dimensions
from them. Backend selection, profiling, time limits and conjugate-gradient
settings belong to the C interface.

Setup raises `NonConvexProblem` if KKT factorisation fails. A failed
refactorisation during a matrix, bound or rho update also raises
`NonConvexProblem`. The invalid factors must be restored by a successful
update before solving again.

### Example APIs

| Call | What it does |
|---|---|
| `frontier(targets, cap~)` in `examples/portfolio` | solve a series of target returns for the illustrative portfolio, with `cap` defaulting to `0.4` |
| `solve(limit)` in `examples/tracking/model` | solve the sample index-tracking problem and return the solver, tracking variance and turnover |
| `solve_path(visit)` in `examples/lasso/model` | solve the fixed sample Lasso path and invoke `visit` at each penalty |
| `solve()` in `examples/svm/model` | train the linear classifier on the fixed sample and return the fit and dual solver |
| `simulate()` in `examples/mpc/model` | run the fixed cart simulation and return the trajectory and iteration totals |

## How it works

Each ADMM iteration solves one linear system with the same quasi-definite KKT matrix

```
[ P + σI     A'      ] [ x~ ]   [ σ x - q      ]
[   A     -diag(1/ρ) ] [ ν  ] = [ z - y/ρ      ]
```

and then projects onto the bounds: `z = Π[l,u](α z~ + (1-α) z + y/ρ)`, `y += ρ(α z~ + (1-α) z - z_new)`.
At setup, **AMD** (approximate minimum degree) reorders the matrix to keep the factor sparse, then
**QDLDL** factorises it as LDLᵀ. Changes to ρ or to the values of P and A reuse the ordering and redo
the numerical factorisation. Around this loop sit Ruiz equilibration of the data, a separate ρ for equality,
inequality and free constraints, residual and duality-gap based termination, primal/dual
infeasibility detection from the iterate differences, iteration-based ρ adaptation, warm starting,
and **polishing** (an exact solve on the guessed active set with iterative refinement).

The port keeps the operand order of every floating-point operation of the C code (including
`a += b + c` evaluating `b + c` first), which is what makes bit-for-bit agreement possible.

## How it is verified

`tools/gen_golden.py` (pinned versions in `tools/requirements.txt`) runs the original C code through
the official Python packages and writes the reference results to `testdata/golden/` and the
`*_gen_test.mbt` files. The test suite runs 464 tests in `moon test`. It includes 437 unit and golden tests across `*_test.mbt` files
(295 generated reference tests and 142 handwritten unit and validation tests), 1 whitebox test
(`tools/qps_parse_bench/synthetic_wbtest.mbt`), and 26 executable `mbt check` documentation tests.

| Component | Reference | Result |
|---|---|---|
| QDLDL factorisation | C QDLDL inside the `qdldl` Python package (0.1.9.post1), 7 matrices (KKT matrices with pivots from 1e-6 to 3e6) | L and D **bit for bit**; etree and pattern equal the definition of fill-in |
| AMD ordering | SuiteSparse AMD inside `qdldl`, 21 orderings (random, grids, KKT, a dense row; upper-triangle and full patterns, up to 300 × 300) | **identical permutations** |
| Solver | OSQP 1.1.3, 28 problems: random QPs up to 60 × 90, an LP, a portfolio, primal and dual infeasible problems, 9 settings variants, warm-start / update sequences, polishing | status, iterations, ρ updates, objective, dual objective, gap, residuals, x, y, certificates **bit for bit** |
| Random differential tests | OSQP 1.1.3, 216 seeded problems and 396 solves | status, iterations, polishing status, ρ updates, objectives, gap, residuals, ρ estimate, primal-dual integral, relative KKT error, x, y and both certificates **bit for bit** |
| [Fresh random problems](#fresh-problems-against-the-c-solver) | OSQP 1.1.3 running next to the port, any seed, up to 220 variables, with updates of all data | status, iterations, ρ updates, all numbers in `info`, x, y and both certificates **bit for bit** |
| Indexed matrix updates | OSQP 1.1.3 Python `solver.update`, 7 cases with scaling on and off, covering P-only, A-only, combined, repeated and mixed indexed/full updates | all solver comparisons **bit for bit** across 10 solves after updates |
| Input validation | OSQP 1.1.3 Python setup exceptions and builtin update return codes | expected error variants and messages, with checks for unchanged solver state after rejected inputs |
| Iteration history | OSQP 1.1.3 Python, 2 problems with 5 independent `max_iter=k` solves each, using fixed and adaptive ρ | primal residual, dual residual, duality gap and current ρ **bit for bit** at all 10 checkpoints |
| QPS reader + solver | 7 Maros–Mészáros problems | CSC data equal an independent Python reader, and solve results match OSQP 1.1.3 bit for bit on wasm-gc, JS and wasm. The table below compares objectives with the published optima. |
| Reviewer quick start | OSQP 1.1.3, one synthetic three-asset portfolio | Solver results **bit for bit**. The scripts normalize CRLF to LF on both sides before comparing the full CLI report with the captured output. |
| Portfolio example | SciPy SLSQP | weights within 2e-5, volatility within 1e-6 |
| Index tracking example | OSQP 1.1.3 and SciPy SLSQP 1.15.3, one case with a binding turnover limit | all solver comparisons **bit for bit**, tracking variance within 1e-9 of SLSQP |
| Lasso regression example | OSQP 1.1.3 and independent Python coordinate descent, seven penalties | all solver comparisons **bit for bit**, original Lasso objectives within 1e-6 relative error of coordinate descent |
| Soft-margin SVM example | OSQP 1.1.3, SciPy 1.15.3 `trust-constr` on the primal, and analytic KKT checks | dual solver results **bit for bit**, weights and bias within 1e-6 of the independent primal solution |
| Cart MPC example | OSQP 1.1.3, two warm/cold solves per step on the same 30-step state sequence | states, raw and applied controls, and iteration counts **bit for bit** |

Golden regeneration was verified with Python 3.13.5, MoonBit 0.1.20261207, and the four
versions pinned in `tools/requirements.txt`. Run these commands from the root of a separate
copy of the project.

```bash
python -m pip install -r tools/requirements.txt
python tools/gen_golden.py
moon fmt
```

Run the [backend test commands](#tested-backends) after regenerating the fixtures.
Compare the 37 JSON files under `testdata/golden/`, the eleven generated test files matching
`*_gen_test.mbt`, and the `sample_data.mbt` files under `examples/tracking/model`,
`examples/lasso/model`, `examples/svm/model` and `examples/mpc/model` with the original fixtures.
Use LF line endings as specified in `.gitattributes`, normalizing CRLF to LF before comparison
if needed.

### Random differential tests

Seed `7201` produces six independent problems for every pairing of six problem
families and six solver settings profiles. The generated problems have 2–14
variables and up to 32 constraint rows, including zero-row problems. The
generator samples the sparse matrix density parameter from `0.12` to `0.68`.
The families cover strictly convex QPs with mixed bounds, unconstrained QPs,
bounded LPs, primal infeasibility, unbounded objectives, and QP update sequences.
Mixed bounds include equalities, lower-only, upper-only, two-sided and free rows.

The settings profiles cover defaults, frequent termination checks with tighter
tolerances, unscaled fixed scalar ρ, polishing with the gap check disabled,
scaled termination with KKT-error-based ρ adaptation and polishing, and cold
starts with termination checked only at the iteration limit. The 36 update
sequences run a solve after changing `q`, `l` and `u`, explicitly warm-starting
`x` and `y`, replacing all of P's stored values and selected entries of A,
warm-starting `y` alone, and changing ρ. The tests use the same unavailable-value
normalization as the other OSQP goldens.
[Generator and fixture provenance](testdata/golden/SOURCE.md#random-differential-tests).

### Fresh problems against the C solver

Stored fixtures cannot show that a port was not fitted to them. `tools/fuzz_osqp.py` draws new
problems from any seed, solves them with this port and with the original C code, and compares the
raw 64-bit patterns of all results:

```bash
python -m pip install -r tools/requirements.txt
python tools/fuzz_osqp.py --seed 1 --target js
```

```text
seed 1, js: 450 of 450 solves bit-identical to OSQP 1.1.3
  231 solved, 73 primal infeasible, 72 dual infeasible, 63 maximum iterations reached, 6 primal infeasible inaccurate, 3 solved inaccurate, 2 dual infeasible inaccurate
```

Each problem is solved after setup, again after a change of q, l and u, and again after a change of
P and A. The problems have up to 220 variables and 300 rows and include linear programs, infeasible
and unbounded problems, data scaled over eight orders of magnitude, duplicate rows, empty rows and
columns, and random solver settings. Seeds 1 to 9 with `--problems 400` (10,800 solves, three of
the seeds on wasm-gc) gave no difference in status, counts, objectives, residuals, solutions or
certificates. CI repeats the command above on Linux.

### Tested backends

The full test suite passes on all four MoonBit backends with MoonBit 0.1.20261207:
WebAssembly GC (`wasm-gc`), JavaScript (`js`), WebAssembly without GC (`wasm`)
and `native`. CI runs it on each of them on Ubuntu. The quick start and the tests also
run on Windows and on ARM Linux, where the bit-for-bit comparisons hold in native code as well.

Run the suite with:

```bash
moon test --target wasm-gc
moon test --target js
moon test --target wasm
moon test --target native   # needs a C compiler
```

### Coverage

Measure line coverage on the core library packages with:

```bash
moon test --enable-coverage
moon coverage analyze
```

### Maros–Mészáros results

All seven cases use `eps_abs = eps_rel = 1e-6`, polishing enabled, and
`max_iter = 20000`. Constraint counts are the original QPS rows before variable
bounds are appended. Objectives include the QPS constant. Relative error is
`abs(objective - published optimum) / abs(published optimum)`, computed before
rounding the displayed values. HS268 reaches the same stopping point as
OSQP 1.1.3, and its published optimum is close enough to zero that an absolute
objective difference of about 0.000205 produces a large relative error.
[Published optima and QPS provenance](testdata/maros_meszaros/SOURCE.md).

<!-- maros-meszaros-table:start -->
| Problem | Variables | Constraints | Status | Iterations | Objective | Published optimum | Relative error | Bitwise vs OSQP 1.1.3 |
|---|---:|---:|---|---:|---:|---:|---:|---|
| HS21 | 2 | 1 | solved | 75 | -99.96 | -99.9599999 | 1.000e-09 | Yes |
| HS268 | 5 | 5 | solved | 250 | 0.000205924912734 | 5.73107049e-07 | 3.583e+02 | Yes |
| HS35 | 3 | 1 | solved | 50 | 0.111111111111 | 0.111111111 | 1.000e-09 | Yes |
| HS35MOD | 3 | 1 | solved | 50 | 0.25 | 0.25 | 0.000e+00 | Yes |
| HS51 | 5 | 3 | solved | 50 | 8.881784197e-16 | 8.8817842e-16 | 3.376e-10 | Yes |
| HS52 | 5 | 3 | solved | 50 | 5.32664756447 | 5.32664756 | 8.392e-10 | Yes |
| QPTEST | 2 | 2 | solved | 75 | 4.371875 | 4.371875 | 0.000e+00 | Yes |
<!-- maros-meszaros-table:end -->

The table's bitwise results cover wasm-gc and JS. The comparison checks status, iterations, polishing
status, ρ updates, objectives, residuals, the gap, ρ estimate, primal-dual
integral, relative KKT error, solution vectors, and infeasibility certificates.
OSQP's unavailable-value sentinel is mapped to NaN before comparison.

The [performance commands](#performance) regenerate this table alongside the timing table.

### What the comparison found in OSQP itself

* OSQP's C code defines `OSQP_NAN` as `(OSQPFloat)0x7fc00000UL` — an integer converted to double —
  so the vectors OSQP marks as "not available" (x of an infeasible problem, unused certificates)
  contain **2143289344.0, not NaN**. This port returns a real NaN; the golden generator maps that
  value before comparing.
* OSQP 1.0 validates the `delta` setting but never uses it: polishing regularises the reduced KKT
  matrix with `sigma`. This port does the same (and documents it) to stay identical.
* Ruiz scaling takes the column norms of P from its stored upper triangle only; reproduced as is.

## Performance

Measured on the author's Windows laptop (Windows 11 build 26300, Intel Core i9-14900HX).
The MoonBit runs use `--release` with `moon` and `moonrun` 0.1.20261207 and Node.js
24.15.0. The C reference uses the builtin algebra in OSQP Python 1.1.3 with Python
3.13.5, NumPy 2.2.6, and SciPy 1.15.3.

Both implementations receive the same CSC matrices, vectors and case settings.
The suite reuses the seeded random QPs and 40-asset portfolio from the solver
goldens, plus the seven Maros–Mészáros cases. The constraint counts below include
the variable-bound rows passed to the solver. Both MoonBit targets match the
live C reference bit for bit, with the unavailable-value sentinel normalized
as in the golden tests.

Each batch times one cold solve on each of 128 fresh solver instances. The table
reports the median of 11 batches after four warmup batches, in wall-clock
microseconds per solve. The timed loops use MoonBit's monotonic clock and
Python's `perf_counter_ns()` around the C binding's solve calls. They include
polishing when enabled and the calls from Python into C. Input generation,
file I/O, parsing, setup, Python result-object construction, bitwise validation,
compilation and process startup happen outside the timed intervals. OSQP's
HS268 polishing notice is captured in memory during its solve.

<!-- solver-performance-table:start -->
| Problem | Variables | Constraints | Status | Iterations | wasm-gc (&micro;s) | JS (&micro;s) | C OSQP 1.1.3 (&micro;s) |
|---|---:|---:|---|---:|---:|---:|---:|
| random_qp_5x8 | 5 | 8 | solved | 100 | 28.85 | 73.15 | 24.66 |
| random_qp_10x15 | 10 | 15 | primal infeasible | 75 | 45.14 | 108.23 | 33.78 |
| random_qp_30x40 | 30 | 40 | solved | 75 | 191.81 | 413.91 | 119.05 |
| random_qp_60x90 | 60 | 90 | solved | 200 | 1478.77 | 2976.22 | 923.69 |
| random_qp_tight_eps | 40 | 60 | solved | 150 | 566.99 | 1207.48 | 340.32 |
| portfolio_40_assets | 46 | 47 | solved | 75 | 156.75 | 349.15 | 80.91 |
| HS21 | 2 | 3 | solved | 75 | 10.81 | 29.15 | 19.98 |
| HS268 | 5 | 10 | solved | 250 | 87.30 | 206.53 | 86.43 |
| HS35 | 3 | 4 | solved | 50 | 9.35 | 28.43 | 15.94 |
| HS35MOD | 3 | 4 | solved | 50 | 9.40 | 26.60 | 15.65 |
| HS51 | 5 | 8 | solved | 50 | 16.45 | 42.35 | 20.14 |
| HS52 | 5 | 8 | solved | 50 | 15.67 | 42.12 | 23.36 |
| QPTEST | 2 | 4 | solved | 75 | 5.88 | 32.13 | 17.69 |
<!-- solver-performance-table:end -->

The JS backend took longer than the C binding for every case in this run.
The wasm-gc backend was faster on six small Maros–Mészáros problems and
slower on the five random problems and the portfolio. Rankings can change
between runs, especially for short solves, where binding overhead matters.

From the repository root, put `moon`, `moonrun` and `node` on PATH and use
MoonBit's cached dependencies. The Python runner invokes both MoonBit release
targets and the C solver. The second command regenerates both README tables
and saves the individual batch samples.

```bash
python -m pip install -r tools/requirements.txt
python tools/bench_solver.py
python tools/gen_maros_table.py --write --samples _build/solver-benchmark-samples.json
```

The QPS parser benchmark reports median microseconds per `qps.parse()` for
4,000 and 20,000 variables, each with one constraint per variable. Each batch
parses the same in-memory CRLF input 10 times and checks the total number of
nonzeros. The median uses 11 batches after four warmup batches. Text generation,
file I/O, compilation, `to_osqp()` and solving are outside the timed interval.

```bash
moon run --release --target wasm-gc tools/qps_parse_bench
moon run --release --target js tools/qps_parse_bench
```

## Not in scope

* Indirect (conjugate-gradient) linear system solvers, GPU and MKL backends
* C code generation and derivative (adjoint) computation from OSQP 1.x
* Time-based ρ adaptation (OSQP's `adaptive_rho = 2` needs a wall clock; the default
  iteration-based rule is implemented)
* Integer variables or non-convex objectives

## Known limitations

* Bit-for-bit agreement assumes the C library is compiled without fused multiply-add; with FMA the
  C results themselves change in the last bits.
* The whole KKT factor is held in memory and the code is single-threaded.

## Development notes

AI tools were used to help translate and test the code. The scope, the decision to port
statement by statement, the verification method (golden data from the C library through its
Python packages, the published Maros-Meszaros optima, an independent solver for the example) and
the review of every component are the author's.

## References

* OSQP v1.0.0, https://github.com/osqp/osqp — Apache-2.0. B. Stellato, G. Banjac, P. Goulart,
  A. Bemporad, S. Boyd (2020), "OSQP: an operator splitting solver for quadratic programs",
  *Mathematical Programming Computation* 12, 637–672.
* OSQP Python 1.1.3, Apache-2.0. Its bundled C sources are the reference for input validation and indexed matrix updates,
  and its C solver generates golden results including the random differential, indexed update, iteration history, index tracking, Lasso, SVM, cart MPC, Maros–Mészáros, and reviewer cases.
  [OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/),
  [golden data provenance](testdata/golden/SOURCE.md).
* QDLDL v0.1.8, https://github.com/osqp/qdldl — Apache-2.0.
* AMD (SuiteSparse): P. R. Amestoy, T. A. Davis, I. S. Duff (1996), "An approximate minimum degree
  ordering algorithm", *SIAM J. Matrix Anal. Appl.* 17; (2004) *ACM TOMS* 30 — BSD-3-Clause.
* I. Maros, C. Meszaros (1999), "A repository of convex quadratic programming problems",
  *Optimization Methods and Software* 11–12; the QPS files in `testdata/maros_meszaros` come from
  GTSAM's examples. See [sources](testdata/maros_meszaros/SOURCE.md) and the
  [BSD-3-Clause notice](testdata/maros_meszaros/LICENSE.BSD).
* H. Markowitz (1952), "Portfolio selection", *Journal of Finance* 7 — the example.
* The synthetic index-tracking returns are part of this Apache-2.0 project. NumPy 2.2.6
  (BSD-3-Clause) generates the seeded returns. [NumPy random generator](https://numpy.org/doc/2.2/reference/random/generator.html),
  [sample and golden provenance](testdata/golden/SOURCE.md).
* The random differential inputs are synthetic and distributed under this project's Apache-2.0 license.
  NumPy 2.2.6 and SciPy 1.15.3 (both BSD-3-Clause) generate the seeded samples and sparse matrices.
  [Random differential provenance](testdata/golden/SOURCE.md#random-differential-tests),
  [verification tool licenses](THIRD_PARTY_LICENSES/Python-Verification-Tools.md).
* The QPS benchmark uses [synthetic input generated by the runner](tools/qps_parse_bench/main.mbt),
  distributed under this project's Apache-2.0 license.
* The solver benchmark reuses the [seeded random QPs and portfolio model](tools/gen_golden.py)
  from this Apache-2.0 project and the [existing Maros–Mészáros files](testdata/maros_meszaros/SOURCE.md).
  [Verification tool licenses](THIRD_PARTY_LICENSES/Python-Verification-Tools.md).
* SciPy 1.15.3 (BSD-3-Clause) provides the independent SLSQP optimum for the tracking sample.
  [SciPy SLSQP](https://docs.scipy.org/doc/scipy-1.15.3/reference/optimize.minimize-slsqp.html),
  [verification tool licenses](THIRD_PARTY_LICENSES/Python-Verification-Tools.md).
* The Lasso sample is synthetic and distributed under this project's Apache-2.0 license.
  NumPy 2.2.6 (BSD-3-Clause) generates the seeded data and SciPy 1.15.3
  (BSD-3-Clause) builds the reference QP matrices. [Sample and golden provenance](testdata/golden/SOURCE.md#lasso-regression).
* J. Friedman, T. Hastie and R. Tibshirani (2010), *Regularization Paths for
  Generalized Linear Models via Coordinate Descent*, equations (5)–(8), describes the
  soft-thresholding step used by the independent Lasso reference. The article
  is CC BY and the Python implementation in this project is Apache-2.0.
  [Article](https://www.jstatsoft.org/article/view/v033i01),
  [journal license](https://www.jstatsoft.org/about/submissions#copyrightNotice).
* C. Cortes and V. Vapnik (1995), *Support-vector networks*, `Machine Learning` 20,
  273–297, describes the soft-margin formulation. The example implementation and
  synthetic sample are distributed under this project's Apache-2.0 license.
  NumPy 2.2.6 and SciPy 1.15.3 are BSD-3-Clause. They generate the sample and
  independently solve the primal, respectively.
  [Paper and publisher rights](https://link.springer.com/article/10.1007/BF00994018),
  [SciPy trust-constr](https://docs.scipy.org/doc/scipy-1.15.3/reference/optimize.minimize-trustconstr.html),
  [sample and golden provenance](testdata/golden/SOURCE.md#soft-margin-svm),
  [verification tool licenses](THIRD_PARTY_LICENSES/Python-Verification-Tools.md).
* The cart MPC example derives the QP from constant-acceleration kinematics.
  The example and its synthetic trajectory are distributed under this project's
  Apache-2.0 license. SciPy 1.15.3 (BSD-3-Clause) builds the reference matrices
  and OSQP Python 1.1.3 (Apache-2.0) produces the reference solves.
  [Sample and golden provenance](testdata/golden/SOURCE.md#cart-mpc).

## License

Apache-2.0 (as a derivative of OSQP and QDLDL) — see [LICENSE](LICENSE) and [NOTICE](NOTICE).

### Third-party code and data

| Project | License | Used for | Notice in this repository |
|---|---|---|---|
| [OSQP v1.0.0](https://github.com/osqp/osqp/tree/v1.0.0), [OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/) | [Apache-2.0](https://github.com/osqp/osqp/blob/v1.0.0/LICENSE) | Ported: the solver, scaling, KKT system, polishing, updates and input validation. The C solver also produces the golden results | [NOTICE](NOTICE), [LICENSE](LICENSE) |
| [QDLDL v0.1.8](https://github.com/osqp/qdldl/tree/v0.1.8) | [Apache-2.0](https://github.com/osqp/qdldl/blob/v0.1.8/LICENSE) | Ported: `qdldl/` | [NOTICE](NOTICE), [LICENSE](LICENSE) |
| [AMD (SuiteSparse)](https://github.com/DrTimothyAldenDavis/SuiteSparse) | BSD-3-Clause | Ported: `amd/` | [Full text](THIRD_PARTY_LICENSES/AMD-BSD-3-Clause.txt) |
| [GTSAM example data](https://github.com/borglab/gtsam/tree/develop/examples/Data) | BSD-3-Clause | The seven QPS files in `testdata/maros_meszaros/`, unmodified | [Full text](testdata/maros_meszaros/LICENSE.BSD), [sources](testdata/maros_meszaros/SOURCE.md) |
| [NumPy 2.2.6](https://github.com/numpy/numpy/tree/v2.2.6), [SciPy 1.15.3](https://github.com/scipy/scipy/tree/v1.15.3) | BSD-3-Clause | Synthetic inputs and independent checks. Neither is distributed here | [Details](THIRD_PARTY_LICENSES/Python-Verification-Tools.md) |
| [MoonBit core](https://github.com/moonbitlang/core), [`moonbitlang/x` 0.5.10](https://mooncakes.io/docs/moonbitlang/x) | [Apache-2.0](https://github.com/moonbitlang/core/blob/main/LICENSE) | Run-time dependencies | – |
