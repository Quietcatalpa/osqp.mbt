///|
/// Reported metrics for one penalty `lambda` along the sample Lasso path.
pub struct PathPoint {
  /// L1 regularisation penalty `lambda`.
  lambda : Double
  /// Number of fitted coefficients with `|x_j| > 1e-7`.
  nonzero : Int32
  /// Original Lasso objective `1/2 ||Ax - b||_2^2 + lambda ||x||_1`.
  objective : Double
  /// ADMM iterations taken for this `lambda`.
  iterations : Int32
}

///|
priv suberror SolveFailed {
  SolveFailed(String)
}

///|
let nonzero_threshold : Double = 1.0e-7

///|
fn constraint_matrix(n : Int32, m : Int32) -> @csc.CscMatrix raise {
  // Variables are (x, t, r). Rows enforce Ax - r = b, x - t <= 0,
  // and -x - t <= 0, so t can attain |x| at the minimum.
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let values : Array[Double] = []
  let residual_start = 2 * n
  for i in 0..<m {
    for j in 0..<n {
      let feature = features[i][j]
      if feature != 0.0 {
        rows.push(i)
        cols.push(j)
        values.push(feature)
      }
    }
    rows.push(i)
    cols.push(residual_start + i)
    values.push(-1.0)
  }
  for j in 0..<n {
    let upper = m + j
    let lower = m + n + j
    rows.push(upper)
    cols.push(j)
    values.push(1.0)
    rows.push(upper)
    cols.push(n + j)
    values.push(-1.0)
    rows.push(lower)
    cols.push(j)
    values.push(-1.0)
    rows.push(lower)
    cols.push(n + j)
    values.push(-1.0)
  }
  @csc.CscMatrix::from_triplets(m + 2 * n, 2 * n + m, rows, cols, values)
}

///|
fn linear_cost(n : Int32, m : Int32, lambda : Double) -> FixedArray[Double] {
  FixedArray::makei(2 * n + m, i => {
    if i >= n && i < 2 * n {
      lambda
    } else {
      0.0
    }
  })
}

///|
fn setup() -> @osqp.Solver raise {
  let n = features[0].length()
  let m = targets.length()
  let residual_start = 2 * n
  let width = residual_start + m
  // Only the residual block has quadratic cost: P = diag(0, 0, I).
  let p = @csc.CscMatrix::new(
    width,
    width,
    FixedArray::makei(width + 1, j => {
      if j <= residual_start {
        0
      } else {
        j - residual_start
      }
    }),
    FixedArray::makei(m, i => residual_start + i),
    FixedArray::make(m, 1.0),
  )
  let a = constraint_matrix(n, m)
  let l = FixedArray::makei(m + 2 * n, i => {
    if i < m {
      targets[i]
    } else {
      -@osqp.infty
    }
  })
  let u = FixedArray::makei(m + 2 * n, i => if i < m { targets[i] } else { 0.0 })
  let settings = @osqp.Settings::new()
  let tolerance = 1.0e-9
  settings.eps_abs = tolerance
  settings.eps_rel = tolerance
  @osqp.Solver::setup(p, linear_cost(n, m, penalties[0]), a, l, u, settings~)
}

///|
fn summarize(lambda : Double, solver : @osqp.Solver) -> PathPoint {
  let n = features[0].length()
  let x = solver.solution.x
  let mut residual_squared = 0.0
  for i in 0..<targets.length() {
    let mut prediction = 0.0
    for j in 0..<n {
      prediction += features[i][j] * x[j]
    }
    let residual = prediction - targets[i]
    residual_squared += residual * residual
  }
  let mut nonzero = 0
  let mut l1 = 0.0
  for j in 0..<n {
    let magnitude = x[j].abs()
    l1 += magnitude
    if magnitude > nonzero_threshold {
      nonzero += 1
    }
  }
  {
    lambda,
    nonzero,
    objective: 0.5 * residual_squared + lambda * l1,
    iterations: solver.info.iter,
  }
}

///|
/// Solves the fixed sample Lasso regularisation path, invoking `visit` for
/// each penalty before the solver is updated and warm-started for the next.
///
/// Parameters:
/// - `visit`: callback receiving `(point, solver)` at each penalty. Copy any
///   solver vectors you need before returning from `visit`.
///
/// Errors:
/// - Raises `@csc.CscError`, `@osqp.OsqpError`, or an internal `SolveFailed`
///   error if setup, update, warm start, or any solve along the path fails.
///
/// Example:
/// ```mbt check
/// test {
///   let lambdas : Array[Double] = []
///   @model.solve_path((pt, solver) => {
///     assert_eq(solver.info.status, @osqp.Solved)
///     lambdas.push(pt.lambda)
///   })
///   inspect(lambdas.length(), content="7")
/// }
/// ```
pub fn solve_path(
  visit : (PathPoint, @osqp.Solver) -> Unit raise,
) -> Unit raise {
  let n = features[0].length()
  let m = targets.length()
  let solver = setup()
  for i, lambda in penalties {
    if i > 0 {
      solver.update_data_vec(q=linear_cost(n, m, lambda))
      solver.warm_start(x=solver.solution.x, y=solver.solution.y)
    }
    solver.solve()
    guard solver.info.status == Solved else {
      raise SolveFailed("lambda=\{lambda}: \{solver.info.status.message()}")
    }
    visit(summarize(lambda, solver), solver)
  }
}
