///|
/// Solver and portfolio metrics for the sample index-tracking problem.
pub struct TrackingResult {
  /// Holds the solve status and the solution, with weights first.
  solver : @osqp.Solver
  /// Sample variance of active returns in percentage points squared.
  variance : Double
  /// Sum of absolute weight changes from the current portfolio.
  turnover : Double
}

///|
fn covariance() -> Array[Array[Double]] {
  let assets = current_weights.length()
  let periods = returns_bps.length()
  let totals = FixedArray::make(assets, 0)
  for period in returns_bps {
    for i in 0..<assets {
      totals[i] += period[i]
    }
  }
  Array::makei(assets, i => {
    Array::makei(assets, j => {
      let mut products = 0
      for period in returns_bps {
        products += period[i] * period[j]
      }
      // Sample covariance in percentage points squared. The integer sums are
      // exact for the small sample, and 100 basis points make one percent.
      let centered = periods * products - totals[i] * totals[j]
      centered.to_double() / ((periods * (periods - 1)).to_double() * 10000.0)
    })
  })
}

///|
/// Minimizes the sample active-return variance of the example portfolio subject
/// to full investment, long-only weights, and a two-way turnover limit.
///
/// Parameters:
/// - `limit`: upper bound on two-way turnover `sum(|w_i - current_weights[i]|)`.
///
/// Returns a `TrackingResult` holding the solved `@osqp.Solver`, active-return
/// variance, and realized turnover.
///
/// Errors:
/// - Raises `@csc.CscError` or `@osqp.OsqpError` if setup or solving fails
///   (for example, negative `limit` makes the turnover constraint infeasible or
///   violates bound ordering).
///
/// Example:
/// ```mbt check
/// test {
///   let res = @model.solve(@model.turnover_limit)
///   assert_eq(res.solver.info.status, @osqp.Solved)
///   assert_true((res.turnover - 0.3).abs() < 1.0e-6)
/// }
/// ```
pub fn solve(limit : Double) -> TrackingResult raise {
  let n = current_weights.length()
  let width = 2 * n
  let s = covariance()
  // x = (w, t). Expand (w-b)'S(w-b) and drop the constant b'Sb.
  let p = @csc.CscMatrix::from_dense(
    Array::makei(width, i => {
      Array::makei(width, j => if i <= j && j < n { 2.0 * s[i][j] } else { 0.0 })
    }),
  )
  let q = FixedArray::make(width, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      q[i] -= 2.0 * s[i][j] * benchmark_weights[j]
    }
  }

  // Rows enforce sum(w) = 1, w >= 0, w - t <= w0, -w - t <= -w0,
  // and sum(t) <= limit. The two middle inequalities imply t >= |w-w0|.
  let turnover_row = 3 * n + 1
  let rows = Array::makei(turnover_row + 1, _ => Array::make(width, 0.0))
  let l = FixedArray::make(rows.length(), -@osqp.infty)
  let u = FixedArray::make(rows.length(), @osqp.infty)
  l[0] = 1.0
  u[0] = 1.0
  u[turnover_row] = limit
  for i in 0..<n {
    let long_only = 1 + i
    let buy = 1 + n + i
    let sell = 1 + 2 * n + i
    let auxiliary = n + i
    rows[0][i] = 1.0
    rows[long_only][i] = 1.0
    l[long_only] = 0.0
    rows[buy][i] = 1.0
    rows[buy][auxiliary] = -1.0
    u[buy] = current_weights[i]
    rows[sell][i] = -1.0
    rows[sell][auxiliary] = -1.0
    u[sell] = -current_weights[i]
    rows[turnover_row][auxiliary] = 1.0
  }
  let a = @csc.CscMatrix::from_dense(rows)
  let settings = @osqp.Settings::new()
  settings.eps_abs = 1.0e-10
  settings.eps_rel = 1.0e-10
  settings.polishing = true
  let solver = @osqp.Solver::setup(p, q, a, l, u, settings~)
  solver.solve()

  let w = solver.solution.x
  let active = FixedArray::makei(n, i => w[i] - benchmark_weights[i])
  let mut variance = 0.0
  let mut turnover = 0.0
  for i in 0..<n {
    turnover += (w[i] - current_weights[i]).abs()
    for j in 0..<n {
      variance += active[i] * s[i][j] * active[j]
    }
  }
  { solver, variance, turnover, }
}
