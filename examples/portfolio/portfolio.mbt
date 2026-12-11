// Mean-variance portfolio optimisation (Markowitz 1952) with osqp.mbt.
//
//   minimise    1/2 w' S w                (variance of the portfolio)
//   subject to  sum(w) = 1                (fully invested)
//               mu' w >= target           (required expected return)
//               0 <= w_i <= cap           (long only, position limit)
//
// Sweeping `target` traces the efficient frontier. Only the bound of the
// return constraint changes between solves, so each point re-uses the KKT
// factorisation and starts from the previous solution (warm start).

///|
/// Names of the eight illustrative asset classes in portfolio weight order.
pub let names : Array[String] = [
  "CN large cap", "CN small cap", "HK equity", "US equity", "Gov bonds", "Credit",
  "Gold", "Cash",
]

///|
/// Annualised expected returns as fractions, in the same order as `names`.
pub let mu : FixedArray[Double] = [
  0.08, 0.11, 0.07, 0.09, 0.03, 0.045, 0.05, 0.02,
]

///|
/// Volatilities and a correlation matrix give the covariance S.
let vol : FixedArray[Double] = [0.22, 0.30, 0.24, 0.18, 0.04, 0.07, 0.15, 0.005]

///|
let corr : Array[Array[Double]] = [
  [1.00, 0.85, 0.60, 0.45, -0.10, 0.10, 0.05, 0.00],
  [0.85, 1.00, 0.55, 0.40, -0.15, 0.10, 0.05, 0.00],
  [0.60, 0.55, 1.00, 0.55, -0.05, 0.15, 0.10, 0.00],
  [0.45, 0.40, 0.55, 1.00, -0.20, 0.20, 0.05, 0.00],
  [-0.10, -0.15, -0.05, -0.20, 1.00, 0.50, 0.20, 0.10],
  [0.10, 0.10, 0.15, 0.20, 0.50, 1.00, 0.10, 0.05],
  [0.05, 0.05, 0.10, 0.05, 0.20, 0.10, 1.00, 0.00],
  [0.00, 0.00, 0.00, 0.00, 0.10, 0.05, 0.00, 1.00],
]

///|
/// Covariance matrix S[i][j] = vol_i vol_j corr_ij (dense, for checks).
pub fn covariance() -> Array[Array[Double]] {
  Array::makei(8, i => Array::makei(8, j => vol[i] * vol[j] * corr[i][j]))
}

///|
/// One point of the frontier.
pub struct FrontierPoint {
  target : Double
  status : String
  /// Expected return mu'w (NaN when the target is unreachable).
  ret : Double
  /// Standard deviation sqrt(w' S w).
  risk : Double
  weights : FixedArray[Double]
  iterations : Int32
}

///|
/// Sets up the QP once and solves it for every target return.
pub fn frontier(
  targets : Array[Double],
  cap~ : Double = 0.4,
) -> Array[FrontierPoint] raise {
  let n = 8
  let s = covariance()
  let p = @csc.CscMatrix::from_dense(s).triu()
  let q = FixedArray::make(n, 0.0)
  // rows: budget, expected return, then one bound row per asset
  let budget = Array::make(n, 1.0)
  let rows = [budget, Array::from_fixed_array(mu)]
  for i in 0..<n {
    rows.push(Array::makei(n, j => if i == j { 1.0 } else { 0.0 }))
  }
  let a = @csc.CscMatrix::from_dense(rows)
  let l = FixedArray::make(n + 2, 0.0)
  let u = FixedArray::make(n + 2, cap)
  l[0] = 1.0
  u[0] = 1.0
  u[1] = @osqp.infty
  let settings = @osqp.Settings::new()
  settings.eps_abs = 1.0e-7
  settings.eps_rel = 1.0e-7
  settings.polishing = true
  let solver = @osqp.Solver::setup(p, q, a, l, u, settings~)
  let out : Array[FrontierPoint] = []
  for target in targets {
    l[1] = target
    solver.update_data_vec(l~)
    solver.solve()
    let w = solver.solution.x
    let ok = solver.info.status == Solved
    let mut ret = 0.0
    let mut variance = 0.0
    for i in 0..<n {
      ret = ret + mu[i] * w[i]
      for j in 0..<n {
        variance = variance + w[i] * s[i][j] * w[j]
      }
    }
    out.push({
      target,
      status: solver.info.status.message(),
      ret: if ok {
        ret
      } else {
        @double.not_a_number
      },
      risk: if ok {
        variance.sqrt()
      } else {
        @double.not_a_number
      },
      weights: w.copy(),
      iterations: solver.info.iter,
    })
  }
  out
}
