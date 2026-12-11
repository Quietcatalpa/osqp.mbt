///|
/// Linear classifier and training metrics for the fixed two-dimensional sample.
pub struct Fit {
  /// Normal vector `(w_0, w_1)` of the separating hyperplane.
  w : (Double, Double)
  /// Bias term `b` averaged over free support vectors (`0 < alpha_i < C`).
  b : Double
  /// Count of support vectors with `alpha_i > 1e-7`.
  support_vectors : Int32
  /// Fraction of training points classified correctly by `w'x + b >= 0`.
  training_accuracy : Double
}

///|
priv suberror FitError {
  FitError(String)
}

///|
let support_tolerance : Double = 1.0e-7

///|
fn dot(a : (Double, Double), b : (Double, Double)) -> Double {
  let (ax, ay) = a
  let (bx, by) = b
  ax * bx + ay * by
}

///|
fn dual_hessian() -> @csc.CscMatrix raise {
  let n = points.length()
  let columns = FixedArray::make(n + 1, 0)
  let rows : Array[Int32] = []
  let values : Array[Double] = []
  // P is the Gram matrix of y_i x_i. Store only its upper triangle in CSC.
  for j in 0..<n {
    for i in 0..<=j {
      let value = labels[i] * labels[j] * dot(points[i], points[j])
      if value != 0.0 {
        rows.push(i)
        values.push(value)
      }
    }
    columns[j + 1] = rows.length()
  }
  @csc.CscMatrix::new(
    n,
    n,
    columns,
    FixedArray::from_array(rows),
    FixedArray::from_array(values),
  )
}

///|
fn dual_constraints(n : Int32) -> @csc.CscMatrix raise {
  // A = [I; y^T]. Each column has an identity entry and a label.
  let entries_per_column = 2
  @csc.CscMatrix::new(
    n + 1,
    n,
    FixedArray::makei(n + 1, j => entries_per_column * j),
    FixedArray::makei(entries_per_column * n, k => {
      if k % entries_per_column == 0 {
        k / entries_per_column
      } else {
        n
      }
    }),
    FixedArray::makei(entries_per_column * n, k => {
      if k % entries_per_column == 0 {
        1.0
      } else {
        labels[k / entries_per_column]
      }
    }),
  )
}

///|
fn recover_fit(alpha : FixedArray[Double]) -> Fit raise FitError {
  let n = points.length()
  let mut wx = 0.0
  let mut wy = 0.0
  for i in 0..<n {
    let (x, y) = points[i]
    let weight = alpha[i] * labels[i]
    wx += weight * x
    wy += weight * y
  }
  let w = (wx, wy)
  let mut support_vectors = 0
  let mut free_support = 0
  let mut bias_sum = 0.0
  for i in 0..<n {
    if alpha[i] > support_tolerance {
      support_vectors += 1
      if alpha[i] < penalty - support_tolerance {
        // Free support vectors satisfy y_i (w^T x_i + b) = 1.
        bias_sum += labels[i] - dot(w, points[i])
        free_support += 1
      }
    }
  }
  guard free_support > 0 else {
    raise FitError("the sample has no free support vector to recover the bias")
  }
  let b = bias_sum / free_support.to_double()
  let mut correct = 0
  for i in 0..<n {
    let predicted = if dot(w, points[i]) + b >= 0.0 { 1.0 } else { -1.0 }
    if predicted == labels[i] {
      correct += 1
    }
  }
  {
    w,
    b,
    support_vectors,
    training_accuracy: correct.to_double() / n.to_double(),
  }
}

///|
/// Solves the sample soft-margin SVM dual QP and returns `(Fit, @osqp.Solver)`.
///
/// Errors:
/// - Raises `@csc.CscError`, `@osqp.OsqpError`, or an internal `FitError` if
///   solving fails or no free support vector exists to recover the bias.
///
/// Example:
/// ```mbt check
/// test {
///   let (fit, solver) = @model.solve()
///   assert_eq(solver.info.status, @osqp.Solved)
///   inspect(fit.support_vectors, content="8")
/// }
/// ```
pub fn solve() -> (Fit, @osqp.Solver) raise {
  let n = points.length()
  let settings = @osqp.Settings::new()
  let tolerance = 1.0e-9
  settings.eps_abs = tolerance
  settings.eps_rel = tolerance
  settings.polishing = true
  let solver = @osqp.Solver::setup(
    dual_hessian(),
    FixedArray::make(n, -1.0),
    dual_constraints(n),
    FixedArray::make(n + 1, 0.0),
    FixedArray::makei(n + 1, i => if i == n { 0.0 } else { penalty }),
    settings~,
  )
  solver.solve()
  guard solver.info.status == Solved else {
    raise FitError(solver.info.status.message())
  }
  (recover_fit(solver.solution.x), solver)
}
