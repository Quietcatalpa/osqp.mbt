///|
/// The example from OSQP's documentation; the expected values are what
/// OSQP 1.1.3 returns, compared bit for bit.
test "OSQP documentation example, bit for bit" {
  let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [0.0, 2.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
  let s = @osqp.Solver::setup(p, [1.0, 1.0], a, [1.0, 0.0, 0.0], [1.0, 0.7, 0.7])
  s.solve()
  inspect(s.info.status.message(), content="solved")
  inspect(s.info.iter, content="25")
  assert_eq(s.info.obj_val, 1.8796620463400857)
  assert_eq(s.solution.x[0], 0.30137570387082474)
  assert_eq(s.solution.x[1], 0.6983956863817343)
  assert_eq(s.solution.y[0], -2.9046271565608808)
  assert_eq(s.solution.y[1], -1.3859012727587406e-18)
  assert_eq(s.solution.y[2], 0.20551196179547895)
  assert_eq(s.info.prim_res, 0.0016043136182657125)
  assert_eq(s.info.dual_res, 0.0009481181311084053)
}

///|
test "invalid data and settings are rejected" {
  let p = @csc.CscMatrix::from_dense([[1.0, 0.0], [0.0, 1.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0]])
  let r1 = try {
    ignore(@osqp.Solver::setup(p, [1.0, 1.0], a, [2.0], [1.0]))
    "ok"
  } catch {
    @osqp.InvalidData(_) => "InvalidData"
    _ => "other"
  }
  inspect(r1, content="InvalidData")
  let lower = @csc.CscMatrix::from_dense([[1.0, 0.0], [1.0, 1.0]])
  let r2 = try {
    ignore(@osqp.Solver::setup(lower, [1.0, 1.0], a, [0.0], [1.0]))
    "ok"
  } catch {
    @osqp.InvalidData(_) => "InvalidData"
    _ => "other"
  }
  inspect(r2, content="InvalidData")
  let s = @osqp.Settings::new()
  s.alpha = 2.5
  let r3 = try {
    ignore(@osqp.Solver::setup(p, [1.0, 1.0], a, [0.0], [1.0], settings=s))
    "ok"
  } catch {
    @osqp.InvalidSettings(_) => "InvalidSettings"
    _ => "other"
  }
  inspect(r3, content="InvalidSettings")
}

///|
test "a non-convex objective is detected at setup" {
  let p = @csc.CscMatrix::from_dense([[-1.0, 0.0], [0.0, 1.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0]])
  let r = try {
    ignore(@osqp.Solver::setup(p, [0.0, 0.0], a, [0.0], [1.0]))
    "ok"
  } catch {
    @osqp.NonConvexProblem => "NonConvexProblem"
    _ => "other"
  }
  inspect(r, content="NonConvexProblem")
}

///|
test "infinite bounds are accepted" {
  let p = @csc.CscMatrix::from_dense([[2.0]])
  let a = @csc.CscMatrix::from_dense([[1.0]])
  let s = @osqp.Solver::setup(p, [-2.0], a, [@double.neg_infinity], [
    @double.infinity,
  ])
  s.solve()
  inspect(s.info.status.message(), content="solved")
  // minimiser of x^2 - 2x is 1
  assert_true((s.solution.x[0] - 1.0).abs() < 1.0e-3)
}
