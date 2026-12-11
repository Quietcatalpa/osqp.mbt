///|
/// Bitwise equality (NaN equals NaN).
fn same_bits(a : Double, b : Double) -> Bool {
  (a.is_nan() && b.is_nan()) ||
  a.reinterpret_as_int64() == b.reinterpret_as_int64()
}

///|
fn check_bits(
  what : String,
  got : FixedArray[Double],
  want : FixedArray[Double],
) -> Unit raise Error {
  assert_eq(got.length(), want.length(), msg="\{what}: length")
  for i in 0..<want.length() {
    assert_true(
      same_bits(got[i], want[i]),
      msg="\{what}[\{i}] = \{got[i]}, OSQP \{want[i]}",
    )
  }
}

///|
/// Compares a finished solve with OSQP 1.1.3 bit for bit: status, iteration
/// count, rho updates, and (in order) objective, dual objective, duality
/// gap, primal and dual residuals, rho estimate, primal-dual integral and
/// relative KKT error, then x, y and both infeasibility certificates.
fn check_solve(
  solver : @osqp.Solver,
  status~ : String,
  iter~ : Int32,
  rho_updates~ : Int32,
  values~ : FixedArray[Double],
  x~ : FixedArray[Double],
  y~ : FixedArray[Double],
  prim_cert~ : FixedArray[Double],
  dual_cert~ : FixedArray[Double],
) -> Unit raise Error {
  let info = solver.info
  assert_eq(info.status.message(), status)
  assert_eq(info.iter, iter)
  assert_eq(info.rho_updates, rho_updates)
  check_bits(
    "info",
    [
      info.obj_val,
      info.dual_obj_val,
      info.duality_gap,
      info.prim_res,
      info.dual_res,
      info.rho_estimate,
      info.primdual_int,
      info.rel_kkt_error,
    ],
    values,
  )
  check_bits("x", solver.solution.x, x)
  check_bits("y", solver.solution.y, y)
  check_bits("prim_inf_cert", solver.solution.prim_inf_cert, prim_cert)
  check_bits("dual_inf_cert", solver.solution.dual_inf_cert, dual_cert)
}

///|
fn check_final_iteration(
  info : @osqp.Info,
) -> Array[@osqp.IterationInfo] raise Error {
  guard info.iteration_history is Some(history) else {
    fail("expected iteration history")
  }
  assert_true(history.length() > 0)
  let last = history[history.length() - 1]
  assert_eq(last.iter, info.iter)
  check_bits(
    "final iteration",
    [last.prim_res, last.dual_res, last.duality_gap],
    [info.prim_res, info.dual_res, info.duality_gap],
  )
  history
}

///|
fn check_iteration_history(
  solver : @osqp.Solver,
  expected : FixedArray[(Int32, FixedArray[Double])],
) -> Unit raise Error {
  let history = check_final_iteration(solver.info)
  assert_eq(history.length(), expected.length())
  for i in 0..<history.length() {
    let point = history[i]
    let (iter, values) = expected[i]
    assert_eq(point.iter, iter)
    assert_false(point.polished)
    check_bits(
      "iteration \{iter}",
      [point.prim_res, point.dual_res, point.duality_gap, point.rho],
      values,
    )
  }
}
