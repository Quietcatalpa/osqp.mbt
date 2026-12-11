///|
fn new_docs_solver(
  settings~ : @osqp.Settings = @osqp.Settings::new(),
) -> @osqp.Solver raise Error {
  let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [0.0, 2.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
  @osqp.Solver::setup(
    p,
    [1.0, 1.0],
    a,
    [1.0, 0.0, 0.0],
    [1.0, 0.7, 0.7],
    settings~,
  )
}

///|
fn check_matching_solutions(
  actual : @osqp.Solver,
  control : @osqp.Solver,
) -> Unit raise Error {
  assert_eq(actual.info.iter, control.info.iter)
  assert_true(same_bits(actual.info.obj_val, control.info.obj_val))
  check_bits("x", actual.solution.x, control.solution.x)
  check_bits("y", actual.solution.y, control.solution.y)
}

///|
/// The example from OSQP's documentation; the expected values are what
/// OSQP 1.1.3 returns, compared bit for bit.
test "OSQP documentation example, bit for bit" {
  let s = new_docs_solver()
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
test "iteration history is optional and starts fresh for each solve" {
  let p = @csc.CscMatrix::diag(1, 2.0)
  let a = @csc.CscMatrix::diag(1, 1.0)
  let settings = @osqp.Settings::new()
  settings.check_termination = 0
  settings.max_iter = 7
  settings.warm_starting = false
  let solver = @osqp.Solver::setup(p, [-2.0], a, [0.0], [0.5], settings~)
  solver.solve()
  assert_true(solver.info.iteration_history is None)
  let obj = solver.info.obj_val
  let x = solver.solution.x.copy()
  let y = solver.solution.y.copy()

  solver.settings.record_history = true
  solver.solve()
  let first = check_final_iteration(solver.info)
  assert_eq(first.length(), 1)
  assert_eq(first[0].iter, 7)
  assert_true(same_bits(solver.info.obj_val, obj))
  check_bits("x", solver.solution.x, x)
  check_bits("y", solver.solution.y, y)

  solver.settings.max_iter = 3
  solver.solve()
  let second = check_final_iteration(solver.info)
  assert_eq(second.length(), 1)
  assert_eq(second[0].iter, 3)
  assert_eq(first.length(), 1)
  assert_eq(first[0].iter, 7)

  solver.settings.record_history = false
  solver.solve()
  assert_true(solver.info.iteration_history is None)
}

///|
test "iteration history preserves the ADMM checkpoint and polished result" {
  let settings = @osqp.Settings::new()
  settings.record_history = true
  settings.warm_starting = false
  let solver = new_docs_solver(settings~)
  solver.solve()
  let admm = check_final_iteration(solver.info)[0]

  solver.settings.polishing = true
  solver.solve()
  assert_eq(solver.info.status_polish, 1)
  let history = check_final_iteration(solver.info)
  assert_eq(history.length(), 2)
  let first = history[0]
  assert_eq(first.iter, admm.iter)
  assert_false(first.polished)
  check_bits(
    "ADMM checkpoint",
    [first.prim_res, first.dual_res, first.duality_gap, first.rho],
    [admm.prim_res, admm.dual_res, admm.duality_gap, admm.rho],
  )
  assert_eq(history[1].iter, admm.iter)
  assert_true(history[1].polished)
}

///|
test "invalid data and settings are rejected" {
  let p = @csc.CscMatrix::from_dense([[1.0, 0.0], [0.0, 1.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0]])
  let reversed_bounds_rejected = try {
    ignore(@osqp.Solver::setup(p, [1.0, 1.0], a, [2.0], [1.0]))
    false
  } catch {
    @osqp.InvalidData(_) => true
    _ => false
  }
  assert_true(reversed_bounds_rejected, msg="expected InvalidData for l > u")
  let lower = @csc.CscMatrix::from_dense([[1.0, 0.0], [1.0, 1.0]])
  let lower_triangle_rejected = try {
    ignore(@osqp.Solver::setup(lower, [1.0, 1.0], a, [0.0], [1.0]))
    false
  } catch {
    @osqp.InvalidData(_) => true
    _ => false
  }
  assert_true(
    lower_triangle_rejected,
    msg="expected InvalidData for a lower-triangular entry in P",
  )
  let s = @osqp.Settings::new()
  s.alpha = 2.5
  let invalid_alpha_rejected = try {
    ignore(@osqp.Solver::setup(p, [1.0, 1.0], a, [0.0], [1.0], settings=s))
    false
  } catch {
    @osqp.InvalidSettings(_) => true
    _ => false
  }
  assert_true(
    invalid_alpha_rejected,
    msg="expected InvalidSettings for alpha above 2",
  )
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(4) (non-convex problem).
test "a non-convex objective is detected at setup" {
  let p = @csc.CscMatrix::from_dense([[-1.0, 0.0], [0.0, 1.0]])
  let a = @csc.CscMatrix::from_dense([[1.0, 1.0]])
  let rejected = try {
    ignore(@osqp.Solver::setup(p, [0.0, 0.0], a, [0.0], [1.0]))
    false
  } catch {
    @osqp.NonConvexProblem => true
    _ => false
  }
  assert_true(
    rejected,
    msg="expected NonConvexProblem for a non-convex objective",
  )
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

///|
test "matrix updates validate both matrices before modifying the solver" {
  let solver = new_docs_solver()
  let control = new_docs_solver()
  solver.solve()
  control.solve()
  let invalid_updates : Array[() -> Unit raise @osqp.OsqpError] = [
    () => solver.update_data_mat(px=[3.0]),
    () => solver.update_data_mat(ax_idx=[0]),
    () => solver.update_data_mat(px=[3.0], px_idx=[0, 1]),
    () => solver.update_data_mat(px=[3.0], px_idx=[-1]),
    () => solver.update_data_mat(px=[3.0, 3.0, 3.0, 3.0], px_idx=[0, 0, 0, 0]),
    () => solver.update_data_mat(px=[3.0], px_idx=[0], ax=[1.1], ax_idx=[4]),
  ]
  for update in invalid_updates {
    let rejected = try {
      update()
      false
    } catch {
      @osqp.InvalidData(_) => true
      _ => false
    }
    assert_true(rejected)
    assert_eq(solver.info.status, control.info.status)
  }
  solver.solve()
  control.solve()
  check_matching_solutions(solver, control)
}

///|
test "matrix updates accept empty selections and write duplicate positions in order" {
  let p = @csc.CscMatrix::diag(2, 2.0)
  let a = @csc.CscMatrix::zeros(1, 2)
  let settings = @osqp.Settings::new()
  settings.scaling = 0
  let solver = @osqp.Solver::setup(p, [-2.0, -2.0], a, [-1.0], [1.0], settings~)
  let control = @osqp.Solver::setup(
    p,
    [-2.0, -2.0],
    a,
    [-1.0],
    [1.0],
    settings~,
  )
  solver.update_data_mat(px=[], px_idx=[], ax=[], ax_idx=[])
  solver.update_data_mat(px=[3.0, 4.0], px_idx=[0, 0])
  control.update_data_mat(px=[4.0, 2.0], ax=[])
  solver.solve()
  control.solve()
  check_matching_solutions(solver, control)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 1 on the zero pivot
// (-sigma). MoonBit also rejects a KKT factorisation with the wrong inertia.
test "a failed matrix refactorisation requires a correction before solving" {
  let p = @csc.CscMatrix::diag(1, 2.0)
  let a = @csc.CscMatrix::zeros(1, 1)
  let settings = @osqp.Settings::new()
  settings.scaling = 0
  let solver = @osqp.Solver::setup(p, [-2.0], a, [-1.0], [1.0], settings~)
  for value in [-1.0, -settings.sigma] {
    let failed_update = try {
      solver.update_data_mat(px=[value], px_idx=[0])
      false
    } catch {
      @osqp.NonConvexProblem => true
      _ => false
    }
    assert_true(failed_update)
    solver.update_data_vec(q=[-2.0])
    let failed_solve = try {
      solver.solve()
      false
    } catch {
      @osqp.NonConvexProblem => true
      _ => false
    }
    assert_true(failed_solve)
  }
  solver.update_data_mat(px=[2.0], px_idx=[0])
  solver.solve()
  assert_eq(solver.info.status, @osqp.Solved)
  assert_true((solver.solution.x[0] - 1.0).abs() < 1.0e-3)
}
