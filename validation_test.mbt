///|
fn validation_solver(
  p~ : @csc.CscMatrix = @csc.CscMatrix::diag(2, 1.0),
  a~ : @csc.CscMatrix = @csc.CscMatrix::unchecked(1, 2, [0, 1, 2], [0, 0], [
    1.0, 1.0,
  ]),
  q~ : FixedArray[Double] = [0.0, 0.0],
  l~ : FixedArray[Double] = [0.0],
  u~ : FixedArray[Double] = [1.0],
  settings~ : @osqp.Settings = @osqp.Settings::new(),
) -> @osqp.Solver raise @osqp.OsqpError {
  @osqp.Solver::setup(p, q, a, l, u, settings~)
}

///|
fn[T] assert_rejected(
  expected : @osqp.OsqpError,
  run : () -> T raise @osqp.OsqpError,
) -> Unit raise Error {
  let actual = try {
    ignore(run())
    None
  } catch {
    error => Some(error)
  }
  assert_eq(actual, Some(expected))
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup requires at least one variable" {
  assert_rejected(
    @osqp.InvalidData("the problem needs at least one variable"),
    () => validation_solver(p=@csc.CscMatrix::zeros(0, 0), q=[]),
  )
}

///|
// The OSQP 1.1.3 ext_builtin constructor raises ValueError('1') for m < 0.
test "setup rejects negative constraint dimensions" {
  let a = @csc.CscMatrix::unchecked(-1, 2, [0, 0, 0], [], [])
  assert_rejected(
    @osqp.InvalidData("A must have a nonnegative row count, got -1"),
    () => validation_solver(a~),
  )
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup requires a square P" {
  assert_rejected(@osqp.InvalidData("P must be square, got 2x3"), () => {
    validation_solver(p=@csc.CscMatrix::zeros(2, 3))
  })
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup requires matching P and A column counts" {
  assert_rejected(@osqp.InvalidData("A has 3 columns, expected 2"), () => {
    validation_solver(a=@csc.CscMatrix::zeros(1, 3))
  })
}

///|
// OSQP Python 1.1.3 setup raises AssertionError('Incorrect dimension of q').
test "setup checks q length" {
  assert_rejected(@osqp.InvalidData("q has 0 entries, expected 2"), () => {
    validation_solver(q=[])
  })
}

///|
// OSQP Python 1.1.3 setup raises AssertionError('Incorrect dimension of l').
test "setup checks l length" {
  assert_rejected(@osqp.InvalidData("l has 0 entries, expected 1"), () => {
    validation_solver(l=[])
  })
}

///|
// OSQP Python 1.1.3 setup raises AssertionError('Incorrect dimension of u').
test "setup checks u length" {
  assert_rejected(@osqp.InvalidData("u has 0 entries, expected 1"), () => {
    validation_solver(u=[])
  })
}

///|
// The OSQP 1.1.3 ext_builtin constructor raises ValueError('1'). The public setup takes triu(P).
test "setup requires an upper-triangular P" {
  let p = @csc.CscMatrix::from_dense([[1.0, 0.0], [1.0, 1.0]])
  assert_rejected(
    @osqp.InvalidData("P must be upper triangular (entry (1, 0))"),
    () => validation_solver(p~),
  )
}

///|
// MoonBit needs a canonical P. Public OSQP Python setup sorts CSC indices.
test "setup requires increasing row indices in P" {
  let p = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 1, 0], [2.0, 2.0, 1.0])
  assert_rejected(
    @osqp.InvalidData("row indices in P column 1 must strictly increase"),
    () => validation_solver(p~),
  )
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup rejects reversed bounds" {
  assert_rejected(@osqp.InvalidData("l[0] = \{2.0} > u[0] = \{1.0}"), () => {
    validation_solver(l=[2.0], u=[1.0])
  })
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup rejects bounds reversed by clamping the lower bound" {
  let bound = -2.0 * @osqp.infty
  assert_rejected(
    @osqp.InvalidData("l[0] = \{-@osqp.infty} > u[0] = \{bound}"),
    () => validation_solver(l=[bound], u=[bound]),
  )
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(1) (data validation).
test "setup rejects bounds reversed by clamping the upper bound" {
  let bound = 2.0 * @osqp.infty
  assert_rejected(
    @osqp.InvalidData("l[0] = \{bound} > u[0] = \{@osqp.infty}"),
    () => validation_solver(l=[bound], u=[bound]),
  )
}

///|
// MoonBit rejects NaN bounds. OSQP Python 1.1.3 setup accepted NaN in the bounds.
test "setup rejects NaN in l" {
  assert_rejected(@osqp.InvalidData("l[0] must not be NaN"), () => {
    validation_solver(l=[@double.not_a_number])
  })
}

///|
// MoonBit rejects NaN bounds. OSQP Python 1.1.3 setup accepted NaN in the bounds.
test "setup rejects NaN in u" {
  assert_rejected(@osqp.InvalidData("u[0] must not be NaN"), () => {
    validation_solver(u=[@double.not_a_number])
  })
}

///|
fn assert_invalid_setting(
  message : String,
  configure : (@osqp.Settings) -> Unit,
) -> Unit raise Error {
  let settings = @osqp.Settings::new()
  configure(settings)
  assert_rejected(@osqp.InvalidSettings(message), () => {
    validation_solver(settings~)
  })
}

// OSQP Python 1.1.3 setup raises OSQPException(2) for each range error below.

///|
test "setup rejects invalid scaling" {
  assert_invalid_setting("scaling must be >= 0", s => s.scaling = -1)
}

///|
test "setup rejects invalid rho" {
  assert_invalid_setting("rho must be positive", s => s.rho = 0.0)
}

///|
test "setup rejects invalid sigma" {
  assert_invalid_setting("sigma must be positive", s => s.sigma = 0.0)
}

///|
test "setup rejects invalid alpha at the lower endpoint" {
  assert_invalid_setting("alpha must be in (0, 2)", s => s.alpha = 0.0)
}

///|
test "setup rejects invalid alpha at the upper endpoint" {
  assert_invalid_setting("alpha must be in (0, 2)", s => s.alpha = 2.0)
}

///|
test "setup rejects invalid adaptive_rho_interval" {
  assert_invalid_setting("adaptive_rho_interval must be >= 0", s => {
    s.adaptive_rho_interval = -1
  })
}

///|
test "setup rejects invalid adaptive_rho_fraction" {
  assert_invalid_setting("adaptive_rho_fraction must be positive", s => {
    s.adaptive_rho_fraction = 0.0
  })
}

///|
test "setup rejects invalid adaptive_rho_tolerance" {
  assert_invalid_setting("adaptive_rho_tolerance must be >= 1", s => {
    s.adaptive_rho_tolerance = 0.5
  })
}

///|
test "setup rejects invalid max_iter" {
  assert_invalid_setting("max_iter must be positive", s => s.max_iter = 0)
}

///|
test "setup rejects invalid eps_abs" {
  assert_invalid_setting("eps_abs must be >= 0", s => s.eps_abs = -1.0)
}

///|
test "setup rejects invalid eps_rel" {
  assert_invalid_setting("eps_rel must be >= 0", s => s.eps_rel = -1.0)
}

///|
test "setup rejects invalid eps_prim_inf" {
  assert_invalid_setting("eps_prim_inf must be positive", s => {
    s.eps_prim_inf = 0.0
  })
}

///|
test "setup rejects invalid eps_dual_inf" {
  assert_invalid_setting("eps_dual_inf must be positive", s => {
    s.eps_dual_inf = 0.0
  })
}

///|
test "setup rejects invalid check_termination" {
  assert_invalid_setting("check_termination must be >= 0", s => {
    s.check_termination = -1
  })
}

///|
test "setup rejects invalid delta" {
  assert_invalid_setting("delta must be positive", s => s.delta = 0.0)
}

///|
test "setup rejects invalid polish_refine_iter" {
  assert_invalid_setting("polish_refine_iter must be >= 0", s => {
    s.polish_refine_iter = -1
  })
}

///|
// OSQP Python 1.1.3 setup raises OSQPException(2).
test "setup rejects two zero stopping tolerances" {
  assert_invalid_setting("eps_abs and eps_rel cannot both be zero", s => {
    s.eps_abs = 0.0
    s.eps_rel = 0.0
  })
}

///|
// OSQP Python 1.1.3 setup accepted NaN for this field.
test "setup rejects NaN rho" {
  assert_invalid_setting("rho must be positive", s => {
    s.rho = @double.not_a_number
  })
}

///|
// OSQP Python 1.1.3 setup accepted NaN for this field.
test "setup rejects NaN alpha" {
  assert_invalid_setting("alpha must be in (0, 2)", s => {
    s.alpha = @double.not_a_number
  })
}

///|
// OSQP Python 1.1.3 setup accepted NaN for this field.
test "setup rejects NaN adaptive_rho_tolerance" {
  assert_invalid_setting("adaptive_rho_tolerance must be >= 1", s => {
    s.adaptive_rho_tolerance = @double.not_a_number
  })
}

///|
// OSQP Python 1.1.3 setup accepted NaN for this field.
test "setup rejects NaN eps_abs" {
  assert_invalid_setting("eps_abs must be >= 0", s => {
    s.eps_abs = @double.not_a_number
  })
}

///|
// OSQP Python 1.1.3 setup accepted NaN for this field.
test "setup rejects NaN eps_rel" {
  assert_invalid_setting("eps_rel must be >= 0", s => {
    s.eps_rel = @double.not_a_number
  })
}

///|
test "setup permits either stopping tolerance to be zero" {
  let settings = @osqp.Settings::new()
  settings.eps_abs = 0.0
  // Use a nonzero solution so relative tolerances stay strictly positive.
  let s1 = validation_solver(q=[-1.0, -1.0], settings~)
  s1.solve()
  assert_eq(s1.info.status, @osqp.Solved)
  assert_true((s1.solution.x[0] - 0.5).abs() < 5.0e-3)
  assert_true((s1.solution.x[1] - 0.5).abs() < 5.0e-3)
  settings.eps_abs = 1.0e-3
  settings.eps_rel = 0.0
  let s2 = validation_solver(q=[-1.0, -1.0], settings~)
  s2.solve()
  assert_eq(s2.info.status, @osqp.Solved)
  assert_true((s2.solution.x[0] - 0.5).abs() < 5.0e-3)
  assert_true((s2.solution.x[1] - 0.5).abs() < 5.0e-3)
}

///|
// The OSQP C API takes raw pointers and has no length argument.
test "warm start checks x length" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("x has 1 entries, expected 2"), () => {
    solver.warm_start(x=[0.0])
  })
}

///|
// The OSQP C API takes raw pointers and has no length argument.
test "warm start rejects invalid y before installing x" {
  let settings = @osqp.Settings::new()
  settings.warm_starting = false
  let solver = new_docs_solver(settings~)
  let control = new_docs_solver(settings~)
  assert_rejected(@osqp.InvalidData("y has 1 entries, expected 3"), () => {
    solver.warm_start(x=[10.0, -5.0], y=[0.0])
  })
  assert_false(solver.settings.warm_starting)
  solver.warm_start(y=[0.0, 0.0, 0.0])
  control.warm_start(y=[0.0, 0.0, 0.0])
  solver.solve()
  control.solve()
  check_matching_solutions(solver, control)
}

///|
// The OSQP C API takes raw pointers and has no length argument.
test "vector update checks l length" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("l has 0 entries, expected 1"), () => {
    solver.update_data_vec(l=[])
  })
}

///|
// The OSQP C API takes raw pointers and has no length argument.
test "vector update checks u length" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("u has 0 entries, expected 1"), () => {
    solver.update_data_vec(u=[])
  })
}

///|
// The OSQP C API takes raw pointers and has no length argument.
test "vector update rejects invalid q before installing bounds" {
  let solver = new_docs_solver()
  let control = new_docs_solver()
  solver.solve()
  control.solve()
  assert_rejected(@osqp.InvalidData("q has 1 entries, expected 2"), () => {
    solver.update_data_vec(q=[1.0], l=[0.4, 0.0, 0.0])
  })
  assert_eq(solver.info.status, control.info.status)
  assert_eq(solver.info.rho_updates, control.info.rho_updates)
  solver.solve()
  control.solve()
  check_matching_solutions(solver, control)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 1 (data validation).
test "vector update rejects a new lower bound above the stored upper bound" {
  let solver = validation_solver()
  solver.solve()
  assert_rejected(@osqp.InvalidData("l[0] = \{2.0} > u[0] = \{1.0}"), () => {
    solver.update_data_vec(l=[2.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 1 (data validation).
test "vector update rejects a new upper bound below the stored lower bound" {
  let solver = validation_solver()
  solver.solve()
  assert_rejected(@osqp.InvalidData("l[0] = \{0.0} > u[0] = \{-1.0}"), () => {
    solver.update_data_vec(u=[-1.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 1 (data validation).
test "vector update rejects two reversed replacement bounds" {
  let solver = validation_solver()
  solver.solve()
  assert_rejected(@osqp.InvalidData("l[0] = \{2.0} > u[0] = \{1.0}"), () => {
    solver.update_data_vec(l=[2.0], u=[1.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 1 on the clamped values.
test "vector update rejects bounds reversed by clamping" {
  let solver = validation_solver()
  let bound = 2.0 * @osqp.infty
  assert_rejected(
    @osqp.InvalidData("l[0] = \{bound} > u[0] = \{@osqp.infty}"),
    () => solver.update_data_vec(l=[bound], u=[bound]),
  )
}

///|
test "vector update reports original bounds when row scaling is not unity" {
  let settings = @osqp.Settings::new()
  settings.scaling = 1
  // Ruiz pass 1 gives row scaling e[0] = 1 / sqrt(16) = 0.25 != 1.0.
  let solver = validation_solver(
    p=@csc.CscMatrix::diag(1, 1.0),
    a=@csc.CscMatrix::diag(1, 16.0),
    q=[0.0],
    l=[0.0],
    u=[1.0],
    settings~,
  )
  solver.solve()
  assert_eq(solver.info.status, @osqp.Solved)
  assert_rejected(@osqp.InvalidData("l[0] = \{2.0} > u[0] = \{1.0}"), () => {
    solver.update_data_vec(l=[2.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
  assert_rejected(@osqp.InvalidData("l[0] = \{0.0} > u[0] = \{-1.0}"), () => {
    solver.update_data_vec(u=[-1.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
  assert_rejected(@osqp.InvalidData("l[0] = \{2.0} > u[0] = \{1.0}"), () => {
    solver.update_data_vec(l=[2.0], u=[1.0])
  })
  assert_eq(solver.info.status, @osqp.Solved)
  solver.update_data_vec(l=[0.5], u=[0.5])
  solver.solve()
  assert_eq(solver.info.status, @osqp.Solved)
  assert_true((solver.solution.x[0] - 0.03125).abs() < 1.0e-3)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 0 for this NaN bound.
test "vector update rejects NaN in l" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("l[0] must not be NaN"), () => {
    solver.update_data_vec(l=[@double.not_a_number])
  })
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_vec returns 0 for this NaN bound.
test "vector update rejects NaN in u" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("u[0] must not be NaN"), () => {
    solver.update_data_vec(u=[@double.not_a_number])
  })
}

///|
// OSQP Python 1.1.3 ext_builtin.update_rho returns 1.
test "rho update rejects a nonpositive step size" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidSettings("rho must be positive"), () => {
    solver.update_rho(0.0)
  })
  assert_eq(solver.settings.rho, @osqp.Settings::new().rho)
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 1.
test "matrix update requires indices for partial P replacement" {
  let solver = validation_solver()
  assert_rejected(
    @osqp.InvalidData("partial P update needs indices (got 1 of 2 values)"),
    () => solver.update_data_mat(px=[3.0]),
  )
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 1.
test "matrix update rejects too many P replacement values" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("P has 2 stored entries, got 3"), () => {
    solver.update_data_mat(px=[3.0, 3.0, 3.0])
  })
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 1.
test "matrix update rejects too many P indices" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("P has 2 stored entries, got 3 indices"), () => {
    solver.update_data_mat(px=[3.0, 3.0, 3.0], px_idx=[0, 0, 0])
  })
}

///|
// The OSQP C API uses a shared element count for values and indices.
test "matrix update checks P value and index lengths" {
  let solver = validation_solver()
  assert_rejected(
    @osqp.InvalidData("P values and indices must have the same length"),
    () => solver.update_data_mat(px=[3.0], px_idx=[0, 1]),
  )
}

///|
// The OSQP C API accepts null values to skip updating a matrix.
test "matrix update requires P values for supplied indices" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("P indices require new values"), () => {
    solver.update_data_mat(px_idx=[0])
  })
}

///|
// The OSQP 1.1.3 C API uses the supplied indices directly.
test "matrix update rejects P index -1" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("P index -1 is outside 0..<2"), () => {
    solver.update_data_mat(px=[3.0], px_idx=[-1])
  })
}

///|
// The OSQP 1.1.3 C API uses the supplied indices directly.
test "matrix update rejects P index 2" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("P index 2 is outside 0..<2"), () => {
    solver.update_data_mat(px=[3.0], px_idx=[2])
  })
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 2.
test "matrix update requires indices for partial A replacement" {
  let solver = validation_solver()
  assert_rejected(
    @osqp.InvalidData("partial A update needs indices (got 1 of 2 values)"),
    () => solver.update_data_mat(ax=[3.0]),
  )
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 2.
test "matrix update rejects too many A replacement values" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("A has 2 stored entries, got 3"), () => {
    solver.update_data_mat(ax=[3.0, 3.0, 3.0])
  })
}

///|
// OSQP Python 1.1.3 ext_builtin.update_data_mat returns 2.
test "matrix update rejects too many A indices" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("A has 2 stored entries, got 3 indices"), () => {
    solver.update_data_mat(ax=[3.0, 3.0, 3.0], ax_idx=[0, 0, 0])
  })
}

///|
// The OSQP C API uses a shared element count for values and indices.
test "matrix update checks A value and index lengths" {
  let solver = validation_solver()
  assert_rejected(
    @osqp.InvalidData("A values and indices must have the same length"),
    () => solver.update_data_mat(ax=[3.0], ax_idx=[0, 1]),
  )
}

///|
// The OSQP C API accepts null values to skip updating a matrix.
test "matrix update requires A values for supplied indices" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("A indices require new values"), () => {
    solver.update_data_mat(ax_idx=[0])
  })
}

///|
// The OSQP 1.1.3 C API uses the supplied indices directly.
test "matrix update rejects A index -1" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("A index -1 is outside 0..<2"), () => {
    solver.update_data_mat(ax=[3.0], ax_idx=[-1])
  })
}

///|
// The OSQP 1.1.3 C API uses the supplied indices directly.
test "matrix update rejects A index 2" {
  let solver = validation_solver()
  assert_rejected(@osqp.InvalidData("A index 2 is outside 0..<2"), () => {
    solver.update_data_mat(ax=[3.0], ax_idx=[2])
  })
}

///|
test "setup rejects non-finite costs and sparse matrix entries" {
  for bad in [@double.not_a_number, 1.0 / 0.0, -1.0 / 0.0] {
    assert_rejected(@osqp.InvalidData("q[1] must be finite"), () => {
      validation_solver(q=[0.0, bad])
    })
    assert_rejected(@osqp.InvalidData("P[0] must be finite"), () => {
      validation_solver(p=@csc.CscMatrix::diag(2, bad))
    })
    assert_rejected(@osqp.InvalidData("A[0] must be finite"), () => {
      validation_solver(a=@csc.CscMatrix::diag(2, bad), l=[0.0, 0.0], u=[
        1.0, 1.0,
      ])
    })
  }
}

///|
test "bad cost cannot change a valid bound in the same update" {
  let s = validation_solver(q=[-1.0, -1.0])
  s.solve()
  assert_rejected(@osqp.InvalidData("q[0] must be finite"), () => {
    s.update_data_vec(q=[@double.not_a_number, 0.0], u=[0.0])
  })
  assert_eq(s.info.status, @osqp.Solved)
  s.solve()
  assert_true((s.solution.x[0] - 0.5).abs() < 0.003)
}

///|
test "nonfinite partial A update leaves the P factor usable" {
  let s = validation_solver(q=[-1.0, -1.0])
  s.solve()
  assert_rejected(@osqp.InvalidData("A[0] must be finite"), () => {
    s.update_data_mat(px=[4.0, 4.0], ax=[1.0 / 0.0], ax_idx=[1])
  })
  assert_eq(s.info.status, @osqp.Solved)
  s.solve()
  assert_true((s.solution.x[0] - 0.5).abs() < 0.003)
}

///|
test "invalid warm start cannot poison future solves" {
  let s = validation_solver()
  assert_rejected(@osqp.InvalidData("x[1] must be finite"), () => {
    s.warm_start(x=[1.0, @double.not_a_number])
  })
  assert_rejected(@osqp.InvalidData("y[0] must be finite"), () => {
    s.warm_start(x=[3.0, 3.0], y=[-1.0 / 0.0])
  })
  s.solve()
  assert_eq(s.info.status, @osqp.Solved)
  assert_eq(s.solution.x[0], 0.0)
}
