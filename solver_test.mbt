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

///|
test "Status::message covers every variant" {
  let pairs : Array[(@osqp.Status, String)] = [
    (Solved, "solved"),
    (SolvedInaccurate, "solved inaccurate"),
    (PrimalInfeasible, "primal infeasible"),
    (PrimalInfeasibleInaccurate, "primal infeasible inaccurate"),
    (DualInfeasible, "dual infeasible"),
    (DualInfeasibleInaccurate, "dual infeasible inaccurate"),
    (MaxIterReached, "maximum iterations reached"),
    (NonConvex, "problem non convex"),
    (Unsolved, "unsolved"),
  ]
  for pair in pairs {
    let (status, expected) = pair
    assert_eq(status.message(), expected)
  }
}

///|
test "all invalid settings ranges and NaNs are rejected at setup" {
  let mutators : Array[(@osqp.Settings) -> Unit] = [
    s => s.scaling = -1,
    s => s.rho = 0.0,
    s => s.rho = @double.not_a_number,
    s => s.sigma = 0.0,
    s => s.alpha = 0.0,
    s => s.alpha = 2.0,
    s => s.alpha = @double.not_a_number,
    s => s.adaptive_rho_interval = -1,
    s => s.adaptive_rho_fraction = 0.0,
    s => s.adaptive_rho_tolerance = 0.5,
    s => s.max_iter = 0,
    s => s.eps_abs = -1.0,
    s => s.eps_rel = -1.0,
    s => {
      s.eps_abs = 0.0
      s.eps_rel = 0.0
    },
    s => s.eps_prim_inf = 0.0,
    s => s.eps_dual_inf = 0.0,
    s => s.check_termination = -1,
    s => s.delta = 0.0,
    s => s.polish_refine_iter = -1,
  ]
  for mutate in mutators {
    let settings = @osqp.Settings::new()
    mutate(settings)
    let rejected = try {
      ignore(new_docs_solver(settings~))
      false
    } catch {
      @osqp.InvalidSettings(_) => true
      _ => false
    }
    assert_true(rejected)
  }
}

///|
test "setup rejects invalid dimensions, unsorted P, NaN bounds and zero pivot" {
  let p2 = @csc.CscMatrix::diag(2, 1.0)
  let a12 = @csc.CscMatrix::from_dense([[1.0, 1.0]])
  let calls : Array[() -> @osqp.Solver raise @osqp.OsqpError] = [
    () => {
      @osqp.Solver::setup(
        @csc.CscMatrix::zeros(0, 0),
        [],
        @csc.CscMatrix::zeros(0, 0),
        [],
        [],
      )
    },
    () => {
      @osqp.Solver::setup(
        @csc.CscMatrix::diag(1, 1.0),
        [0.0],
        @csc.CscMatrix::unchecked(-1, 1, [0, 0], [], []),
        [],
        [],
      )
    },
    () => {
      @osqp.Solver::setup(
        @csc.CscMatrix::zeros(2, 1),
        [0.0],
        @csc.CscMatrix::zeros(1, 1),
        [0.0],
        [1.0],
      )
    },
    () => @osqp.Solver::setup(p2, [1.0], a12, [0.0], [1.0]),
    () => {
      @osqp.Solver::setup(p2, [1.0, 1.0], @csc.CscMatrix::zeros(1, 1), [0.0], [
        1.0,
      ])
    },
    () => @osqp.Solver::setup(p2, [1.0, 1.0], a12, [0.0, 0.0], [1.0]),
    () => @osqp.Solver::setup(p2, [1.0, 1.0], a12, [0.0], [1.0, 1.0]),
    () => {
      let unsorted = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 1, 0], [
        1.0, 0.0, 1.0,
      ]) catch {
        _ => abort("unreachable")
      }
      @osqp.Solver::setup(unsorted, [1.0, 1.0], a12, [0.0], [1.0])
    },
    () => {
      @osqp.Solver::setup(p2, [1.0, 1.0], a12, [@double.not_a_number], [1.0])
    },
    () => {
      @osqp.Solver::setup(p2, [1.0, 1.0], a12, [0.0], [@double.not_a_number])
    },
  ]
  for call in calls {
    let rejected = try {
      ignore(call())
      false
    } catch {
      @osqp.InvalidData(_) => true
      _ => false
    }
    assert_true(rejected)
  }

  let zero_pivot = try {
    let s = @osqp.Settings::new()
    s.scaling = 0
    ignore(
      @osqp.Solver::setup(
        @csc.CscMatrix::diag(1, -s.sigma),
        [0.0],
        @csc.CscMatrix::diag(1, 1.0),
        [0.0],
        [1.0],
        settings=s,
      ),
    )
    false
  } catch {
    @osqp.NonConvexProblem => true
    _ => false
  }
  assert_true(zero_pivot)
}

///|
test "warm_start validates lengths atomically and handles y-only and unscaled calls" {
  let settings = @osqp.Settings::new()
  settings.warm_starting = false
  let solver = new_docs_solver(settings~)
  let control = new_docs_solver(settings~)
  let bad_calls : Array[() -> Unit raise @osqp.OsqpError] = [
    () => solver.warm_start(x=[1.0]),
    () => solver.warm_start(x=[0.3, 0.7], y=[0.0]),
  ]
  for call in bad_calls {
    let rejected = try {
      call()
      false
    } catch {
      @osqp.InvalidData(_) => true
      _ => false
    }
    assert_true(rejected)
    assert_false(solver.settings.warm_starting)
  }
  solver.solve()
  control.solve()
  check_matching_solutions(solver, control)

  solver.warm_start(y=[-2.9, 0.0, 0.2])
  solver.warm_start()
  solver.solve()
  assert_eq(solver.info.status, @osqp.Solved)

  let unscaled_s = @osqp.Settings::new()
  unscaled_s.scaling = 0
  let unscaled = new_docs_solver(settings=unscaled_s)
  unscaled.warm_start(x=[0.3, 0.7], y=[-2.9, 0.0, 0.2])
  unscaled.solve()
  assert_eq(unscaled.info.status, @osqp.Solved)
}

///|
test "update_data_vec validates inputs, handles constraint type changes and scalar rho" {
  let solver = new_docs_solver()
  solver.solve()
  let bad_vecs : Array[() -> Unit raise @osqp.OsqpError] = [
    () => solver.update_data_vec(q=[1.0]),
    () => solver.update_data_vec(l=[0.0]),
    () => solver.update_data_vec(u=[1.0]),
    () => solver.update_data_vec(l=[@double.not_a_number, 0.0, 0.0]),
    () => solver.update_data_vec(u=[1.0, @double.not_a_number, 1.0]),
    () => solver.update_data_vec(l=[2.0, 0.0, 0.0]),
    () => solver.update_data_vec(u=[0.5, 0.7, 0.7]),
    () => solver.update_data_mat(px=[1.0, 2.0, 3.0, 4.0]),
  ]
  for call in bad_vecs {
    let rejected = try {
      call()
      false
    } catch {
      @osqp.InvalidData(_) => true
      _ => false
    }
    assert_true(rejected)
    assert_eq(solver.info.status, @osqp.Solved)
  }

  // Transition a constraint across inequality -> equality -> free -> inequality.
  let p = @csc.CscMatrix::diag(1, 2.0)
  let a = @csc.CscMatrix::diag(1, 1.0)
  let s1 = @osqp.Solver::setup(p, [-2.0], a, [-1.0], [2.0])
  s1.update_data_vec(l=[0.5], u=[0.5])
  s1.solve()
  assert_eq(s1.info.status, @osqp.Solved)
  assert_true((s1.solution.x[0] - 0.5).abs() < 1.0e-3)
  s1.update_data_vec(l=[@double.neg_infinity], u=[@double.infinity])
  s1.solve()
  assert_eq(s1.info.status, @osqp.Solved)
  assert_true((s1.solution.x[0] - 1.0).abs() < 1.0e-3)
  s1.update_data_vec(l=[0.0], u=[0.25])
  s1.solve()
  assert_eq(s1.info.status, @osqp.Solved)
  assert_true((s1.solution.x[0] - 0.25).abs() < 1.0e-3)

  // Scalar rho + unscaled updates.
  let no_scale = @osqp.Settings::new()
  no_scale.scaling = 0
  no_scale.rho_is_vec = false
  let s2 = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0], settings=no_scale)
  s2.update_data_vec(q=[-4.0], l=[0.0], u=[1.5])
  s2.solve()
  assert_eq(s2.info.status, @osqp.Solved)
  assert_true((s2.solution.x[0] - 1.5).abs() < 1.0e-3)
}

///|
test "update_rho validates, clamps, supports scalar rho and recovers from NonConvexProblem" {
  let solver = new_docs_solver()
  for bad_rho in [0.0, -1.0, @double.not_a_number] {
    let rejected = try {
      solver.update_rho(bad_rho)
      false
    } catch {
      @osqp.InvalidSettings(_) => true
      _ => false
    }
    assert_true(rejected)
  }
  solver.update_rho(1.0e-9)
  assert_eq(solver.settings.rho, 1.0e-6)
  solver.update_rho(1.0e9)
  assert_eq(solver.settings.rho, 1.0e6)

  // Mixed constraint types (equality, inequality, free) with rho_is_vec = true.
  let p = @csc.CscMatrix::diag(1, 2.0)
  let a = @csc.CscMatrix::from_dense([[1.0], [1.0], [1.0]])
  let mixed = @osqp.Solver::setup(
    p,
    [-2.0],
    a,
    [0.5, 0.0, @double.neg_infinity],
    [0.5, 2.0, @double.infinity],
  )
  mixed.update_rho(0.5)
  mixed.solve()
  assert_eq(mixed.info.status, @osqp.Solved)

  // Scalar rho update_rho + NonConvexProblem failure and recovery.
  let s = @osqp.Settings::new()
  s.scaling = 0
  s.rho_is_vec = false
  s.adaptive_rho = Disabled
  s.rho = 2.0
  let kkt_recover = @osqp.Solver::setup(
    @csc.CscMatrix::diag(1, -0.5),
    [-1.0],
    @csc.CscMatrix::from_dense([[1.0], [1.0]]),
    [0.0, 0.0],
    [1.0, 1.0],
    settings=s,
  )
  let rho_failed = try {
    kkt_recover.update_rho(0.1)
    false
  } catch {
    @osqp.NonConvexProblem => true
    _ => false
  }
  assert_true(rho_failed)
  let solve_blocked = try {
    kkt_recover.solve()
    false
  } catch {
    @osqp.NonConvexProblem => true
    _ => false
  }
  assert_true(solve_blocked)
  kkt_recover.update_rho(5.0)
  kkt_recover.solve()
  assert_eq(kkt_recover.info.status, @osqp.Solved)
}

///|
test "unconstrained m == 0, adaptive_rho_interval defaults, rho clamping and scaling limits" {
  // m == 0 with polishing and without scaling
  for polish in [false, true] {
    for sc in [0, 10] {
      let s = @osqp.Settings::new()
      s.polishing = polish
      s.scaling = sc
      let solver = @osqp.Solver::setup(
        @csc.CscMatrix::diag(2, 2.0),
        [-2.0, 4.0],
        @csc.CscMatrix::zeros(0, 2),
        [],
        [],
        settings=s,
      )
      solver.solve()
      assert_eq(solver.info.status, @osqp.Solved)
      if polish {
        assert_eq(solver.info.status_polish, 2)
      }
      assert_true((solver.solution.x[0] - 1.0).abs() < 1.0e-3)
      assert_true((solver.solution.x[1] + 2.0).abs() < 1.0e-3)
    }
  }

  // adaptive_rho_interval == 0 defaults and setup rho clamping
  let s1 = @osqp.Settings::new()
  s1.adaptive_rho = Iterations
  s1.adaptive_rho_interval = 0
  s1.check_termination = 10
  s1.rho = 1.0e-9
  let sol1 = new_docs_solver(settings=s1)
  assert_eq(sol1.settings.adaptive_rho_interval, 40)
  assert_eq(sol1.settings.rho, 1.0e-6)

  let s2 = @osqp.Settings::new()
  s2.adaptive_rho = Iterations
  s2.adaptive_rho_interval = 0
  s2.check_termination = 0
  s2.rho_is_vec = false
  s2.rho = 1.0e9
  let sol2 = new_docs_solver(settings=s2)
  assert_eq(sol2.settings.adaptive_rho_interval, 100)
  assert_eq(sol2.settings.rho, 1.0e6)

  let s3 = @osqp.Settings::new()
  s3.adaptive_rho = KktError
  s3.adaptive_rho_interval = 0
  let sol3 = new_docs_solver(settings=s3)
  assert_eq(sol3.settings.adaptive_rho_interval, 1)

  // Scaling limits: zero column (< min_scaling) and huge entries (> max_scaling).
  let extreme = @osqp.Solver::setup(
    @csc.CscMatrix::from_dense([[0.0, 0.0], [0.0, 1.0e12]]),
    [0.0, -1.0e12],
    @csc.CscMatrix::from_dense([[0.0, 1.0]]),
    [0.0],
    [2.0],
  )
  extreme.solve()
  assert_eq(extreme.info.status, @osqp.Solved)

  let zero_pq = @osqp.Solver::setup(
    @csc.CscMatrix::zeros(1, 1),
    [0.0],
    @csc.CscMatrix::diag(1, 1.0),
    [0.0],
    [1.0],
  )
  zero_pq.solve()
  assert_eq(zero_pq.info.status, @osqp.Solved)
}

///|
test "infeasible unscaled/scaled_termination, inaccurate statuses and divergent NonConvex" {
  // Primal and dual infeasibility with scaling = 0 and scaled_termination = true
  for use_scaling in [0, 10] {
    let s = @osqp.Settings::new()
    s.scaling = use_scaling
    s.scaled_termination = true
    let prim_inf = @osqp.Solver::setup(
      @csc.CscMatrix::diag(2, 1.0),
      [1.0, 1.0],
      @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 1.0]]),
      [2.0, @double.neg_infinity],
      [@double.infinity, 1.0],
      settings=s,
    )
    prim_inf.solve()
    assert_eq(prim_inf.info.status, @osqp.PrimalInfeasible)

    let dual_inf = @osqp.Solver::setup(
      @csc.CscMatrix::zeros(2, 2),
      [-1.0, 0.0],
      @csc.CscMatrix::from_dense([[1.0, 0.0]]),
      [0.0],
      [@double.infinity],
      settings=s,
    )
    dual_inf.solve()
    assert_eq(dual_inf.info.status, @osqp.DualInfeasible)
  }

  // SolvedInaccurate at max_iter
  let s_inacc = @osqp.Settings::new()
  s_inacc.max_iter = 25
  s_inacc.eps_abs = 5.0e-4
  s_inacc.eps_rel = 5.0e-4
  let sol_inacc = new_docs_solver(settings=s_inacc)
  sol_inacc.solve()
  assert_eq(sol_inacc.info.status, @osqp.SolvedInaccurate)

  // PrimalInfeasibleInaccurate at max_iter
  let s_pinf = @osqp.Settings::new()
  s_pinf.scaling = 0
  s_pinf.adaptive_rho = Disabled
  s_pinf.rho_is_vec = false
  s_pinf.rho = 0.1
  s_pinf.alpha = 1.0
  s_pinf.max_iter = 25
  s_pinf.eps_prim_inf = 0.02
  let pinf_inacc = @osqp.Solver::setup(
    @csc.CscMatrix::diag(1, 1.0),
    [0.0],
    @csc.CscMatrix::from_dense([[1.0], [1.0]]),
    [2.0, @double.neg_infinity],
    [@double.infinity, 1.0],
    settings=s_pinf,
  )
  pinf_inacc.solve()
  assert_eq(pinf_inacc.info.status, @osqp.PrimalInfeasibleInaccurate)

  // DualInfeasibleInaccurate at max_iter
  let s_dinf = @osqp.Settings::new()
  s_dinf.scaling = 0
  s_dinf.adaptive_rho = Disabled
  s_dinf.rho_is_vec = false
  s_dinf.rho = 0.1
  s_dinf.alpha = 1.0
  s_dinf.max_iter = 25
  s_dinf.eps_dual_inf = 0.002
  let dinf_inacc = @osqp.Solver::setup(
    @csc.CscMatrix::diag(1, 0.01),
    [-1.0],
    @csc.CscMatrix::from_dense([[1.0]]),
    [0.0],
    [@double.infinity],
    settings=s_dinf,
  )
  dinf_inacc.solve()
  assert_eq(dinf_inacc.info.status, @osqp.DualInfeasibleInaccurate)

  // NonConvex detected during solve when iterates diverge beyond infty
  let s_nc = @osqp.Settings::new()
  s_nc.sigma = 1.0
  s_nc.scaling = 0
  s_nc.adaptive_rho = Disabled
  s_nc.max_iter = 200
  let div_nc = @osqp.Solver::setup(
    @csc.CscMatrix::diag(1, -0.5),
    [-1.0],
    @csc.CscMatrix::zeros(0, 1),
    [],
    [],
    settings=s_nc,
  )
  div_nc.solve()
  assert_eq(div_nc.info.status, @osqp.NonConvex)
  assert_true(div_nc.info.obj_val.is_nan())
  assert_true(div_nc.solution.x[0].is_nan())
}
