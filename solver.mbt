// The OSQP solver: ADMM on the scaled problem
//
//   minimize 1/2 x'Px + q'x   subject to  l <= Ax <= u.
//
// Translated from OSQP v1.0.0 (src/osqp_api.c, src/auxil.c, src/scaling.c,
// algebra/builtin/vector.c; Apache-2.0, Copyright (c) 2019 Bartolomeo
// Stellato, Goran Banjac, Paul Goulart, Stephen Boyd). Every vector update
// keeps the operand order of the C code (including `a += b + c` evaluating
// `b + c` first), so iterates match OSQP bit for bit when no fused
// multiply-add is used. Modified: memory management, error types, and the
// time-based rho update (not available; iteration-based is the default).

///|
/// Residuals and gap from one termination checkpoint or a polished result.
pub struct IterationInfo {
  /// ADMM iteration number when this checkpoint was recorded.
  iter : Int32
  /// Primal residual norm at this checkpoint.
  prim_res : Double
  /// Dual residual norm at this checkpoint.
  dual_res : Double
  /// Duality gap at this checkpoint.
  duality_gap : Double
  /// Base ADMM penalty rho in effect when this entry was recorded.
  rho : Double
  /// True for the final entry appended after successful polishing.
  polished : Bool
}

///|
/// Solver statistics after `solve` (OSQP `OSQPInfo`).
pub struct Info {
  /// Solve outcome (`Unsolved` before `solve()` or after data updates).
  mut status : Status
  /// Number of ADMM iterations performed.
  mut iter : Int32
  /// Primal objective value `1/2 x'Px + q'x`.
  mut obj_val : Double
  /// Dual objective value.
  mut dual_obj_val : Double
  /// Signed duality gap `obj_val - dual_obj_val` (as computed by OSQP).
  mut duality_gap : Double
  /// Primal residual norm `||Ax - z||_inf`.
  mut prim_res : Double
  /// Dual residual norm `||Px + q + A'y||_inf`.
  mut dual_res : Double
  /// Number of adaptive `rho` updates performed during the solve.
  mut rho_updates : Int32
  /// Latest estimated `rho`.
  mut rho_estimate : Double
  /// Relative KKT error at termination.
  mut rel_kkt_error : Double
  /// Primal-dual integral tracked across iterations.
  mut primdual_int : Double
  /// Polishing status and corresponding CLI labels.
  ///
  /// - `0` ("not polished") means polishing has not run.
  /// - `1` ("polished") means the refined result was accepted.
  /// - `-1` ("polishing rejected") means the refined result was rejected.
  /// - `2` ("no active set to polish") means no active constraints were found.
  /// - `-2` ("polishing failed") means the reduced KKT factorisation failed.
  ///
  /// A solve that skips polishing can retain the previous polishing status.
  mut status_polish : Int32
  /// Checkpoints from the latest solve, present when `record_history` is on.
  mut iteration_history : Array[IterationInfo]?
}

///|
/// Primal-dual solution, or certificates of infeasibility.
///
/// The solver reuses all four arrays across solves. Copy any arrays needed
/// as a snapshot of a particular solve.
pub struct Solution {
  /// Primal variables in the original problem units when a solution is stored.
  x : FixedArray[Double]
  /// Dual variables in the original problem units when a solution is stored.
  y : FixedArray[Double]
  /// Certificate of primal infeasibility (NaN when not infeasible).
  prim_inf_cert : FixedArray[Double]
  /// Certificate of dual infeasibility (NaN when not infeasible).
  dual_inf_cert : FixedArray[Double]
}

///|
/// Ruiz scaling of the problem: the solver works with `D P D * c`,
/// `c D q`, `E A D`, `E l`, `E u`.
priv struct Scaling {
  d : FixedArray[Double]
  dinv : FixedArray[Double]
  e : FixedArray[Double]
  einv : FixedArray[Double]
  mut c : Double
  mut cinv : Double
}

///|
/// A set-up quadratic program solver ready to solve and update in place
/// (OSQP `OSQPSolver` + workspace).
pub struct Solver {
  /// Number of decision variables.
  n : Int32
  /// Number of linear constraints.
  m : Int32
  /// Active solver settings (copied at `setup`).
  settings : Settings
  /// Latest solve status, iteration counts and residuals.
  info : Info
  /// Primal-dual solution and infeasibility certificates (reused across solves).
  solution : Solution
  // problem data, scaled in place
  priv p : @csc.CscMatrix
  priv q : FixedArray[Double]
  priv a : @csc.CscMatrix
  priv mut l : FixedArray[Double]
  priv mut u : FixedArray[Double]
  priv scaling : Scaling?
  // rho
  priv rho_vec : FixedArray[Double]
  priv rho_inv_vec : FixedArray[Double]
  priv constr_type : FixedArray[Int32]
  priv mut rho_inv : Double
  // iterates (x/x_prev and z/z_prev are swapped every iteration)
  priv mut x : FixedArray[Double]
  priv mut z : FixedArray[Double]
  priv mut x_prev : FixedArray[Double]
  priv mut z_prev : FixedArray[Double]
  priv xz_tilde : FixedArray[Double]
  priv y : FixedArray[Double]
  // work vectors
  priv ax : FixedArray[Double]
  priv px : FixedArray[Double]
  priv aty : FixedArray[Double]
  priv delta_y : FixedArray[Double]
  priv atdelta_y : FixedArray[Double]
  priv delta_x : FixedArray[Double]
  priv pdelta_x : FixedArray[Double]
  priv adelta_x : FixedArray[Double]
  priv kkt : KktSolver
  priv mut scaled_prim_res : Double
  priv mut scaled_dual_res : Double
  priv mut scaled_dual_gap : Double
  priv mut xtpx : Double
  priv mut qtx : Double
  priv mut sup_term : Double
  priv mut last_rel_kkt : Double
  priv mut rho_updated : Bool
}

// ---------------------------------------------------------------- vectors

///|
/// OSQP `norm_inf`: max |v_i| (0 for an empty vector).
fn norm_inf(v : FixedArray[Double]) -> Double {
  let mut nv = 0.0
  for i in 0..<v.length() {
    let a = if v[i] < 0.0 { -v[i] } else { v[i] }
    if a > nv {
      nv = a
    }
  }
  nv
}

///|
/// max |s_i v_i|.
fn scaled_norm_inf(s : FixedArray[Double], v : FixedArray[Double]) -> Double {
  let mut nv = 0.0
  for i in 0..<v.length() {
    let t = s[i] * v[i]
    let a = if t < 0.0 { -t } else { t }
    if a > nv {
      nv = a
    }
  }
  nv
}

///|
fn dot(a : FixedArray[Double], b : FixedArray[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<a.length() {
    s = s + a[i] * b[i]
  }
  s
}

///|
fn cmax(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
fn cmin(a : Double, b : Double) -> Double {
  if a < b {
    a
  } else {
    b
  }
}

///|
/// `sum a_i max(b_i, 0)` (sign = 1) or `sum a_i min(b_i, 0)` (sign = -1).
fn dot_signed(
  a : FixedArray[Double],
  b : FixedArray[Double],
  sign : Int32,
) -> Double {
  let mut s = 0.0
  if sign == 1 {
    for i in 0..<a.length() {
      s = s + a[i] * cmax(b[i], 0.0)
    }
  } else {
    for i in 0..<a.length() {
      s = s + a[i] * cmin(b[i], 0.0)
    }
  }
  s
}

///|
/// Projects `y` onto the polar of the recession cone of [l, u].
fn project_polar_reccone(
  y : FixedArray[Double],
  l : FixedArray[Double],
  u : FixedArray[Double],
  infval : Double,
) -> Unit {
  for i in 0..<y.length() {
    if u[i] > infval {
      if l[i] < -infval {
        y[i] = 0.0
      } else {
        y[i] = cmin(y[i], 0.0)
      }
    } else if l[i] < -infval {
      y[i] = cmax(y[i], 0.0)
    }
  }
}

///|
fn in_reccone(
  y : FixedArray[Double],
  l : FixedArray[Double],
  u : FixedArray[Double],
  infval : Double,
  tol : Double,
) -> Bool {
  for i in 0..<y.length() {
    if (u[i] < infval && y[i] > tol) || (l[i] > -infval && y[i] < -tol) {
      return false
    }
  }
  true
}

// ---------------------------------------------------------------- setup

///|
fn validate_data(
  p : @csc.CscMatrix,
  q : FixedArray[Double],
  a : @csc.CscMatrix,
  l : FixedArray[Double],
  u : FixedArray[Double],
) -> Unit raise OsqpError {
  let n = p.n
  let m = a.m
  if n <= 0 {
    raise InvalidData("the problem needs at least one variable")
  }
  if m < 0 {
    raise InvalidData("A must have a nonnegative row count, got \{m}")
  }
  if p.m != n {
    raise InvalidData("P must be square, got \{p.m}x\{p.n}")
  }
  validate_vector_length("q", q, n)
  if a.n != n {
    raise InvalidData("A has \{a.n} columns, expected \{n}")
  }
  validate_vector_length("l", l, m)
  validate_vector_length("u", u, m)
  validate_finite("q", q)
  validate_finite("P", p.x)
  validate_finite("A", a.x)
  for j in 0..<n {
    for k in p.p[j]..<p.p[j + 1] {
      if p.i[k] > j {
        raise InvalidData(
          "P must be upper triangular (entry (\{p.i[k]}, \{j}))",
        )
      }
      if k > p.p[j] && p.i[k] <= p.i[k - 1] {
        raise InvalidData("row indices in P column \{j} must strictly increase")
      }
    }
  }
}

///|
fn limit_scaling_vector(v : FixedArray[Double]) -> Unit {
  for i in 0..<v.length() {
    v[i] = if v[i] < min_scaling { 1.0 } else { v[i] }
  }
  for i in 0..<v.length() {
    v[i] = if v[i] > max_scaling { max_scaling } else { v[i] }
  }
}

///|
fn limit_scaling_scalar(v : Double) -> Double {
  let w = if v < min_scaling { 1.0 } else { v }
  if w > max_scaling {
    max_scaling
  } else {
    w
  }
}

///|
/// Ruiz equilibration of the KKT matrix plus cost scaling, applied in place
/// to the data (OSQP `scale_data`).
fn scale_data(
  passes : Int32,
  p : @csc.CscMatrix,
  q : FixedArray[Double],
  a : @csc.CscMatrix,
  l : FixedArray[Double],
  u : FixedArray[Double],
  sc : Scaling,
) -> Unit {
  let n = p.n
  let m = a.m
  sc.c = 1.0
  sc.d.fill(1.0)
  sc.dinv.fill(1.0)
  sc.e.fill(1.0)
  sc.einv.fill(1.0)
  let d_temp = FixedArray::make(n, 0.0)
  let d_temp_a = FixedArray::make(n, 0.0)
  let e_temp = FixedArray::make(m, 0.0)
  for _pass in 0..<passes {
    p.col_norm_inf(d_temp)
    a.col_norm_inf(d_temp_a)
    for i in 0..<n {
      d_temp[i] = cmax(d_temp_a[i], d_temp[i])
    }
    a.row_norm_inf(e_temp)
    limit_scaling_vector(d_temp)
    limit_scaling_vector(e_temp)
    for i in 0..<n {
      d_temp[i] = d_temp[i].sqrt()
    }
    for i in 0..<m {
      e_temp[i] = e_temp[i].sqrt()
    }
    for i in 0..<n {
      d_temp[i] = 1.0 / d_temp[i]
    }
    for i in 0..<m {
      e_temp[i] = 1.0 / e_temp[i]
    }
    p.lmult_diag(d_temp)
    p.rmult_diag(d_temp)
    a.lmult_diag(e_temp)
    a.rmult_diag(d_temp)
    for i in 0..<n {
      q[i] = q[i] * d_temp[i]
    }
    for i in 0..<n {
      sc.d[i] = sc.d[i] * d_temp[i]
    }
    for i in 0..<m {
      sc.e[i] = sc.e[i] * e_temp[i]
    }
    p.col_norm_inf(d_temp)
    let mut c_temp = 0.0
    for i in 0..<n {
      c_temp = c_temp + (if d_temp[i] < 0.0 { -d_temp[i] } else { d_temp[i] })
    }
    c_temp = c_temp / n.to_double()
    let inf_norm_q = limit_scaling_scalar(norm_inf(q))
    c_temp = cmax(c_temp, inf_norm_q)
    c_temp = limit_scaling_scalar(c_temp)
    c_temp = 1.0 / c_temp
    p.scale(c_temp)
    for i in 0..<n {
      q[i] = q[i] * c_temp
    }
    sc.c = sc.c * c_temp
  }
  sc.cinv = 1.0 / sc.c
  for i in 0..<n {
    sc.dinv[i] = 1.0 / sc.d[i]
  }
  for i in 0..<m {
    sc.einv[i] = 1.0 / sc.e[i]
  }
  for i in 0..<m {
    l[i] = l[i] * sc.e[i]
  }
  for i in 0..<m {
    u[i] = u[i] * sc.e[i]
  }
}

///|
/// Classifies constraints (free -1 / inequality 0 / equality 1) and sets
/// the rho vector (OSQP `set_rho_vec`). Returns whether any type changed.
fn set_rho_vec(
  settings : Settings,
  l : FixedArray[Double],
  u : FixedArray[Double],
  constr_type : FixedArray[Int32],
  rho_vec : FixedArray[Double],
  rho_inv_vec : FixedArray[Double],
) -> Bool {
  settings.rho = cmin(cmax(settings.rho, rho_min), rho_max)
  let infval = infty * min_scaling
  let mut changed = false
  for i in 0..<l.length() {
    let old = constr_type[i]
    constr_type[i] = if l[i] < -infval && u[i] > infval {
      -1
    } else if u[i] - l[i] < rho_tol {
      1
    } else {
      0
    }
    changed = changed || constr_type[i] != old
  }
  for i in 0..<l.length() {
    rho_vec[i] = if constr_type[i] == 0 {
      settings.rho
    } else if constr_type[i] > 0 {
      rho_eq_over_rho_ineq * settings.rho
    } else {
      rho_min
    }
  }
  for i in 0..<l.length() {
    rho_inv_vec[i] = 1.0 / rho_vec[i]
  }
  changed
}

///|
/// Sets up the problem `minimize 1/2 x'Px + q'x s.t. l <= Ax <= u`.
///
/// Parameters:
/// - `p`: `n x n` upper triangle of symmetric `P` in CSC form (`n > 0`) with
///   strictly increasing row indices within each column.
///   For a full symmetric matrix, call `CscMatrix::from_dense(rows).triu()`.
/// - `q`: linear cost vector of length `n`.
/// - `a`: `m x n` constraint matrix in CSC form (`m >= 0`).
/// - All stored matrix entries and linear costs must be finite.
/// - `l`, `u`: lower and upper bound vectors of length `m` with no `NaN`s and
///   `l[i] <= u[i]` after clamping to `[-infty, infty]`. Use `-infty` /
///   `infty` (or IEEE infinities) for missing bounds.
/// - `settings`: optional solver configuration (`Settings::new()` by default).
///
/// The solver copies both matrices (pattern and values), all three vectors,
/// and `settings` before scaling or modifying its problem data.
///
/// Errors:
/// - `OsqpError::InvalidData` for inconsistent dimensions, `P` storage or bounds.
/// - `OsqpError::InvalidSettings` for settings outside their supported ranges.
/// - `OsqpError::NonConvexProblem` if the main KKT factorisation fails.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [0.0, 2.0]])
///   let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
///   let s = @osqp.Solver::setup(p, [1.0, 1.0], a, [1.0, 0.0, 0.0], [1.0, 0.7, 0.7])
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
///   assert_eq(s.info.iter, 25)
/// }
/// ```
pub fn Solver::setup(
  p : @csc.CscMatrix,
  q : FixedArray[Double],
  a : @csc.CscMatrix,
  l : FixedArray[Double],
  u : FixedArray[Double],
  settings~ : Settings = Settings::new(),
) -> Solver raise OsqpError {
  validate_data(p, q, a, l, u)
  let ld = copy_bound(l, lower=true)
  let ud = copy_bound(u, lower=false)
  validate_bounds(ld, ud)
  validate_settings(settings)
  let n = p.n
  let m = a.m
  let s = { ..settings, }
  let pd = p.copy()
  let ad = a.copy()
  let qd = q.copy()
  let scaling = if s.scaling > 0 {
    let sc : Scaling = {
      d: FixedArray::make(n, 1.0),
      dinv: FixedArray::make(n, 1.0),
      e: FixedArray::make(m, 1.0),
      einv: FixedArray::make(m, 1.0),
      c: 1.0,
      cinv: 1.0,
    }
    scale_data(s.scaling, pd, qd, ad, ld, ud, sc)
    Some(sc)
  } else {
    None
  }
  let rho_vec = FixedArray::make(m, 0.0)
  let rho_inv_vec = FixedArray::make(m, 0.0)
  let constr_type = FixedArray::make(m, 0)
  let mut rho_inv = 0.0
  if s.rho_is_vec {
    ignore(set_rho_vec(s, ld, ud, constr_type, rho_vec, rho_inv_vec))
  } else {
    s.rho = cmin(cmax(s.rho, rho_min), rho_max)
    rho_inv = 1.0 / s.rho
  }
  let kkt = KktSolver::new(
    pd,
    ad,
    s.sigma,
    if s.rho_is_vec {
      Some(rho_vec)
    } else {
      None
    },
    s.rho,
  )
  if s.adaptive_rho == Iterations && s.adaptive_rho_interval == 0 {
    s.adaptive_rho_interval = if s.check_termination > 0 {
      4 * s.check_termination
    } else {
      100
    }
  }
  if s.adaptive_rho == KktError && s.adaptive_rho_interval == 0 {
    s.adaptive_rho_interval = 1
  }
  let nan = @double.not_a_number
  {
    n,
    m,
    settings: s,
    info: {
      status: Unsolved,
      iter: 0,
      obj_val: infty,
      dual_obj_val: infty,
      duality_gap: infty,
      prim_res: infty,
      dual_res: infty,
      rho_updates: 0,
      rho_estimate: s.rho,
      rel_kkt_error: infty,
      primdual_int: 0.0,
      status_polish: polish_not_run,
      iteration_history: None,
    },
    solution: {
      x: FixedArray::make(n, nan),
      y: FixedArray::make(m, nan),
      prim_inf_cert: FixedArray::make(m, nan),
      dual_inf_cert: FixedArray::make(n, nan),
    },
    p: pd,
    q: qd,
    a: ad,
    l: ld,
    u: ud,
    scaling,
    rho_vec,
    rho_inv_vec,
    constr_type,
    rho_inv,
    x: FixedArray::make(n, 0.0),
    z: FixedArray::make(m, 0.0),
    x_prev: FixedArray::make(n, 0.0),
    z_prev: FixedArray::make(m, 0.0),
    xz_tilde: FixedArray::make(n + m, 0.0),
    y: FixedArray::make(m, 0.0),
    ax: FixedArray::make(m, 0.0),
    px: FixedArray::make(n, 0.0),
    aty: FixedArray::make(n, 0.0),
    delta_y: FixedArray::make(m, 0.0),
    atdelta_y: FixedArray::make(n, 0.0),
    delta_x: FixedArray::make(n, 0.0),
    pdelta_x: FixedArray::make(n, 0.0),
    adelta_x: FixedArray::make(m, 0.0),
    kkt,
    scaled_prim_res: 0.0,
    scaled_dual_res: 0.0,
    scaled_dual_gap: 0.0,
    xtpx: 0.0,
    qtx: 0.0,
    sup_term: 0.0,
    last_rel_kkt: infty,
    rho_updated: false,
  }
}

// ---------------------------------------------------------------- ADMM steps

///|
fn Solver::unscaled_termination(self : Solver) -> Bool {
  self.scaling is Some(_) && !self.settings.scaled_termination
}

///|
/// Right-hand side of the KKT system (OSQP `compute_rhs`).
fn Solver::compute_rhs(self : Solver) -> Unit {
  let n = self.n
  let sigma = self.settings.sigma
  for i in 0..<n {
    self.xz_tilde[i] = sigma * self.x_prev[i] + -1.0 * self.q[i]
  }
  if self.settings.rho_is_vec {
    for i in 0..<self.m {
      self.xz_tilde[n + i] = self.rho_inv_vec[i] * self.y[i]
    }
    for i in 0..<self.m {
      self.xz_tilde[n + i] = -1.0 * self.xz_tilde[n + i] + 1.0 * self.z_prev[i]
    }
  } else {
    for i in 0..<self.m {
      self.xz_tilde[n + i] = 1.0 * self.z_prev[i] + -self.rho_inv * self.y[i]
    }
  }
}

///|
fn Solver::update_x(self : Solver) -> Unit {
  let alpha = self.settings.alpha
  let beta = 1.0 - alpha
  for i in 0..<self.n {
    self.x[i] = alpha * self.xz_tilde[i] + beta * self.x_prev[i]
  }
  for i in 0..<self.n {
    self.delta_x[i] = self.x[i] - self.x_prev[i]
  }
}

///|
fn Solver::update_z(self : Solver) -> Unit {
  let n = self.n
  let alpha = self.settings.alpha
  let beta = 1.0 - alpha
  if self.settings.rho_is_vec {
    for i in 0..<self.m {
      self.z[i] = self.rho_inv_vec[i] * self.y[i]
    }
    for i in 0..<self.m {
      self.z[i] = self.z[i] +
        (alpha * self.xz_tilde[n + i] + beta * self.z_prev[i])
    }
  } else {
    for i in 0..<self.m {
      self.z[i] = alpha * self.xz_tilde[n + i] +
        beta * self.z_prev[i] +
        self.rho_inv * self.y[i]
    }
  }
  for i in 0..<self.m {
    self.z[i] = cmin(cmax(self.z[i], self.l[i]), self.u[i])
  }
}

///|
fn Solver::update_y(self : Solver) -> Unit {
  let n = self.n
  let alpha = self.settings.alpha
  let beta = 1.0 - alpha
  for i in 0..<self.m {
    self.delta_y[i] = alpha * self.xz_tilde[n + i] +
      beta * self.z_prev[i] +
      -1.0 * self.z[i]
  }
  if self.settings.rho_is_vec {
    for i in 0..<self.m {
      self.delta_y[i] = self.delta_y[i] * self.rho_vec[i]
    }
  } else {
    for i in 0..<self.m {
      self.delta_y[i] = self.delta_y[i] * self.settings.rho
    }
  }
  for i in 0..<self.m {
    self.y[i] = self.y[i] + self.delta_y[i]
  }
}

// ---------------------------------------------------------------- residuals

///|
fn Solver::compute_prim_res(
  self : Solver,
  x : FixedArray[Double],
  z : FixedArray[Double],
) -> Double {
  self.a.axpy(x, self.ax, 1.0, 0.0)
  for i in 0..<self.m {
    self.z_prev[i] = self.ax[i] - z[i]
  }
  self.scaled_prim_res = norm_inf(self.z_prev)
  match self.scaling {
    Some(sc) if !self.settings.scaled_termination =>
      scaled_norm_inf(sc.einv, self.z_prev)
    _ => self.scaled_prim_res
  }
}

///|
fn Solver::compute_dual_res(
  self : Solver,
  x : FixedArray[Double],
  y : FixedArray[Double],
) -> Double {
  for i in 0..<self.n {
    self.x_prev[i] = self.q[i]
  }
  self.p.axpy_sym_triu(x, self.px, 1.0, 0.0)
  for i in 0..<self.n {
    self.x_prev[i] = self.x_prev[i] + self.px[i]
  }
  if self.m > 0 {
    self.a.atxpy(y, self.aty, 1.0, 0.0)
    for i in 0..<self.n {
      self.x_prev[i] = self.x_prev[i] + self.aty[i]
    }
  }
  self.scaled_dual_res = norm_inf(self.x_prev)
  match self.scaling {
    Some(sc) if !self.settings.scaled_termination =>
      sc.cinv * scaled_norm_inf(sc.dinv, self.x_prev)
    _ => self.scaled_dual_res
  }
}

///|
/// Primal / dual objective and duality gap at `(x, y)` (OSQP
/// `compute_obj_val_dual_gap`); uses `px` from the last dual residual.
fn Solver::compute_obj_val_dual_gap(
  self : Solver,
  x : FixedArray[Double],
  y : FixedArray[Double],
) -> (Double, Double, Double) {
  let quad = dot(self.px, x)
  let lin = dot(self.q, x)
  for i in 0..<self.m {
    self.z_prev[i] = y[i]
  }
  project_polar_reccone(self.z_prev, self.l, self.u, infty * min_scaling)
  for i in 0..<self.m {
    if (if self.z_prev[i] < 0.0 { -self.z_prev[i] } else { self.z_prev[i] }) <
      zero_deadzone {
      self.z_prev[i] = 0.0
    }
  }
  let mut sup = dot_signed(self.u, self.z_prev, 1)
  sup = sup + dot_signed(self.l, self.z_prev, -1)
  let mut prim = 0.5 * quad + lin
  let mut dual = -0.5 * quad - sup
  self.scaled_dual_gap = quad + lin + sup
  let gap = match self.scaling {
    Some(sc) => {
      prim = prim * sc.cinv
      dual = dual * sc.cinv
      sc.cinv * self.scaled_dual_gap
    }
    None => self.scaled_dual_gap
  }
  self.xtpx = quad
  self.qtx = lin
  self.sup_term = sup
  (prim, dual, gap)
}

///|
fn Solver::update_info(self : Solver, iter : Int32) -> Unit {
  self.info.iter = iter
  self.info.prim_res = if self.m == 0 {
    0.0
  } else {
    self.compute_prim_res(self.x, self.z)
  }
  self.info.dual_res = self.compute_dual_res(self.x, self.y)
  let (prim, dual, gap) = self.compute_obj_val_dual_gap(self.x, self.y)
  self.info.obj_val = prim
  self.info.dual_obj_val = dual
  self.info.duality_gap = gap
  self.info.primdual_int = self.info.primdual_int +
    (if gap < 0.0 { -gap } else { gap })
  self.info.rel_kkt_error = cmax(
    cmax(self.info.dual_res, self.info.prim_res),
    gap,
  )
}

///|
fn Solver::prim_tol(
  self : Solver,
  eps_abs : Double,
  eps_rel : Double,
) -> Double {
  let rel = match self.scaling {
    Some(sc) if !self.settings.scaled_termination =>
      cmax(scaled_norm_inf(sc.einv, self.z), scaled_norm_inf(sc.einv, self.ax))
    _ => cmax(norm_inf(self.z), norm_inf(self.ax))
  }
  eps_abs + eps_rel * rel
}

///|
fn Solver::dual_tol(
  self : Solver,
  eps_abs : Double,
  eps_rel : Double,
) -> Double {
  let rel = match self.scaling {
    Some(sc) if !self.settings.scaled_termination => {
      let mut r = scaled_norm_inf(sc.dinv, self.q)
      r = cmax(r, scaled_norm_inf(sc.dinv, self.aty))
      r = cmax(r, scaled_norm_inf(sc.dinv, self.px))
      r * sc.cinv
    }
    _ => {
      let mut r = norm_inf(self.q)
      r = cmax(r, norm_inf(self.aty))
      cmax(r, norm_inf(self.px))
    }
  }
  eps_abs + eps_rel * rel
}

///|
fn Solver::duality_gap_tol(
  self : Solver,
  eps_abs : Double,
  eps_rel : Double,
) -> Double {
  let mut r = if self.xtpx < 0.0 { -self.xtpx } else { self.xtpx }
  r = cmax(r, if self.qtx < 0.0 { -self.qtx } else { self.qtx })
  r = cmax(r, if self.sup_term < 0.0 { -self.sup_term } else { self.sup_term })
  match self.scaling {
    Some(sc) if !self.settings.scaled_termination => r = sc.cinv * r
    _ => ()
  }
  eps_abs + eps_rel * r
}

// ---------------------------------------------------------------- infeasibility

///|
/// `||A' dy|| < eps ||dy||` and `u' max(dy, 0) + l' min(dy, 0) < 0`.
fn Solver::is_primal_infeasible(self : Solver, eps : Double) -> Bool {
  project_polar_reccone(self.delta_y, self.l, self.u, infty * min_scaling)
  let norm_dy = match self.scaling {
    Some(sc) if !self.settings.scaled_termination => {
      for i in 0..<self.m {
        self.adelta_x[i] = sc.e[i] * self.delta_y[i]
      }
      norm_inf(self.adelta_x)
    }
    _ => norm_inf(self.delta_y)
  }
  if norm_dy > division_tol {
    let mut lhs = dot_signed(self.u, self.delta_y, 1)
    lhs = lhs + dot_signed(self.l, self.delta_y, -1)
    if lhs < 0.0 {
      self.a.atxpy(self.delta_y, self.atdelta_y, 1.0, 0.0)
      match self.scaling {
        Some(sc) if !self.settings.scaled_termination =>
          for i in 0..<self.n {
            self.atdelta_y[i] = self.atdelta_y[i] * sc.dinv[i]
          }
        _ => ()
      }
      return norm_inf(self.atdelta_y) < eps * norm_dy
    }
  }
  false
}

///|
/// `q' dx < 0`, `||P dx|| < eps ||dx||` and `A dx` in the recession cone.
fn Solver::is_dual_infeasible(self : Solver, eps : Double) -> Bool {
  let (norm_dx, cost_scaling) = match self.scaling {
    Some(sc) if !self.settings.scaled_termination =>
      (scaled_norm_inf(sc.d, self.delta_x), sc.c)
    _ => (norm_inf(self.delta_x), 1.0)
  }
  if norm_dx > division_tol {
    if dot(self.q, self.delta_x) < 0.0 {
      self.p.axpy_sym_triu(self.delta_x, self.pdelta_x, 1.0, 0.0)
      match self.scaling {
        Some(sc) if !self.settings.scaled_termination =>
          for i in 0..<self.n {
            self.pdelta_x[i] = self.pdelta_x[i] * sc.dinv[i]
          }
        _ => ()
      }
      if norm_inf(self.pdelta_x) < cost_scaling * eps * norm_dx {
        self.a.axpy(self.delta_x, self.adelta_x, 1.0, 0.0)
        match self.scaling {
          Some(sc) if !self.settings.scaled_termination =>
            for i in 0..<self.m {
              self.adelta_x[i] = self.adelta_x[i] * sc.einv[i]
            }
          _ => ()
        }
        return in_reccone(
          self.adelta_x,
          self.l,
          self.u,
          infty * min_scaling,
          eps * norm_dx,
        )
      }
    }
  }
  false
}

///|
fn Solver::record_iteration(
  self : Solver,
  history : Array[IterationInfo],
  polished~ : Bool,
) -> Unit {
  let info = self.info
  history.push({
    iter: info.iter,
    prim_res: info.prim_res,
    dual_res: info.dual_res,
    duality_gap: info.duality_gap,
    rho: self.settings.rho,
    polished,
  })
}

///|
/// OSQP `check_termination`; `approximate` loosens every tolerance by 10.
fn Solver::check_termination(self : Solver, approximate : Bool) -> Bool {
  if self.info.iteration_history is Some(history) && !approximate {
    self.record_iteration(history, polished=false)
  }
  let mut eps_abs = self.settings.eps_abs
  let mut eps_rel = self.settings.eps_rel
  let mut eps_prim_inf = self.settings.eps_prim_inf
  let mut eps_dual_inf = self.settings.eps_dual_inf
  if self.info.prim_res > infty || self.info.dual_res > infty {
    self.info.status = NonConvex
    self.info.obj_val = @double.not_a_number
    return true
  }
  if approximate {
    eps_abs = eps_abs * 10.0
    eps_rel = eps_rel * 10.0
    eps_prim_inf = eps_prim_inf * 10.0
    eps_dual_inf = eps_dual_inf * 10.0
  }
  let mut prim_ok = false
  let mut dual_ok = false
  let mut gap_ok = false
  let mut prim_inf = false
  let mut dual_inf = false
  if self.m == 0 {
    prim_ok = true
  } else if self.info.prim_res < self.prim_tol(eps_abs, eps_rel) {
    prim_ok = true
  } else {
    prim_inf = self.is_primal_infeasible(eps_prim_inf)
  }
  if self.info.dual_res < self.dual_tol(eps_abs, eps_rel) {
    dual_ok = true
  } else {
    dual_inf = self.is_dual_infeasible(eps_dual_inf)
  }
  if self.settings.check_dualgap {
    let tol = self.duality_gap_tol(eps_abs, eps_rel)
    let gap = if self.unscaled_termination() {
      self.info.duality_gap
    } else {
      self.scaled_dual_gap
    }
    if (if gap < 0.0 { -gap } else { gap }) < tol {
      gap_ok = true
    }
  } else {
    gap_ok = true
  }
  if prim_ok && dual_ok && gap_ok {
    self.info.status = if approximate { SolvedInaccurate } else { Solved }
    return true
  }
  if prim_inf {
    self.info.status = if approximate {
      PrimalInfeasibleInaccurate
    } else {
      PrimalInfeasible
    }
    match self.scaling {
      Some(sc) if !self.settings.scaled_termination =>
        for i in 0..<self.m {
          self.delta_y[i] = self.delta_y[i] * sc.e[i]
        }
      _ => ()
    }
    self.info.obj_val = infty
    return true
  }
  if dual_inf {
    self.info.status = if approximate {
      DualInfeasibleInaccurate
    } else {
      DualInfeasible
    }
    match self.scaling {
      Some(sc) if !self.settings.scaled_termination =>
        for i in 0..<self.n {
          self.delta_x[i] = self.delta_x[i] * sc.d[i]
        }
      _ => ()
    }
    self.info.obj_val = -infty
    return true
  }
  false
}

// ---------------------------------------------------------------- rho

///|
fn Solver::compute_rho_estimate(self : Solver) -> Double {
  let mut prim_res = self.scaled_prim_res
  let mut dual_res = self.scaled_dual_res
  let prim_norm = cmax(norm_inf(self.z), norm_inf(self.ax))
  prim_res = prim_res / (prim_norm + division_tol)
  let mut dual_norm = norm_inf(self.q)
  dual_norm = cmax(dual_norm, norm_inf(self.aty))
  dual_norm = cmax(dual_norm, norm_inf(self.px))
  dual_res = dual_res / (dual_norm + division_tol)
  let estimate = self.settings.rho * (prim_res / dual_res).sqrt()
  cmin(cmax(estimate, rho_min), rho_max)
}

///|
/// Sets a new base ADMM penalty `rho_new` and refactorises the KKT matrix
/// (OSQP `osqp_update_rho`).
///
/// `rho_new` must be strictly positive (not `NaN`) and is clamped to
/// `[1e-6, 1e6]`.
///
/// Errors:
/// - `OsqpError::InvalidSettings` if `!(rho_new > 0.0)`.
/// - `OsqpError::NonConvexProblem` if KKT refactorisation fails (after `rho`
///   has been updated), leaving the KKT factors invalid until restored.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let s = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0])
///   s.update_rho(0.5)
///   inspect(s.settings.rho, content="0.5")
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
/// }
/// ```
pub fn Solver::update_rho(
  self : Solver,
  rho_new : Double,
) -> Unit raise OsqpError {
  if !(rho_new > 0.0) {
    raise InvalidSettings("rho must be positive")
  }
  self.settings.rho = cmin(cmax(rho_new, rho_min), rho_max)
  if self.settings.rho_is_vec {
    for i in 0..<self.m {
      self.rho_vec[i] = if self.constr_type[i] == 0 {
        self.settings.rho
      } else if self.constr_type[i] > 0 {
        rho_eq_over_rho_ineq * self.settings.rho
      } else {
        rho_min
      }
    }
    for i in 0..<self.m {
      self.rho_inv_vec[i] = 1.0 / self.rho_vec[i]
    }
  } else {
    self.rho_inv = 1.0 / self.settings.rho
  }
  let ok = self.kkt.update_rho(
    if self.settings.rho_is_vec {
      Some(self.rho_vec)
    } else {
      None
    },
    self.settings.rho,
  )
  if !ok {
    raise NonConvexProblem
  }
}

///|
fn Solver::adapt_rho(self : Solver) -> Unit raise OsqpError {
  let rho_new = self.compute_rho_estimate()
  self.info.rho_estimate = rho_new
  let tol = self.settings.adaptive_rho_tolerance
  if rho_new > self.settings.rho * tol || rho_new < self.settings.rho / tol {
    self.update_rho(rho_new)
    self.info.rho_updates = self.info.rho_updates + 1
    self.rho_updated = true
  }
}

// ---------------------------------------------------------------- solve

///|
fn Solver::has_solution(self : Solver) -> Bool {
  match self.info.status {
    PrimalInfeasible
    | PrimalInfeasibleInaccurate
    | DualInfeasible
    | DualInfeasibleInaccurate
    | NonConvex => false
    _ => true
  }
}

///|
/// Resets the internal primal and dual iterates (`x`, `z`, `y`) to zero.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let s = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0])
///   s.solve()
///   s.cold_start()
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
/// }
/// ```
pub fn Solver::cold_start(self : Solver) -> Unit {
  self.x.fill(0.0)
  self.z.fill(0.0)
  self.y.fill(0.0)
}

///|
fn Solver::store_solution(self : Solver) -> Unit {
  let nan = @double.not_a_number
  if self.has_solution() {
    match self.scaling {
      Some(sc) => {
        for i in 0..<self.n {
          self.solution.x[i] = self.x[i] * sc.d[i]
        }
        for i in 0..<self.m {
          self.solution.y[i] = self.y[i] * sc.e[i]
        }
        for i in 0..<self.m {
          self.solution.y[i] = self.solution.y[i] * sc.cinv
        }
      }
      None => {
        for i in 0..<self.n {
          self.solution.x[i] = self.x[i]
        }
        for i in 0..<self.m {
          self.solution.y[i] = self.y[i]
        }
      }
    }
    self.solution.prim_inf_cert.fill(nan)
    self.solution.dual_inf_cert.fill(nan)
  } else {
    self.solution.x.fill(nan)
    self.solution.y.fill(nan)
    self.cold_start()
    match self.info.status {
      PrimalInfeasible | PrimalInfeasibleInaccurate => {
        let nv = norm_inf(self.delta_y)
        for i in 0..<self.m {
          self.solution.prim_inf_cert[i] = self.delta_y[i] * (1.0 / nv)
        }
        self.solution.dual_inf_cert.fill(nan)
      }
      DualInfeasible | DualInfeasibleInaccurate => {
        let nv = norm_inf(self.delta_x)
        for i in 0..<self.n {
          self.solution.dual_inf_cert[i] = self.delta_x[i] * (1.0 / nv)
        }
        self.solution.prim_inf_cert.fill(nan)
      }
      _ => ()
    }
  }
}

///|
/// Runs ADMM until termination criteria hold, infeasibility is detected, or
/// `max_iter` is reached (OSQP `osqp_solve`).
///
/// This method returns `Unit`. Read `self.info.status` before reporting an
/// optimum. `Solved` meets the requested tolerances and `SolvedInaccurate`
/// meets relaxed tolerances. Read the corresponding primal and dual vectors
/// in `self.solution` or use its certificate fields for infeasible statuses.
/// Copy the solution or certificate arrays you need after the next solve.
///
/// Errors:
/// - `OsqpError::NonConvexProblem` if the main KKT factors are invalid at
///   entry or refactorisation during an adaptive `rho` update fails.
///
/// Failure to factorise the reduced polishing system sets `info.status_polish`
/// to `-2` and returns with the previously stored solution arrays in place.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let s = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0])
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
///   assert_true((s.solution.x[0] - 1.0).abs() < 1.0e-3)
/// }
/// ```
pub fn Solver::solve(self : Solver) -> Unit raise OsqpError {
  if !self.kkt.factor_valid {
    raise NonConvexProblem
  }
  let s = self.settings
  self.info.iteration_history = if s.record_history { Some([]) } else { None }
  if !s.warm_starting {
    self.cold_start()
  }
  let mut can_check = false
  let mut iter = 1
  while iter <= s.max_iter {
    let tx = self.x
    self.x = self.x_prev
    self.x_prev = tx
    let tz = self.z
    self.z = self.z_prev
    self.z_prev = tz
    self.compute_rhs()
    self.kkt.solve(self.xz_tilde)
    self.update_x()
    self.update_z()
    self.update_y()
    can_check = s.check_termination > 0 && iter % s.check_termination == 0
    let mut can_adapt = match s.adaptive_rho {
      Disabled => false
      _ => s.adaptive_rho_interval > 0 && iter % s.adaptive_rho_interval == 0
    }
    if can_check || can_adapt || iter == 1 {
      self.update_info(iter)
    }
    if can_check && self.check_termination(false) {
      break
    }
    self.rho_updated = false
    if can_adapt && s.adaptive_rho == KktError {
      can_adapt = self.info.rel_kkt_error <=
        s.adaptive_rho_fraction * self.last_rel_kkt
    }
    if can_adapt {
      self.adapt_rho()
    }
    if self.rho_updated {
      self.last_rel_kkt = self.info.rel_kkt_error
    }
    iter = iter + 1
  }
  if !can_check {
    self.update_info(iter - 1)
    ignore(self.check_termination(false))
  }
  if self.has_solution() {
    let (prim, dual, gap) = self.compute_obj_val_dual_gap(self.x, self.y)
    self.info.obj_val = prim
    self.info.dual_obj_val = dual
    self.info.duality_gap = gap
  }
  if self.info.status == Unsolved {
    if !self.check_termination(true) {
      self.info.status = MaxIterReached
    }
  }
  self.info.rho_estimate = self.compute_rho_estimate()
  if s.polishing && self.info.status == Solved {
    if !self.polish() {
      // the reduced KKT matrix was not quasi-definite: like OSQP, leave the
      // stored solution untouched
      return
    }
    if self.info.iteration_history is Some(history) &&
      self.info.status_polish == polish_success {
      self.record_iteration(history, polished=true)
    }
  }
  self.store_solution()
}
