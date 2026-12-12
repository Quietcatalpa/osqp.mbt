// Warm starting and changing problem data after setup (OSQP v1.0.0
// osqp_warm_start, osqp_update_data_vec, osqp_update_data_mat; Apache-2.0).

///|
/// Copies supplied starting iterates (`x` and/or `y`) in the original problem
/// units and enables `settings.warm_starting`.
/// With the default settings, a second `solve()` already starts from the
/// preceding iterates. Use `warm_start` to supply your own starting point.
///
/// Parameters:
/// - `x`: optional primal starting point of length `n`.
/// - `y`: optional dual starting point of length `m`.
///
/// Both lengths and finiteness are checked before enabling warm starting or mutating iterates.
/// If scaling is active, supplied iterates are scaled internally and `z = A x`
/// is recomputed when `x` is given.
///
/// Errors:
/// - `OsqpError::InvalidData` if `x` does not have `n` entries or `y` does not
///   have `m` entries.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let s = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0])
///   s.warm_start(x=[1.0], y=[0.0])
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
/// }
/// ```
pub fn Solver::warm_start(
  self : Solver,
  x? : FixedArray[Double],
  y? : FixedArray[Double],
) -> Unit raise OsqpError {
  validate_optional_vector_length("x", x, self.n)
  validate_optional_vector_length("y", y, self.m)
  if x is Some(xs) {
    validate_finite("x", xs)
  }
  if y is Some(ys) {
    validate_finite("y", ys)
  }
  self.settings.warm_starting = true
  if x is Some(xs) {
    for i in 0..<self.n {
      self.x[i] = xs[i]
    }
  }
  if y is Some(ys) {
    for i in 0..<self.m {
      self.y[i] = ys[i]
    }
  }
  if self.scaling is Some(sc) {
    if x is Some(_) {
      for i in 0..<self.n {
        self.x[i] = self.x[i] * sc.dinv[i]
      }
    }
    if y is Some(_) {
      for i in 0..<self.m {
        self.y[i] = self.y[i] * sc.einv[i]
      }
      for i in 0..<self.m {
        self.y[i] = self.y[i] * sc.c
      }
    }
  }
  if x is Some(_) {
    self.a.axpy(self.x, self.z, 1.0, 0.0)
  }
}

///|
fn Solver::reset_info(self : Solver) -> Unit {
  self.info.status = Unsolved
  self.info.rho_updates = 0
}

///|
/// Replaces linear cost and/or constraint bounds in the original problem units.
///
/// Parameters:
/// - `q`: optional linear cost vector of length `n`.
/// - `l`, `u`: optional lower and upper bound vectors of length `m`. Omitted
///   vectors keep their current values. Use `-@osqp.infty` / `@osqp.infty` (or
///   IEEE infinities) for missing bounds.
///
/// Lengths, finite linear costs and non-`NaN` bounds (with `l[i] <= u[i]` after clamping and
/// scaling) are validated before mutating solver data or status; `InvalidData`
/// reports reversed bounds in the original (clamped) units. A change of
/// constraint type triggers KKT refactorisation when `rho_is_vec` is enabled.
///
/// Errors:
/// - `OsqpError::InvalidData` on vector length mismatch, `NaN` bounds, or
///   reversed bounds.
/// - `OsqpError::NonConvexProblem` if KKT refactorisation fails, leaving the
///   new bounds and invalid KKT factors in place.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let s = @osqp.Solver::setup(p, [-2.0], a, [0.0], [2.0])
///   s.update_data_vec(q=[-4.0], u=[1.5])
///   s.solve()
///   assert_true((s.solution.x[0] - 1.5).abs() < 1.0e-3)
/// }
/// ```
pub fn Solver::update_data_vec(
  self : Solver,
  q? : FixedArray[Double],
  l? : FixedArray[Double],
  u? : FixedArray[Double],
) -> Unit raise OsqpError {
  validate_optional_vector_length("l", l, self.m)
  validate_optional_vector_length("u", u, self.m)
  validate_optional_vector_length("q", q, self.n)
  if q is Some(qv) {
    validate_finite("q", qv)
  }
  let ok = if l is Some(_) || u is Some(_) {
    self.update_bounds(l, u)
  } else {
    true
  }
  self.reset_info()
  if !ok {
    raise NonConvexProblem
  }
  if q is Some(qv) {
    for i in 0..<self.n {
      self.q[i] = qv[i]
    }
    if self.scaling is Some(sc) {
      for i in 0..<self.n {
        self.q[i] = self.q[i] * sc.d[i]
      }
      for i in 0..<self.n {
        self.q[i] = self.q[i] * sc.c
      }
    }
  }
}

///|
fn Solver::validate_updated_bounds(
  self : Solver,
  l_new : FixedArray[Double],
  u_new : FixedArray[Double],
  l : FixedArray[Double]?,
  u : FixedArray[Double]?,
) -> Unit raise OsqpError {
  for i in 0..<self.m {
    if l_new[i] > u_new[i] {
      let (l_msg, u_msg) = match self.scaling {
        Some(sc) => {
          let l_user = match l {
            Some(v) => cmax(v[i], -infty)
            None => self.l[i] * sc.einv[i]
          }
          let u_user = match u {
            Some(v) => cmin(v[i], infty)
            None => self.u[i] * sc.einv[i]
          }
          (l_user, u_user)
        }
        None => (l_new[i], u_new[i])
      }
      raise InvalidData("l[\{i}] = \{l_msg} > u[\{i}] = \{u_msg}")
    }
  }
}

///|
fn Solver::update_bounds(
  self : Solver,
  l : FixedArray[Double]?,
  u : FixedArray[Double]?,
) -> Bool raise OsqpError {
  let l_new = match l {
    Some(v) => copy_bound(v, lower=true)
    None => self.l
  }
  let u_new = match u {
    Some(v) => copy_bound(v, lower=false)
    None => self.u
  }
  if self.scaling is Some(sc) {
    if l is Some(_) {
      for i in 0..<self.m {
        l_new[i] = l_new[i] * sc.e[i]
      }
    }
    if u is Some(_) {
      for i in 0..<self.m {
        u_new[i] = u_new[i] * sc.e[i]
      }
    }
  }
  self.validate_updated_bounds(l_new, u_new, l, u)
  self.l = l_new
  self.u = u_new
  if !self.settings.rho_is_vec {
    return true
  }
  let changed = set_rho_vec(
    self.settings,
    l_new,
    u_new,
    self.constr_type,
    self.rho_vec,
    self.rho_inv_vec,
  )
  !changed || self.kkt.update_rho(Some(self.rho_vec), self.settings.rho)
}

///|
fn validate_matrix_update(
  name : String,
  nnz : Int32,
  values : FixedArray[Double]?,
  indices : FixedArray[Int32]?,
) -> Unit raise OsqpError {
  if values is Some(v) {
    validate_finite(name, v)
  }
  match (values, indices) {
    (Some(v), Some(idx)) => {
      if v.length() != idx.length() {
        raise InvalidData(
          "\{name} values and indices must have the same length",
        )
      }
      if idx.length() > nnz {
        raise InvalidData(
          "\{name} has \{nnz} stored entries, got \{idx.length()} indices",
        )
      }
      for i in idx {
        if i < 0 || i >= nnz {
          raise InvalidData("\{name} index \{i} is outside 0..<\{nnz}")
        }
      }
    }
    (Some(v), None) => {
      if v.length() > nnz {
        raise InvalidData(
          "\{name} has \{nnz} stored entries, got \{v.length()}",
        )
      }
      if v.length() < nnz {
        raise InvalidData(
          "partial \{name} update needs indices (got \{v.length()} of \{nnz} values)",
        )
      }
    }
    (None, Some(_)) => raise InvalidData("\{name} indices require new values")
    (None, None) => ()
  }
}

///|
/// Updates stored values of `P` (upper triangle) and/or `A` in original units
/// without changing the sparsity pattern.
///
/// Parameters:
/// - `px`, `ax`: new finite values for `P` and/or `A`.
/// - `px_idx`, `ax_idx`: optional zero-based indices into the CSC value arrays
///   of `P` and `A`. When supplied, the corresponding value array must have the
///   same length; when omitted with a value array, all stored entries of that
///   matrix must be supplied. Indexed writes occur in the given order.
///   On the original CSC inputs, `p.x` and `a.x` show that value order.
///   Only existing entries can be changed. `from_dense` skips zeros.
///
/// Both matrices' lengths and indices are validated before any data changes,
/// then the solver rescales if enabled, refactorises the KKT matrix, and resets
/// `info.status` and `info.rho_updates`.
///
/// Errors:
/// - `OsqpError::InvalidData` for mismatched lengths, missing values for
///   supplied indices, or out-of-range indices.
/// - `OsqpError::NonConvexProblem` if KKT refactorisation fails, leaving the
///   new values and invalid KKT factors in place until corrected.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [0.0, 2.0]])
///   let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
///   let s = @osqp.Solver::setup(p, [1.0, 1.0], a, [1.0, 0.0, 0.0], [1.0, 0.7, 0.7])
///   s.update_data_mat(px=[1.35], px_idx=[1])
///   s.solve()
///   assert_eq(s.info.status, @osqp.Solved)
///   assert_eq(s.info.iter, 50)
/// }
/// ```
pub fn Solver::update_data_mat(
  self : Solver,
  px? : FixedArray[Double],
  ax? : FixedArray[Double],
  px_idx? : FixedArray[Int32],
  ax_idx? : FixedArray[Int32],
) -> Unit raise OsqpError {
  validate_matrix_update("P", self.p.nnz(), px, px_idx)
  validate_matrix_update("A", self.a.nnz(), ax, ax_idx)
  if self.scaling is Some(sc) {
    unscale_data(self.p, self.q, self.a, self.l, self.u, sc)
  }
  if px is Some(v) {
    self.p.update_values(v, idx?=px_idx)
  }
  if ax is Some(v) {
    self.a.update_values(v, idx?=ax_idx)
  }
  // OSQP rescales the entire problem, so every KKT entry from P and A
  // needs refreshing when scaling is enabled.
  let (kkt_px_idx, kkt_ax_idx) = if self.scaling is Some(sc) {
    scale_data(
      self.settings.scaling,
      self.p,
      self.q,
      self.a,
      self.l,
      self.u,
      sc,
    )
    (None, None)
  } else {
    (px_idx, ax_idx)
  }
  let ok = self.kkt.update_matrices(self.p, self.a, kkt_px_idx, kkt_ax_idx)
  self.reset_info()
  if !ok {
    raise NonConvexProblem
  }
}

///|
/// Undoes `scale_data` on the data (OSQP `unscale_data`).
fn unscale_data(
  p : @csc.CscMatrix,
  q : FixedArray[Double],
  a : @csc.CscMatrix,
  l : FixedArray[Double],
  u : FixedArray[Double],
  sc : Scaling,
) -> Unit {
  p.scale(sc.cinv)
  p.lmult_diag(sc.dinv)
  p.rmult_diag(sc.dinv)
  for i in 0..<q.length() {
    q[i] = q[i] * sc.cinv
  }
  for i in 0..<q.length() {
    q[i] = q[i] * sc.dinv[i]
  }
  a.lmult_diag(sc.einv)
  a.rmult_diag(sc.dinv)
  for i in 0..<l.length() {
    l[i] = l[i] * sc.einv[i]
  }
  for i in 0..<u.length() {
    u[i] = u[i] * sc.einv[i]
  }
}
