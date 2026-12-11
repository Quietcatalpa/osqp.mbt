// Warm starting and changing problem data after setup (OSQP v1.0.0
// osqp_warm_start, osqp_update_data_vec, osqp_update_data_mat; Apache-2.0).

///|
/// Copies supplied starting iterates in the original problem units.
/// `x` must have `n` entries and `y` must have `m` entries. After both
/// length checks pass, the solver scales the supplied iterates if scaling
/// is enabled and recomputes its internal `z = A x` when `x` was supplied.
///
/// The solver enables warm starting before validating lengths. It checks and
/// copies `x` before checking `y`. An invalid `y` can therefore leave an
/// already copied `x` in original units, with the old `y` and `z`.
pub fn Solver::warm_start(
  self : Solver,
  x? : FixedArray[Double],
  y? : FixedArray[Double],
) -> Unit raise OsqpError {
  self.settings.warm_starting = true
  if x is Some(xs) {
    if xs.length() != self.n {
      raise InvalidData("x has \{xs.length()} entries, expected \{self.n}")
    }
    for i in 0..<self.n {
      self.x[i] = xs[i]
    }
  }
  if y is Some(ys) {
    if ys.length() != self.m {
      raise InvalidData("y has \{ys.length()} entries, expected \{self.m}")
    }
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
/// Copies supplied vectors in the original problem units. `q` must have
/// `n` entries and each supplied bound must have `m` entries. Omitted
/// vectors keep their values. Use IEEE infinities or `-infty` / `infty`
/// for missing lower or upper bounds.
///
/// The solver sets `info.status` to `Unsolved` and clears `info.rho_updates`
/// before validation. It checks the bounds after clamping and scaling, then
/// installs them before checking the length of `q`. If per-constraint rho
/// is enabled, a change of constraint type triggers a KKT refactorisation.
/// A refactorisation failure leaves the new bounds and rho data in place and
/// the KKT factors invalid. An invalid `q` length can leave valid new bounds
/// and their KKT updates in place.
pub fn Solver::update_data_vec(
  self : Solver,
  q? : FixedArray[Double],
  l? : FixedArray[Double],
  u? : FixedArray[Double],
) -> Unit raise OsqpError {
  self.reset_info()
  if l is Some(_) || u is Some(_) {
    let l_new = match l {
      Some(v) => {
        if v.length() != self.m {
          raise InvalidData("l has \{v.length()} entries, expected \{self.m}")
        }
        FixedArray::makei(self.m, i => cmax(v[i], -infty))
      }
      None => self.l.copy()
    }
    let u_new = match u {
      Some(v) => {
        if v.length() != self.m {
          raise InvalidData("u has \{v.length()} entries, expected \{self.m}")
        }
        FixedArray::makei(self.m, i => cmin(v[i], infty))
      }
      None => self.u.copy()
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
    for i in 0..<self.m {
      if l_new[i] > u_new[i] {
        raise InvalidData("l[\{i}] > u[\{i}]")
      }
    }
    self.l = l_new
    self.u = u_new
    if self.settings.rho_is_vec {
      let changed = set_rho_vec(
        self.settings,
        self.l,
        self.u,
        self.constr_type,
        self.rho_vec,
        self.rho_inv_vec,
      )
      if changed && !self.kkt.update_rho(Some(self.rho_vec), self.settings.rho) {
        raise NonConvexProblem
      }
    }
  }
  if q is Some(qv) {
    if qv.length() != self.n {
      raise InvalidData("q has \{qv.length()} entries, expected \{self.n}")
    }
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
fn validate_matrix_update(
  name : String,
  nnz : Int32,
  values : FixedArray[Double]?,
  indices : FixedArray[Int32]?,
) -> Unit raise OsqpError {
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
    (Some(v), None) =>
      if v.length() != nnz {
        raise InvalidData(
          "\{name} has \{nnz} stored entries, got \{v.length()}",
        )
      }
    (None, Some(_)) => raise InvalidData("\{name} indices require new values")
    (None, None) => ()
  }
}

///|
/// Updates P (upper triangle) and/or A in original units, with a fixed pattern.
/// `px_idx` and `ax_idx` select zero-based positions in the CSC value arrays.
/// Each supplied index array needs a corresponding value array with one value
/// per index and at most as many indices as stored entries.
/// Omitting indices with a supplied value array requires a full replacement.
/// Indexed writes use the order given, including repeated positions.
///
/// Both matrices' lengths and indices are validated before any data changes.
/// The solver copies the values into its own matrices, rescales the problem
/// if enabled, then refactorises the KKT matrix and resets the solve status
/// and rho update count. A refactorisation failure raises `NonConvexProblem`
/// with the new values and invalid KKT factors in place. Correct the values
/// with a successful update before solving again.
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
