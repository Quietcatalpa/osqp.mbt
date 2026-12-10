// Warm starting and changing problem data after setup (OSQP v1.0.0
// osqp_warm_start, osqp_update_data_vec, osqp_update_data_mat; Apache-2.0).

///|
/// Starts the next solve from `x` and/or `y` (given in the original,
/// unscaled problem). `z` is set to `A x`.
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
/// Replaces `q`, `l` and/or `u` (in original units). Changing bounds may
/// change which constraints are equalities and so refactor the KKT matrix.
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
/// Replaces all values of P (upper triangle, same pattern) and/or A (same
/// pattern), in original units, rescales and refactorises.
pub fn Solver::update_data_mat(
  self : Solver,
  px? : FixedArray[Double],
  ax? : FixedArray[Double],
) -> Unit raise OsqpError {
  self.reset_info()
  if px is Some(v) && v.length() != self.p.nnz() {
    raise InvalidData("P has \{self.p.nnz()} stored entries, got \{v.length()}")
  }
  if ax is Some(v) && v.length() != self.a.nnz() {
    raise InvalidData("A has \{self.a.nnz()} stored entries, got \{v.length()}")
  }
  if self.scaling is Some(sc) {
    unscale_data(self.p, self.q, self.a, self.l, self.u, sc)
  }
  if px is Some(v) {
    self.p.update_values(v)
  }
  if ax is Some(v) {
    self.a.update_values(v)
  }
  if self.scaling is Some(sc) {
    scale_data(
      self.settings.scaling,
      self.p,
      self.q,
      self.a,
      self.l,
      self.u,
      sc,
    )
  }
  if !self.kkt.update_matrices(self.p, self.a) {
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
