// Solution polishing (OSQP v1.0.0 src/polish.c, Apache-2.0).
//
// After ADMM converges, guess the active constraints from (z, y), solve the
// equality-constrained QP on that active set exactly with one regularised
// KKT factorisation plus iterative refinement, and keep the result if its
// residuals are better. As in OSQP 1.0, the reduced KKT matrix is
// [P + sigma I, A_red'; A_red, -sigma I]: the `delta` setting is validated
// but not used by the C code either.

///|
/// Factorised reduced KKT matrix for polishing (`init_linsys_solver_qdldl`
/// with `polishing = 1`).
priv struct PolishSystem {
  perm : FixedArray[Int32]
  ldl : @qdldl.LdlFactorization
  bp : FixedArray[Double]
}

///|
fn PolishSystem::new(
  p : @csc.CscMatrix,
  ared : @csc.CscMatrix,
  sigma : Double,
) -> PolishSystem? {
  let form = form_kkt(p, ared, sigma, None, sigma)
  let k = form.kkt
  let perm = @amd.order(k.n, k.p, k.i) catch { _ => return None }
  let permuted = k.symperm(@csc.invert_permutation(perm))
  let ldl = @qdldl.LdlFactorization::new(permuted) catch { _ => return None }
  if ldl.positive_pivots() < p.n {
    return None
  }
  Some({ perm, ldl, bp: FixedArray::make(k.n, 0.0), })
}

///|
/// Solves in place (`LDLSolve(b, b, ...)`).
fn PolishSystem::solve(self : PolishSystem, b : FixedArray[Double]) -> Unit {
  let nk = self.perm.length()
  for j in 0..<nk {
    self.bp[j] = b[self.perm[j]]
  }
  self.ldl.solve_in_place(self.bp)
  for j in 0..<nk {
    b[self.perm[j]] = self.bp[j]
  }
}

///|
/// Runs polishing; returns false when the reduced KKT matrix could not be
/// factorised (OSQP then leaves the stored solution untouched).
fn Solver::polish(self : Solver) -> Bool {
  let n = self.n
  let m = self.m
  // active set guess (form_Ared)
  let flags = FixedArray::make(m, 0)
  let mut n_active = 0
  for j in 0..<m {
    if self.z[j] - self.l[j] < -self.y[j] || self.l[j] == self.u[j] {
      flags[j] = -1
      n_active = n_active + 1
    } else if self.u[j] - self.z[j] < self.y[j] {
      flags[j] = 1
      n_active = n_active + 1
    }
  }
  if n_active == 0 {
    self.info.status_polish = polish_no_active_set
    return true
  }
  let ared = self.a.submatrix_by_rows(FixedArray::makei(m, j => flags[j] != 0))
  let sys = match PolishSystem::new(self.p, ared, self.settings.sigma) {
    Some(s) => s
    None => {
      self.info.status_polish = polish_factorization_failed
      return false
    }
  }
  // right-hand side [-q; l or u of the active rows]
  let rhs = FixedArray::make(n + n_active, 0.0)
  for j in 0..<n {
    rhs[j] = -self.q[j]
  }
  let mut counter = 0
  for j in 0..<m {
    if flags[j] == -1 {
      rhs[n + counter] = self.l[j]
      counter = counter + 1
    } else if flags[j] == 1 {
      rhs[n + counter] = self.u[j]
      counter = counter + 1
    }
  }
  let sol = rhs.copy()
  sys.solve(sol)
  // iterative refinement against the unregularised reduced KKT matrix
  if self.settings.polish_refine_iter > 0 {
    let r = FixedArray::make(n + n_active, 0.0)
    let r1 = FixedArray::make(n, 0.0)
    let r2 = FixedArray::make(n_active, 0.0)
    let z1 = FixedArray::make(n, 0.0)
    let z2 = FixedArray::make(n_active, 0.0)
    for _it in 0..<self.settings.polish_refine_iter {
      for i in 0..<n {
        r1[i] = rhs[i]
        z1[i] = sol[i]
      }
      for i in 0..<n_active {
        r2[i] = rhs[n + i]
        z2[i] = sol[n + i]
      }
      self.p.axpy_sym_triu(z1, r1, -1.0, 1.0)
      ared.atxpy(z2, r1, -1.0, 1.0)
      ared.axpy(z1, r2, -1.0, 1.0)
      for i in 0..<n {
        r[i] = r1[i]
      }
      for i in 0..<n_active {
        r[n + i] = r2[i]
      }
      sys.solve(r)
      for i in 0..<(n + n_active) {
        sol[i] = sol[i] + r[i]
      }
    }
  }
  // polished primal and dual variables
  let px = FixedArray::makei(n, i => sol[i])
  let pz = FixedArray::make(m, 0.0)
  self.a.axpy(px, pz, 1.0, 0.0)
  let py = FixedArray::make(m, 0.0)
  counter = 0
  for j in 0..<m {
    if flags[j] == 0 {
      py[j] = 0.0
    } else {
      py[j] = sol[n + counter]
      counter = counter + 1
    }
  }
  for j in 0..<m {
    py[j] = py[j] + pz[j]
  }
  for j in 0..<m {
    pz[j] = cmin(cmax(py[j], self.l[j]), self.u[j])
  }
  for j in 0..<m {
    py[j] = py[j] - pz[j]
  }
  // residuals of the polished point (update_info with polishing = 1)
  let prim_res = if m == 0 { 0.0 } else { self.compute_prim_res(px, pz) }
  let dual_res = self.compute_dual_res(px, py)
  let (obj, dual_obj, gap) = self.compute_obj_val_dual_gap(px, py)
  self.info.rel_kkt_error = cmax(cmax(dual_res, prim_res), gap)
  let info = self.info
  let ok = (prim_res < info.prim_res && dual_res < info.dual_res) ||
    (prim_res < info.prim_res && info.dual_res < 1.0e-10) ||
    (dual_res < info.dual_res && info.prim_res < 1.0e-10)
  if ok {
    info.obj_val = obj
    info.dual_obj_val = dual_obj
    info.duality_gap = gap
    info.prim_res = prim_res
    info.dual_res = dual_res
    info.status_polish = polish_success
    for i in 0..<n {
      self.x[i] = px[i]
    }
    for j in 0..<m {
      self.z[j] = pz[j]
    }
    for j in 0..<m {
      self.y[j] = py[j]
    }
  } else {
    info.status_polish = polish_rejected
  }
  true
}
