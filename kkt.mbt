// The quasi-definite KKT system solved at every ADMM iteration,
//
//   [ P + sigma I        A'          ] [ x~ ]   [ sigma x - q        ]
//   [     A        -diag(1/rho)      ] [ nu ] = [ z - diag(1/rho) y  ]
//
// formed once (upper triangle, CSC), permuted with AMD and factorised with
// QDLDL; later only the numeric factorisation is redone (when rho, P or A
// change). Translated from OSQP v1.0.0 algebra/_common/kkt.c and
// algebra/_common/lin_sys/qdldl/qdldl_interface.c (Apache-2.0); the order of
// every fill and floating-point operation is kept.

///|
/// The KKT matrix in CSC form plus the positions where each entry of P, A and
/// each `-1/rho_i` ended up (OSQP `form_KKT` with `format = 0`).
priv struct KktForm {
  kkt : @csc.CscMatrix
  p_to_kkt : FixedArray[Int32]
  a_to_kkt : FixedArray[Int32]
  rho_to_kkt : FixedArray[Int32]
}

///|
/// Whether column `j` of the upper-triangular `p` ends with its diagonal.
fn has_diag_last(p : @csc.CscMatrix, j : Int32) -> Bool {
  p.p[j] != p.p[j + 1] && p.i[p.p[j + 1] - 1] == j
}

///|
fn form_kkt(
  p : @csc.CscMatrix,
  a : @csc.CscMatrix,
  sigma : Double,
  rho_inv_vec : FixedArray[Double]?,
  rho_inv : Double,
) -> KktForm {
  let m = a.m
  let n = p.n
  let nk = m + n
  let mut ndiag = 0
  for j in 0..<n {
    if has_diag_last(p, j) {
      ndiag = ndiag + 1
    }
  }
  let nnz = p.nnz() + n - ndiag + a.nnz() + m
  let kp = FixedArray::make(nk + 1, 0)
  let ki = FixedArray::make(nnz, 0)
  let kx = FixedArray::make(nnz, 0.0)
  let p_to_kkt = FixedArray::make(p.nnz(), 0)
  let a_to_kkt = FixedArray::make(a.nnz(), 0)
  let rho_to_kkt = FixedArray::make(m, 0)
  // column counts
  for j in 0..<n {
    kp[j] = kp[j] + (p.p[j + 1] - p.p[j])
  }
  for j in 0..<n {
    if !has_diag_last(p, j) {
      kp[j] = kp[j] + 1
    }
  }
  for k in 0..<a.nnz() {
    kp[a.i[k] + n] = kp[a.i[k] + n] + 1
  }
  for j in n..<(n + m) {
    kp[j] = kp[j] + 1
  }
  // counts to column pointers
  let mut current = 0
  for j in 0..<=nk {
    let count = kp[j]
    kp[j] = current
    current = current + count
  }
  // fill P (upper triangle, columns 0..n)
  for col in 0..<n {
    for jj in p.p[col]..<p.p[col + 1] {
      let dest = kp[col]
      kp[col] = dest + 1
      ki[dest] = p.i[jj]
      kx[dest] = p.x[jj]
      p_to_kkt[jj] = dest
    }
  }
  // structural zeros for missing diagonals of P
  for j in 0..<n {
    if !has_diag_last(p, j) {
      let dest = kp[j]
      ki[dest] = j
      kx[dest] = 0.0
      kp[j] = dest + 1
    }
  }
  // fill A' into columns n..n+m
  for ii in 0..<a.n {
    for jj in a.p[ii]..<a.p[ii + 1] {
      let col = a.i[jj] + n
      let dest = kp[col]
      kp[col] = dest + 1
      ki[dest] = ii
      kx[dest] = a.x[jj]
      a_to_kkt[jj] = dest
    }
  }
  // diagonal of the (2,2) block
  for j in 0..<m {
    let col = j + n
    let dest = kp[col]
    ki[dest] = col
    kx[dest] = 0.0
    kp[col] = dest + 1
    rho_to_kkt[j] = dest
  }
  // shift column pointers back
  for j = nk; j > 0; j = j - 1 {
    kp[j] = kp[j - 1]
  }
  kp[0] = 0
  // + sigma on the diagonal of the (1,1) block (last entry of each column)
  for i in 0..<n {
    kx[kp[i + 1] - 1] = kx[kp[i + 1] - 1] + sigma
  }
  // - 1/rho on the diagonal of the (2,2) block
  for i in 0..<m {
    let pos = kp[i + n + 1] - 1
    kx[pos] = kx[pos] -
      (match rho_inv_vec {
        Some(v) => v[i]
        None => rho_inv
      })
  }
  {
    kkt: @csc.CscMatrix::unchecked(nk, nk, kp, ki, kx),
    p_to_kkt,
    a_to_kkt,
    rho_to_kkt,
  }
}

///|
/// Direct solver for the ADMM KKT system (OSQP `qdldl_solver`).
priv struct KktSolver {
  n : Int32
  m : Int32
  sigma : Double
  /// The permuted KKT matrix `P' K P` (upper triangle).
  kkt : @csc.CscMatrix
  /// AMD ordering: row `perm[k]` of K is row `k` of the permuted matrix.
  perm : FixedArray[Int32]
  ldl : @qdldl.LdlFactorization
  mut factor_valid : Bool
  p_to_kkt : FixedArray[Int32]
  a_to_kkt : FixedArray[Int32]
  rho_to_kkt : FixedArray[Int32]
  rho_inv_vec : FixedArray[Double]?
  mut rho_inv : Double
  bp : FixedArray[Double]
  sol : FixedArray[Double]
}

///|
/// Forms, orders and factorises the KKT matrix (OSQP
/// `init_linsys_solver_qdldl` with `polishing = 0`).
fn KktSolver::new(
  p : @csc.CscMatrix,
  a : @csc.CscMatrix,
  sigma : Double,
  rho_vec : FixedArray[Double]?,
  rho : Double,
) -> KktSolver raise OsqpError {
  let n = p.n
  let m = a.m
  let rho_inv_vec = match rho_vec {
    Some(r) => Some(FixedArray::makei(m, i => 1.0 / r[i]))
    None => None
  }
  let rho_inv = 1.0 / rho
  let form = form_kkt(p, a, sigma, rho_inv_vec, rho_inv)
  let k = form.kkt
  let perm = @amd.order(k.n, k.p, k.i) catch { _ => raise NonConvexProblem }
  let pinv = @csc.invert_permutation(perm)
  let k_to_pkp = FixedArray::make(k.nnz(), 0)
  let permuted = k.symperm(pinv, a_to_c=k_to_pkp)
  for i in 0..<form.p_to_kkt.length() {
    form.p_to_kkt[i] = k_to_pkp[form.p_to_kkt[i]]
  }
  for i in 0..<form.a_to_kkt.length() {
    form.a_to_kkt[i] = k_to_pkp[form.a_to_kkt[i]]
  }
  for i in 0..<m {
    form.rho_to_kkt[i] = k_to_pkp[form.rho_to_kkt[i]]
  }
  let ldl = @qdldl.LdlFactorization::new(permuted) catch {
    _ => raise NonConvexProblem
  }
  if ldl.positive_pivots() < n {
    raise NonConvexProblem
  }
  {
    n,
    m,
    sigma,
    kkt: permuted,
    perm,
    ldl,
    factor_valid: true,
    p_to_kkt: form.p_to_kkt,
    a_to_kkt: form.a_to_kkt,
    rho_to_kkt: form.rho_to_kkt,
    rho_inv_vec,
    rho_inv,
    bp: FixedArray::make(n + m, 0.0),
    sol: FixedArray::make(n + m, 0.0),
  }
}

///|
/// Solves the KKT system for the right-hand side in `b` (length n + m) and
/// overwrites it with `(x~, z~)`: `b[0..n] = x~`, `b[n..] += rho^-1 nu`
/// (OSQP `solve_linsys_qdldl`).
fn KktSolver::solve(self : KktSolver, b : FixedArray[Double]) -> Unit {
  let nk = self.n + self.m
  for j in 0..<nk {
    self.bp[j] = b[self.perm[j]]
  }
  self.ldl.solve_in_place(self.bp)
  for j in 0..<nk {
    self.sol[self.perm[j]] = self.bp[j]
  }
  for j in 0..<self.n {
    b[j] = self.sol[j]
  }
  match self.rho_inv_vec {
    Some(v) =>
      for j in 0..<self.m {
        b[j + self.n] = b[j + self.n] + v[j] * self.sol[j + self.n]
      }
    None =>
      for j in 0..<self.m {
        b[j + self.n] = b[j + self.n] + self.rho_inv * self.sol[j + self.n]
      }
  }
}

///|
/// New rho values: rewrite the (2,2) diagonal and refactorise
/// (OSQP `update_linsys_solver_rho_vec_qdldl`). Returns false on failure.
fn KktSolver::update_rho(
  self : KktSolver,
  rho_vec : FixedArray[Double]?,
  rho : Double,
) -> Bool {
  match (self.rho_inv_vec, rho_vec) {
    (Some(inv), Some(r)) => {
      for i in 0..<self.m {
        inv[i] = 1.0 / r[i]
      }
      for i in 0..<self.m {
        self.kkt.x[self.rho_to_kkt[i]] = -inv[i]
      }
    }
    _ => {
      self.rho_inv = 1.0 / rho
      for i in 0..<self.m {
        self.kkt.x[self.rho_to_kkt[i]] = -self.rho_inv
      }
    }
  }
  self.refactor()
}

///|
fn KktSolver::refactor(self : KktSolver) -> Bool {
  let ok = (Some(self.ldl.refactor(self.kkt)) catch { _ => None }) is Some(_)
  self.factor_valid = ok && self.ldl.positive_pivots() == self.n
  self.factor_valid
}

///|
/// Rewrites all entries or the selected CSC positions of P and A in the
/// permuted KKT matrix, then refactorises on the same symbolic pattern.
/// Follows OSQP `update_linsys_solver_matrices_qdldl`.
fn KktSolver::update_matrices(
  self : KktSolver,
  p : @csc.CscMatrix,
  a : @csc.CscMatrix,
  px_idx : FixedArray[Int32]?,
  ax_idx : FixedArray[Int32]?,
) -> Bool {
  let p_count = match px_idx {
    Some(idx) => idx.length()
    None => p.nnz()
  }
  for j in 0..<p_count {
    let pidx = match px_idx {
      Some(idx) => idx[j]
      None => j
    }
    let kidx = self.p_to_kkt[pidx]
    self.kkt.x[kidx] = p.x[pidx]
    let row = p.i[pidx]
    if p.p[row] < p.p[row + 1] && p.p[row + 1] - 1 == pidx {
      self.kkt.x[kidx] = self.kkt.x[kidx] + self.sigma
    }
  }
  let a_count = match ax_idx {
    Some(idx) => idx.length()
    None => a.nnz()
  }
  for j in 0..<a_count {
    let aidx = match ax_idx {
      Some(idx) => idx[j]
      None => j
    }
    self.kkt.x[self.a_to_kkt[aidx]] = a.x[aidx]
  }
  self.refactor()
}
