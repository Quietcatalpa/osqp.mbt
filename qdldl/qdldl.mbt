// LDL' factorisation of quasi-definite matrices.
//
// Translated from QDLDL v0.1.8 (src/qdldl.c), Copyright 2018 Paul Goulart,
// Bartolomeo Stellato, Goran Banjac and the OSQP developers, Apache-2.0.
// The four routines below follow the C code statement by statement (same
// loop order, same work-array layout) so that L and D agree bit for bit with
// QDLDL. Modified: C pointers became FixedArray offsets, and the
// `LdlFactorization` wrapper with typed errors is new.

///|
/// Marker for "no parent yet" in the elimination tree (`QDLDL_UNKNOWN`).
pub let unknown : Int32 = -1

///|
let int_max : Int32 = 2147483647

///|
/// Elimination tree of the symmetric matrix whose upper triangle is
/// `(n, ap, ai)` (QDLDL `QDLDL_etree`).
///
/// Fills `lnz[k]` with the number of nonzeros below the diagonal in column `k`
/// of L and `etree[k]` with the parent of `k` (or `unknown`). Returns the total
/// number of nonzeros of L, `-1` if a column is empty or an entry lies below
/// the diagonal, and `-2` if the count overflows.
///
/// For `n >= 0`, supply at least `n + 1` column pointers starting at zero
/// in nondecreasing order and at least `ap[n]` row indices in `0..<n`.
/// The separate writable buffers `work`, `lnz` and `etree` each need at least
/// `n` entries. Buffer lengths and CSC storage are assumed to be valid.
pub fn etree(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  work : FixedArray[Int32],
  lnz : FixedArray[Int32],
  etree : FixedArray[Int32],
) -> Int32 {
  for i in 0..<n {
    work[i] = 0
    lnz[i] = 0
    etree[i] = unknown
    if ap[i] == ap[i + 1] {
      return -1
    }
  }
  for j in 0..<n {
    work[j] = j
    for p in ap[j]..<ap[j + 1] {
      let mut i = ai[p]
      if i > j {
        return -1
      }
      while work[i] != j {
        if etree[i] == unknown {
          etree[i] = j
        }
        lnz[i] = lnz[i] + 1
        work[i] = j
        i = etree[i]
      }
    }
  }
  let mut sum_lnz = 0
  for i in 0..<n {
    if sum_lnz > int_max - lnz[i] {
      return -2
    }
    sum_lnz = sum_lnz + lnz[i]
  }
  sum_lnz
}

///|
/// Numeric factorisation `A = (L + I) D (L + I)'` (QDLDL `QDLDL_factor`).
///
/// Requires `n > 0` and a valid upper-triangular CSC pattern with unique row
/// indices and a stored diagonal in each column. Provide at least `n + 1`
/// pointers in `ap` and `ap[n]` entries in both `ai` and `ax`.
/// Supply `lnz` and `etree` (at least `n` entries each) from a successful
/// `etree` call for that pattern.
///
/// The separate output buffers need at least `n + 1` entries in `lp`, the
/// symbolic nonzero count in each of `li` and `lx`, and `n` entries each
/// in `d` and `dinv`. The work buffers need at least `n` booleans in `bwork`,
/// `3 * n` integers in `iwork`, and `n` doubles in `fwork`. Buffer sizes
/// are unchecked and must fit in `Int32`.
///
/// Returns the number of positive entries of `D`, or `-1` on a zero pivot.
pub fn factor(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  ax : FixedArray[Double],
  lp : FixedArray[Int32],
  li : FixedArray[Int32],
  lx : FixedArray[Double],
  d : FixedArray[Double],
  dinv : FixedArray[Double],
  lnz : FixedArray[Int32],
  etree : FixedArray[Int32],
  bwork : FixedArray[Bool],
  iwork : FixedArray[Int32],
  fwork : FixedArray[Double],
) -> Int32 {
  // iwork layout, as in C: yIdx = iwork[0..n), elimBuffer = iwork[n..2n),
  // LNextSpaceInCol = iwork[2n..3n). bwork = yMarkers, fwork = yVals.
  let elim = n
  let next_space = 2 * n
  let mut positive = 0
  lp[0] = 0
  for i in 0..<n {
    lp[i + 1] = lp[i] + lnz[i]
    bwork[i] = false
    fwork[i] = 0.0
    d[i] = 0.0
    iwork[next_space + i] = lp[i]
  }
  d[0] = ax[0]
  if d[0] == 0.0 {
    return -1
  }
  if d[0] > 0.0 {
    positive = positive + 1
  }
  dinv[0] = 1.0 / d[0]
  for k in 1..<n {
    let mut nnz_y = 0
    let tmp_end = ap[k + 1]
    for i in ap[k]..<tmp_end {
      let bidx = ai[i]
      if bidx == k {
        d[k] = ax[i]
        continue
      }
      fwork[bidx] = ax[i]
      let mut next_idx = bidx
      if !bwork[next_idx] {
        bwork[next_idx] = true
        iwork[elim] = next_idx
        let mut nnz_e = 1
        next_idx = etree[bidx]
        while next_idx != unknown && next_idx < k {
          if bwork[next_idx] {
            break
          }
          bwork[next_idx] = true
          iwork[elim + nnz_e] = next_idx
          nnz_e = nnz_e + 1
          next_idx = etree[next_idx]
        }
        while nnz_e > 0 {
          nnz_e = nnz_e - 1
          iwork[nnz_y] = iwork[elim + nnz_e]
          nnz_y = nnz_y + 1
        }
      }
    }
    for i = nnz_y - 1; i >= 0; i = i - 1 {
      let cidx = iwork[i]
      let tmp_idx = iwork[next_space + cidx]
      let y_cidx = fwork[cidx]
      for j in lp[cidx]..<tmp_idx {
        fwork[li[j]] = fwork[li[j]] - lx[j] * y_cidx
      }
      li[tmp_idx] = k
      lx[tmp_idx] = y_cidx * dinv[cidx]
      d[k] = d[k] - y_cidx * lx[tmp_idx]
      iwork[next_space + cidx] = iwork[next_space + cidx] + 1
      fwork[cidx] = 0.0
      bwork[cidx] = false
    }
    if d[k] == 0.0 {
      return -1
    }
    if d[k] > 0.0 {
      positive = positive + 1
    }
    dinv[k] = 1.0 / d[k]
  }
  positive
}

///|
/// Solves `(L + I) x = b` in place (QDLDL `QDLDL_Lsolve`).
///
/// For `n >= 0`, supply `n + 1` pointers in `lp`, `lp[n]` indices/values in
/// `li` and `lx`, and `n` entries in `x` (overwritten with the solution).
pub fn lsolve(
  n : Int32,
  lp : FixedArray[Int32],
  li : FixedArray[Int32],
  lx : FixedArray[Double],
  x : FixedArray[Double],
) -> Unit {
  for i in 0..<n {
    let v = x[i]
    for j in lp[i]..<lp[i + 1] {
      x[li[j]] = x[li[j]] - lx[j] * v
    }
  }
}

///|
/// Solves `(L + I)' x = b` in place (QDLDL `QDLDL_Ltsolve`).
///
/// For `n >= 0`, supply `n + 1` pointers in `lp`, `lp[n]` indices/values in
/// `li` and `lx`, and `n` entries in `x` (overwritten with the solution).
pub fn ltsolve(
  n : Int32,
  lp : FixedArray[Int32],
  li : FixedArray[Int32],
  lx : FixedArray[Double],
  x : FixedArray[Double],
) -> Unit {
  for i = n - 1; i >= 0; i = i - 1 {
    let mut v = x[i]
    for j in lp[i]..<lp[i + 1] {
      v = v - lx[j] * x[li[j]]
    }
    x[i] = v
  }
}

///|
/// Solves `A x = b` in place from the factors `(L, dinv)` of `A` (QDLDL `QDLDL_solve`).
///
/// Supply `n >= 0`, `lp` (`n + 1`), `li`/`lx` (`lp[n]`), `dinv` (`n`), and
/// `x` (`n`, holding `b` on entry and overwritten with the solution).
pub fn solve(
  n : Int32,
  lp : FixedArray[Int32],
  li : FixedArray[Int32],
  lx : FixedArray[Double],
  dinv : FixedArray[Double],
  x : FixedArray[Double],
) -> Unit {
  lsolve(n, lp, li, lx, x)
  for i in 0..<n {
    x[i] = x[i] * dinv[i]
  }
  ltsolve(n, lp, li, lx, x)
}

///|
/// Why a factorisation failed.
#derive(Debug, Eq)
pub(all) suberror QdldlError {
  /// The matrix is not square.
  NotSquare(Int32, Int32)
  /// A column is empty or an entry lies below the diagonal: the input must be
  /// the upper triangle of a symmetric matrix with every diagonal stored.
  NotUpperTriangular
  /// The number of nonzeros in L overflows a 32-bit integer.
  TooManyNonzeros
  /// A zero pivot appeared, so no LDL' factorisation exists for this ordering.
  ZeroPivot
  /// `refactor` was given a matrix with a different sparsity pattern.
  PatternChanged
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for QdldlError with fn output(self, logger) {
  let message = match self {
    NotSquare(rows, cols) => "expected a square matrix, got \{rows} x \{cols}"
    NotUpperTriangular =>
      "expected an upper triangle with every diagonal entry stored"
    TooManyNonzeros => "the factor has too many nonzeros for 32-bit indices"
    ZeroPivot => "zero pivot: no LDL' factorisation exists for this ordering"
    PatternChanged => "the matrix has a different sparsity pattern"
  }
  logger.write_string(message)
}

///|
/// Factors and workspace for a symmetric matrix `A = (L + I) D (L + I)'`,
/// supporting fast `refactor` on new values with the same sparsity pattern
/// (as OSQP does when `rho` or matrix entries change).
pub struct LdlFactorization {
  /// Matrix dimension `n` of the `n x n` factored system.
  n : Int32
  /// Elimination tree parent array of length `n` (`unknown` for roots).
  etree : FixedArray[Int32]
  /// Number of subdiagonal nonzeros in each column of `L` (length `n`).
  lnz : FixedArray[Int32]
  /// Column pointers of `L` (length `n + 1`).
  lp : FixedArray[Int32]
  /// Row indices of `L` (length `nnz_l()`).
  li : FixedArray[Int32]
  /// Subdiagonal values of `L` (length `nnz_l()`).
  lx : FixedArray[Double]
  /// Diagonal pivots `D` (length `n`).
  d : FixedArray[Double]
  /// Element-wise reciprocals `1.0 / D[i]` (length `n`).
  dinv : FixedArray[Double]
  priv ap : FixedArray[Int32]
  priv ai : FixedArray[Int32]
  priv bwork : FixedArray[Bool]
  priv iwork : FixedArray[Int32]
  priv fwork : FixedArray[Double]
  priv mut positive : Int32
}

///|
/// Performs symbolic analysis and numeric LDL' factorisation of the upper
/// triangle `a` of a symmetric matrix.
///
/// Parameters:
/// - `a`: square `n x n` CSC matrix containing only the upper triangle, with
///   every diagonal entry stored (explicit zeros allowed).
///
/// Errors:
/// - `QdldlError::NotSquare` if `a.m != a.n`.
/// - `QdldlError::NotUpperTriangular` if a column is empty or an entry lies
///   strictly below the diagonal.
/// - `QdldlError::TooManyNonzeros` if the nonzero count of `L` overflows `Int32`.
/// - `QdldlError::ZeroPivot` if a zero pivot is encountered.
///
/// Example:
/// ```mbt check
/// test {
///   let a = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 0, 1], [2.0, 1.0, -1.0])
///   let f = @qdldl.LdlFactorization::new(a)
///   let b : FixedArray[Double] = [3.0, 0.0]
///   f.solve_in_place(b)
///   debug_inspect(b, content="<FixedArray: [1, 1]>")
/// }
/// ```
pub fn LdlFactorization::new(
  a : @csc.CscMatrix,
) -> LdlFactorization raise QdldlError {
  if a.m != a.n {
    raise NotSquare(a.m, a.n)
  }
  let n = a.n
  let work = FixedArray::make(n, 0)
  let lnz = FixedArray::make(n, 0)
  let tree = FixedArray::make(n, 0)
  let sum_lnz = etree(n, a.p, a.i, work, lnz, tree)
  if sum_lnz == -1 {
    raise NotUpperTriangular
  }
  if sum_lnz == -2 {
    raise TooManyNonzeros
  }
  let f : LdlFactorization = {
    n,
    etree: tree,
    lnz,
    lp: FixedArray::make(n + 1, 0),
    li: FixedArray::make(sum_lnz, 0),
    lx: FixedArray::make(sum_lnz, 0.0),
    d: FixedArray::make(n, 0.0),
    dinv: FixedArray::make(n, 0.0),
    ap: a.p.copy(),
    ai: a.i.copy(),
    bwork: FixedArray::make(n, false),
    iwork: FixedArray::make(3 * n, 0),
    fwork: FixedArray::make(n, 0.0),
    positive: 0,
  }
  f.refactor_values(a.x)
  f
}

///|
/// Recomputes the numeric LDL' factors for new values on the same sparsity
/// pattern as the initial factorisation.
///
/// Parameters:
/// - `a`: upper-triangular CSC matrix with identical dimensions, column
///   pointers `p`, and row indices `i`.
///
/// Errors:
/// - `QdldlError::PatternChanged` if dimensions, `p`, or `i` differ.
/// - `QdldlError::ZeroPivot` if a zero pivot is encountered.
pub fn LdlFactorization::refactor(
  self : LdlFactorization,
  a : @csc.CscMatrix,
) -> Unit raise QdldlError {
  if a.n != self.n || a.nnz() != self.ap[self.n] {
    raise PatternChanged
  }
  for k in 0..<=self.n {
    if a.p[k] != self.ap[k] {
      raise PatternChanged
    }
  }
  for k in 0..<a.nnz() {
    if a.i[k] != self.ai[k] {
      raise PatternChanged
    }
  }
  self.refactor_values(a.x)
}

///|
fn LdlFactorization::refactor_values(
  self : LdlFactorization,
  ax : FixedArray[Double],
) -> Unit raise QdldlError {
  if self.n == 0 {
    self.positive = 0
    return
  }
  let positive = factor(
    self.n,
    self.ap,
    self.ai,
    ax,
    self.lp,
    self.li,
    self.lx,
    self.d,
    self.dinv,
    self.lnz,
    self.etree,
    self.bwork,
    self.iwork,
    self.fwork,
  )
  if positive < 0 {
    raise ZeroPivot
  }
  self.positive = positive
}

///|
/// Number of positive pivots in D. For the quasi-definite KKT matrices OSQP
/// builds, this equals the number of primal variables.
pub fn LdlFactorization::positive_pivots(self : LdlFactorization) -> Int32 {
  self.positive
}

///|
/// Number of stored nonzeros below the diagonal of L.
pub fn LdlFactorization::nnz_l(self : LdlFactorization) -> Int32 {
  self.lp[self.n]
}

///|
/// Overwrites `x` (holding right-hand side `b`, length `n`) in place with the
/// solution to `A x = b`.
///
/// `x` must have at least `self.n` entries.
pub fn LdlFactorization::solve_in_place(
  self : LdlFactorization,
  x : FixedArray[Double],
) -> Unit {
  solve(self.n, self.lp, self.li, self.lx, self.dinv, x)
}
