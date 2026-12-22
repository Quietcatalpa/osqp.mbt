// Compressed sparse column (CSC) matrices for osqp.mbt.
//
// The products, norms and scalings below are translated from OSQP v1.0.0
// (algebra/_common/csc_math.c and csc_utils.c, Apache-2.0, Copyright (c) 2019
// Bartolomeo Stellato, Goran Banjac, Paul Goulart, Stephen Boyd). The loop
// order of every floating-point operation is kept identical to the C code so
// that solver iterates can be compared bit for bit against OSQP. Modified:
// memory management, validation and the triplet/dense constructors are new.

///|
/// Errors raised when a matrix is built from inconsistent data.
#derive(Debug, Eq)
pub(all) suberror CscError {
  /// The column pointer array is not `0 = p[0] <= p[1] <= ... <= p[n] = nnz`.
  BadColumnPointers(String)
  /// A row index lies outside `0..<m`, or a column has repeated rows.
  BadRowIndex(String)
  /// Arrays that must have equal length do not.
  LengthMismatch(String)
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for CscError with fn output(self, logger) {
  match self {
    BadColumnPointers(message)
    | BadRowIndex(message)
    | LengthMismatch(message) => logger.write_string(message)
  }
}

///|
/// An `m x n` matrix in compressed sparse column (CSC) form.
///
/// The entries of column `j` are `x[p[j]..<p[j+1]]` at row indices
/// `i[p[j]..<p[j+1]]`.
///
/// `new` and `unchecked` share the supplied arrays with the caller.
/// Treat `p` and `i` as a fixed sparsity pattern. In-place value operations
/// write to the shared `x` array. Use `copy()` for independent storage.
/// Operations assume consistent CSC storage and correctly sized buffers.
pub struct CscMatrix {
  /// Number of rows.
  m : Int32
  /// Number of columns.
  n : Int32
  /// Column pointer array of length `n + 1` with `p[0] = 0` and `p[n] = nnz`.
  p : FixedArray[Int32]
  /// Row index array of length `nnz`.
  i : FixedArray[Int32]
  /// Nonzero value array of length `nnz`.
  x : FixedArray[Double]
}

///|
/// Validates and wraps existing CSC arrays `p`, `i` and `x` without copying.
///
/// Parameters:
/// - `m`, `n`: nonnegative row and column counts.
/// - `p`: column pointers of length `n + 1` with `0 = p[0] <= ... <= p[n]`.
/// - `i`: row indices of length `p[n]`, each in `0..<m` and unique per column.
/// - `x`: values of length `p[n]`.
///
/// Unsorted row indices are accepted and retain their input order.
/// For use as solver `P`, supply the upper triangle with increasing row indices.
///
/// Errors:
/// - `CscError::LengthMismatch` for negative dimensions or mismatched array lengths.
/// - `CscError::BadColumnPointers` if `p[0] != 0` or `p` decreases.
/// - `CscError::BadRowIndex` if a row index is out of `0..<m` or repeated in a column.
///
/// Example:
/// ```mbt check
/// test {
///   let m = @csc.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [4.0, 2.0])
///   inspect(m.nnz(), content="2")
/// }
/// ```
pub fn CscMatrix::new(
  m : Int32,
  n : Int32,
  p : FixedArray[Int32],
  i : FixedArray[Int32],
  x : FixedArray[Double],
) -> CscMatrix raise CscError {
  if m < 0 || n < 0 {
    raise LengthMismatch("negative dimension \{m} x \{n}")
  }
  if p.length() != n + 1 {
    raise LengthMismatch(
      "p has length \{p.length()}, expected n + 1 = \{n + 1}",
    )
  }
  if p[0] != 0 {
    raise BadColumnPointers("p[0] = \{p[0]}, expected 0")
  }
  for j in 0..<n {
    if p[j + 1] < p[j] {
      raise BadColumnPointers("p[\{j + 1}] = \{p[j + 1]} < p[\{j}] = \{p[j]}")
    }
  }
  let nnz = p[n]
  if i.length() != nnz || x.length() != nnz {
    raise LengthMismatch(
      "p[n] = \{nnz} but i has \{i.length()} and x has \{x.length()} entries",
    )
  }
  let seen = FixedArray::make(m, -1)
  for j in 0..<n {
    for k in p[j]..<p[j + 1] {
      let r = i[k]
      if r < 0 || r >= m {
        raise BadRowIndex("row index \{r} in column \{j} is outside 0..<\{m}")
      }
      if seen[r] == j {
        raise BadRowIndex("row \{r} appears twice in column \{j}")
      }
      seen[r] = j
    }
  }
  { m, n, p, i, x, }
}

///|
/// Builds a canonical CSC matrix (row indices sorted within each column,
/// duplicate coordinates summed) from triplets `(rows[k], cols[k], vals[k])`.
///
/// Parameters:
/// - `m`, `n`: nonnegative matrix dimensions.
/// - `rows`, `cols`, `vals`: equal-length coordinate arrays.
///
/// Supply only upper-triangular entries for solver `P`, or take the upper
/// triangle of the result with `triu()`.
///
/// Errors:
/// - `CscError::LengthMismatch` if `rows`, `cols` and `vals` differ in length.
/// - `CscError::BadRowIndex` if any coordinate lies outside `0..<m` x `0..<n`.
///
/// Example:
/// ```mbt check
/// test {
///   let a = @csc.CscMatrix::from_triplets(2, 2, [0, 0, 1], [0, 0, 1], [
///     1.0, 3.0, 2.0,
///   ])
///   debug_inspect(a.to_dense(), content="[[4, 0], [0, 2]]")
/// }
/// ```
pub fn CscMatrix::from_triplets(
  m : Int32,
  n : Int32,
  rows : Array[Int32],
  cols : Array[Int32],
  vals : Array[Double],
) -> CscMatrix raise CscError {
  let nz = rows.length()
  if cols.length() != nz || vals.length() != nz {
    raise LengthMismatch(
      "\{nz} rows, \{cols.length()} cols and \{vals.length()} values",
    )
  }
  let order = Array::makei(nz, k => k)
  for k in 0..<nz {
    if rows[k] < 0 || rows[k] >= m || cols[k] < 0 || cols[k] >= n {
      raise BadRowIndex(
        "entry (\{rows[k]}, \{cols[k]}) is outside a \{m} x \{n} matrix",
      )
    }
  }
  order.sort_by((a, b) => {
    let c = cols[a].compare(cols[b])
    if c != 0 {
      c
    } else {
      rows[a].compare(rows[b])
    }
  })
  let p = FixedArray::make(n + 1, 0)
  let ri : Array[Int32] = []
  let rx : Array[Double] = []
  let mut last_row = -1
  let mut last_col = -1
  for k in order {
    if rows[k] == last_row && cols[k] == last_col {
      rx[rx.length() - 1] = rx[rx.length() - 1] + vals[k]
    } else {
      ri.push(rows[k])
      rx.push(vals[k])
      p[cols[k] + 1] = p[cols[k] + 1] + 1
      last_row = rows[k]
      last_col = cols[k]
    }
  }
  for j in 0..<n {
    p[j + 1] = p[j + 1] + p[j]
  }
  { m, n, p, i: FixedArray::from_array(ri), x: FixedArray::from_array(rx), }
}

///|
/// Builds a canonical CSC matrix from dense row-major `rows`, storing all
/// entries that differ from `0.0`.
///
/// Parameters:
/// - `rows`: array of equal-length rows.
///
/// Use `triu()` on the result for solver `P` if the dense input includes
/// entries below the diagonal.
///
/// Errors:
/// - `CscError::LengthMismatch` if rows do not all have the same length.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]]).triu()
///   inspect(p.is_triu(), content="true")
///   inspect(p.nnz(), content="3")
/// }
/// ```
pub fn CscMatrix::from_dense(
  rows : Array[Array[Double]],
) -> CscMatrix raise CscError {
  let m = rows.length()
  let n = if m == 0 { 0 } else { rows[0].length() }
  let r : Array[Int32] = []
  let c : Array[Int32] = []
  let v : Array[Double] = []
  for a in 0..<m {
    if rows[a].length() != n {
      raise LengthMismatch(
        "row \{a} has \{rows[a].length()} entries, expected \{n}",
      )
    }
    for b in 0..<n {
      if rows[a][b] != 0.0 {
        r.push(a)
        c.push(b)
        v.push(rows[a][b])
      }
    }
  }
  CscMatrix::from_triplets(m, n, r, c, v)
}

///|
/// An `m x n` matrix with no stored entries.
/// Both dimensions must be nonnegative.
pub fn CscMatrix::zeros(m : Int32, n : Int32) -> CscMatrix {
  { m, n, p: FixedArray::make(n + 1, 0), i: [], x: [], }
}

///|
/// The `n x n` identity scaled by `value` (all diagonal entries stored).
/// The dimension `n` must be nonnegative.
pub fn CscMatrix::diag(n : Int32, value : Double) -> CscMatrix {
  {
    m: n,
    n,
    p: FixedArray::makei(n + 1, k => k),
    i: FixedArray::makei(n, k => k),
    x: FixedArray::make(n, value),
  }
}

///|
/// Number of stored entries.
pub fn CscMatrix::nnz(self : CscMatrix) -> Int32 {
  self.p[self.n]
}

///|
/// An independent copy (pattern and values).
pub fn CscMatrix::copy(self : CscMatrix) -> CscMatrix {
  {
    m: self.m,
    n: self.n,
    p: self.p.copy(),
    i: self.i.copy(),
    x: self.x.copy(),
  }
}

///|
/// Dense row-major copy, for tests and small examples.
pub fn CscMatrix::to_dense(self : CscMatrix) -> Array[Array[Double]] {
  let out = Array::makei(self.m, _ => Array::make(self.n, 0.0))
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      out[self.i[k]][j] = out[self.i[k]][j] + self.x[k]
    }
  }
  out
}

///|
/// The transpose, with rows sorted inside every column.
pub fn CscMatrix::transpose(self : CscMatrix) -> CscMatrix {
  let count = FixedArray::make(self.m, 0)
  for k in 0..<self.nnz() {
    count[self.i[k]] = count[self.i[k]] + 1
  }
  let p = FixedArray::make(self.m + 1, 0)
  let nz = cumsum(p, count, self.m)
  let ti = FixedArray::make(nz, 0)
  let tx = FixedArray::make(nz, 0.0)
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      let q = count[self.i[k]]
      count[self.i[k]] = q + 1
      ti[q] = j
      tx[q] = self.x[k]
    }
  }
  { m: self.n, n: self.m, p, i: ti, x: tx, }
}

///|
/// Copies the entries on and above the diagonal, retaining the dimensions
/// and row order within each column.
pub fn CscMatrix::triu(self : CscMatrix) -> CscMatrix {
  let p = FixedArray::make(self.n + 1, 0)
  let ti : Array[Int32] = []
  let tx : Array[Double] = []
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      if self.i[k] <= j {
        ti.push(self.i[k])
        tx.push(self.x[k])
      }
    }
    p[j + 1] = ti.length()
  }
  {
    m: self.m,
    n: self.n,
    p,
    i: FixedArray::from_array(ti),
    x: FixedArray::from_array(tx),
  }
}

///|
/// True when no stored entry lies strictly below the diagonal.
pub fn CscMatrix::is_triu(self : CscMatrix) -> Bool {
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      if self.i[k] > j {
        return false
      }
    }
  }
  true
}

///|
/// Same dimensions, same pattern, and values within `tol` (OSQP `csc_is_eq`).
pub fn CscMatrix::is_eq(
  self : CscMatrix,
  other : CscMatrix,
  tol : Double,
) -> Bool {
  if self.n != other.n || self.m != other.m {
    return false
  }
  for j in 0..<self.n {
    if self.p[j + 1] != other.p[j + 1] {
      return false
    }
    for k in self.p[j]..<self.p[j + 1] {
      if self.i[k] != other.i[k] || (self.x[k] - other.x[k]).abs() > tol {
        return false
      }
    }
  }
  true
}

///|
/// Computes column pointers from counts (CSparse `cs_cumsum`). On return
/// `p[0..=n]` holds the running sums and `c[k]` is reset to `p[k]`.
/// For `n >= 0`, provide separate arrays with at least `n + 1` entries in
/// `p` and `n` entries in `c`. The nonnegative counts must sum to an
/// `Int32`-representable total.
pub fn cumsum(p : FixedArray[Int32], c : FixedArray[Int32], n : Int32) -> Int32 {
  let mut nz = 0
  for k in 0..<n {
    p[k] = nz
    nz = nz + c[k]
    c[k] = p[k]
  }
  p[n] = nz
  nz
}

///|
/// Inverts a permutation. `perm` must contain each index in
/// `0..<perm.length()` exactly once.
pub fn invert_permutation(perm : FixedArray[Int32]) -> FixedArray[Int32] {
  let pinv = FixedArray::make(perm.length(), 0)
  for k in 0..<perm.length() {
    pinv[perm[k]] = k
  }
  pinv
}

///|
/// `C = P A P'` for a symmetric matrix stored as its upper triangle, where
/// `pinv` maps old to new indices (OSQP `csc_symperm`). Entries below the
/// diagonal of `A` are ignored. When `a_to_c` is given, `a_to_c[k]` receives
/// the position in `C` of entry `k` of `A`.
/// The matrix must be square and `pinv` a permutation of `0..<n`. Supply
/// a separate buffer of at least `nnz()` entries for `a_to_c` if used.
pub fn CscMatrix::symperm(
  self : CscMatrix,
  pinv : FixedArray[Int32],
  a_to_c? : FixedArray[Int32],
) -> CscMatrix {
  let n = self.n
  let w = FixedArray::make(n, 0)
  for j in 0..<n {
    let j2 = pinv[j]
    for k in self.p[j]..<self.p[j + 1] {
      let r = self.i[k]
      if r > j {
        continue
      }
      let i2 = pinv[r]
      let col = if i2 > j2 { i2 } else { j2 }
      w[col] = w[col] + 1
    }
  }
  let cp = FixedArray::make(n + 1, 0)
  let nz = cumsum(cp, w, n)
  let ci = FixedArray::make(nz, 0)
  let cx = FixedArray::make(nz, 0.0)
  for j in 0..<n {
    let j2 = pinv[j]
    for k in self.p[j]..<self.p[j + 1] {
      let r = self.i[k]
      if r > j {
        continue
      }
      let i2 = pinv[r]
      let col = if i2 > j2 { i2 } else { j2 }
      let q = w[col]
      w[col] = q + 1
      ci[q] = if i2 < j2 { i2 } else { j2 }
      cx[q] = self.x[k]
      if a_to_c is Some(map) {
        map[k] = q
      }
    }
  }
  { m: n, n, p: cp, i: ci, x: cx, }
}

///|
/// Returns the vertical concatenation `[self; other]` of two matrices with equal
/// column counts.
///
/// Errors:
/// - `CscError::LengthMismatch` if `self.n != other.n`.
///
/// Example:
/// ```mbt check
/// test {
///   let a = @csc.CscMatrix::diag(2, 1.0)
///   let b = @csc.CscMatrix::from_dense([[2.0, 3.0]])
///   let stacked = a.vstack(b)
///   inspect("\{stacked.m}x\{stacked.n}", content="3x2")
/// }
/// ```
pub fn CscMatrix::vstack(
  self : CscMatrix,
  other : CscMatrix,
) -> CscMatrix raise CscError {
  if self.n != other.n {
    raise LengthMismatch("cannot stack \{self.n} and \{other.n} columns")
  }
  let n = self.n
  let p = FixedArray::make(n + 1, 0)
  let nz = self.nnz() + other.nnz()
  let ci = FixedArray::make(nz, 0)
  let cx = FixedArray::make(nz, 0.0)
  let mut q = 0
  for j in 0..<n {
    for k in self.p[j]..<self.p[j + 1] {
      ci[q] = self.i[k]
      cx[q] = self.x[k]
      q = q + 1
    }
    for k in other.p[j]..<other.p[j + 1] {
      ci[q] = other.i[k] + self.m
      cx[q] = other.x[k]
      q = q + 1
    }
    p[j + 1] = q
  }
  { m: self.m + other.m, n, p, i: ci, x: cx, }
}

///|
/// The rows `r` with `keep[r]` set, in their original order
/// (OSQP `csc_submatrix_byrows`).
/// The row mask must have at least `m` entries.
pub fn CscMatrix::submatrix_by_rows(
  self : CscMatrix,
  keep : FixedArray[Bool],
) -> CscMatrix {
  let new_index = FixedArray::make(self.m, -1)
  let mut rows = 0
  for r in 0..<self.m {
    if keep[r] {
      new_index[r] = rows
      rows = rows + 1
    }
  }
  let p = FixedArray::make(self.n + 1, 0)
  let ci : Array[Int32] = []
  let cx : Array[Double] = []
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      if new_index[self.i[k]] >= 0 {
        ci.push(new_index[self.i[k]])
        cx.push(self.x[k])
      }
    }
    p[j + 1] = ci.length()
  }
  {
    m: rows,
    n: self.n,
    p,
    i: FixedArray::from_array(ci),
    x: FixedArray::from_array(cx),
  }
}

///|
/// Multiplies every stored value by `sc` (OSQP `csc_scale`).
pub fn CscMatrix::scale(self : CscMatrix, sc : Double) -> Unit {
  for k in 0..<self.nnz() {
    self.x[k] = self.x[k] * sc
  }
}

///|
/// `A <- diag(d) A` (OSQP `csc_lmult_diag`).
/// Supply at least `m` entries in `d`, separate from the matrix values.
pub fn CscMatrix::lmult_diag(self : CscMatrix, d : FixedArray[Double]) -> Unit {
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      self.x[k] = self.x[k] * d[self.i[k]]
    }
  }
}

///|
/// `A <- A diag(d)` (OSQP `csc_rmult_diag`).
/// Supply at least `n` entries in `d`, separate from the matrix values.
pub fn CscMatrix::rmult_diag(self : CscMatrix, d : FixedArray[Double]) -> Unit {
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      self.x[k] = self.x[k] * d[j]
    }
  }
}

///|
/// Overwrites stored values (OSQP `csc_update_values`). With `idx`, it
/// writes `values[k]` to `x[idx[k]]` in index order, including repeats.
/// Supply at least `idx.length()` values and indices in `0..<nnz()`.
/// Without `idx`, it overwrites the prefix of length `values.length()`,
/// which must be at most `nnz()`. The caller must check these bounds.
pub fn CscMatrix::update_values(
  self : CscMatrix,
  values : FixedArray[Double],
  idx? : FixedArray[Int32],
) -> Unit {
  match idx {
    Some(positions) =>
      for k in 0..<positions.length() {
        self.x[positions[k]] = values[k]
      }
    None =>
      for k in 0..<values.length() {
        self.x[k] = values[k]
      }
  }
}

///|
/// `d[j] = sum_i A[i,j]^2 * w[i]`, the diagonal of `A' diag(w) A`
/// (OSQP `csc_AtDA_extract_diag`).
/// Supply at least `m` entries in `w` and `n` in `d`. The output buffer
/// `d` must be separate from `w` and the matrix values.
pub fn CscMatrix::at_d_a_diag(
  self : CscMatrix,
  w : FixedArray[Double],
  d : FixedArray[Double],
) -> Unit {
  for j in 0..<self.n {
    d[j] = 0.0
    for k in self.p[j]..<self.p[j + 1] {
      d[j] = d[j] + self.x[k] * self.x[k] * w[self.i[k]]
    }
  }
}

///|
/// Stored diagonal entries (zero where none is stored) (OSQP `csc_extract_diag`).
/// Supply a separate output buffer `d` with at least `n` entries.
pub fn CscMatrix::extract_diag(
  self : CscMatrix,
  d : FixedArray[Double],
) -> Unit {
  for j in 0..<self.n {
    d[j] = 0.0
    for k in self.p[j]..<self.p[j + 1] {
      if self.i[k] == j {
        d[j] = self.x[k]
      }
    }
  }
}

///|
/// `a > b ? a : b`, exactly as OSQP's `c_max` macro (argument order matters
/// only for NaN and signed zeros, kept for bit-for-bit agreement).
fn c_max(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
fn scale_vector(y : FixedArray[Double], len : Int32, beta : Double) -> Unit {
  if beta == 0.0 {
    for k in 0..<len {
      y[k] = 0.0
    }
  } else if beta == 1.0 {
    ()
  } else if beta == -1.0 {
    for k in 0..<len {
      y[k] = -y[k]
    }
  } else {
    for k in 0..<len {
      y[k] = y[k] * beta
    }
  }
}

///|
/// `y <- alpha A x + beta y` (OSQP `csc_Axpy`).
/// Supply at least `n` entries in `x` and `m` in `y`. The output buffer
/// `y` must be separate from `x` and the matrix values.
pub fn CscMatrix::axpy(
  self : CscMatrix,
  x : FixedArray[Double],
  y : FixedArray[Double],
  alpha : Double,
  beta : Double,
) -> Unit {
  scale_vector(y, self.m, beta)
  if self.nnz() == 0 || alpha == 0.0 {
    return
  }
  if alpha == -1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[self.i[k]] = y[self.i[k]] - self.x[k] * x[j]
      }
    }
  } else if alpha == 1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[self.i[k]] = y[self.i[k]] + self.x[k] * x[j]
      }
    }
  } else {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[self.i[k]] = y[self.i[k]] + alpha * self.x[k] * x[j]
      }
    }
  }
}

///|
/// `y <- alpha A' x + beta y` (OSQP `csc_Atxpy`).
/// Supply at least `m` entries in `x` and `n` in `y`. The output buffer
/// `y` must be separate from `x` and the matrix values.
pub fn CscMatrix::atxpy(
  self : CscMatrix,
  x : FixedArray[Double],
  y : FixedArray[Double],
  alpha : Double,
  beta : Double,
) -> Unit {
  scale_vector(y, self.n, beta)
  if self.nnz() == 0 || alpha == 0.0 {
    return
  }
  if alpha == -1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[j] = y[j] - self.x[k] * x[self.i[k]]
      }
    }
  } else if alpha == 1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[j] = y[j] + self.x[k] * x[self.i[k]]
      }
    }
  } else {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        y[j] = y[j] + alpha * self.x[k] * x[self.i[k]]
      }
    }
  }
}

///|
/// `y <- alpha A x + beta y` for a symmetric `A` of which only the upper
/// triangle is stored (OSQP `csc_Axpy_sym_triu`).
/// The matrix must be square. Supply at least `n` entries in both vectors,
/// with `y` separate from `x` and the matrix values.
pub fn CscMatrix::axpy_sym_triu(
  self : CscMatrix,
  x : FixedArray[Double],
  y : FixedArray[Double],
  alpha : Double,
  beta : Double,
) -> Unit {
  scale_vector(y, self.m, beta)
  if self.nnz() == 0 || alpha == 0.0 {
    return
  }
  if alpha == -1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        let r = self.i[k]
        y[r] = y[r] - self.x[k] * x[j]
        if r != j {
          y[j] = y[j] - self.x[k] * x[r]
        }
      }
    }
  } else if alpha == 1.0 {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        let r = self.i[k]
        y[r] = y[r] + self.x[k] * x[j]
        if r != j {
          y[j] = y[j] + self.x[k] * x[r]
        }
      }
    }
  } else {
    for j in 0..<self.n {
      for k in self.p[j]..<self.p[j + 1] {
        let r = self.i[k]
        y[r] = y[r] + alpha * self.x[k] * x[j]
        if r != j {
          y[j] = y[j] + alpha * self.x[k] * x[r]
        }
      }
    }
  }
}

///|
/// Largest absolute value in each column (OSQP `csc_col_norm_inf`).
/// Supply a separate output buffer `e` with at least `n` entries.
pub fn CscMatrix::col_norm_inf(
  self : CscMatrix,
  e : FixedArray[Double],
) -> Unit {
  for j in 0..<self.n {
    e[j] = 0.0
  }
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      e[j] = c_max(self.x[k].abs(), e[j])
    }
  }
}

///|
/// Largest absolute value in each row (OSQP `csc_row_norm_inf`).
/// Supply a separate output buffer `e` with at least `m` entries.
pub fn CscMatrix::row_norm_inf(
  self : CscMatrix,
  e : FixedArray[Double],
) -> Unit {
  for r in 0..<self.m {
    e[r] = 0.0
  }
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      let r = self.i[k]
      e[r] = c_max(self.x[k].abs(), e[r])
    }
  }
}

///|
/// Row infinity norms of a symmetric matrix stored as its upper triangle
/// (OSQP `csc_row_norm_inf_sym_triu`).
/// The matrix must be square. Supply a separate output buffer `e` with at
/// least `n` entries.
pub fn CscMatrix::row_norm_inf_sym_triu(
  self : CscMatrix,
  e : FixedArray[Double],
) -> Unit {
  for r in 0..<self.m {
    e[r] = 0.0
  }
  for j in 0..<self.n {
    for k in self.p[j]..<self.p[j + 1] {
      let r = self.i[k]
      let a = self.x[k].abs()
      e[j] = c_max(a, e[j])
      if r != j {
        e[r] = c_max(a, e[r])
      }
    }
  }
}

///|
/// Wraps raw CSC arrays by reference without validation.
/// The caller must ensure nonnegative dimensions, `n + 1` column pointers
/// starting at zero in nondecreasing order, and `p[n]` entries in both
/// `i` and `x`. Every row index must be in `0..<m` and unique within
/// its column. Invalid storage may cause out-of-bounds access in later calls.
pub fn CscMatrix::unchecked(
  m : Int32,
  n : Int32,
  p : FixedArray[Int32],
  i : FixedArray[Int32],
  x : FixedArray[Double],
) -> CscMatrix {
  { m, n, p, i, x, }
}
