///|
test "etree of a tridiagonal matrix is a path" {
  // upper triangle of tridiag(1, 4, 1), n = 4
  let ap : FixedArray[Int32] = [0, 1, 3, 5, 7]
  let ai : FixedArray[Int32] = [0, 0, 1, 1, 2, 2, 3]
  let work = FixedArray::make(4, 0)
  let lnz = FixedArray::make(4, 0)
  let tree = FixedArray::make(4, 0)
  inspect(@qdldl.etree(4, ap, ai, work, lnz, tree), content="3")
  debug_inspect(tree, content="<FixedArray: [1, 2, 3, -1]>")
  debug_inspect(lnz, content="<FixedArray: [1, 1, 1, 0]>")
}

///|
test "etree rejects lower-triangular entries and empty columns" {
  let work = FixedArray::make(2, 0)
  let lnz = FixedArray::make(2, 0)
  let tree = FixedArray::make(2, 0)
  // entry (1, 0) lies below the diagonal
  inspect(@qdldl.etree(2, [0, 2, 3], [0, 1, 1], work, lnz, tree), content="-1")
  // column 1 is empty
  inspect(@qdldl.etree(2, [0, 1, 1], [0], work, lnz, tree), content="-1")
}

///|
test "zero pivot is reported" {
  // [[0, 1], [1, 0]] has no LDL' factorisation without pivoting
  let a = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 0, 1], [0.0, 1.0, 0.0])
  let r = try {
    ignore(@qdldl.LdlFactorization::new(a))
    "factored"
  } catch {
    ZeroPivot => "ZeroPivot"
    _ => "other"
  }
  inspect(r, content="ZeroPivot")
}

///|
test "non-square and lower-triangular inputs are rejected" {
  let rect = @csc.CscMatrix::new(3, 2, [0, 1, 2], [0, 1], [1.0, 1.0])
  let r1 = try {
    ignore(@qdldl.LdlFactorization::new(rect))
    "factored"
  } catch {
    NotSquare(m, n) => "NotSquare(\{m}, \{n})"
    _ => "other"
  }
  inspect(r1, content="NotSquare(3, 2)")
  let full = @csc.CscMatrix::from_dense([[2.0, 1.0], [1.0, 2.0]])
  let r2 = try {
    ignore(@qdldl.LdlFactorization::new(full))
    "factored"
  } catch {
    NotUpperTriangular => "NotUpperTriangular"
    _ => "other"
  }
  inspect(r2, content="NotUpperTriangular")
}

///|
fn assert_refactor_error(
  f : @qdldl.LdlFactorization,
  a : @csc.CscMatrix,
  expected : @qdldl.QdldlError,
) -> Unit raise Error {
  let err : @qdldl.QdldlError? = try {
    f.refactor(a)
    None
  } catch {
    e => Some(e)
  }
  assert_eq(err, Some(expected))
}

///|
test "refactor reuses the symbolic analysis" {
  // KKT-like quasi-definite matrix [[2, 1], [1, -1]]
  let a = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 0, 1], [2.0, 1.0, -1.0])
  let f = @qdldl.LdlFactorization::new(a)
  inspect(f.positive_pivots(), content="1")
  let x : FixedArray[Double] = [3.0, 0.0]
  f.solve_in_place(x)
  // 2x + y = 3, x - y = 0
  debug_inspect(x, content="<FixedArray: [1, 1]>")
  let b = a.copy()
  b.update_values([4.0, 2.0, -2.0])
  f.refactor(b)
  let y : FixedArray[Double] = [6.0, 0.0]
  f.solve_in_place(y)
  debug_inspect(y, content="<FixedArray: [1, 1]>")
  let c = @csc.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [1.0, 1.0])
  assert_refactor_error(f, c, PatternChanged)
}

///|
test "empty matrix, nnz_l, zero pivot at k > 0, and shared tree path" {
  inspect(@qdldl.etree(0, [0], [], [], [], []), content="0")
  let empty = @qdldl.LdlFactorization::new(@csc.CscMatrix::zeros(0, 0))
  inspect(empty.positive_pivots(), content="0")
  inspect(empty.nnz_l(), content="0")
  let empty_x : FixedArray[Double] = []
  empty.solve_in_place(empty_x)

  let empty_col = @csc.CscMatrix::new(2, 2, [0, 1, 1], [0], [1.0])
  let r_empty_col = try {
    ignore(@qdldl.LdlFactorization::new(empty_col))
    "factored"
  } catch {
    NotUpperTriangular => "NotUpperTriangular"
    _ => "other"
  }
  inspect(r_empty_col, content="NotUpperTriangular")

  // Singular 2x2: d[0] = 1, d[1] = 0
  let singular = @csc.CscMatrix::new(2, 2, [0, 1, 3], [0, 0, 1], [1.0, 1.0, 1.0])
  let r_zero_k = try {
    ignore(@qdldl.LdlFactorization::new(singular))
    "factored"
  } catch {
    ZeroPivot => "ZeroPivot"
    _ => "other"
  }
  inspect(r_zero_k, content="ZeroPivot")

  // 4x4 SPD where column 3 entries (0, 1) merge at common ancestor 2.
  let shared = @csc.CscMatrix::new(
    4,
    4,
    [0, 1, 2, 5, 8],
    [0, 1, 0, 1, 2, 0, 1, 3],
    [4.0, 4.0, 1.0, 1.0, 4.0, 1.0, 1.0, 4.0],
  )
  let f = @qdldl.LdlFactorization::new(shared)
  inspect(f.positive_pivots(), content="4")
  inspect(f.nnz_l(), content="5")
}

///|
test "refactor detects all pattern changes and zero pivots" {
  let a = @csc.CscMatrix::new(3, 3, [0, 1, 2, 4], [0, 1, 0, 2], [
    2.0, 2.0, 1.0, 2.0,
  ])
  let f = @qdldl.LdlFactorization::new(a)
  assert_refactor_error(f, @csc.CscMatrix::diag(2, 1.0), PatternChanged)
  let b_p = @csc.CscMatrix::new(3, 3, [0, 1, 3, 4], [0, 0, 1, 2], [
    2.0, 1.0, 2.0, 2.0,
  ])
  assert_refactor_error(f, b_p, PatternChanged)
  let b_i = @csc.CscMatrix::new(3, 3, [0, 1, 2, 4], [0, 1, 1, 2], [
    2.0, 2.0, 1.0, 2.0,
  ])
  assert_refactor_error(f, b_i, PatternChanged)
  let b_zero = @csc.CscMatrix::new(3, 3, [0, 1, 2, 4], [0, 1, 0, 2], [
    0.0, 2.0, 1.0, 2.0,
  ])
  assert_refactor_error(f, b_zero, ZeroPivot)
}

///|
test "errors print their reason" {
  let message = (f : () -> Unit raise) => {
    try {
      f()
      "no error"
    } catch {
      e => "\{e}"
    }
  }
  let singular = @csc.CscMatrix::new(1, 1, [0, 1], [0], [0.0])
  inspect(
    message(() => ignore(@qdldl.LdlFactorization::new(singular))),
    content="zero pivot: no LDL' factorisation exists for this ordering",
  )
  let wide = @csc.CscMatrix::from_dense([[1.0, 2.0]])
  inspect(
    message(() => ignore(@qdldl.LdlFactorization::new(wide))),
    content="expected a square matrix, got 1 x 2",
  )
}
