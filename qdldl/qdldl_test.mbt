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
  let r = try {
    f.refactor(c)
    "refactored"
  } catch {
    PatternChanged => "PatternChanged"
    _ => "other"
  }
  inspect(r, content="PatternChanged")
}
