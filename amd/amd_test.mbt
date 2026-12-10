///|
fn is_permutation(p : FixedArray[Int32], n : Int32) -> Bool {
  if p.length() != n {
    return false
  }
  let seen = FixedArray::make(n, false)
  for k in 0..<n {
    if p[k] < 0 || p[k] >= n || seen[p[k]] {
      return false
    }
    seen[p[k]] = true
  }
  true
}

///|
/// Upper triangle of the 5-point Laplacian on a k x k grid, as CSC arrays.
fn grid_upper(k : Int32) -> (Int32, FixedArray[Int32], FixedArray[Int32]) {
  let n = k * k
  let ap = FixedArray::make(n + 1, 0)
  let ai : Array[Int32] = []
  for v in 0..<n {
    // neighbours with smaller index, then the diagonal (rows sorted)
    if v >= k {
      ai.push(v - k)
    }
    if v % k > 0 {
      ai.push(v - 1)
    }
    ai.push(v)
    ap[v + 1] = ai.length()
  }
  (n, ap, FixedArray::from_array(ai))
}

///|
/// Nonzeros of L when factorising the permuted pattern (symbolic only).
fn fill_in(
  n : Int32,
  ap : FixedArray[Int32],
  ai : FixedArray[Int32],
  perm : FixedArray[Int32],
) -> Int32 raise {
  let x = FixedArray::make(ap[n], 1.0)
  let a = @csc.CscMatrix::new(n, n, ap, ai, x)
  let c = a.symperm(@csc.invert_permutation(perm))
  let work = FixedArray::make(n, 0)
  let lnz = FixedArray::make(n, 0)
  let tree = FixedArray::make(n, 0)
  @qdldl.etree(n, c.p, c.i, work, lnz, tree)
}

///|
test "empty matrix gives an empty ordering" {
  inspect(@amd.order(0, [0], []).length(), content="0")
}

///|
test "invalid patterns are rejected" {
  let r1 = try {
    ignore(@amd.order(2, [0, 2, 1], [0, 1]))
    "ok"
  } catch {
    InvalidMatrix(_) => "InvalidMatrix"
  }
  inspect(r1, content="InvalidMatrix")
  let r2 = try {
    ignore(@amd.order(2, [0, 1, 2], [0, 5]))
    "ok"
  } catch {
    InvalidMatrix(_) => "InvalidMatrix"
  }
  inspect(r2, content="InvalidMatrix")
  let r3 = try {
    ignore(@amd.order(2, [1, 1, 2], [0, 1]))
    "ok"
  } catch {
    InvalidMatrix(_) => "InvalidMatrix"
  }
  inspect(r3, content="InvalidMatrix")
  inspect(@amd.valid(-1, 2, [0, 0, 0], []), content="-2")
}

///|
test "jumbled columns are sorted first, as in AMD_preprocess" {
  // Upper triangle of a 10x10 grid with every column's rows reversed (and
  // one duplicate): AMD orders the transpose of the cleaned pattern.
  let (n, ap, ai) = grid_upper(10)
  let jai : Array[Int32] = []
  let jap = FixedArray::make(n + 1, 0)
  for j in 0..<n {
    for p = ap[j + 1] - 1; p >= ap[j]; p = p - 1 {
      jai.push(ai[p])
    }
    if j == 3 {
      jai.push(ai[ap[j]])
    }
    jap[j + 1] = jai.length()
  }
  let jumbled = FixedArray::from_array(jai)
  inspect(@amd.valid(n, n, jap, jumbled), content="1")
  let lower = @csc.CscMatrix::new(n, n, ap, ai, FixedArray::make(ap[n], 1.0)).transpose()
  assert_eq(@amd.order(n, jap, jumbled), @amd.order(n, lower.p, lower.i))
}

///|
test "orderings reduce fill on grids, with and without aggressive absorption" {
  for k in [4, 9, 16] {
    let (n, ap, ai) = grid_upper(k)
    let natural = FixedArray::makei(n, i => i)
    let with_agg = @amd.order(n, ap, ai)
    let without = @amd.order(n, ap, ai, aggressive=false)
    assert_true(is_permutation(with_agg, n))
    assert_true(is_permutation(without, n))
    let f0 = fill_in(n, ap, ai, natural)
    assert_true(fill_in(n, ap, ai, with_agg) <= f0)
    assert_true(fill_in(n, ap, ai, without) <= f0)
  }
}

///|
test "dense threshold can be changed" {
  // an arrow matrix: one row couples to everything
  let n = 40
  let ap = FixedArray::make(n + 1, 0)
  let ai : Array[Int32] = []
  for j in 0..<n {
    if j == n - 1 {
      for r in 0..<n {
        ai.push(r)
      }
    } else {
      ai.push(j)
    }
    ap[j + 1] = ai.length()
  }
  let a = FixedArray::from_array(ai)
  let p1 = @amd.order(n, ap, a)
  let p2 = @amd.order(n, ap, a, dense=-1.0)
  assert_true(is_permutation(p1, n))
  assert_true(is_permutation(p2, n))
  // the hub is ordered last either way
  inspect(p1[n - 1], content="39")
  inspect(p2[n - 1], content="39")
}
