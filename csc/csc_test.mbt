///|
/// Deterministic pseudo-random numbers for building test matrices.
priv struct Lcg {
  mut state : UInt64
}

///|
fn Lcg::next(self : Lcg) -> Double {
  self.state = self.state * 6364136223846793005UL + 1442695040888963407UL
  (self.state >> 11).to_double() / 9007199254740992.0
}

///|
fn random_matrix(
  rng : Lcg,
  m : Int32,
  n : Int32,
  density : Double,
) -> Array[Array[Double]] {
  Array::makei(m, _ => {
    Array::makei(n, _ => {
      if rng.next() < density {
        (rng.next() * 4.0 - 2.0).round() / 2.0 + 0.25
      } else {
        0.0
      }
    })
  })
}

///|
fn dense_mul(a : Array[Array[Double]], x : FixedArray[Double]) -> Array[Double] {
  a.map(row => {
    let mut s = 0.0
    for j in 0..<row.length() {
      s = s + row[j] * x[j]
    }
    s
  })
}

///|
fn close(a : Double, b : Double) -> Bool {
  (a - b).abs() <= 1.0e-12 * (1.0 + a.abs() + b.abs())
}

///|
test "constructor rejects inconsistent arrays" {
  let bad_ptr = try {
    ignore(@csc.CscMatrix::new(2, 2, [0, 2, 1], [0, 1], [1.0, 2.0]))
    "accepted"
  } catch {
    BadColumnPointers(_) => "BadColumnPointers"
    _ => "other"
  }
  inspect(bad_ptr, content="BadColumnPointers")
  let bad_row = try {
    ignore(@csc.CscMatrix::new(2, 1, [0, 1], [2], [1.0]))
    "accepted"
  } catch {
    BadRowIndex(_) => "BadRowIndex"
    _ => "other"
  }
  inspect(bad_row, content="BadRowIndex")
  let repeated = try {
    ignore(@csc.CscMatrix::new(2, 1, [0, 2], [1, 1], [1.0, 2.0]))
    "accepted"
  } catch {
    BadRowIndex(_) => "BadRowIndex"
    _ => "other"
  }
  inspect(repeated, content="BadRowIndex")
  let short = try {
    ignore(@csc.CscMatrix::new(2, 2, [0, 1], [0], [1.0]))
    "accepted"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(short, content="LengthMismatch")
}

///|
test "from_triplets sorts rows and sums duplicates" {
  let a = @csc.CscMatrix::from_triplets(3, 2, [2, 0, 2, 1], [0, 0, 0, 1], [
    1.0, 4.0, 2.5, -1.0,
  ])
  debug_inspect(
    a.p,
    content=(
      #|<FixedArray: [0, 2, 3]>
    ),
  )
  debug_inspect(
    a.i,
    content=(
      #|<FixedArray: [0, 2, 1]>
    ),
  )
  debug_inspect(
    a.x,
    content=(
      #|<FixedArray: [4, 3.5, -1]>
    ),
  )
  inspect(a.nnz(), content="3")
}

///|
test "from_dense round trip and transpose" {
  let d = [[1.0, 0.0, 2.0], [0.0, 3.0, 0.0]]
  let a = @csc.CscMatrix::from_dense(d)
  debug_inspect(a.to_dense(), content="[[1, 0, 2], [0, 3, 0]]")
  let t = a.transpose()
  inspect("\{t.m}x\{t.n}", content="3x2")
  debug_inspect(t.to_dense(), content="[[1, 0], [0, 3], [2, 0]]")
  debug_inspect(t.transpose().to_dense(), content="[[1, 0, 2], [0, 3, 0]]")
}

///|
test "triu keeps the diagonal and above" {
  let a = @csc.CscMatrix::from_dense([
    [4.0, 1.0, 0.0],
    [1.0, 5.0, 2.0],
    [0.0, 2.0, 6.0],
  ])
  inspect(a.is_triu(), content="false")
  let u = a.triu()
  inspect(u.is_triu(), content="true")
  debug_inspect(u.to_dense(), content="[[4, 1, 0], [0, 5, 2], [0, 0, 6]]")
}

///|
test "axpy, atxpy and axpy_sym_triu agree with dense products" {
  let rng = { state: 42UL, }
  for trial in 0..<20 {
    let m = 1 + trial % 7
    let n = 1 + trial * 3 % 5
    let d = random_matrix(rng, m, n, 0.5)
    let a = @csc.CscMatrix::from_dense(d)
    let x = FixedArray::makei(n, _ => rng.next() - 0.5)
    let ax = dense_mul(d, x)
    for alpha in [1.0, -1.0, 0.5, 0.0] {
      for beta in [0.0, 1.0, -1.0, 2.0] {
        let y0 = FixedArray::makei(m, _ => rng.next())
        let y = y0.copy()
        a.axpy(x, y, alpha, beta)
        for r in 0..<m {
          assert_true(close(y[r], alpha * ax[r] + beta * y0[r]))
        }
      }
    }
    let t = a.transpose()
    let xt = FixedArray::makei(m, _ => rng.next() - 0.5)
    let atx = dense_mul(t.to_dense(), xt)
    let z = FixedArray::make(n, 1.0)
    a.atxpy(xt, z, 2.0, -1.0)
    for j in 0..<n {
      assert_true(close(z[j], 2.0 * atx[j] - 1.0))
    }
    // symmetric product from the upper triangle only
    let k = 1 + trial % 6
    let s = random_matrix(rng, k, k, 0.6)
    for r in 0..<k {
      for c in 0..<r {
        s[r][c] = s[c][r]
      }
    }
    let full = @csc.CscMatrix::from_dense(s)
    let upper = full.triu()
    let v = FixedArray::makei(k, _ => rng.next() - 0.5)
    let sv = dense_mul(s, v)
    for alpha in [1.0, -1.0, 3.0] {
      let w = FixedArray::make(k, 0.5)
      upper.axpy_sym_triu(v, w, alpha, 1.0)
      for r in 0..<k {
        assert_true(close(w[r], alpha * sv[r] + 0.5))
      }
    }
  }
}

///|
test "row and column infinity norms" {
  let a = @csc.CscMatrix::from_dense([[1.0, -7.0, 0.0], [-3.0, 2.0, 0.5]])
  let col = FixedArray::make(3, -1.0)
  a.col_norm_inf(col)
  debug_inspect(
    col,
    content=(
      #|<FixedArray: [3, 7, 0.5]>
    ),
  )
  let row = FixedArray::make(2, -1.0)
  a.row_norm_inf(row)
  debug_inspect(
    row,
    content=(
      #|<FixedArray: [7, 3]>
    ),
  )
  let s = @csc.CscMatrix::from_dense([
    [1.0, -9.0, 0.0],
    [0.0, 2.0, 4.0],
    [0.0, 0.0, -0.5],
  ])
  let e = FixedArray::make(3, 0.0)
  s.row_norm_inf_sym_triu(e)
  debug_inspect(
    e,
    content=(
      #|<FixedArray: [9, 9, 4]>
    ),
  )
}

///|
test "diagonal scalings and AtDA diagonal" {
  let a = @csc.CscMatrix::from_dense([[1.0, 2.0], [3.0, 0.0], [0.0, 4.0]])
  a.lmult_diag([2.0, 1.0, 0.5])
  debug_inspect(a.to_dense(), content="[[2, 4], [3, 0], [0, 2]]")
  a.rmult_diag([1.0, -1.0])
  debug_inspect(a.to_dense(), content="[[2, -4], [3, 0], [0, -2]]")
  a.scale(0.5)
  debug_inspect(a.to_dense(), content="[[1, -2], [1.5, 0], [0, -1]]")
  let d = FixedArray::make(2, 0.0)
  a.at_d_a_diag([1.0, 2.0, 3.0], d)
  debug_inspect(
    d,
    content=(
      #|<FixedArray: [5.5, 7]>
    ),
  )
  let diag = FixedArray::make(3, 9.0)
  @csc.CscMatrix::from_dense([[1.0, 2.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 5.0]]).extract_diag(
    diag,
  )
  debug_inspect(
    diag,
    content=(
      #|<FixedArray: [1, 0, 5]>
    ),
  )
}

///|
test "symperm matches the dense permuted matrix" {
  let rng = { state: 7UL, }
  for trial in 0..<10 {
    let n = 2 + trial
    let s = random_matrix(rng, n, n, 0.4)
    for r in 0..<n {
      s[r][r] = s[r][r] + 1.0
      for c in 0..<r {
        s[r][c] = s[c][r]
      }
    }
    let upper = @csc.CscMatrix::from_dense(s).triu()
    // a permutation built from the random stream
    let perm = FixedArray::makei(n, k => k)
    for k in 0..<n {
      let j = k + (rng.next() * (n - k).to_double()).to_int()
      perm.swap(k, j)
    }
    let pinv = @csc.invert_permutation(perm)
    let map = FixedArray::make(upper.nnz(), -1)
    let c = upper.symperm(pinv, a_to_c=map)
    inspect(c.is_triu(), content="true")
    // C[pinv[i], pinv[j]] == S[i, j]
    let cd = c.to_dense()
    for r in 0..<n {
      for col in r..<n {
        let a = pinv[r]
        let b = pinv[col]
        let got = if a <= b { cd[a][b] } else { cd[b][a] }
        assert_eq(got, s[r][col])
      }
    }
    for k in 0..<upper.nnz() {
      assert_eq(c.x[map[k]], upper.x[k])
    }
  }
}

///|
test "vstack, submatrix and is_eq" {
  let a = @csc.CscMatrix::from_dense([[1.0, 0.0], [0.0, 2.0]])
  let b = @csc.CscMatrix::from_dense([[3.0, 4.0]])
  let s = a.vstack(b)
  debug_inspect(s.to_dense(), content="[[1, 0], [0, 2], [3, 4]]")
  let sub = s.submatrix_by_rows([true, false, true])
  debug_inspect(sub.to_dense(), content="[[1, 0], [3, 4]]")
  inspect(s.is_eq(s.copy(), 0.0), content="true")
  let t = s.copy()
  t.update_values([10.0], idx=[0])
  inspect(s.is_eq(t, 1.0), content="false")
  inspect(s.is_eq(t, 9.0), content="true")
  let i3 = @csc.CscMatrix::diag(3, 2.0)
  debug_inspect(i3.to_dense(), content="[[2, 0, 0], [0, 2, 0], [0, 0, 2]]")
  inspect(@csc.CscMatrix::zeros(2, 3).nnz(), content="0")
}

///|
test "constructors reject negative dimensions, bad pointers and bad triplets" {
  let neg_dim = try {
    ignore(@csc.CscMatrix::new(-1, 1, [0, 0], [], []))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(neg_dim, content="LengthMismatch")
  let bad_p0 = try {
    ignore(@csc.CscMatrix::new(1, 1, [1, 1], [], []))
    "ok"
  } catch {
    BadColumnPointers(_) => "BadColumnPointers"
    _ => "other"
  }
  inspect(bad_p0, content="BadColumnPointers")
  let bad_i_len = try {
    ignore(@csc.CscMatrix::new(2, 1, [0, 1], [], [1.0]))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(bad_i_len, content="LengthMismatch")
  let bad_x_len = try {
    ignore(@csc.CscMatrix::new(2, 1, [0, 1], [0], []))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(bad_x_len, content="LengthMismatch")
  let neg_row = try {
    ignore(@csc.CscMatrix::new(2, 1, [0, 1], [-1], [1.0]))
    "ok"
  } catch {
    BadRowIndex(_) => "BadRowIndex"
    _ => "other"
  }
  inspect(neg_row, content="BadRowIndex")
  let triplet_len = try {
    ignore(@csc.CscMatrix::from_triplets(2, 2, [0], [0, 1], [1.0]))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(triplet_len, content="LengthMismatch")
  let triplet_oob = try {
    ignore(@csc.CscMatrix::from_triplets(2, 2, [0], [2], [1.0]))
    "ok"
  } catch {
    BadRowIndex(_) => "BadRowIndex"
    _ => "other"
  }
  inspect(triplet_oob, content="BadRowIndex")
  let dense_ragged = try {
    ignore(@csc.CscMatrix::from_dense([[1.0, 2.0], [3.0]]))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(dense_ragged, content="LengthMismatch")
  let vstack_mismatch = try {
    ignore(@csc.CscMatrix::zeros(1, 2).vstack(@csc.CscMatrix::zeros(1, 3)))
    "ok"
  } catch {
    LengthMismatch(_) => "LengthMismatch"
    _ => "other"
  }
  inspect(vstack_mismatch, content="LengthMismatch")
}

///|
test "empty matrices, equality mismatches, submatrix and update_values" {
  let empty = @csc.CscMatrix::new(0, 0, [0], [], [])
  inspect(empty.nnz(), content="0")
  inspect(@csc.CscMatrix::from_dense([]).n, content="0")
  inspect(@csc.CscMatrix::diag(0, 1.0).nnz(), content="0")
  let z = @csc.CscMatrix::zeros(2, 3)
  let zt = z.transpose()
  inspect("\{zt.m}x\{zt.n}:\{zt.nnz()}", content="3x2:0")
  let y : FixedArray[Double] = [1.0, 2.0]
  z.axpy([1.0, 2.0, 3.0], y, 1.0, 1.0)
  debug_inspect(y, content="<FixedArray: [1, 2]>")
  let yt : FixedArray[Double] = [3.0, 4.0, 5.0]
  z.atxpy([1.0, 2.0], yt, 1.0, 1.0)
  debug_inspect(yt, content="<FixedArray: [3, 4, 5]>")
  let z2 = @csc.CscMatrix::zeros(2, 2)
  let ys : FixedArray[Double] = [2.0, 3.0]
  z2.axpy_sym_triu([1.0, 1.0], ys, 1.0, 1.0)
  debug_inspect(ys, content="<FixedArray: [2, 3]>")
  let a = @csc.CscMatrix::from_dense([[1.0, 0.0], [0.0, 2.0]])
  assert_false(a.is_eq(@csc.CscMatrix::from_dense([[1.0, 0.0]]), 0.0))
  assert_false(
    a.is_eq(@csc.CscMatrix::from_dense([[1.0, 1.0], [0.0, 2.0]]), 0.0),
  )
  assert_false(
    a.is_eq(@csc.CscMatrix::from_dense([[0.0, 0.0], [1.0, 2.0]]), 0.0),
  )
  let sub_empty = a.submatrix_by_rows([false, false])
  inspect("\{sub_empty.m}x\{sub_empty.n}", content="0x2")
  let u = a.copy()
  u.update_values([5.0, 6.0])
  debug_inspect(u.to_dense(), content="[[5, 0], [0, 6]]")
}

///|
test "symperm skips lower triangle and atxpy handles special alpha values" {
  let full = @csc.CscMatrix::from_dense([
    [4.0, 1.0, 0.0],
    [99.0, 5.0, 2.0],
    [99.0, 99.0, 6.0],
  ])
  let pinv = @csc.invert_permutation([2, 0, 1])
  let permuted = full.symperm(pinv)
  assert_true(permuted.is_triu())
  let expected = full.triu().symperm(pinv)
  assert_true(permuted.is_eq(expected, 0.0))
  let a = @csc.CscMatrix::from_dense([[1.0, 2.0], [3.0, 4.0]])
  let x : FixedArray[Double] = [2.0, -1.0]
  let y0 : FixedArray[Double] = [5.0, 6.0]
  a.atxpy(x, y0, 0.0, 1.0)
  debug_inspect(y0, content="<FixedArray: [5, 6]>")
  let y1 : FixedArray[Double] = [0.0, 0.0]
  a.atxpy(x, y1, 1.0, 0.0)
  debug_inspect(y1, content="<FixedArray: [-1, 0]>")
  let ym1 : FixedArray[Double] = [0.0, 0.0]
  a.atxpy(x, ym1, -1.0, 0.0)
  debug_inspect(ym1, content="<FixedArray: [1, 0]>")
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
  inspect(
    message(() => ignore(@csc.CscMatrix::new(1, 1, [0, 1], [3], [1.0]))),
    content="row index 3 in column 0 is outside 0..<1",
  )
}
