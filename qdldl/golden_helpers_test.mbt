///|
/// Checks one golden case.
///
/// 1. The symbolic analysis of `A` (elimination tree, column counts and the
///    pattern of L) must equal the definition of fill-in exactly.
/// 2. Solving with the factors of `A` must leave a small residual.
/// 3. Factorising `P' A P` (with the AMD ordering the reference used) must
///    reproduce the C QDLDL factors bit for bit.
fn check_ldl(
  n~ : Int32,
  ap~ : FixedArray[Int32],
  ai~ : FixedArray[Int32],
  ax~ : FixedArray[Double],
  etree~ : FixedArray[Int32],
  lnz~ : FixedArray[Int32],
  lp~ : FixedArray[Int32],
  li~ : FixedArray[Int32],
  perm~ : FixedArray[Int32],
  plp~ : FixedArray[Int32],
  pli~ : FixedArray[Int32],
  plx~ : FixedArray[Double],
  pd~ : FixedArray[Double],
  positive~ : Int32,
  b~ : FixedArray[Double],
) -> Unit raise Error {
  let a = @csc.CscMatrix::new(n, n, ap, ai, ax)
  let f = @qdldl.LdlFactorization::new(a)
  assert_eq(f.etree, etree)
  assert_eq(f.lnz, lnz)
  assert_eq(f.lp, lp)
  assert_eq(f.li, li)
  assert_eq(f.positive_pivots(), positive)
  let x = b.copy()
  f.solve_in_place(x)
  let r = b.copy()
  a.axpy_sym_triu(x, r, 1.0, -1.0)
  let mut r_norm = 0.0
  let mut x_norm = 0.0
  for k in 0..<n {
    r_norm = r_norm.max(r[k].abs())
    x_norm = x_norm.max(x[k].abs())
  }
  let a_norm = FixedArray::make(n, 0.0)
  a.row_norm_inf_sym_triu(a_norm)
  let mut big = 0.0
  for k in 0..<n {
    big = big.max(a_norm[k])
  }
  assert_true(
    r_norm <= 1.0e-8 * (big * x_norm + 1.0),
    msg="residual \{r_norm} too large",
  )
  let c = a.symperm(@csc.invert_permutation(perm))
  let g = @qdldl.LdlFactorization::new(c)
  assert_eq(g.lp, plp)
  assert_eq(g.li, pli)
  assert_eq(g.lx, plx)
  assert_eq(g.d, pd)
  assert_eq(g.positive_pivots(), positive)
}
