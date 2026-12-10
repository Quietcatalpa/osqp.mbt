///|
test "frontier points are feasible portfolios and risk grows with return" {
  let pts = @portfolio.frontier([0.03, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10])
  let mut last_risk = 0.0
  for pt in pts {
    if pt.status != "solved" {
      continue
    }
    let mut total = 0.0
    for w in pt.weights {
      total = total + w
      assert_true(w >= -1.0e-6 && w <= 0.4 + 1.0e-6)
    }
    assert_true((total - 1.0).abs() < 1.0e-6)
    assert_true(pt.ret >= pt.target - 1.0e-6)
    assert_true(pt.risk >= last_risk - 1.0e-9)
    last_risk = pt.risk
  }
  // the best long-only return with 40% caps is 0.4*11% + 0.4*9% + 0.2*8% = 9.6%
  inspect(pts[5].status, content="solved")
  inspect(pts[6].status, content="primal infeasible")
}

///|
test "frontier agrees with an independent solver (SciPy SLSQP)" {
  let pts = @portfolio.frontier([0.06, 0.08])
  // SciPy 1.15.3 scipy.optimize.minimize(method="SLSQP", ftol=1e-15)
  let want : Array[FixedArray[Double]] = [
    [0.0, 0.0906096, 0.0, 0.24486297, 0.16781059, 0.37497662, 0.12174022, 0.0],
    [0.0, 0.24929476, 0.0, 0.4, 0.0, 0.19153716, 0.15916807, 0.0],
  ]
  let risk = [0.07477373598678999, 0.12975392117050497]
  for k in 0..<2 {
    for i in 0..<8 {
      assert_true(
        (pts[k].weights[i] - want[k][i]).abs() < 2.0e-5,
        msg="point \{k} asset \{i}: \{pts[k].weights[i]} vs \{want[k][i]}",
      )
    }
    assert_true((pts[k].risk - risk[k]).abs() < 1.0e-6)
  }
}
