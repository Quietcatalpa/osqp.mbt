///|
test "zero turnover keeps the current holdings" {
  let result = @model.solve(0.0)
  assert_eq(result.solver.info.status, Solved)
  for i in 0..<@model.current_weights.length() {
    let w = result.solver.solution.x[i]
    assert_true((w - @model.current_weights[i]).abs() < 1.0e-9)
  }
  assert_true(result.turnover < 1.0e-9)
}

///|
test "a loose turnover limit allows exact benchmark tracking" {
  let limit = 1.0
  let result = @model.solve(limit)
  assert_eq(result.solver.info.status, Solved)
  for i in 0..<@model.benchmark_weights.length() {
    let w = result.solver.solution.x[i]
    assert_true((w - @model.benchmark_weights[i]).abs() < 1.0e-9)
  }
  assert_true(result.turnover < limit)
  assert_true(result.variance.abs() < 1.0e-9)
}
