///|
fn main {
  let result = @model.solve(@model.turnover_limit) catch { _ => panic() }
  let solver = result.solver
  println("status              \{solver.info.status.message()}")
  println("iterations          \{solver.info.iter}")
  guard solver.info.status == Solved else { return }
  println(
    "turnover            \{percent(result.turnover)} (limit \{percent(@model.turnover_limit)})",
  )
  println("tracking variance   \{result.variance} percentage points squared")
  println(
    "tracking error      \{round_six(result.variance.sqrt())}% per period",
  )
  println("asset    current    benchmark    optimized")
  for i in 0..<@model.current_weights.length() {
    let current = percent(@model.current_weights[i])
    let benchmark = percent(@model.benchmark_weights[i])
    let weight = percent(solver.solution.x[i])
    println("\{i + 1}        \{current}        \{benchmark}          \{weight}")
  }
}

///|
fn round_six(x : Double) -> Double {
  (x * 1.0e6).round() / 1.0e6
}

///|
fn percent(x : Double) -> String {
  "\{round_six(x * 100.0)}%"
}
