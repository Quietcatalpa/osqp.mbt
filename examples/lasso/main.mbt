///|
fn main {
  @model.solve_path((point, _) => {
    println(
      "lambda=\{point.lambda}  nonzero=\{point.nonzero}  objective=\{point.objective}  iterations=\{point.iterations}",
    )
  }) catch {
    error => println("Lasso error: \{error}")
  }
}
