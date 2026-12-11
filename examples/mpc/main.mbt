///|
fn main {
  println(report(@model.simulate())) catch {
    error => println("MPC error: \{error}")
  }
}
