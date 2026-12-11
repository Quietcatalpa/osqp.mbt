///|
fn main {
  let (result, _) = @model.solve() catch {
    error => {
      println("SVM error: \{error}")
      return
    }
  }
  let (wx, wy) = result.w
  println("support vectors: \{result.support_vectors}")
  println("training accuracy: \{100.0 * result.training_accuracy}%")
  println("w = (\{wx}, \{wy})")
  println("b = \{result.b}")
}
