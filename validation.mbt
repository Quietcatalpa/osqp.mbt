///|
fn validate_vector_length(
  name : String,
  values : FixedArray[Double],
  expected : Int32,
) -> Unit raise OsqpError {
  if values.length() != expected {
    raise InvalidData(
      "\{name} has \{values.length()} entries, expected \{expected}",
    )
  }
}

///|
fn validate_optional_vector_length(
  name : String,
  values : FixedArray[Double]?,
  expected : Int32,
) -> Unit raise OsqpError {
  if values is Some(v) {
    validate_vector_length(name, v, expected)
  }
}

///|
fn copy_bound(
  values : FixedArray[Double],
  lower~ : Bool,
) -> FixedArray[Double] raise OsqpError {
  let result = FixedArray::make(values.length(), 0.0)
  for i in 0..<values.length() {
    let value = values[i]
    if value.is_nan() {
      let name = if lower { "l" } else { "u" }
      raise InvalidData("\{name}[\{i}] must not be NaN")
    }
    // Match the Python interface's one-sided clamping of bounds.
    result[i] = if lower { cmax(value, -infty) } else { cmin(value, infty) }
  }
  result
}

///|
fn validate_bounds(
  l : FixedArray[Double],
  u : FixedArray[Double],
) -> Unit raise OsqpError {
  for i in 0..<l.length() {
    if l[i] > u[i] {
      raise InvalidData("l[\{i}] = \{l[i]} > u[\{i}] = \{u[i]}")
    }
  }
}

///|
// Only constraint bounds have an infinity convention. Non-finite values
// elsewhere can contaminate scaling, factorization or all subsequent solves.
fn validate_finite(
  name : String,
  values : FixedArray[Double],
) -> Unit raise OsqpError {
  for i in 0..<values.length() {
    if values[i].is_nan() || values[i].is_inf() {
      raise InvalidData("\{name}[\{i}] must be finite")
    }
  }
}
