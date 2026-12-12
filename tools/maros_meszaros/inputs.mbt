///|
#derive(FromJson)
priv struct MatrixInput {
  rows : Int32
  cols : Int32
  pointers : FixedArray[Int32]
  indices : FixedArray[Int32]
  values : FixedArray[String]
}

///|
#derive(FromJson)
priv struct CaseSettings {
  eps_abs : Double
  eps_rel : Double
  polishing : Bool
  max_iter : Int32
}

///|
#derive(FromJson)
priv struct CaseInput {
  name : String
  p : MatrixInput
  q : FixedArray[String]
  a : MatrixInput
  l : FixedArray[String]
  u : FixedArray[String]
  c0 : String
  settings : CaseSettings
}

///|
#derive(FromJson)
priv struct BenchmarkInput {
  batch_size : Int32
  warmup_batches : Int32
  measured_batches : Int32
  cases : Array[CaseInput]
}

///|
fn read_inputs(path : String) -> BenchmarkInput raise {
  let text = @fs.read_file_to_string(path)
  @json.from_json(@json.parse(text))
}

///|
fn double_from_bits(bits : String) -> Double raise {
  @string.parse_int64(bits, radix=10).reinterpret_as_double()
}

///|
fn MatrixInput::to_csc(self : MatrixInput) -> @csc.CscMatrix raise {
  @csc.CscMatrix::new(
    self.rows,
    self.cols,
    self.pointers,
    self.indices,
    self.values.map(double_from_bits),
  )
}

///|
fn CaseSettings::to_settings(self : CaseSettings) -> @osqp.Settings {
  let settings = @osqp.Settings::new()
  settings.eps_abs = self.eps_abs
  settings.eps_rel = self.eps_rel
  settings.polishing = self.polishing
  settings.max_iter = self.max_iter
  settings
}
