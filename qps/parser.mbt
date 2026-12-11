///|
priv enum QpsSection {
  BeforeSection
  Name
  Rows
  Columns
  Rhs
  Ranges
  Bounds
  QuadObj
  QMatrix
  ObjSense
  EndData
}

///|
priv struct ParseState {
  mut name : String
  mut obj_row : String
  row_type : Map[String, String]
  row_index : Map[String, Int32]
  con_names : Array[String]
  col_index : Map[String, Int32]
  var_names : Array[String]
  // Constraint and Hessian triplets.
  ar : Array[Int32]
  ac : Array[Int32]
  av : Array[Double]
  qr : Array[Int32]
  qc : Array[Int32]
  qv : Array[Double]
  c : Array[Double]
  rhs : Map[Int32, Double]
  ranges : Map[Int32, Double]
  lb : Array[Double]
  ub : Array[Double]
  lb_set : Array[Bool]
  mut c0 : Double
}

///|
fn ParseState::new() -> ParseState {
  {
    name: "",
    obj_row: "",
    row_type: Map([]),
    row_index: Map([]),
    con_names: [],
    col_index: Map([]),
    var_names: [],
    ar: [],
    ac: [],
    av: [],
    qr: [],
    qc: [],
    qv: [],
    c: [],
    rhs: Map([]),
    ranges: Map([]),
    lb: [],
    ub: [],
    lb_set: [],
    c0: 0.0,
  }
}

///|
fn fields(line : String) -> Array[String] {
  line
  .split(" ")
  .flat_map(s => s.split("\t"))
  .map(s => s.to_owned())
  .filter(s => s.length() > 0)
  .collect()
}

///|
fn read_header(
  fields : Array[String],
  line : Int32,
) -> QpsSection raise QpsError {
  match fields[0] {
    "NAME" => Name
    "ROWS" => Rows
    "COLUMNS" => Columns
    "RHS" => Rhs
    "RANGES" => Ranges
    "BOUNDS" => Bounds
    "QUADOBJ" => QuadObj
    "QMATRIX" => QMatrix
    "OBJSENSE" => ObjSense
    "ENDATA" => EndData
    name => raise Syntax(line~, message="unknown section \{name}")
  }
}

///|
/// Parses QPS text.
pub fn parse(text : String) -> QpsProblem raise QpsError {
  let state = ParseState::new()
  let mut section = BeforeSection
  let lines = text
    .split("\n")
    .map(s => s.trim_end(chars="\r").to_owned())
    .collect()
  for k in 0..<lines.length() {
    let line = k + 1
    let raw = lines[k]
    if raw.trim().length() == 0 || raw.has_prefix("*") {
      continue
    }
    let record = fields(raw)
    if !raw.has_prefix(" ") && !raw.has_prefix("\t") {
      section = read_header(record, line)
      match section {
        Name => state.name = record[1:].to_owned().join(" ")
        EndData => break
        _ => ()
      }
      continue
    }
    state.read_record(section, record, line)
  }
  state.finish()
}
