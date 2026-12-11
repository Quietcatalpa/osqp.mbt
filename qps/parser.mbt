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
fn fields(line : StringView) -> Array[String] {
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
/// Parses a convex QP in free-MPS QPS format (`ROWS`, `COLUMNS`, `RHS`,
/// `RANGES`, `BOUNDS`, and `QUADOBJ` or `QMATRIX`).
///
/// Parameters:
/// - `text`: QPS source text (LF or CRLF line endings; content after `ENDATA`
///   is ignored).
///
/// Errors:
/// - `QpsError::Syntax` for malformed headers, records, or numbers.
/// - `QpsError::UnknownName` for undeclared row or column names.
/// - `QpsError::Unsupported` for maximisation or integer/binary markers and bounds.
///
/// Example:
/// ```mbt check
/// test {
///   let prob = @qps.parse(
///     "NAME DEMO\nROWS\n N obj\nCOLUMNS\n x obj 1.0\nQUADOBJ\n x x 2.0\nENDATA",
///   )
///   inspect(prob.name, content="DEMO")
///   assert_eq(prob.var_names, ["x"])
/// }
/// ```
pub fn parse(text : String) -> QpsProblem raise QpsError {
  let state = ParseState::new()
  let mut section = BeforeSection
  let mut line_number = 0
  for line in text.split("\n") {
    line_number += 1
    let raw = line.trim_end(chars="\r")
    if raw.trim().length() == 0 || raw.has_prefix("*") {
      continue
    }
    let record = fields(raw)
    if !raw.has_prefix(" ") && !raw.has_prefix("\t") {
      section = read_header(record, line_number)
      match section {
        Name => state.name = record[1:].to_owned().join(" ")
        EndData => break
        _ => ()
      }
      continue
    }
    state.read_record(section, record, line_number)
  }
  state.finish()
}
