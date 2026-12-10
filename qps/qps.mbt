// Reader for the QPS format of the Maros-Meszaros convex QP test set: MPS
// (ROWS, COLUMNS, RHS, RANGES, BOUNDS) plus a QUADOBJ section holding one
// triangle of the symmetric Hessian (QMATRIX, both triangles, is accepted
// too). The problem is
//
//   minimize   c0 + c'x + 1/2 x'Qx
//   subject to row bounds on Ax and variable bounds lb <= x <= ub,
//
// where c0 is minus the RHS entry of the objective row (MPS convention).
// Fields are separated by blanks (free MPS), which covers the test set.

///|
/// Problems found while reading a QPS file.
#derive(Debug, Eq)
pub(all) suberror QpsError {
  /// A malformed line, with its 1-based line number.
  Syntax(line~ : Int32, message~ : String)
  /// A row or column name that was never declared.
  UnknownName(line~ : Int32, name~ : String)
  /// Features outside convex continuous QPs (integer or binary bounds).
  Unsupported(line~ : Int32, message~ : String)
}

///|
/// A QP read from a QPS file.
pub struct QpsProblem {
  name : String
  var_names : Array[String]
  con_names : Array[String]
  /// Upper triangle of Q (canonical CSC).
  p : @csc.CscMatrix
  /// Linear objective c.
  q : FixedArray[Double]
  /// Constant term of the objective.
  c0 : Double
  /// Constraint matrix (rows in the order of the ROWS section).
  a : @csc.CscMatrix
  /// Row bounds.
  cl : FixedArray[Double]
  cu : FixedArray[Double]
  /// Variable bounds.
  lb : FixedArray[Double]
  ub : FixedArray[Double]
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
fn number(s : String, line : Int32) -> Double raise QpsError {
  @string.parse_double(s) catch {
    _ => raise Syntax(line~, message="\"\{s}\" is not a number")
  }
}

///|
/// Parses QPS text.
pub fn parse(text : String) -> QpsProblem raise QpsError {
  let inf = @double.infinity
  let mut name = ""
  let mut section = ""
  let mut obj_row = ""
  let row_type : Map[String, String] = Map([])
  let row_index : Map[String, Int32] = Map([])
  let con_names : Array[String] = []
  let col_index : Map[String, Int32] = Map([])
  let var_names : Array[String] = []
  // coordinate lists
  let ar : Array[Int32] = []
  let ac : Array[Int32] = []
  let av : Array[Double] = []
  let qr : Array[Int32] = []
  let qc : Array[Int32] = []
  let qv : Array[Double] = []
  let c : Array[Double] = []
  let rhs : Map[Int32, Double] = Map([])
  let ranges : Map[Int32, Double] = Map([])
  let lb : Array[Double] = []
  let ub : Array[Double] = []
  let lb_set : Array[Bool] = []
  let mut c0 = 0.0
  let lines = text
    .split("\n")
    .map(s => s.trim_end(chars="\r").to_owned())
    .collect()
  let col = (nm : String, ln : Int32) => {
    match col_index.get(nm) {
      Some(j) => j
      None => raise UnknownName(line=ln, name=nm)
    }
  }
  for k in 0..<lines.length() {
    let ln = k + 1
    let raw = lines[k]
    if raw.trim().length() == 0 || raw.has_prefix("*") {
      continue
    }
    let f = fields(raw)
    if !raw.has_prefix(" ") && !raw.has_prefix("\t") {
      // section header
      section = f[0]
      if section == "NAME" {
        name = f[1:].to_owned().join(" ")
      } else if section == "ENDATA" {
        break
      } else if ![
          "ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "QUADOBJ", "QMATRIX", "OBJSENSE",
        ].contains(section) {
        raise Syntax(line=ln, message="unknown section \{section}")
      }
      continue
    }
    match section {
      "ROWS" => {
        if f.length() < 2 {
          raise Syntax(line=ln, message="ROWS lines need a type and a name")
        }
        let t = f[0]
        if t == "N" {
          if obj_row == "" {
            obj_row = f[1]
          }
          row_type[f[1]] = "N"
        } else if t == "E" || t == "L" || t == "G" {
          row_type[f[1]] = t
          row_index[f[1]] = con_names.length()
          con_names.push(f[1])
        } else {
          raise Syntax(line=ln, message="unknown row type \{t}")
        }
      }
      "COLUMNS" => {
        if f.length() >= 3 && f[1] == "'MARKER'" {
          raise Unsupported(
            line=ln,
            message="integer markers are not supported",
          )
        }
        if f.length() != 3 && f.length() != 5 {
          raise Syntax(line=ln, message="COLUMNS lines have 3 or 5 fields")
        }
        let cname = f[0]
        let j = match col_index.get(cname) {
          Some(j) => j
          None => {
            let j = var_names.length()
            col_index[cname] = j
            var_names.push(cname)
            c.push(0.0)
            lb.push(0.0)
            ub.push(inf)
            lb_set.push(false)
            j
          }
        }
        let mut p = 1
        while p + 1 < f.length() {
          let rname = f[p]
          let v = number(f[p + 1], ln)
          if rname == obj_row {
            c[j] = c[j] + v
          } else {
            match row_index.get(rname) {
              Some(i) => {
                ar.push(i)
                ac.push(j)
                av.push(v)
              }
              None =>
                if !row_type.contains(rname) {
                  raise UnknownName(line=ln, name=rname)
                }
            }
          }
          p = p + 2
        }
      }
      "RHS" | "RANGES" => {
        // an optional set name comes first: 2 or 4 fields without it
        let start = if f.length() % 2 == 1 { 1 } else { 0 }
        let mut p = start
        while p + 1 < f.length() {
          let rname = f[p]
          let v = number(f[p + 1], ln)
          if section == "RHS" && rname == obj_row {
            c0 = -v
          } else {
            match row_index.get(rname) {
              Some(i) =>
                if section == "RHS" {
                  rhs[i] = v
                } else {
                  ranges[i] = v
                }
              None => raise UnknownName(line=ln, name=rname)
            }
          }
          p = p + 2
        }
      }
      "BOUNDS" => {
        let t = f[0]
        // type, [set name], column, [value]
        let needs_value = !["FR", "MI", "PL", "BV"].contains(t)
        let (cname, value) = if needs_value {
          if f.length() == 4 {
            (f[2], number(f[3], ln))
          } else if f.length() == 3 {
            (f[1], number(f[2], ln))
          } else {
            raise Syntax(
              line=ln,
              message="bound \{t} needs a column and a value",
            )
          }
        } else if f.length() >= 3 {
          (f[2], 0.0)
        } else if f.length() == 2 {
          (f[1], 0.0)
        } else {
          raise Syntax(line=ln, message="bound \{t} needs a column")
        }
        let j = col(cname, ln)
        match t {
          "UP" => {
            ub[j] = value
            if value < 0.0 && !lb_set[j] {
              lb[j] = -inf
            }
          }
          "LO" => {
            lb[j] = value
            lb_set[j] = true
          }
          "FX" => {
            lb[j] = value
            ub[j] = value
            lb_set[j] = true
          }
          "FR" => {
            lb[j] = -inf
            ub[j] = inf
            lb_set[j] = true
          }
          "MI" => {
            lb[j] = -inf
            lb_set[j] = true
          }
          "PL" => ub[j] = inf
          _ =>
            raise Unsupported(
              line=ln,
              message="bound type \{t} (integer/binary) is not supported",
            )
        }
      }
      "QUADOBJ" | "QMATRIX" => {
        if f.length() != 3 {
          raise Syntax(line=ln, message="\{section} lines have 3 fields")
        }
        let i = col(f[0], ln)
        let j = col(f[1], ln)
        let v = number(f[2], ln)
        // keep the upper triangle; QMATRIX lists both triangles
        if section == "QUADOBJ" || i <= j {
          qr.push(if i < j { i } else { j })
          qc.push(if i < j { j } else { i })
          qv.push(v)
        }
      }
      "OBJSENSE" =>
        if f[0] == "MAX" || f[0] == "MAXIMIZE" {
          raise Unsupported(line=ln, message="maximisation is not supported")
        }
      _ => raise Syntax(line=ln, message="data outside a section")
    }
  }
  let n = var_names.length()
  let m = con_names.length()
  let cl = FixedArray::make(m, 0.0)
  let cu = FixedArray::make(m, 0.0)
  for i in 0..<m {
    let b = rhs.get(i).unwrap_or(0.0)
    let t = row_type.get(con_names[i]).unwrap_or("E")
    let (lo, hi) = match t {
      "E" => (b, b)
      "L" => (-inf, b)
      _ => (b, inf)
    }
    let (lo2, hi2) = match ranges.get(i) {
      None => (lo, hi)
      Some(r) =>
        match t {
          "E" => if r > 0.0 { (b, b + r) } else { (b + r, b) }
          "L" => (b - r.abs(), b)
          _ => (b, b + r.abs())
        }
    }
    cl[i] = lo2
    cu[i] = hi2
  }
  let p = @csc.CscMatrix::from_triplets(n, n, qr, qc, qv) catch {
    _ => raise Syntax(line=0, message="bad Hessian entries")
  }
  let a = @csc.CscMatrix::from_triplets(m, n, ar, ac, av) catch {
    _ => raise Syntax(line=0, message="bad constraint entries")
  }
  {
    name,
    var_names,
    con_names,
    p,
    q: FixedArray::from_array(c),
    c0,
    a,
    cl,
    cu,
    lb: FixedArray::from_array(lb),
    ub: FixedArray::from_array(ub),
  }
}

///|
/// The problem in OSQP form `l <= [A; I] x <= u`: constraint rows first, then
/// one row per variable carrying its bounds (infinite where unbounded).
/// Returns `(P, q, A, l, u)`; the objective constant is `self.c0`.
pub fn QpsProblem::to_osqp(
  self : QpsProblem,
) -> (
  @csc.CscMatrix,
  FixedArray[Double],
  @csc.CscMatrix,
  FixedArray[Double],
  FixedArray[Double],
) raise {
  let n = self.var_names.length()
  let m = self.con_names.length()
  let a = self.a.vstack(@csc.CscMatrix::diag(n, 1.0))
  let l = FixedArray::makei(m + n, i => {
    if i < m {
      self.cl[i]
    } else {
      self.lb[i - m]
    }
  })
  let u = FixedArray::makei(m + n, i => {
    if i < m {
      self.cu[i]
    } else {
      self.ub[i - m]
    }
  })
  (self.p, self.q, a, l, u)
}
