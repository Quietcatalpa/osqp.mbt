///|
fn ParseState::read_record(
  self : ParseState,
  section : QpsSection,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  match section {
    Rows => self.read_row(fields, line)
    Columns => self.read_column(fields, line)
    Rhs | Ranges => self.read_rhs_or_range(section, fields, line)
    Bounds => self.read_bound(fields, line)
    QuadObj | QMatrix => self.read_quadratic(section, fields, line)
    ObjSense =>
      if fields[0] == "MAX" || fields[0] == "MAXIMIZE" {
        raise Unsupported(line~, message="maximisation is not supported")
      }
    BeforeSection | Name | EndData =>
      raise Syntax(line~, message="data outside a section")
  }
}

///|
fn ParseState::read_row(
  self : ParseState,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  if fields.length() < 2 {
    raise Syntax(line~, message="ROWS lines need a type and a name")
  }
  let kind = fields[0]
  let name = fields[1]
  if kind == "N" {
    if self.obj_row == "" {
      self.obj_row = name
    }
    self.row_type[name] = "N"
  } else if kind == "E" || kind == "L" || kind == "G" {
    self.row_type[name] = kind
    self.row_index[name] = self.con_names.length()
    self.con_names.push(name)
  } else {
    raise Syntax(line~, message="unknown row type \{kind}")
  }
}

///|
fn ParseState::read_column(
  self : ParseState,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  if fields.length() >= 3 && fields[1] == "'MARKER'" {
    raise Unsupported(line~, message="integer markers are not supported")
  }
  if fields.length() != 3 && fields.length() != 5 {
    raise Syntax(line~, message="COLUMNS lines have 3 or 5 fields")
  }
  let name = fields[0]
  let j = match self.col_index.get(name) {
    Some(j) => j
    None => {
      let j = self.var_names.length()
      self.col_index[name] = j
      self.var_names.push(name)
      self.c.push(0.0)
      self.lb.push(0.0)
      self.ub.push(@double.infinity)
      self.lb_set.push(false)
      j
    }
  }
  let mut p = 1
  while p + 1 < fields.length() {
    let row = fields[p]
    let value = number(fields[p + 1], line)
    if row == self.obj_row {
      self.c[j] = self.c[j] + value
    } else {
      match self.row_index.get(row) {
        Some(i) => {
          self.ar.push(i)
          self.ac.push(j)
          self.av.push(value)
        }
        None =>
          if !self.row_type.contains(row) {
            raise UnknownName(line~, name=row)
          }
      }
    }
    p = p + 2
  }
}

///|
fn ParseState::read_rhs_or_range(
  self : ParseState,
  section : QpsSection,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  // An optional set name comes first: 2 or 4 fields without it.
  let start = if fields.length() % 2 == 1 { 1 } else { 0 }
  let mut p = start
  while p + 1 < fields.length() {
    let row = fields[p]
    let value = number(fields[p + 1], line)
    if section is Rhs && row == self.obj_row {
      self.c0 = -value
    } else {
      match self.row_index.get(row) {
        Some(i) =>
          if section is Rhs {
            self.rhs[i] = value
          } else {
            self.ranges[i] = value
          }
        None => raise UnknownName(line~, name=row)
      }
    }
    p = p + 2
  }
}

///|
fn ParseState::read_bound(
  self : ParseState,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  let inf = @double.infinity
  let kind = fields[0]
  // Type, [set name], column, [value].
  let needs_value = !["FR", "MI", "PL", "BV"].contains(kind)
  let (name, value) = if needs_value {
    if fields.length() == 4 {
      (fields[2], number(fields[3], line))
    } else if fields.length() == 3 {
      (fields[1], number(fields[2], line))
    } else {
      raise Syntax(line~, message="bound \{kind} needs a column and a value")
    }
  } else if fields.length() >= 3 {
    (fields[2], 0.0)
  } else if fields.length() == 2 {
    (fields[1], 0.0)
  } else {
    raise Syntax(line~, message="bound \{kind} needs a column")
  }
  let j = self.column_index(name, line)
  match kind {
    "UP" => {
      self.ub[j] = value
      if value < 0.0 && !self.lb_set[j] {
        self.lb[j] = -inf
      }
    }
    "LO" => {
      self.lb[j] = value
      self.lb_set[j] = true
    }
    "FX" => {
      self.lb[j] = value
      self.ub[j] = value
      self.lb_set[j] = true
    }
    "FR" => {
      self.lb[j] = -inf
      self.ub[j] = inf
      self.lb_set[j] = true
    }
    "MI" => {
      self.lb[j] = -inf
      self.lb_set[j] = true
    }
    "PL" => self.ub[j] = inf
    _ =>
      raise Unsupported(
        line~,
        message="bound type \{kind} (integer/binary) is not supported",
      )
  }
}

///|
fn ParseState::read_quadratic(
  self : ParseState,
  section : QpsSection,
  fields : Array[String],
  line : Int32,
) -> Unit raise QpsError {
  if fields.length() != 3 {
    let name = if section is QuadObj { "QUADOBJ" } else { "QMATRIX" }
    raise Syntax(line~, message="\{name} lines have 3 fields")
  }
  let i = self.column_index(fields[0], line)
  let j = self.column_index(fields[1], line)
  let value = number(fields[2], line)
  // Keep the upper triangle; QMATRIX lists both triangles.
  if section is QuadObj || i <= j {
    self.qr.push(if i < j { i } else { j })
    self.qc.push(if i < j { j } else { i })
    self.qv.push(value)
  }
}

///|
fn ParseState::column_index(
  self : ParseState,
  name : String,
  line : Int32,
) -> Int32 raise QpsError {
  match self.col_index.get(name) {
    Some(j) => j
    None => raise UnknownName(line~, name~)
  }
}

///|
fn number(s : String, line : Int32) -> Double raise QpsError {
  @string.parse_double(s) catch {
    _ => raise Syntax(line~, message="\"\{s}\" is not a number")
  }
}
