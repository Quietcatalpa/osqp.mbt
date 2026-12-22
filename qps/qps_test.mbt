///|
test "ranges, bound types and the objective constant" {
  let text =
    #|NAME          TOY
    #|ROWS
    #| N  cost
    #| E  e1
    #| L  l1
    #| G  g1
    #| E  e2
    #|COLUMNS
    #|    x  cost  1.0  e1  1.0
    #|    x  l1    2.0  g1  1.0
    #|    y  cost  -1.0 e2  1.0
    #|    y  l1    1.0
    #|    z  g1    3.0
    #|RHS
    #|    rhs  cost  -7.5
    #|    rhs  e1  4.0   l1  10.0
    #|    rhs  g1  1.0   e2  2.0
    #|RANGES
    #|    rng  e1  2.0   l1  3.0
    #|    rng  g1  -5.0  e2  -1.0
    #|BOUNDS
    #| UP bnd  x  -1.0
    #| MI bnd  y
    #| UP bnd  y  6.0
    #| FX bnd  z  0.5
    #|QUADOBJ
    #|    x  x  2.0
    #|    x  y  0.5
    #|ENDATA
  let p = @qps.parse(text)
  inspect(p.name, content="TOY")
  debug_inspect(
    p.con_names,
    content=(
      #|["e1", "l1", "g1", "e2"]
    ),
  )
  // E with positive range: [4, 6]; L: [7, 10]; G: [1, 6]; E negative: [1, 2]
  debug_inspect(
    p.cl,
    content=(
      #|<FixedArray: [4, 7, 1, 1]>
    ),
  )
  debug_inspect(
    p.cu,
    content=(
      #|<FixedArray: [6, 10, 6, 2]>
    ),
  )
  // UP < 0 without LO makes x free below; MI then UP 6 for y; FX for z
  debug_inspect(
    p.lb,
    content=(
      #|<FixedArray: [-Infinity, -Infinity, 0.5]>
    ),
  )
  debug_inspect(
    p.ub,
    content=(
      #|<FixedArray: [-1, 6, 0.5]>
    ),
  )
  inspect(p.c0, content="7.5")
  debug_inspect(
    p.p.to_dense(),
    content=(
      #|[[2, 0.5, 0], [0, 0, 0], [0, 0, 0]]
    ),
  )
  let (_, _, a, l, _) = p.to_osqp()
  inspect(a.m, content="7")
  inspect(l.length(), content="7")
}

///|
test "QMATRIX lists both triangles" {
  let text =
    #|NAME Q
    #|ROWS
    #| N obj
    #|COLUMNS
    #|    a obj 1.0
    #|    b obj 1.0
    #|QMATRIX
    #|    a a 4.0
    #|    a b 1.0
    #|    b a 1.0
    #|    b b 2.0
    #|ENDATA
  let p = @qps.parse(text)
  debug_inspect(
    p.p.to_dense(),
    content=(
      #|[[4, 1], [0, 2]]
    ),
  )
}

///|
test "errors name the line" {
  let bad_number =
    #|NAME X
    #|ROWS
    #| N obj
    #|COLUMNS
    #|    a obj one
    #|ENDATA
  let r1 = try {
    ignore(@qps.parse(bad_number))
    "ok"
  } catch {
    Syntax(line~, message~) => "Syntax line \{line}: \{message}"
    _ => "other"
  }
  inspect(
    r1,
    content=(
      #|Syntax line 5: "one" is not a number
    ),
  )
  let unknown =
    #|NAME X
    #|ROWS
    #| N obj
    #|COLUMNS
    #|    a nowhere 1.0
    #|ENDATA
  let r2 = try {
    ignore(@qps.parse(unknown))
    "ok"
  } catch {
    UnknownName(line~, name~) => "UnknownName line \{line}: \{name}"
    _ => "other"
  }
  inspect(
    r2,
    content=(
      #|UnknownName line 5: nowhere
    ),
  )
  let binary =
    #|NAME X
    #|ROWS
    #| N obj
    #|COLUMNS
    #|    a obj 1.0
    #|BOUNDS
    #| BV bnd a
    #|ENDATA
  let r3 = try {
    ignore(@qps.parse(binary))
    "ok"
  } catch {
    Unsupported(line~, ..) => "Unsupported line \{line}"
    _ => "other"
  }
  inspect(
    r3,
    content=(
      #|Unsupported line 7
    ),
  )
}

///|
fn assert_parse_error(
  text : String,
  expected : @qps.QpsError,
) -> Unit raise Error {
  let error : @qps.QpsError? = try {
    ignore(@qps.parse(text))
    None
  } catch {
    err => Some(err)
  }
  assert_eq(error, Some(expected))
}

///|
fn assert_parse_errors(
  inputs : Array[(String, @qps.QpsError)],
) -> Unit raise Error {
  for input in inputs {
    let (text, expected) = input
    assert_parse_error(text, expected)
  }
}

///|
test "CRLF errors use physical line numbers" {
  let text = "NAME X\r\n\r\n* comment\r\nROWS\r\n N obj\r\nCOLUMNS\r\n\t\r\n\ta missing one\r\nENDATA\r\n"
  assert_parse_error(text, Syntax(line=8, message="\"one\" is not a number"))
}

///|
test "duplicate entries keep their accumulation and declaration order" {
  let text =
    #|NAME ORDER
    #|ROWS
    #| N cost
    #| N free
    #| E zrow
    #| L arow
    #| G zrow
    #|COLUMNS
    #| z cost 1e16 zrow 3
    #| a free 99 arow 2
    #| z cost 1 zrow 4
    #| z cost -1e16 arow 3
    #| a cost 4 zrow 5
    #|ENDATA
  let p = @qps.parse(text)
  assert_eq(p.var_names, ["z", "a"])
  assert_eq(p.con_names, ["zrow", "arow", "zrow"])
  assert_eq(p.q, [0.0, 4.0])
  assert_eq(p.a.to_dense(), [[0.0, 0.0], [3.0, 2.0], [7.0, 5.0]])
}

///|
test "ENDATA discards later headers and records" {
  let text =
    #|NAME FIRST PROBLEM
    #|ROWS
    #| N cost
    #|COLUMNS
    #| z cost 2
    #|ENDATA
    #| z cost one
    #|NAME REPLACEMENT
    #|UNKNOWN
  let p = @qps.parse(text)
  assert_eq(p.name, "FIRST PROBLEM")
  assert_eq(p.var_names, ["z"])
  assert_eq(p.q, [2.0])
}

///|
test "CRLF records and ENDATA work with or without a trailing newline" {
  let text = "NAME X\r\n* comment\r\n\r\nROWS\r\n N cost\r\n\t \r\nCOLUMNS\r\n\tz\tcost\t2\r\nENDATA"
  for tail in ["", "\r\n", "\r\nUNKNOWN\r\n\tz\tcost\tone"] {
    let p = @qps.parse(text + tail)
    assert_eq(p.name, "X")
    assert_eq(p.var_names, ["z"])
    assert_eq(p.q, [2.0])
  }
}

///|
test "empty input and EOF without ENDATA are accepted" {
  let empty = @qps.parse("")
  assert_eq(empty.name, "")
  assert_eq(empty.p.n, 0)
  assert_eq(empty.a.m, 0)
  let p = @qps.parse("ROWS\n N cost\nCOLUMNS\n z cost 2")
  assert_eq(p.var_names, ["z"])
  assert_eq(p.q, [2.0])
}

///|
test "column markers and quadratic lookups keep error priority" {
  let inputs : Array[(String, @qps.QpsError)] = [
    (
      "COLUMNS\n x 'MARKER' 'INTORG' extra",
      Unsupported(line=2, message="integer markers are not supported"),
    ),
    (
      "ROWS\n N cost\nCOLUMNS\n x cost 0\nQUADOBJ\n x missing one",
      UnknownName(line=6, name="missing"),
    ),
    (
      "QMATRIX\n missing one",
      Syntax(line=2, message="QMATRIX lines have 3 fields"),
    ),
  ]
  assert_parse_errors(inputs)
}

///|
test "OBJSENSE, unnamed RHS/RANGES/BOUNDS, PL, and swapped QUADOBJ indices" {
  let text =
    #|NAME NOSET
    #|OBJSENSE
    #| MIN
    #|ROWS
    #| N cost
    #| L c1
    #| G c2
    #|COLUMNS
    #| x cost 1.0 c1 1.0
    #| y cost 2.0 c2 1.0
    #| z cost 0.0
    #|RHS
    #| cost -3.0 c1 5.0
    #| c2 2.0
    #|RANGES
    #| c1 1.5
    #|BOUNDS
    #| LO x -5.0
    #| UP x -1.0
    #| UP y 4.0
    #| PL y
    #| FR z
    #|QUADOBJ
    #| y x 1.5
    #|ENDATA
  let p = @qps.parse(text)
  inspect(p.c0, content="3")
  assert_eq(p.cl, [3.5, 2.0])
  assert_eq(p.cu, [5.0, @double.infinity])
  assert_eq(p.lb, [-5.0, 0.0, @double.neg_infinity])
  assert_eq(p.ub, [-1.0, @double.infinity, @double.infinity])
  debug_inspect(p.p.to_dense(), content="[[0, 1.5, 0], [0, 0, 0], [0, 0, 0]]")
}

///|
test "section, row, column, RHS, bound and quadratic errors" {
  let inputs : Array[(String, @qps.QpsError)] = [
    ("FOOBAR", Syntax(line=1, message="unknown section FOOBAR")),
    (" indented", Syntax(line=1, message="data outside a section")),
    ("NAME X\n indented", Syntax(line=2, message="data outside a section")),
    (
      "OBJSENSE\n MAX",
      Unsupported(line=2, message="maximisation is not supported"),
    ),
    (
      "OBJSENSE\n MAXIMIZE",
      Unsupported(line=2, message="maximisation is not supported"),
    ),
    ("ROWS\n N", Syntax(line=2, message="ROWS lines need a type and a name")),
    ("ROWS\n Z r1", Syntax(line=2, message="unknown row type Z")),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj",
      Syntax(line=4, message="COLUMNS lines have 3 or 5 fields"),
    ),
    ("ROWS\n N obj\nRHS\n rhs missing 1.0", UnknownName(line=4, name="missing")),
    (
      "ROWS\n N obj\nRANGES\n rng missing 1.0",
      UnknownName(line=4, name="missing"),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n UP bnd",
      Syntax(line=6, message="bound UP needs a column and a value"),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n FR",
      Syntax(line=6, message="bound FR needs a column"),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n UI bnd x 5",
      Unsupported(
        line=6,
        message="bound type UI (integer/binary) is not supported",
      ),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nBOUNDS\n LO bnd missing 1",
      UnknownName(line=6, name="missing"),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nQUADOBJ\n x x",
      Syntax(line=6, message="QUADOBJ lines have 3 fields"),
    ),
    (
      "ROWS\n N obj\nCOLUMNS\n x obj 1\nQUADOBJ\n missing x 1",
      UnknownName(line=6, name="missing"),
    ),
  ]
  assert_parse_errors(inputs)
}

///|
test "errors print their reason" {
  let message = (f : () -> Unit raise) => {
    try {
      f()
      "no error"
    } catch {
      e => "\{e}"
    }
  }
  inspect(
    message(() => {
      ignore(@qps.parse("NAME T\nROWS\n N obj\nCOLUMNS\n x c9 1.0\nENDATA\n"))
    }),
    content="line 5: unknown name c9",
  )
  inspect(
    message(() => ignore(@qps.parse("NAME T\nNONSENSE\nENDATA\n"))),
    content="line 2: unknown section NONSENSE",
  )
}
