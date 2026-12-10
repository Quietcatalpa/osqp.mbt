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
