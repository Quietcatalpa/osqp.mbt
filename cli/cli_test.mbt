///|
let hs21 : String =
  #|NAME          HS21
  #|ROWS
  #|  N OBJ.FUNC
  #|  G R------1
  #|COLUMNS
  #|    C------1  R------1  0.100000e+02
  #|    C------2  R------1  -.100000e+01
  #|RHS
  #|    RHS       OBJ.FUNC  0.100000e+03
  #|    RHS       R------1  0.100000e+02
  #|RANGES
  #|BOUNDS
  #| LO BOUNDS    C------1  0.200000e+01
  #| UP BOUNDS    C------1  0.500000e+02
  #| LO BOUNDS    C------2  -.500000e+02
  #| UP BOUNDS    C------2  0.500000e+02
  #|QUADOBJ
  #|    C------1  C------1  0.200000e-01
  #|    C------2  C------2  0.200000e+01
  #|ENDATA

///|
fn read(path : String) -> String raise {
  if path == "HS21.QPS" {
    hs21
  } else if path == "bad.qps" {
    "NAME X\nROWS\n N obj\nCOLUMNS\n    a obj oops\nENDATA\n"
  } else if path == "nonconvex.qps" {
    "NAME NC\nROWS\n N obj\n G c\nCOLUMNS\n    a c 1.0\nRHS\n    rhs c 1.0\nQUADOBJ\n    a a -1.0\nENDATA\n"
  } else {
    fail("no such file")
  }
}

///|
fn run(args : Array[String]) -> String {
  @cli.run(args, read) catch {
    @cli.Usage(msg) => "error: " + msg
  }
}

///|
test "solve a QPS file" {
  inspect(
    run(["HS21.QPS", "--polish", "--eps", "1e-6"]),
    content=(
      #|problem     HS21 (2 variables, 1 constraint)
      #|status      solved
      #|iterations  75 (rho updated 1 times, polished)
      #|objective   -9.99600e+01
      #|residuals   primal 0, dual 1.15199e-16
      #|
    ),
  )
  let with_x = run(["HS21.QPS", "--show-x", "--max-iter", "25"])
  assert_true(with_x.contains("C------1 = "))
}

///|
test "errors are explained" {
  inspect(
    run([]),
    content=(
      #|error: a QPS file is required
      #|usage: osqp FILE.QPS [--eps TOL] [--polish] [--max-iter N] [--rho R]
      #|                     [--no-scaling] [--show-x]
      #|
      #|Solves the convex QP in FILE (QPS format, as in the Maros-Meszaros test
      #|set) with OSQP's ADMM and prints the status, iteration count, objective
      #|(including the constant term) and residuals. --eps sets both eps_abs and
      #|eps_rel (default 1e-3).
    ),
  )
  inspect(
    run(["missing.qps"]),
    content=(
      #|error: cannot read missing.qps
    ),
  )
  inspect(
    run(["bad.qps"]),
    content=(
      #|error: bad.qps:5: "oops" is not a number
    ),
  )
  inspect(
    run(["nonconvex.qps"]),
    content=(
      #|error: the problem is not convex (P is not positive semidefinite)
    ),
  )
  inspect(
    run(["HS21.QPS", "--eps", "tiny"]),
    content=(
      #|error: --eps needs a number, got "tiny"
    ),
  )
}

///|
let expected_usage : String =
  #|usage: osqp FILE.QPS [--eps TOL] [--polish] [--max-iter N] [--rho R]
  #|                     [--no-scaling] [--show-x]
  #|
  #|Solves the convex QP in FILE (QPS format, as in the Maros-Meszaros test
  #|set) with OSQP's ADMM and prints the status, iteration count, objective
  #|(including the constant term) and residuals. --eps sets both eps_abs and
  #|eps_rel (default 1e-3).

///|
test "help stops parsing and does not read the file" {
  let mut reads = 0
  let read_file : (String) -> String raise = _ => {
    reads = reads + 1
    hs21
  }
  assert_eq(
    @cli.run(["missing.qps", "--help", "--unknown"], read_file),
    expected_usage,
  )
  assert_eq(@cli.run(["-h", "--eps"], read_file), expected_usage)
  assert_eq(@cli.usage, expected_usage)
  assert_eq(reads, 0)
}

///|
test "unknown arguments and extra paths fail before help" {
  assert_eq(
    run(["--unknown", "--help"]),
    "error: unexpected argument \"--unknown\"\n" + expected_usage,
  )
  assert_eq(
    run(["HS21.QPS", "another.qps", "-h"]),
    "error: unexpected argument \"another.qps\"\n" + expected_usage,
  )
}

///|
test "value options retain their missing and invalid value errors" {
  assert_eq(run(["HS21.QPS", "--eps"]), "error: --eps needs a value")
  assert_eq(run(["HS21.QPS", "--rho"]), "error: --rho needs a value")
  assert_eq(
    run(["HS21.QPS", "--max-iter"]),
    "error: --max-iter needs an integer",
  )
  assert_eq(
    run(["HS21.QPS", "--max-iter", "1.5", "--help"]),
    "error: --max-iter needs an integer",
  )
  assert_eq(
    run(["HS21.QPS", "--eps", "--help"]),
    "error: --eps needs a number, got \"--help\"",
  )
}

///|
test "show x prints the entire report using the last max-iter value" {
  inspect(
    run(["HS21.QPS", "--max-iter", "1", "--show-x", "--max-iter", "25"]),
    content=(
      #|problem     HS21 (2 variables, 1 constraint)
      #|status      maximum iterations reached
      #|iterations  25 (rho updated 0 times, not polished)
      #|objective   -9.99595e+01
      #|residuals   primal 1.29370e-02, dual 1.01097e-02
      #|  C------1 = 2.012936977141004
      #|  C------2 = -0.0004020195007569576
      #|
    ),
  )
}
