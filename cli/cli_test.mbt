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
  } else if path == "unknown.qps" {
    "NAME U\nROWS\n N obj\nCOLUMNS\n    a nowhere 1.0\nENDATA\n"
  } else if path == "unsupported.qps" {
    "NAME S\nOBJSENSE\n MAX\nENDATA\n"
  } else if path == "empty.qps" {
    "NAME E\nENDATA\n"
  } else if path == "infeasible.qps" {
    "NAME INF\nROWS\n N obj\n G c1\n L c2\nCOLUMNS\n    x c1 1.0 c2 1.0\nRHS\n    rhs c1 2.0 c2 1.0\nQUADOBJ\n    x x 2.0\nENDATA\n"
  } else if path == "unconstrained.qps" {
    "NAME FREE\nROWS\n N obj\nCOLUMNS\n    x obj 0.0\nRHS\n    rhs obj -9.999999\nBOUNDS\n FR bnd x\nQUADOBJ\n    x x 2.0\nENDATA\n"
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
      #|error: KKT factorisation failed: the problem seems to be non-convex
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

///|
test "parse, data, settings and option errors are reported" {
  assert_eq(
    run(["HS21.QPS", "--rho", "abc"]),
    "error: --rho needs a number, got \"abc\"",
  )
  assert_eq(run(["HS21.QPS", "--eps", "-1"]), "error: eps_abs must be >= 0")
  assert_eq(run(["unknown.qps"]), "error: unknown.qps:5: unknown name nowhere")
  assert_eq(
    run(["unsupported.qps"]),
    "error: unsupported.qps:3: maximisation is not supported",
  )
  assert_eq(
    run(["empty.qps"]),
    "error: the problem needs at least one variable",
  )
}

///|
test "no-scaling, rho, no-active-set polish, rounding carry and infeasible report" {
  inspect(
    run([
      "unconstrained.qps", "--polish", "--eps", "1e-6", "--no-scaling", "--rho",
      "0.5",
    ]),
    content=(
      #|problem     FREE (1 variable, 0 constraints)
      #|status      solved
      #|iterations  25 (rho updated 0 times, no active set to polish)
      #|objective   1.00000e+01
      #|residuals   primal 0, dual 0
      #|
    ),
  )
  let inf_report = run(["infeasible.qps"])
  assert_true(inf_report.contains("status      primal infeasible"))
  assert_false(inf_report.contains("objective"))
}

///|
test "infeasibility has no primal allocation to display" {
  let report = run(["infeasible.qps", "--show-x"])
  assert_true(report.contains("primal infeasible"))
  assert_eq(report, run(["infeasible.qps"]))
}
