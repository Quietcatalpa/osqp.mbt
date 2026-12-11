// Command-line front end: solve a QP stored in a QPS file. `run` takes the
// arguments and a file reader and returns the text to print.

///|
/// Errors reported by the command-line library.
pub(all) suberror CliError {
  /// Diagnostic for an argument, input file, problem data or solver error.
  Usage(String)
}

///|
/// Parses CLI options, solves a QPS problem, and returns the formatted report
/// (or `usage` when `--help` / `-h` is given).
///
/// Parameters:
/// - `argv`: command-line arguments excluding the program name.
/// - `read_file`: file-reading callback invoked with the QPS file path.
///
/// Errors:
/// - `CliError::Usage` on invalid arguments, unreadable files, QPS parse
///   failures, inconsistent data, non-convex problems, or invalid solver settings.
///
/// Example:
/// ```mbt check
/// test {
///   let out = @cli.run(["--help"], _ => "")
///   assert_true(out.has_prefix("usage: osqp FILE.QPS"))
/// }
/// ```
pub fn run(
  argv : Array[String],
  read_file : (String) -> String raise,
) -> String raise CliError {
  match parse_args(argv) {
    Help => usage
    Solve(options) => {
      let problem = read_problem(options.path, read_file)
      let (info, x) = solve_problem(problem, options.settings)
      render_report(problem, info, x, options.show_x)
    }
  }
}

///|
fn read_problem(
  path : String,
  read_file : (String) -> String raise,
) -> @qps.QpsProblem raise CliError {
  let text = read_file(path) catch { _ => raise Usage("cannot read \{path}") }
  @qps.parse(text) catch {
    @qps.Syntax(line~, message~) => raise Usage("\{path}:\{line}: \{message}")
    @qps.UnknownName(line~, name~) =>
      raise Usage("\{path}:\{line}: unknown name \{name}")
    @qps.Unsupported(line~, message~) =>
      raise Usage("\{path}:\{line}: \{message}")
  }
}

///|
fn solve_problem(
  problem : @qps.QpsProblem,
  settings : @osqp.Settings,
) -> (@osqp.Info, FixedArray[Double]) raise CliError {
  let (p, q, a, l, u) = problem.to_osqp() catch {
    _ => raise Usage("inconsistent problem data")
  }
  let solver = @osqp.Solver::setup(p, q, a, l, u, settings~) catch {
    @osqp.NonConvexProblem =>
      raise Usage("the problem is not convex (P is not positive semidefinite)")
    @osqp.InvalidData(msg) => raise Usage(msg)
    @osqp.InvalidSettings(msg) => raise Usage(msg)
  }
  solver.solve() catch {
    _ => raise Usage("the KKT system could not be refactorised")
  }
  (solver.info, solver.solution.x)
}
