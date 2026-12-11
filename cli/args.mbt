///|
priv enum CliCommand {
  Help
  Solve(SolveOptions)
}

///|
priv struct SolveOptions {
  path : String
  settings : @osqp.Settings
  show_x : Bool
}

///|
/// Help text returned by `run` for `-h` or `--help`.
pub let usage : String =
  #|usage: osqp FILE.QPS [--eps TOL] [--polish] [--max-iter N] [--rho R]
  #|                     [--no-scaling] [--show-x]
  #|
  #|Solves the convex QP in FILE (QPS format, as in the Maros-Meszaros test
  #|set) with OSQP's ADMM and prints the status, iteration count, objective
  #|(including the constant term) and residuals. --eps sets both eps_abs and
  #|eps_rel (default 1e-3).

///|
fn number(s : String, what : String) -> Double raise CliError {
  @string.parse_double(s) catch {
    _ => raise Usage("\{what} needs a number, got \"\{s}\"")
  }
}

///|
fn parse_args(argv : Array[String]) -> CliCommand raise CliError {
  let settings = @osqp.Settings::new()
  let mut path = ""
  let mut show_x = false
  let mut i = 0
  while i < argv.length() {
    let arg = argv[i]
    i = i + 1
    let take_value = () => {
      if i >= argv.length() {
        raise Usage("\{arg} needs a value")
      }
      let next = argv[i]
      i = i + 1
      next
    }
    match arg {
      "--help" | "-h" => return Help
      "--polish" => settings.polishing = true
      "--no-scaling" => settings.scaling = 0
      "--show-x" => show_x = true
      "--eps" => {
        let eps = number(take_value(), arg)
        settings.eps_abs = eps
        settings.eps_rel = eps
      }
      "--rho" => settings.rho = number(take_value(), arg)
      "--max-iter" =>
        // Both a missing value and a failed conversion use this diagnostic.
        settings.max_iter = @string.parse_int(take_value()) catch {
          _ => raise Usage("--max-iter needs an integer")
        }
      _ =>
        if arg.has_prefix("--") || path != "" {
          raise Usage("unexpected argument \"\{arg}\"\n" + usage)
        } else {
          path = arg
        }
    }
  }
  if path == "" {
    raise Usage("a QPS file is required\n" + usage)
  }
  Solve({ path, settings, show_x, })
}
