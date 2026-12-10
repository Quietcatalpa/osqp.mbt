// Command-line front end: solve a QP stored in a QPS file. `run` takes the
// arguments and a file reader and returns the text to print.

///|
pub(all) suberror CliError {
  Usage(String)
}

///|
pub let usage : String =
  #|usage: osqp FILE.QPS [--eps TOL] [--polish] [--max-iter N] [--rho R]
  #|                     [--no-scaling] [--show-x]
  #|
  #|Solves the convex QP in FILE (QPS format, as in the Maros-Meszaros test
  #|set) with OSQP's ADMM and prints the status, iteration count, objective
  #|(including the constant term) and residuals. --eps sets both eps_abs and
  #|eps_rel (default 1e-3).

///|
fn sci(x : Double) -> String {
  // compact scientific notation with 6 significant digits
  if x == 0.0 || x.is_nan() || x.is_inf() {
    return x.to_string()
  }
  let neg = x < 0.0
  let mut a = x.abs()
  let mut e = 0
  while a >= 10.0 {
    a = a / 10.0
    e = e + 1
  }
  while a < 1.0 {
    a = a * 10.0
    e = e - 1
  }
  let digits = (a * 100000.0).round()
  let (d, e2) = if digits >= 1000000.0 {
    (digits / 10.0, e + 1)
  } else {
    (digits, e)
  }
  let s = d.to_int64().to_string()
  let mant = s.clamped_view(end=1).to_owned() +
    "." +
    s.clamped_view(start=1).to_owned()
  let ex = e2.abs().to_string()
  (if neg { "-" } else { "" }) +
  mant +
  "e" +
  (if e2 < 0 { "-" } else { "+" }) +
  (if ex.length() < 2 { "0" + ex } else { ex })
}

///|
fn plural(k : Int32, word : String) -> String {
  if k == 1 {
    "1 \{word}"
  } else {
    "\{k} \{word}s"
  }
}

///|
fn number(s : String, what : String) -> Double raise CliError {
  @string.parse_double(s) catch {
    _ => raise Usage("\{what} needs a number, got \"\{s}\"")
  }
}

///|
/// Runs the command; `argv` excludes the program name.
pub fn run(
  argv : Array[String],
  read_file : (String) -> String raise,
) -> String raise CliError {
  let settings = @osqp.Settings::new()
  let mut path = ""
  let mut show_x = false
  let mut i = 0
  while i < argv.length() {
    let a = argv[i]
    let value = (what : String) => {
      if i + 1 >= argv.length() {
        raise Usage("\{what} needs a value")
      }
      argv[i + 1]
    }
    match a {
      "--help" | "-h" => return usage
      "--polish" => settings.polishing = true
      "--no-scaling" => settings.scaling = 0
      "--show-x" => show_x = true
      "--eps" => {
        let e = number(value(a), a)
        settings.eps_abs = e
        settings.eps_rel = e
        i = i + 1
      }
      "--rho" => {
        settings.rho = number(value(a), a)
        i = i + 1
      }
      "--max-iter" => {
        settings.max_iter = @string.parse_int(value(a)) catch {
          _ => raise Usage("--max-iter needs an integer")
        }
        i = i + 1
      }
      _ =>
        if a.has_prefix("--") || path != "" {
          raise Usage("unexpected argument \"\{a}\"\n" + usage)
        } else {
          path = a
        }
    }
    i = i + 1
  }
  if path == "" {
    raise Usage("a QPS file is required\n" + usage)
  }
  let text = read_file(path) catch { _ => raise Usage("cannot read \{path}") }
  let prob = @qps.parse(text) catch {
    @qps.Syntax(line~, message~) => raise Usage("\{path}:\{line}: \{message}")
    @qps.UnknownName(line~, name~) =>
      raise Usage("\{path}:\{line}: unknown name \{name}")
    @qps.Unsupported(line~, message~) =>
      raise Usage("\{path}:\{line}: \{message}")
  }
  let (p, q, a, l, u) = prob.to_osqp() catch {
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
  let info = solver.info
  let out = StringBuilder()
  out.write_string(
    "problem     \{prob.name} (\{plural(prob.var_names.length(), "variable")}, \{plural(prob.con_names.length(), "constraint")})\n",
  )
  out.write_string("status      \{info.status.message()}\n")
  let polish = match info.status_polish {
    1 => "polished"
    -1 => "polishing rejected"
    2 => "no active set to polish"
    -2 => "polishing failed"
    _ => "not polished"
  }
  out.write_string(
    "iterations  \{info.iter} (rho updated \{info.rho_updates} times, \{polish})\n",
  )
  if info.status == Solved ||
    info.status == SolvedInaccurate ||
    info.status == MaxIterReached {
    out.write_string("objective   \{sci(info.obj_val + prob.c0)}\n")
  }
  out.write_string(
    "residuals   primal \{sci(info.prim_res)}, dual \{sci(info.dual_res)}\n",
  )
  if show_x {
    for j in 0..<prob.var_names.length() {
      out.write_string("  \{prob.var_names[j]} = \{solver.solution.x[j]}\n")
    }
  }
  out.to_string()
}
