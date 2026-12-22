// Solves the problems that `tools/fuzz_osqp.py` writes and prints every result
// as raw 64-bit patterns, so that the comparison with OSQP is exact.

///|
/// Reads one token per line: numbers in shortest round-trip notation.
priv struct Reader {
  tokens : Array[StringView]
  mut next : Int32
}

///|
fn Reader::token(self : Reader) -> StringView {
  self.next = self.next + 1
  self.tokens[self.next - 1]
}

///|
fn Reader::integer(self : Reader) -> Int32 raise {
  @string.parse_int(self.token())
}

///|
fn Reader::number(self : Reader) -> Double raise {
  match self.token() {
    "inf" => @osqp.infty
    "-inf" => -@osqp.infty
    token => @string.parse_double(token)
  }
}

///|
fn Reader::numbers(self : Reader, n : Int32) -> FixedArray[Double] raise {
  FixedArray::makei(n, _ => self.number())
}

///|
/// Number of entries, column pointers, row indices, values.
fn Reader::matrix(self : Reader, m : Int32, n : Int32) -> @csc.CscMatrix raise {
  let nnz = self.integer()
  let p = FixedArray::makei(n + 1, _ => self.integer())
  let i = FixedArray::makei(nnz, _ => self.integer())
  @csc.CscMatrix::new(m, n, p, i, self.numbers(nnz))
}

///|
fn Reader::settings(self : Reader) -> @osqp.Settings raise {
  let settings = @osqp.Settings::new()
  settings.eps_abs = self.number()
  settings.eps_rel = settings.eps_abs
  settings.max_iter = self.integer()
  settings.polishing = self.integer() == 1
  settings.scaling = self.integer()
  settings.alpha = self.number()
  settings.rho = self.number()
  settings.adaptive_rho = if self.integer() == 1 {
    Iterations
  } else {
    Disabled
  }
  settings.check_termination = self.integer()
  settings.check_dualgap = self.integer() == 1
  settings
}

///|
fn bits(values : FixedArray[Double]) -> String {
  values.iter().map(v => v.reinterpret_as_int64().to_string()).join(" ")
}

///|
fn report(solver : @osqp.Solver) -> String {
  let info = solver.info
  [
    info.status.message(),
    info.iter.to_string(),
    info.rho_updates.to_string(),
    info.status_polish.to_string(),
    bits([
      info.obj_val,
      info.dual_obj_val,
      info.duality_gap,
      info.prim_res,
      info.dual_res,
      info.rho_estimate,
      info.rel_kkt_error,
      info.primdual_int,
    ]),
    bits(solver.solution.x),
    bits(solver.solution.y),
    bits(solver.solution.prim_inf_cert),
    bits(solver.solution.dual_inf_cert),
  ].join("|")
}

///|
fn main {
  let args = @env.args()
  try {
    let text = @fs.read_file_to_string(args[args.length() - 1])
    let input = { tokens: text.split("\n").collect(), next: 0, }
    for _ in 0..<input.integer() {
      let n = input.integer()
      let m = input.integer()
      let p = input.matrix(n, n)
      let q = input.numbers(n)
      let a = input.matrix(m, n)
      let l = input.numbers(m)
      let u = input.numbers(m)
      let solver = @osqp.Solver::setup(p, q, a, l, u, settings=input.settings())
      solver.solve()
      println(report(solver))
      let q = input.numbers(n)
      let l = input.numbers(m)
      let u = input.numbers(m)
      solver.update_data_vec(q~, l~, u~)
      solver.solve()
      println(report(solver))
      let px = input.numbers(p.nnz())
      let ax = input.numbers(a.nnz())
      solver.update_data_mat(px~, ax~)
      solver.solve()
      println(report(solver))
    }
  } catch {
    error => {
      println("error: \{error}")
      @env.exit(1)
    }
  }
}
