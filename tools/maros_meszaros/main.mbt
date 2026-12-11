///|
fn float_bits(values : FixedArray[Double]) -> Json {
  @json.ToJson::to_json(
    values.map(value => value.reinterpret_as_int64().to_string()),
  )
}

///|
fn measure(path : String, settings : @osqp.Settings) -> Json raise {
  let problem = @qps.parse(@fs.read_file_to_string(path))
  let (p, q, a, l, u) = problem.to_osqp()
  let setup = () => @osqp.Solver::setup(p, q, a, l, u, settings~)
  let batch_size = 128
  let samples = []
  // Discard four warmup batches. Each solver is fresh so adaptive rho and
  // other state from one solve cannot affect the next solve.
  for batch in 0..<15 {
    let solvers = Array::makei(batch_size, _ => setup())
    let start = @bench.monotonic_clock_start()
    for solver in solvers {
      solver.solve()
    }
    let elapsed = @bench.monotonic_clock_end(start)
    if batch >= 4 {
      samples.push(elapsed / batch_size.to_double())
    }
  }
  let solver = setup()
  solver.solve()
  let info = solver.info
  let solution = solver.solution
  let values = float_bits([
    info.obj_val,
    info.dual_obj_val,
    info.duality_gap,
    info.prim_res,
    info.dual_res,
    info.rho_estimate,
    info.primdual_int,
    info.rel_kkt_error,
  ])
  {
    "n": problem.var_names.length(),
    "m": problem.con_names.length(),
    "c0": problem.c0.reinterpret_as_int64().to_string(),
    "objective": (info.obj_val + problem.c0).reinterpret_as_int64().to_string(),
    "samples_us": @json.ToJson::to_json(samples),
    "record": {
      "status": info.status.message(),
      "iter": info.iter,
      "rho_updates": info.rho_updates,
      "status_polish": info.status_polish,
      "values": values,
      "x": float_bits(solution.x),
      "y": float_bits(solution.y),
      "prim_inf_cert": float_bits(solution.prim_inf_cert),
      "dual_inf_cert": float_bits(solution.dual_inf_cert),
    },
  }
}

///|
fn main {
  let args = @env.args()
  let start = if args[1].has_suffix(".js") || args[1].has_suffix(".wasm") {
    2
  } else {
    1
  }
  let settings = @osqp.Settings::new()
  settings.eps_abs = @string.parse_double(args[start])
  settings.eps_rel = @string.parse_double(args[start + 1])
  settings.polishing = args[start + 2] == "1"
  settings.max_iter = @string.parse_int(args[start + 3])
  let rows : Array[Json] = []
  for path in args[start + 4:] {
    rows.push(measure(path, settings))
  }
  println(@json.ToJson::to_json(rows).stringify())
}
