///|
priv suberror BenchmarkError {
  InvalidInput(String)
  CaseFailed(String, Error)
}

///|
fn measure(
  setup : () -> @osqp.Solver raise @osqp.OsqpError,
  input : BenchmarkInput,
) -> Array[Double] raise {
  let samples = []
  let batch_size = input.batch_size
  // Each solver is fresh so adaptive rho and other solve state are independent.
  for batch in 0..<(input.warmup_batches + input.measured_batches) {
    let solvers = Array::makei(batch_size, _ => setup())
    let start = @bench.monotonic_clock_start()
    for solver in solvers {
      solver.solve()
    }
    let elapsed = @bench.monotonic_clock_end(start)
    if batch >= input.warmup_batches {
      samples.push(elapsed / batch_size.to_double())
    }
  }
  samples
}

///|
fn run_case(case : CaseInput, input : BenchmarkInput) -> Json raise {
  let p = case.p.to_csc()
  let a = case.a.to_csc()
  let q = case.q.map(double_from_bits)
  let l = case.l.map(double_from_bits)
  let u = case.u.map(double_from_bits)
  let c0 = double_from_bits(case.c0)
  let settings = case.settings.to_settings()
  let setup = () => @osqp.Solver::setup(p, q, a, l, u, settings~)
  let samples = measure(setup, input)
  let solver = setup()
  solver.solve()
  {
    "name": case.name,
    "n": case.p.cols,
    "m": case.a.rows,
    "c0": double_bits(c0),
    "objective": double_bits(solver.info.obj_val + c0),
    "samples_us": @json.ToJson::to_json(samples),
    "record": solve_record(solver),
  }
}

///|
fn run_benchmark(input : BenchmarkInput) -> Array[Json] raise {
  if input.batch_size <= 0 ||
    input.warmup_batches < 0 ||
    input.measured_batches <= 0 ||
    input.warmup_batches > @int.MAX_VALUE - input.measured_batches ||
    input.cases.is_empty() {
    raise InvalidInput(
      "expected positive batch size, measured batches and case count, and a valid warmup count",
    )
  }
  input.cases.map(case => {
    run_case(case, input) catch {
      err => raise CaseFailed(case.name, err)
    }
  })
}
