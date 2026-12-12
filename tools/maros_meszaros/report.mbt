///|
fn double_bits(value : Double) -> String {
  value.reinterpret_as_int64().to_string()
}

///|
fn float_bits(values : FixedArray[Double]) -> Json {
  @json.ToJson::to_json(values.map(double_bits))
}

///|
fn solve_record(solver : @osqp.Solver) -> Json {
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
    "status": info.status.message(),
    "iter": info.iter,
    "rho_updates": info.rho_updates,
    "status_polish": info.status_polish,
    "values": values,
    "x": float_bits(solution.x),
    "y": float_bits(solution.y),
    "prim_inf_cert": float_bits(solution.prim_inf_cert),
    "dual_inf_cert": float_bits(solution.dual_inf_cert),
  }
}
