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
fn render_report(
  problem : @qps.QpsProblem,
  info : @osqp.Info,
  x : FixedArray[Double],
  show_x : Bool,
) -> String {
  let out = StringBuilder()
  out.write_string(
    "problem     \{problem.name} (\{plural(problem.var_names.length(), "variable")}, \{plural(problem.con_names.length(), "constraint")})\n",
  )
  out.write_string("status      \{info.status.message()}\n")
  // Keep numeric codes aligned with internal `polish_*` constants in `settings.mbt`.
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
  let has_iterate = info.status == Solved ||
    info.status == SolvedInaccurate ||
    info.status == MaxIterReached
  if has_iterate {
    out.write_string("objective   \{sci(info.obj_val + problem.c0)}\n")
  }
  out.write_string(
    "residuals   primal \{sci(info.prim_res)}, dual \{sci(info.dual_res)}\n",
  )
  if show_x && has_iterate {
    for j in 0..<problem.var_names.length() {
      out.write_string("  \{problem.var_names[j]} = \{x[j]}\n")
    }
  }
  out.to_string()
}
