///|
fn ParseState::finish(self : ParseState) -> QpsProblem raise QpsError {
  let n = self.var_names.length()
  let m = self.con_names.length()
  let cl = FixedArray::make(m, 0.0)
  let cu = FixedArray::make(m, 0.0)
  for i in 0..<m {
    let (lo, hi) = self.row_bounds(i)
    cl[i] = lo
    cu[i] = hi
  }
  let p = @csc.CscMatrix::from_triplets(n, n, self.qr, self.qc, self.qv) catch {
    _ => raise Syntax(line=0, message="bad Hessian entries")
  }
  let a = @csc.CscMatrix::from_triplets(m, n, self.ar, self.ac, self.av) catch {
    _ => raise Syntax(line=0, message="bad constraint entries")
  }
  {
    name: self.name,
    var_names: self.var_names,
    con_names: self.con_names,
    p,
    q: FixedArray::from_array(self.c),
    c0: self.c0,
    a,
    cl,
    cu,
    lb: FixedArray::from_array(self.lb),
    ub: FixedArray::from_array(self.ub),
  }
}

///|
fn ParseState::row_bounds(self : ParseState, i : Int32) -> (Double, Double) {
  let inf = @double.infinity
  let b = self.rhs.get(i).unwrap_or(0.0)
  let kind = self.row_type.get(self.con_names[i]).unwrap_or("E")
  let (lo, hi) = match kind {
    "E" => (b, b)
    "L" => (-inf, b)
    _ => (b, inf)
  }
  match self.ranges.get(i) {
    None => (lo, hi)
    Some(r) =>
      match kind {
        "E" => if r > 0.0 { (b, b + r) } else { (b + r, b) }
        "L" => (b - r.abs(), b)
        _ => (b, b + r.abs())
      }
  }
}
