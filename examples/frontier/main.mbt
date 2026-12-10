///|
/// Efficient frontier of eight asset classes; see examples/portfolio.
///
///   moon run examples/frontier
fn main {
  let targets = [0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.12]
  let points = @portfolio.frontier(targets) catch { _ => panic() }
  println(
    "target  status                 return    risk    iters   largest weights",
  )
  for pt in points {
    let line = StringBuilder()
    line.write_string(pad(pct(pt.target), 8))
    line.write_string(pad(pt.status, 23))
    if pt.status == "solved" {
      line.write_string(pad(pct(pt.ret), 10))
      line.write_string(pad(pct(pt.risk), 8))
      line.write_string(pad(pt.iterations.to_string(), 8))
      // the three largest positions
      let idx = Array::makei(pt.weights.length(), i => i)
      idx.sort_by((a, b) => pt.weights[b].compare(pt.weights[a]))
      for k in 0..<3 {
        let i = idx[k]
        if pt.weights[i] > 0.005 {
          line.write_string("\{@portfolio.names[i]} \{pct(pt.weights[i])}  ")
        }
      }
    } else {
      line.write_string(
        "(no long-only portfolio with 40% caps earns this much)",
      )
    }
    println(line.to_string())
  }
}

///|
fn pct(x : Double) -> String {
  let r = (x * 1000.0).round() / 10.0
  let s = r.to_string()
  (if s.contains(".") { s } else { s + ".0" }) + "%"
}

///|
fn pad(s : String, w : Int32) -> String {
  if s.length() >= w {
    s + " "
  } else {
    s + " ".repeat(w - s.length())
  }
}
