///|
fn synthetic_qps(n : Int32) -> String {
  let text = StringBuilder()
  text.write_string("NAME SYNTH\r\nROWS\r\n N OBJ\r\n")
  for i in 0..<n {
    text.write_string(" G R\{i}\r\n")
  }
  text.write_string("COLUMNS\r\n")
  for i in 0..<n {
    text.write_string(" X\{i}\tR\{i}\t1.25\r\n")
  }
  text.write_string("QUADOBJ\r\n")
  for i in 0..<n {
    text.write_string(" X\{i}\tX\{i}\t2.0\r\n")
  }
  text.write_string("ENDATA\r\n")
  text.to_string()
}

///|
fn measure(n : Int32) -> Double raise {
  let text = synthetic_qps(n)
  let parses_per_batch = 10
  let warmup_batches = 4
  let measured_batches = 11
  let expected_nnz = parses_per_batch * (n + n)
  let samples : Array[Double] = []
  for batch in 0..<(warmup_batches + measured_batches) {
    let mut nnz = 0
    let start = @bench.monotonic_clock_start()
    for _ in 0..<parses_per_batch {
      let problem = @qps.parse(text)
      nnz += problem.a.nnz() + problem.p.nnz()
    }
    let elapsed_us = @bench.monotonic_clock_end(start)
    guard nnz == expected_nnz else {
      fail(
        "n=\{n}, batch=\{batch + 1}: expected \{expected_nnz} entries, got \{nnz}",
      )
    }
    if batch >= warmup_batches {
      samples.push(elapsed_us / parses_per_batch.to_double())
    }
  }
  samples.sort()
  samples[measured_batches / 2]
}

///|
fn main {
  for n in [4000, 20000] {
    let median_us = measure(n)
    println("n=\{n} median_us_per_parse=\{median_us}")
  }
}
