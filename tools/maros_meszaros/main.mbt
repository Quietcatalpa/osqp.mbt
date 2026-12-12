///|
fn main {
  let args = @env.args()
  let start = if args.length() > 1 &&
    (args[1].has_suffix(".js") || args[1].has_suffix(".wasm")) {
    2
  } else {
    1
  }
  if args.length() != start + 1 {
    println(
      "usage: moon run --frozen --release tools/maros_meszaros -- INPUTS.json",
    )
    @env.exit(2)
  }
  let path = args[start]
  let results = run_benchmark(read_inputs(path)) catch {
    err => {
      let message = match err {
        @fs.IOError(message) => "cannot read input file: \{message}"
        InvalidInput(message) => message
        CaseFailed(name, err) => "case \{name}: \{err}"
        _ => err.to_string()
      }
      println("benchmark error in \{path}: \{message}")
      @env.exit(1)
    }
  }
  println(@json.ToJson::to_json(results).stringify())
}
