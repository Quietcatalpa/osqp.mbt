///|
/// `moon run cmd/main -- testdata/maros_meszaros/HS21.QPS --polish`
fn main {
  let all = @env.args()
  // drop the program path (and the script path under node)
  let mut start = 1
  if all.length() > 1 &&
    (all[1].has_suffix(".js") || all[1].has_suffix(".wasm")) {
    start = 2
  }
  let argv = all[start:].to_owned()
  let out = @cli.run(argv, path => @fs.read_file_to_string(path)) catch {
    @cli.Usage(msg) => {
      println("error: " + msg)
      @env.exit(2)
    }
  }
  println(out.trim_end(chars="\n").to_owned())
}
