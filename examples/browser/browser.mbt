///|
/// Run a one-file request in memory. Arguments are separated by newlines.
/// The reader never accesses the filesystem.
#export_name("runDemo")
pub fn run_demo(arguments : String, data : String) -> String {
  let args = arguments.split("\n").map(arg => arg.to_owned()).collect()
  @cli.run(args, _ => data) catch {
    @cli.Usage(msg) => "error: " + msg
  }
}
