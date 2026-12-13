///|
test "in-memory QPS preserves the problem name" {
  let qps = "NAME DEMO\nROWS\n N obj\nCOLUMNS\n    x obj 0.0\nQUADOBJ\n    x x 2.0\nENDATA\n"
  let report = @browser.run_demo("demo.qps\n--show-x", qps)
  assert_true(report.contains("DEMO"))
  assert_true(report.contains("solved"))
}

///|
test "help and invalid arguments use the same interface as the command line" {
  assert_true(@browser.run_demo("--help", "").has_prefix("usage:"))
  assert_true(@browser.run_demo("--bad-input", "").has_prefix("error:"))
}
