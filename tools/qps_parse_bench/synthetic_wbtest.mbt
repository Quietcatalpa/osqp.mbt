///|
test "synthetic QPS has the same CSC layout and exact values" {
  for n in [4000, 20000] {
    let problem = @qps.parse(synthetic_qps(n))
    let offsets = FixedArray::makei(n + 1, i => i)
    let indices = FixedArray::makei(n, i => i)
    assert_eq(problem.name, "SYNTH")
    assert_eq(problem.var_names, Array::makei(n, i => "X\{i}"))
    assert_eq(problem.con_names, Array::makei(n, i => "R\{i}"))
    assert_eq(problem.c0.reinterpret_as_int64(), 0L)
    assert_eq(problem.p.m, n)
    assert_eq(problem.p.n, n)
    assert_eq(problem.a.m, n)
    assert_eq(problem.a.n, n)
    assert_eq(problem.p.p, offsets)
    assert_eq(problem.a.p, offsets)
    assert_eq(problem.p.i, indices)
    assert_eq(problem.a.i, indices)
    let p_bits = 2.0.reinterpret_as_int64()
    let a_bits = 1.25.reinterpret_as_int64()
    let positive_infinity_bits = 0x7ff0000000000000L
    for
      (values, bits) in [
        (problem.p.x, p_bits),
        (problem.a.x, a_bits),
        (problem.q, 0L),
        (problem.cl, 0L),
        (problem.cu, positive_infinity_bits),
        (problem.lb, 0L),
        (problem.ub, positive_infinity_bits),
      ] {
      assert_eq(values.length(), n)
      for value in values {
        assert_eq(value.reinterpret_as_int64(), bits)
      }
    }
  }
}
