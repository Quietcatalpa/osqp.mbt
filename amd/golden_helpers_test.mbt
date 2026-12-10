///|
/// The ordering must be exactly the one SuiteSparse AMD produced.
fn check_amd(
  n~ : Int32,
  ap~ : FixedArray[Int32],
  ai~ : FixedArray[Int32],
  perm~ : FixedArray[Int32],
) -> Unit raise Error {
  assert_eq(@amd.order(n, ap, ai), perm)
}
