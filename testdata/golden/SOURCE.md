# Indexed matrix update golden data

The `update_*` cases in `solver/solver.json` and `golden_solver_gen_test.mbt`
use the example already present in the solver suite and synthetic sparse QPs
from `tools/gen_golden.py`. The generator solves each initial problem, calls
`solver.update` on the same model, and records the reference solve after each
update. The reference is the built-in C solver distributed with OSQP Python
1.1.3 under Apache-2.0. [OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/),
[license and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).
