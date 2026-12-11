# OSQP golden data

## Indexed matrix updates

The `update_*` cases in `solver/solver.json` and `golden_solver_gen_test.mbt`
use the example already present in the solver suite and synthetic sparse QPs
from `tools/gen_golden.py`. The generator solves each initial problem, calls
`solver.update` on the same model, and records the reference solve after each
update. The reference is the built-in C solver distributed with OSQP Python
1.1.3 under Apache-2.0. [OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/),
[license and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).

## Iteration history

`solver/iteration_history.json` and `golden_iteration_history_gen_test.mbt`
reuse the OSQP documentation example and the synthetic 5 × 8 QP from
`tools/gen_golden.py`. For each checkpoint `k`, the generator starts a
fresh OSQP Python 1.1.3 model with `max_iter=k` and polishing disabled.
The documentation example uses fixed ρ. The synthetic QP uses the same
adaptive ρ schedule in both solvers. The C solver supplies the two
residuals, duality gap and current ρ. [OSQP Python 1.1.3 (Apache-2.0)](https://pypi.org/project/osqp/1.1.3/),
[license and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).
