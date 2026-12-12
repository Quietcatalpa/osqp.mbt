# OSQP golden data

## Input-validation comparisons

The synthetic cases in [validation_test.mbt](../../validation_test.mbt) use
the C validation paths in `codegen/codegen_src/src/auxil.c` and `osqp_api.c`
from OSQP Python 1.1.3. Test comments record exceptions observed in public
`setup` and the builtin constructor, and integer codes returned by builtin
update methods. The high-level Python wrapper discards the update codes.
These tests use handwritten inputs and assertions.
[OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/),
[Apache-2.0 and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).

## Indexed matrix updates

The `update_*` cases in `solver/solver.json` and `golden_solver_gen_test.mbt`
use the example already present in the solver suite and synthetic sparse QPs
from `tools/gen_golden.py`. The generator solves each initial problem, calls
`solver.update` on the same model, and records the reference solve after each
update. The reference is the built-in C solver distributed with OSQP Python
1.1.3 under Apache-2.0. [OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/),
[license and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).

## Random differential tests

`tools/gen_golden.py` generates 216 synthetic problems with seed `7201` using
NumPy 2.2.6 and SciPy 1.15.3, both BSD-3-Clause. The synthetic inputs are
distributed under the project's Apache-2.0 license. OSQP Python 1.1.3's
built-in C solver (Apache-2.0) supplies the reference for each of the 396 solves.
`solver/random_differential.json` records the matrices in CSC order, the bounds
and costs, settings, update sequences and the result of each solve. Missing
lower and upper bounds and unavailable result entries are stored as `null`.
`golden_random_differential_gen_test.mbt` embeds the inputs and uses the shared
bitwise assertions, including the established OSQP sentinel-to-NaN mapping.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md),
[NumPy and SciPy licenses](../../THIRD_PARTY_LICENSES/Python-Verification-Tools.md).

## Iteration history

`solver/iteration_history.json` and `golden_iteration_history_gen_test.mbt`
reuse the OSQP documentation example and the synthetic 5 × 8 QP from
`tools/gen_golden.py`. For each checkpoint `k`, the generator starts a
fresh OSQP Python 1.1.3 model with `max_iter=k` and polishing disabled.
The documentation example uses fixed ρ. The synthetic QP uses the same
adaptive ρ schedule in both solvers. The C solver supplies the two
residuals, duality gap and current ρ. [OSQP Python 1.1.3 (Apache-2.0)](https://pypi.org/project/osqp/1.1.3/),
[license and attribution](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).

## Index tracking

`tools/gen_golden.py` uses NumPy 2.2.6 and seed `20261211` to generate 12 periods
of synthetic integer basis-point returns for four assets. It writes those returns
and the example weights and turnover limit to `examples/tracking/model/sample_data.mbt`.
The generated sample is distributed under the project's Apache-2.0 license.

`solver/tracking.json` records the inputs, solver settings and results. The C
solver in OSQP Python 1.1.3 (Apache-2.0) solves the auxiliary-variable formulation.
SciPy 1.15.3 SLSQP (BSD-3-Clause) independently minimizes the variance of the
sample active returns using linear constraints for every turnover sign pattern.
`golden_tracking_gen_test.mbt` compares the OSQP diagnostics and solution bit for
bit and the minimum tracking variance to the SLSQP result within `1e-9`.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md),
[NumPy and SciPy licenses](../../THIRD_PARTY_LICENSES/Python-Verification-Tools.md).

## Lasso regression

`tools/gen_golden.py` uses NumPy 2.2.6 with seed `20261211` to synthesize
16 observations of six features and a noisy response from three nonzero
coefficients. It writes the sample and seven penalties to
`examples/lasso/model/sample_data.mbt`. The sample is distributed under the
project's Apache-2.0 license.

`solver/lasso.json` records the sample, solver settings, OSQP 1.1.3 results
and independent reference for the full penalty path. SciPy 1.15.3 builds the
sparse QP matrices. OSQP's C solver updates the linear cost and warm-starts
from its previous primal and dual solution at each new penalty.

The Python coordinate descent reference works directly in the coefficients
from a zero start for every penalty. It minimizes one coordinate at a time by
soft-thresholding and stops when the maximum absolute KKT violation is at
most `1e-12`. The generated MoonBit tests in `golden_lasso_gen_test.mbt`
compare the solver diagnostics and vectors bit for bit with OSQP and verify
the nonzero count and original objective against coordinate descent with a
relative objective tolerance of `1e-6`.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md),
[NumPy, SciPy and coordinate descent references](../../THIRD_PARTY_LICENSES/Python-Verification-Tools.md).

## Soft-margin SVM

`tools/gen_golden.py` uses NumPy 2.2.6 with seed `20261211` to draw
two-dimensional jitter for six points in each class. It shifts the two
class centers in opposite directions and writes the sample, labels and
penalty to `examples/svm/model/sample_data.mbt`. The synthetic data and
example code are distributed under the project's Apache-2.0 license.

`solver/svm.json` records the inputs, settings and C solver results from
OSQP Python 1.1.3. It also records the independent primal classifier from
SciPy 1.15.3's `trust-constr` and the maximum analytic KKT violation of
the recovered dual classifier. `golden_svm_gen_test.mbt` checks the status,
diagnostics and solution vectors bit for bit with OSQP, and compares the
classifier's weights and bias to the primal solution within `1e-6`.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md),
[NumPy and SciPy licenses](../../THIRD_PARTY_LICENSES/Python-Verification-Tools.md),
[Cortes and Vapnik's soft-margin formulation](https://link.springer.com/article/10.1007/BF00994018).

## Cart MPC

The cart parameters and constant-acceleration model are synthetic and
distributed under this project's Apache-2.0 license. `tools/gen_golden.py`
writes the parameters to `examples/mpc/model/sample_data.mbt` and independently
assembles the sparse QP with SciPy 1.15.3 (BSD-3-Clause). The C solver in
OSQP Python 1.1.3 (Apache-2.0) solves each measured-state QP both with and
without warm starting. The two solvers reuse their factors and receive
the same bound updates. Only the warm solution advances the trajectory,
after clamping its first acceleration to the actuator limit.

`solver/mpc.json` records the sample, solver settings, the per-step state,
the two raw controls, the applied control, both iteration counts, and
the terminal state and totals. `golden_mpc_gen_test.mbt` checks these results
bit for bit against the runnable MoonBit simulation.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md),
[SciPy license](../../THIRD_PARTY_LICENSES/Python-Verification-Tools.md).

## Maros–Mészáros QPS

`maros_meszaros/maros_meszaros.json` records the seven bundled problems and
their published objectives. The independent Python QPS reader in
`tools/gen_golden.py` builds the matrices and bounds, and the C solver in
OSQP Python 1.1.3 (Apache-2.0) supplies the reference results. The objective
adds the QPS constant. Unavailable certificate entries are recorded as
`null` after mapping OSQP's sentinel to NaN. `golden_qps_gen_test.mbt`
checks the parsed inputs and solve results on both backends.
[QPS sources and published values](../maros_meszaros/SOURCE.md),
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).

## Reviewer quick start

The [three-asset portfolio QPS](../../examples/quickstart/problem.qps) uses
synthetic inputs written for this Apache-2.0 project. `tools/gen_golden.py`
reads it with the independent Python QPS reader and runs the C solver from
OSQP Python 1.1.3 with the settings in the reviewer request. It writes the
reference to `solver/quickstart.json` and `golden_quickstart_gen_test.mbt`.
The test uses the MoonBit library API and compares the solver results bit for
bit. The CLI output fixture is captured from the MoonBit CLI.
[OSQP license](../../THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md).
