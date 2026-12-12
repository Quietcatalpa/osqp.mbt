"""Compare release MoonBit solves with the C solver in OSQP Python 1.1.3."""

import argparse
from contextlib import redirect_stdout
from dataclasses import dataclass
import io
import json
import math
from pathlib import Path
import statistics
import struct
import subprocess
import sys
import tempfile
from time import perf_counter_ns

import osqp

from gen_golden import MM_OPTIMA, MM_SETTINGS, ROOT, read_qps, reference_record, result_code, solver_cases


OSQP_VERSION = "1.1.3"
TARGETS = ("wasm-gc", "js")
BATCH_SIZE = 128
WARMUP_BATCHES = 4
MEASURED_BATCHES = 11
DEFAULT_SETTINGS = dict(eps_abs=1e-3, eps_rel=1e-3, polishing=False, max_iter=4000)


@dataclass
class BenchmarkCase:
    name: str
    problem: tuple
    settings: dict
    c0: float = 0.0

    def inputs(self):
        p, q, a, l, u = self.problem
        return dict(
            name=self.name, p=matrix_input(p), q=list(map(double_bits, q)),
            a=matrix_input(a), l=list(map(double_bits, l)), u=list(map(double_bits, u)),
            c0=double_bits(self.c0), settings=self.settings,
        )

    def setup(self):
        solver = osqp.OSQP(algebra="builtin")
        solver.setup(*self.problem, verbose=False, adaptive_rho=1, **self.settings)
        return solver


def benchmark_cases():
    cases = [
        BenchmarkCase(name, problem, DEFAULT_SETTINGS | settings)
        for name, problem, settings, steps in solver_cases()
        if (name.startswith("random_qp_") or name == "portfolio_40_assets") and not steps
    ]
    for name in sorted(MM_OPTIMA):
        path = ROOT / "testdata" / "maros_meszaros" / f"{name}.QPS"
        *problem, c0 = read_qps(path.read_text(encoding="utf-8"))
        cases.append(BenchmarkCase(name, tuple(problem), MM_SETTINGS | {"polishing": True}, c0))
    for case in cases:
        p, _, a, _, _ = case.problem
        p.sort_indices()
        a.sort_indices()
    return cases


def double_bits(value):
    return str(struct.unpack(">q", struct.pack(">d", value))[0])


def from_bits(bits):
    return struct.unpack(">d", struct.pack(">q", int(bits)))[0]


def same_bits(bits, expected):
    if expected is None or math.isnan(expected):
        return math.isnan(from_bits(bits))
    return bits == double_bits(expected)


def matrix_input(matrix):
    rows, cols = matrix.shape
    return dict(
        rows=rows, cols=cols, pointers=matrix.indptr.tolist(),
        indices=matrix.indices.tolist(), values=list(map(double_bits, matrix.data)),
    )


def measure_c(case):
    samples = []
    for batch in range(WARMUP_BATCHES + MEASURED_BATCHES):
        solvers = [case.setup() for _ in range(BATCH_SIZE)]
        # Call the C binding through the pinned package. The public solve()
        # also builds a Python result object, which is done below for parity.
        solves = [solver._solver.solve for solver in solvers]
        start = perf_counter_ns()
        for solve in solves:
            solve()
        elapsed_ns = perf_counter_ns() - start
        if batch >= WARMUP_BATCHES:
            samples.append(elapsed_ns / (1000 * BATCH_SIZE))
    result = case.setup().solve(raise_error=False)
    _, record = result_code(result)
    p, _, a, _, _ = case.problem
    return dict(
        n=p.shape[0], m=a.shape[0], c0=case.c0, objective=result.info.obj_val + case.c0,
        record=reference_record(result, record), samples_us=samples,
    )


def run_moon(target, path, names):
    run = subprocess.run(
        ["moon", "run", "--frozen", "--release", "--target", target,
         "tools/maros_meszaros", "--", str(path)],
        cwd=ROOT, check=False, stdout=subprocess.PIPE, encoding="utf-8",
    )
    if run.returncode:
        raise RuntimeError(f"MoonBit {target} runner exited with {run.returncode}\n{run.stdout.strip()}")
    rows = json.loads(run.stdout)
    if [row["name"] for row in rows] != names:
        raise ValueError(f"MoonBit {target} returned unexpected cases")
    return {row["name"]: row for row in rows}


def check_parity(name, target, row, reference):
    expected = reference["record"]
    actual = row["record"]
    for field in ("n", "m"):
        if row[field] != reference[field]:
            raise ValueError(f"{name} ({target}): {field} differs from C OSQP")
    for field in ("status", "iter", "rho_updates", "status_polish"):
        if actual[field] != expected[field]:
            raise ValueError(f"{name} ({target}): {field} differs from C OSQP")
    for field in ("values", "x", "y", "prim_inf_cert", "dual_inf_cert"):
        got, want = actual[field], expected[field]
        if len(got) != len(want) or not all(same_bits(a, b) for a, b in zip(got, want)):
            raise ValueError(f"{name} ({target}): {field} differs bitwise from C OSQP")
    for field in ("c0", "objective"):
        if not same_bits(row[field], reference[field]):
            raise ValueError(f"{name} ({target}): {field} differs bitwise from C OSQP")


def run_suite():
    if osqp.__version__ != OSQP_VERSION:
        raise ValueError(f"Expected OSQP Python {OSQP_VERSION}, got {osqp.__version__}")
    cases = benchmark_cases()
    names = [case.name for case in cases]
    config = dict(batch_size=BATCH_SIZE, warmup_batches=WARMUP_BATCHES, measured_batches=MEASURED_BATCHES)
    with tempfile.NamedTemporaryFile(
        mode="w", prefix="osqp-bench-", suffix=".json", encoding="utf-8", delete_on_close=False,
    ) as manifest:
        path = Path(manifest.name)
        manifest.write(json.dumps(dict(cases=[case.inputs() for case in cases], **config)))
        manifest.flush()
        runs = {target: run_moon(target, path, names) for target in TARGETS}
    # HS268 emits a polishing notice even with verbose=False. Keep it in
    # memory so terminal I/O does not dominate that case.
    with redirect_stdout(io.StringIO()):
        runs["c"] = {case.name: measure_c(case) for case in cases}
    for name in names:
        reference = runs["c"][name]
        if reference["record"]["status"] not in ("solved", "primal infeasible"):
            raise ValueError(f"{name}: C OSQP returned {reference['record']['status']}")
        for target in TARGETS:
            check_parity(name, target, runs[target][name], reference)
        for target, results in runs.items():
            samples = results[name]["samples_us"]
            if len(samples) != MEASURED_BATCHES or not all(math.isfinite(t) and t > 0 for t in samples):
                raise ValueError(f"{name} ({target}): invalid timing samples")
    return runs


def render_performance_table(runs):
    lines = [
        f"| Problem | Variables | Constraints | Status | Iterations | wasm-gc (&micro;s) | JS (&micro;s) | C OSQP {OSQP_VERSION} (&micro;s) |",
        "|---|---:|---:|---|---:|---:|---:|---:|",
    ]
    for name, reference in runs["c"].items():
        times = [statistics.median(results[name]["samples_us"]) for results in runs.values()]
        elapsed = " | ".join(f"{time:.2f}" for time in times)
        record = reference["record"]
        lines.append(
            f"| {name} | {reference['n']} | {reference['m']} | {record['status']} | {record['iter']} | {elapsed} |"
        )
    return "\n".join(lines)


def write_samples(path, runs):
    samples = {target: {name: row["samples_us"] for name, row in rows.items()} for target, rows in runs.items()}
    output = dict(
        osqp_version=OSQP_VERSION, unit="microseconds per solve", batch_size=BATCH_SIZE,
        warmup_batches=WARMUP_BATCHES, measured_batches=MEASURED_BATCHES, samples=samples,
    )
    path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")


def add_samples_argument(parser):
    parser.add_argument("--samples", type=Path, help="write the unrounded timing samples to a JSON file")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_samples_argument(parser)
    args = parser.parse_args()
    try:
        runs = run_suite()
        if args.samples:
            write_samples(args.samples, runs)
        print(render_performance_table(runs))
    except (OSError, RuntimeError, ValueError, osqp.OSQPException) as error:
        sys.exit(f"benchmark error: {error}")


if __name__ == "__main__":
    main()
