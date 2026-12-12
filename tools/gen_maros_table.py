"""Run the solver benchmark and print or refresh both README result tables."""

import argparse
import json
import sys

import osqp

from bench_solver import TARGETS, add_samples_argument, check_parity, render_performance_table, run_suite, write_samples
from gen_golden import GOLDEN, ROOT


def render_maros_table(golden, runs):
    lines = [
        "| Problem | Variables | Constraints | Status | Iterations | Objective | Published optimum | "
        "Relative error | Bitwise vs OSQP 1.1.3 |",
        "|---|---:|---:|---|---:|---:|---:|---:|---|",
    ]
    for name, expected in golden.items():
        # Golden dimensions count source QPS rows. Setup also gets one bound row
        # per variable, as in the original independent QPS reader.
        reference = expected | {"m": expected["m"] + expected["n"]}
        for target in TARGETS:
            check_parity(name, target, runs[target][name], reference)
        objective = runs["c"][name]["objective"]
        record = runs["c"][name]["record"]
        optimum = expected["published"]
        relative_error = abs(objective - optimum) / abs(optimum) if optimum else None
        relative = "&mdash;" if relative_error is None else f"{relative_error:.3e}"
        lines.append(
            f"| {name} | {expected['n']} | {expected['m']} | {record['status']} | {record['iter']} | "
            f"{objective:.12g} | {optimum:.10g} | {relative} | Yes |"
        )
    return "\n".join(lines)


def replace_table(readme, name, table):
    start = f"<!-- {name}:start -->"
    end = f"<!-- {name}:end -->"
    before, marker, remainder = readme.partition(start)
    _, closing_marker, after = remainder.partition(end)
    if not marker or not closing_marker:
        raise ValueError(f"README.md is missing the {name} markers")
    return f"{before}{start}\n{table}\n{end}{after}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace both generated tables in README.md")
    add_samples_argument(parser)
    args = parser.parse_args()
    try:
        golden_path = GOLDEN / "maros_meszaros" / "maros_meszaros.json"
        golden = json.loads(golden_path.read_text(encoding="utf-8"))
        runs = run_suite()
        maros = render_maros_table(golden, runs)
        performance = render_performance_table(runs)
        if args.samples:
            write_samples(args.samples, runs)
        if args.write:
            path = ROOT / "README.md"
            readme = path.read_text(encoding="utf-8")
            readme = replace_table(readme, "maros-meszaros-table", maros)
            readme = replace_table(readme, "solver-performance-table", performance)
            path.write_text(readme, encoding="utf-8", newline="\n")
        print(maros, performance, sep="\n\n")
    except (OSError, RuntimeError, ValueError, osqp.OSQPException) as error:
        sys.exit(f"benchmark error: {error}")


if __name__ == "__main__":
    main()
