"""Run the Maros-Meszaros benchmark and print or refresh the README table."""

import argparse
import json
import math
import statistics
import struct
import subprocess

from gen_golden import GOLDEN, MM_SETTINGS, ROOT


TARGETS = ("wasm-gc", "js")
START = "<!-- maros-meszaros-table:start -->"
END = "<!-- maros-meszaros-table:end -->"


def run_benchmark(target, names):
    settings = [str(MM_SETTINGS[k]) for k in ("eps_abs", "eps_rel", "polishing", "max_iter")]
    paths = [f"testdata/maros_meszaros/{name}.QPS" for name in names]
    result = subprocess.run(
        ["moon", "run", "--frozen", "--release", "--target", target,
         "tools/maros_meszaros", "--", *settings, *paths],
        cwd=ROOT, check=True, stdout=subprocess.PIPE, encoding="utf-8",
    )
    return dict(zip(names, json.loads(result.stdout), strict=True))


def from_bits(bits):
    return struct.unpack(">d", struct.pack(">q", int(bits)))[0]


def same_bits(bits, expected):
    if expected is None or math.isnan(expected):
        return math.isnan(from_bits(bits))
    return struct.pack(">q", int(bits)) == struct.pack(">d", expected)


def matches_golden(row, golden):
    actual, expected = row["record"], golden["record"]
    for field in ("status", "iter", "rho_updates", "status_polish"):
        if actual[field] != expected[field]:
            return False
    for field in ("values", "x", "y", "prim_inf_cert", "dual_inf_cert"):
        got, want = actual[field], expected[field]
        if len(got) != len(want) or not all(same_bits(a, b) for a, b in zip(got, want)):
            return False
    return all(same_bits(row[k], golden[k]) for k in ("c0", "objective"))


def summary(row):
    return row["n"], row["m"], row["record"]["status"], row["record"]["iter"], row["objective"]


def render_table(golden, results):
    lines = [
        "| Problem | Variables | Constraints | Status | Iterations | Objective | Published optimum | "
        "Relative error | Bitwise vs OSQP 1.1.3 | wasm-gc (&micro;s) | JS (&micro;s) |",
        "|---|---:|---:|---|---:|---:|---:|---:|---|---:|---:|",
    ]
    for name, reference in golden.items():
        wasm, js = (results[target][name] for target in TARGETS)
        if summary(wasm) != summary(js):
            raise ValueError(f"{name}: backends disagree on the reported solve")
        n, m, status, iterations, objective_bits = summary(wasm)
        if (n, m) != (reference["n"], reference["m"]):
            raise ValueError(f"{name}: QPS dimensions differ from the reference")
        objective = from_bits(objective_bits)
        optimum = reference["published"]
        relative_error = abs(objective - optimum) / abs(optimum) if optimum else None
        relative = "&mdash;" if relative_error is None else f"{relative_error:.3e}"
        matching = [target for target in TARGETS if matches_golden(results[target][name], reference)]
        parity = {0: "No", 1: ", ".join(matching) + " only", 2: "Yes"}[len(matching)]
        elapsed = [statistics.median(row["samples_us"]) for row in (wasm, js)]
        lines.append(
            f"| {name} | {n} | {m} | {status} | {iterations} | {objective:.12g} | {optimum:.10g} | "
            f"{relative} | {parity} | {elapsed[0]:.2f} | {elapsed[1]:.2f} |"
        )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the generated table in README.md")
    args = parser.parse_args()
    golden_path = GOLDEN / "maros_meszaros" / "maros_meszaros.json"
    golden = json.loads(golden_path.read_text(encoding="utf-8"))
    results = {target: run_benchmark(target, golden) for target in TARGETS}
    table = render_table(golden, results)
    if args.write:
        readme = ROOT / "README.md"
        before, _, old_table_and_after = readme.read_text(encoding="utf-8").partition(START)
        if not old_table_and_after or END not in old_table_and_after:
            raise ValueError("README.md is missing the generated table markers")
        _, _, after = old_table_and_after.partition(END)
        readme.write_text(f"{before}{START}\n{table}\n{END}{after}", encoding="utf-8", newline="\n")
    print(table)


if __name__ == "__main__":
    main()
