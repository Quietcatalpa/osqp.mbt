"""Compare fresh random problems with the original OSQP, bit for bit.

    python tools/fuzz_osqp.py [--problems 150] [--seed 1] [--target js]

Every problem is solved three times: after setup, after a change of q, l and u,
and after a change of the values in P and A. Unlike the fixed cases of the test
suite, the problems have up to 220 variables and include linear programs,
infeasible and unbounded problems, data scaled over eight orders of magnitude,
duplicate rows, empty rows and columns, and random solver settings. Status,
counts, objectives, residuals, solutions and certificates must agree exactly.
Needs Moon, Node.js for the js target, and tools/requirements.txt.
"""
import argparse
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import osqp
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
UNAVAILABLE = 2143289344.0  # What OSQP stores instead of NaN, see README.
INFO = ("obj_val", "dual_obj_val", "duality_gap", "prim_res", "dual_res",
        "rho_estimate", "rel_kkt_error", "primdual_int")
KINDS = ["random", "random", "sparse", "lp", "equality", "infeasible", "unbounded",
         "scaled", "duplicates", "holes", "box", "tiny"]


def sparse_normal(rng, rows, cols, density):
    state = np.random.RandomState(int(rng.integers(1 << 30)))
    return sp.random(rows, cols, density, random_state=state, data_rvs=rng.standard_normal).tocsc()


def random_problem(rng):
    """`(kind, P, q, A, l, u)` with P upper triangular."""
    kind = str(rng.choice(KINDS))
    n, m = int(rng.integers(2, 40)), int(rng.integers(1, 60))
    density = float(rng.choice([0.15, 0.5, 1.0]))
    if kind == "sparse":
        n, m, density = int(rng.integers(100, 221)), int(rng.integers(80, 300)), 0.02
    elif kind == "tiny":
        n, m, density = int(rng.integers(1, 4)), int(rng.integers(1, 4)), 1.0
    root = sparse_normal(rng, n, n, density)
    P = (root @ root.T + float(rng.choice([0, 1e-2])) * sp.eye(n)).tocsc()
    q = rng.normal(size=n)
    A = sparse_normal(rng, m, n, density)

    # Bounds around a feasible point: two-sided, one-sided and equality rows.
    x = rng.normal(size=n)
    z = A @ x
    l, u = z - rng.exponential(size=m), z + rng.exponential(size=m)
    side = rng.uniform(size=m)
    l[side < 0.25], u[side > 0.75] = -np.inf, np.inf
    equality = (side > 0.45) & (side < 0.6)
    l[equality] = u[equality] = z[equality]

    if kind == "lp":
        P = sp.csc_matrix((n, n))
        A, l, u = sp.vstack([A, sp.eye(n)]), np.r_[l, x - 5], np.r_[u, x + 5]
    elif kind == "equality":
        rows = min(m, max(1, n - 1))
        A, l, u = A[:rows], z[:rows].copy(), z[:rows].copy()
    elif kind == "infeasible":
        A, l, u = sp.vstack([A, A[:1]]), np.r_[l, z[0] + 50], np.r_[u, np.inf]
        l[0], u[0] = -np.inf, z[0]
    elif kind == "unbounded":
        P, A = P.tolil(), A.tolil()
        P[-1, :] = P[:, -1] = A[:, -1] = 0
        q[-1] = -3.0
    elif kind == "scaled":
        cols, rows = 10.0 ** rng.uniform(-4, 4, n), 10.0 ** rng.uniform(-3, 3, m)
        P, q = sp.diags(cols) @ P @ sp.diags(cols), q * cols
        A, l, u = sp.diags(rows) @ A @ sp.diags(cols), l * rows, u * rows
    elif kind == "duplicates":
        A, l, u = sp.vstack([A, A]), np.r_[l, l], np.r_[u, u]
    elif kind == "holes" and min(n, m) > 3:
        A = A.tolil()
        A[:, 1] = A[2, :] = 0
        l[2], u[2] = -1, 1
    elif kind == "box":
        A, l, u = sp.eye(n), -rng.exponential(size=n), rng.exponential(size=n)

    P, A = sp.triu(P).tocsc(), sp.csc_matrix(A)
    for matrix in (P, A):
        matrix.eliminate_zeros()
        matrix.sort_indices()
    return kind, P, q, A, l, u


def random_settings(rng):
    eps = float(rng.choice([1e-3, 1e-5, 1e-8]))
    return dict(eps_abs=eps, eps_rel=eps, max_iter=int(rng.choice([50, 4000, 4000, 20000])),
                polishing=bool(rng.integers(2)), scaling=int(rng.choice([0, 3, 10, 10])),
                alpha=float(rng.choice([1.0, 1.6, 1.8])), rho=float(rng.choice([1e-3, 0.1, 0.1, 10.0])),
                adaptive_rho=int(rng.uniform() < 0.8), check_termination=int(rng.choice([1, 10, 25, 25])),
                check_dualgap=bool(rng.uniform() < 0.8))


def random_updates(rng, problem):
    """New `(q, l, u)` and new stored values `(Px, Ax)` for a problem."""
    _, P, q, A, l, u = problem
    size = 1 + np.minimum(abs(np.nan_to_num(l, neginf=0)), abs(np.nan_to_num(u, posinf=0)))
    shift = 0.1 * size * rng.normal(size=len(l))
    # Widening some rows turns equalities into inequalities.
    vectors = (q * (1 + 0.2 * rng.normal(size=len(q))), l + shift - size * (rng.uniform(size=len(l)) < 0.2), u + shift)
    values = (P.data * np.exp(rng.normal()), A.data * (1 + 0.05 * rng.normal(size=A.nnz)))
    return vectors, values


def tokens(case):
    """The case in the order that tools/fuzz/main.mbt reads it."""
    (_, P, q, A, l, u), s, (vectors, values) = case
    yield from (P.shape[0], A.shape[0])
    for matrix, following in ((P, [q]), (A, [l, u])):
        yield from (matrix.nnz, *matrix.indptr, *matrix.indices)
        for numbers in (matrix.data, *following):
            yield from map(float, numbers)
    yield from (s["eps_abs"], s["max_iter"], int(s["polishing"]), s["scaling"], s["alpha"], s["rho"],
                s["adaptive_rho"], s["check_termination"], int(s["check_dualgap"]))
    for numbers in (*vectors, *values):
        yield from map(float, numbers)


def pattern(numbers):
    """Raw bits, with a single pattern for NaN and values OSQP marks as unavailable."""
    numbers = np.array(numbers, dtype=float)
    numbers[np.isnan(numbers) | (numbers == UNAVAILABLE)] = np.nan
    return tuple(numbers.view(np.int64))


def moonbit(cases, target):
    """The results of the port, three per case."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "problems.txt"
        lines = [str(len(cases))] + [str(t) for case in cases for t in tokens(case)]
        path.write_text("\n".join(lines), encoding="utf-8", newline="\n")
        out = subprocess.run(["moon", "run", "--release", "--target", target, "tools/fuzz", "--", str(path)],
                             cwd=ROOT, stdout=subprocess.PIPE, encoding="utf-8", check=True).stdout
    for line in out.splitlines():
        status, iterations, rho_updates, polish, *numbers = line.split("|")
        yield (status, int(iterations), int(rho_updates), int(polish),
               *(pattern(np.array(bits.split(), dtype=np.int64).view(float)) for bits in numbers))


def reference(cases):
    """The results of the original C code, three per case."""
    for (_, P, q, A, l, u), settings, ((new_q, new_l, new_u), (new_p, new_a)) in cases:
        solver = osqp.OSQP()
        solver.setup(P=P, q=q, A=A, l=l, u=u, verbose=False, **settings)
        for update in ({}, dict(q=new_q, l=new_l, u=new_u), dict(Px=new_p, Ax=new_a)):
            solver.update(**update)
            result = solver.solve(raise_error=False)
            info = result.info
            yield (info.status, info.iter, info.rho_updates, info.status_polish,
                   *map(pattern, ([getattr(info, name) for name in INFO], result.x, result.y,
                                  result.prim_inf_cert, result.dual_inf_cert)))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--problems", type=int, default=150)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--target", default="js", choices=["js", "wasm-gc", "wasm", "native"])
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    cases = []
    for _ in range(args.problems):
        problem = random_problem(rng)
        cases.append((problem, random_settings(rng), random_updates(rng, problem)))
    statuses, failures = Counter(), 0
    for k, (ours, want) in enumerate(zip(moonbit(cases, args.target), reference(cases), strict=True)):
        statuses[want[0]] += 1
        if ours != want:
            failures += 1
            problem, settings, _ = cases[k // 3]
            print(f"problem {k // 3} ({problem[0]}), solve {k % 3 + 1}: {ours[:4]} instead of {want[:4]}, {settings}")
    solves = statuses.total()
    print(f"seed {args.seed}, {args.target}: {solves - failures} of {solves} solves bit-identical to OSQP "
          f"{osqp.__version__}\n  " + ", ".join(f"{count} {status}" for status, count in statuses.most_common()))
    sys.exit(failures > 0)


if __name__ == "__main__":
    main()
