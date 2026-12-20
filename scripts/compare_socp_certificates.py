# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["clarabel==0.11.1", "numpy==2.5.5", "scipy==1.18.1", "scs==3.3.2"]
# ///
"""Compare certificate recovery on identical mixed cone programs and CBLIB."""

import argparse
import csv
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import compare_cblib as cb
import numpy as np
from scipy import sparse

TOL = 1e-8
GAP = 1e-5
LIMIT = 0.5
SOLVERS = ("jkopt", "clarabel", "scs")
BINARY = cb.ROOT / "target/release/examples/audit_socp"


def mixed(n, slope, blocked):
    # Minimize t + v/4 per block. At the optimum v=1, u=d-1, and
    # t + 1 = hypot(1, slope) * u. A cap of 0 makes the first block impossible.
    base = sparse.csr_matrix(
        [
            [0, 1, 1],
            [1, 0, 0],
            [0, 1, 0],
            [0, slope, 0],
            [0, 0, 1],
            [1, 0, 0],
        ],
        dtype=float,
    )
    a = sparse.kron(sparse.eye(n), base, format="csr")
    demands = 3 + np.arange(n) % 4
    b = np.array([[-d, 1, 0, 0, -1, -10] for d in demands], dtype=float)
    if blocked:
        b[0, 5] = 0
    model = cb.Model(
        1,
        np.tile([1.0, 0.0, 0.25], n),
        0,
        a,
        b.ravel(),
        [("F", 2), ("L+", 1)] * n,
        [("L+", 1), ("Q", 3), ("L-", 2)] * n,
    )
    optimum = float((np.hypot(1, slope) * (demands - 1) - 0.75).sum())
    return model, "infeasible" if blocked else optimum


def cases(public):
    for n in (1, 16, 128, 5, 47):
        for slope in ((0.5, 1.5) if n in (5, 47) else (0.0, 0.75, 1.0)):
            for blocked in (False, True):
                suffix = "blocked" if blocked else "open"
                yield f"mixed-{n}-{slope}-{suffix}", *mixed(n, slope, blocked)
    if public:
        with (cb.ROOT / "benchmarks/cblib.tsv").open() as manifest:
            rows = csv.DictReader(
                (line for line in manifest if not line.startswith("#")), delimiter="\t"
            )
            for row in rows:
                if row["name"] in ("sambal", "sched_50_50_scaled"):
                    model = cb.load(row)
                    assert model.c0 == 0
                    # Lift variable cones to explicit rows so peer prices and
                    # the Rust verifier use the same coordinates.
                    if any(k == "Q" for k, _ in model.var_cones):
                        n = len(model.c)
                        model = model._replace(
                            a=sparse.vstack([model.a, sparse.eye(n)], format="csr"),
                            b=np.r_[model.b, np.zeros(n)],
                            con_cones=model.con_cones + model.var_cones,
                            var_cones=[("F", n)],
                        )
                    yield row["name"], model, None


def audit(path, request):
    result = subprocess.run(
        [BINARY, path],
        input=request,
        capture_output=True,
        check=True,
        text=True,
        timeout=10,
    )
    return json.loads(result.stdout)


def peer(name, model, path):
    prepare = cb.clarabel_solver if name == "clarabel" else cb.scs_solver
    solve, point = prepare(model, TOL, LIMIT)
    start = perf_counter_ns()
    result = solve()
    elapsed = perf_counter_ns() - start
    status, solved, x, y = point(result)
    if solved:
        request = f"point {GAP} " + " ".join(map(str, np.r_[x, y].tolist()))
    elif status in ("PrimalInfeasible", "infeasible"):
        request = f"ray {GAP} " + " ".join(map(str, y.tolist()))
    else:
        return {
            "status": status,
            "solve_ns": elapsed,
            "check_ns": 0,
            "verified": False,
            "bounds": None,
        }
    return audit(path, request) | {"status": status, "solve_ns": elapsed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--public", action="store_true", help="include cached CBLIB inputs"
    )
    parser.add_argument("--rounds", default=5, type=int)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        path = Path(folder) / "model.cone"
        for index, (case, model, expected) in enumerate(cases(args.public)):
            path.write_text(cb.jkopt_input(model)[0])
            for trial in range(args.rounds):
                shift = (trial + index) % len(SOLVERS)
                for name in SOLVERS[shift:] + SOLVERS[:shift]:
                    row = (
                        audit(path, f"solve {GAP} {TOL} {LIMIT}")
                        if name == "jkopt"
                        else peer(name, model, path)
                    )
                    if row["verified"] and expected is not None:
                        if expected == "infeasible":
                            assert row["bounds"] is None
                        else:
                            lo, hi = row["bounds"]
                            assert lo - 1e-10 <= expected <= hi + 1e-10
                    row.update(
                        case=case,
                        trial=trial,
                        solver=name,
                        oracle=expected,
                        in_budget=row["solve_ns"] + row["check_ns"] <= LIMIT * 1e9,
                    )
                    print(json.dumps(row, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
