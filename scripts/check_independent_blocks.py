"""Compare two release CLIs on independent weighted LP, QP and binary blocks.

Run with the baseline and candidate paths. Each timed process reads the input,
solves and writes a fresh point. Validation and model generation are untimed.
Exit unsuccessfully if the candidate misses any verification check.
"""

import argparse
import csv
import itertools
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def block(kind, i):
    if kind == "balance":
        weights = [-1, 2, 3, 4]
        costs = [5] + [-weights[j] * (1 + (i + j) % 4) for j in range(1, 4)]
        return costs, [0] * 4, [math.inf] * 4, [(weights, 12)]
    if kind == "milp":
        return ([-6.25, -5.5, -3.25, -5.75, -1.25, -3.5], [0] * 6, [1] * 6,
                [([5, 4, 2, 4, 1, 1], 7), ([1, 3, 7, 5, 4, 2], 7), ([5, 4, 7, 1, 4, 2], 7)])
    cols = range(8 * i, 8 * i + 8)
    return ([-1 - (j * 19 + 3) % 67 for j in cols],
            [1 + j % 5 if kind == "qp" else 0 for j in cols],
            [1 + j % 3 for j in cols],
            [([1 + j * 13 % 7 for j in cols], 16 + i % 4)])


def cost(c, h, x):
    return math.fsum((a + 0.5 * b * v) * v for a, b, v in zip(c, h, x, strict=True))


def optimum(kind, data):
    c, h, upper, rows = data
    if kind == "milp":
        return min(cost(c, h, x) for x in itertools.product((0, 1), repeat=len(c))
                   if all(math.sumprod(a, x) <= b for a, b in rows))
    (a, b), = rows
    if kind == "balance":
        # Buying another unit of capacity costs 5. Each unit returns at most 4.
        return b * min(v / w for v, w in zip(c, a, strict=True) if w > 0)
    if kind == "lp":
        x = [0.] * len(c)
        for j in sorted(range(len(c)), key=lambda j: c[j] / a[j]):
            x[j] = min(upper[j], b / a[j])
            b -= x[j] * a[j]
    else:
        lo, hi = 0., max(-v for v in c)
        for _ in range(64):
            mid = (lo + hi) / 2
            x = [min(u, max(0., (-v - mid * w) / q))
                 for v, w, q, u in zip(c, a, h, upper, strict=True)]
            if math.sumprod(a, x) > b:
                lo = mid
            else:
                hi = mid
    return cost(c, h, x)


def write_model(path, kind, blocks):
    rows, cols, bounds, rhs, hessian = [], [], [], [], []
    for i, (c, h, upper, limits) in enumerate(blocks):
        for k, (_, b) in enumerate(limits):
            rows.append(f" L R{i}_{k}")
            rhs.append(f" RHS1 R{i}_{k} {b}")
        for j, v in enumerate(c):
            name = f"X{i}_{j}"
            cols.append(f" {name} OBJ {v}")
            for k, (a, _) in enumerate(limits):
                cols.append(f" {name} R{i}_{k} {a[j]}")
            if math.isfinite(upper[j]):
                bounds.append(f" BV B {name}" if kind == "milp" else f" UP B {name} {upper[j]}")
            if h[j]:
                hessian.append(f" {name} {name} {h[j]}")
    path.write_text("\n".join(["NAME blocks", "ROWS", " N OBJ", *rows, "COLUMNS", *cols,
                               "RHS", *rhs, *(["BOUNDS", *bounds] if bounds else []),
                               *(["QUADOBJ", *hessian] if hessian else []), "ENDATA", ""]))


def verify(point, blocks, kind, reference, reported):
    values = {k: float(v) for k, v in (line.split() for line in point.read_text().splitlines())}
    costs = []
    miss = 0.
    for i, (c, h, upper, rows) in enumerate(blocks):
        x = [values.pop(f"X{i}_{j}") for j in range(len(c))]
        if not all(map(math.isfinite, x)) or (kind == "milp" and not set(x) <= {0., 1.}):
            raise ValueError(f"invalid block {i}")
        for v, u in zip(x, upper, strict=True):
            miss = max(miss, -v, v - u)
        for a, b in rows:
            miss = max(miss, (math.sumprod(a, x) - b) / (1 + abs(b)))
        costs.append(cost(c, h, x))
    actual = math.fsum(costs)
    error = abs(actual - reference) / max(1., abs(reference))
    if values or not math.isclose(actual, reported, rel_tol=1e-12):
        raise ValueError((actual, reported, reference, miss, error))
    return miss, error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--rounds", type=int, default=5)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if args.rounds < 1:
        parser.error("round count must be positive")
    writer.writerow(["case", "round", "build", "status", "verified", "wall_s", "solve_s", "iterations",
                     "nodes", "violation", "objective_error"])
    failed = False
    with tempfile.TemporaryDirectory() as tmp:
        for kind, count in [("lp", 1000), ("qp", 1000), ("milp", 256), ("milp", 512),
                            ("balance", 8192)]:
            blocks = [block(kind, i) for i in range(count)]
            reference = math.fsum(optimum(kind, data) for data in blocks)
            case = f"{kind}-{count}"
            path = Path(tmp) / (case + (".qps" if kind == "qp" else ".mps"))
            write_model(path, kind, blocks)
            pair = [("before", args.before), ("after", args.after)]
            for trial in range(1, args.rounds + 1):
                for label, binary in pair if trial % 2 else reversed(pair):
                    point = Path(tmp) / f"{case}-{label}-{trial}.tsv"
                    command = [binary.resolve(), "solve", path, "--solution", point, "--method",
                               "milp" if kind == "milp" else "auto", "--tolerance", "1e-8",
                               "--time-limit", "5" if kind == "balance" else "1"]
                    start = time.perf_counter()
                    run = subprocess.run(command, text=True, stdout=subprocess.PIPE, timeout=10)
                    wall = time.perf_counter() - start
                    fields = dict(line.split(maxsplit=1) for line in run.stdout.splitlines())
                    status = fields["status"]
                    if run.returncode == 0 and status == "Optimal":
                        checks = verify(point, blocks, kind, reference, float(fields["objective"]))
                    elif run.returncode == 1 and status in {"TimeLimit", "NodeLimit", "IterationLimit"}:
                        checks = ("", "")
                    else:
                        raise ValueError(run.stdout)
                    verified = status == "Optimal" and max(checks) <= 1e-8
                    if label == "after" and not verified:
                        failed = True
                    writer.writerow([case, trial, label, status, verified, wall, fields["time"].split()[0],
                                     fields["iterations"].split()[0], fields.get("nodes", ""), *checks])
                    sys.stdout.flush()
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
