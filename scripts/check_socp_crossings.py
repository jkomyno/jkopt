# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Check assignment SOCPs with scalar crossings or many tied choices."""

import argparse
import csv
import json
import math
import random
import subprocess
import tempfile
from pathlib import Path

import bench_binary
import compare_cblib as cb
import numpy as np
from scipy import sparse


def instance(rng, scale):
    a, b = [rng.uniform(-1, 1) * scale for _ in range(2)]
    c, d, l0, l1 = [rng.uniform(0, 0.5) * scale**2 for _ in range(4)]
    # For x0 = x, x1 = 1-x the two pieces are L and A*x²+B*x+C.
    # Check endpoints, the stationary point and all real crossings.
    quadratic = (a - b) ** 2 / 4
    slope = c - d + b * (a - b) / 2
    constant = d + b * b / 4
    points = [0.0, 1.0]
    diff = slope - l0 + l1
    if quadratic:
        points.append(-slope / (2 * quadratic))
        disc = diff**2 - 4 * quadratic * (constant - l1)
        if disc >= 0:
            root = -(diff + math.copysign(math.sqrt(disc), diff)) / 2
            if root:
                points.extend([root / quadratic, (constant - l1) / root])
    elif diff:
        points.append((l1 - constant) / diff)

    optimum = min(
        max(l0 * x + l1 * (1 - x), c * x + d * (1 - x) + (a * x + b * (1 - x)) ** 2 / 4)
        for x in points
        if 0 <= x <= 1
    )
    model = cb.Model(
        1,
        np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
        0.0,
        sparse.csr_matrix(
            [
                [1, 1, 0, 0, 0, 0, 0],
                [l0, l1, -1, 1, 0, 0, 0],
                [-c, -d, 1, 0, -1, 0, 0],
                [c, d, -1, 0, 0, -1, 0],
                [a, b, 0, 0, 0, 0, -1],
            ]
        ),
        np.array([-1.0, 0.0, 1.0, 1.0, 0.0]),
        [("L+", 4), ("Q", 3)],
        [("L=", 5)],
    )
    return model, optimum


def ties(seed):
    # Every feasible assignment has load two. The quadratic cost thus
    # equals 2 * groups - L. Each group straddles one, so L = groups
    # is attainable and minimizes the maximum of the two costs.
    rng = np.random.default_rng(seed)
    for groups in [2, 3, 7, 30, 100]:
        for size in [3, 5, 11, 40]:
            n = groups * size
            linear = rng.uniform(0, 2, (groups, size))
            linear[:, 0] *= 0.25
            linear[:, -1] = 2 - linear[:, -1] * 0.25
            linear = linear.flatten()
            cost = 2 - linear - 1 / groups
            a = sparse.lil_matrix((groups + 4, n + 5))
            for g in range(groups):
                a[g, g * size : (g + 1) * size] = 1
            a[groups, :n] = linear
            a[groups + 1, :n] = -cost
            a[groups + 2, :n] = cost
            a[groups + 3, :n] = 2 / groups
            a[groups:, n:] = [
                [-1, 1, 0, 0, 0],
                [1, 0, -1, 0, 0],
                [-1, 0, 0, -1, 0],
                [0, 0, 0, 0, -1],
            ]
            yield (
                cb.Model(
                    1,
                    np.r_[np.zeros(n), 1.0, 0.0, 0.0, 0.0, 0.0],
                    0.0,
                    a.tocsr(),
                    np.r_[-np.ones(groups), 0.0, 1.0, 1.0, 0.0],
                    [("L+", n + 2), ("Q", 3)],
                    [("L=", groups + 4)],
                ),
                groups,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--seed", type=int, default=942371)
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument(
        "--ties",
        action="store_true",
        help="run the fixed panel of 20 multi-group ties instead of the scalar sample",
    )
    args = parser.parse_args()
    if args.count < 1:
        parser.error("count must be positive")
    rng = random.Random(args.seed)
    tolerance = 1e-8
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        binary = args.binary or bench_binary.build(directory, "cblib")
        problem, point = directory / "problem.txt", directory / "point.txt"
        cases = (
            ties(args.seed)
            if args.ties
            else (instance(rng, (1, 10, 100)[i % 3]) for i in range(args.count))
        )
        for i, (model, optimum) in enumerate(cases):
            text, multipliers = cb.jkopt_input(model)
            problem.write_text(text)
            point.unlink(missing_ok=True)
            result = subprocess.run(
                [
                    binary,
                    problem,
                    "--method",
                    "auto",
                    "--time-limit",
                    "0.1",
                    "--tolerance",
                    str(tolerance),
                    "--point",
                    point,
                ],
                check=True,
                text=True,
                capture_output=True,
                timeout=5,
            )
            row = next(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            values = np.loadtxt(point)
            split = 1 + model.c.size
            *residuals, objective = cb.check(
                model, values[1:split], multipliers(values[split:])
            )
            error = abs(objective - optimum) / (1 + abs(optimum))
            ok = (
                row["status"] == "Optimal"
                and 0 <= values[0] <= 0.1
                and all(v <= tolerance for v in [*residuals, error])
            )
            failures += not ok
            print(
                json.dumps(
                    {
                        "case": i,
                        "status": row["status"],
                        "iterations": int(row["iterations"]),
                        "seconds": values[0],
                        "residuals": residuals,
                        "error": error,
                        "verified": bool(ok),
                    },
                    allow_nan=False,
                )
            )
    if failures:
        raise SystemExit(f"{failures} failed checks")


if __name__ == "__main__":
    main()
