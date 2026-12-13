"""Measure scale sensitivity against exhaustive enumeration on small binary MILPs."""

import argparse
import csv
import itertools
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def instance(seed):
    rng = random.Random(seed)
    costs = [rng.randrange(-10, 17) for _ in range(9)]
    witness = [rng.randrange(2) for _ in costs]
    rows = [[rng.randrange(-7, 8) for _ in costs] for _ in range(4)]
    rhs = [
        sum(a * x for a, x in zip(row, witness)) + (rng.randrange(4) if i else 0)
        for i, row in enumerate(rows)
    ]

    def feasible(x):
        for i, (row, b) in enumerate(zip(rows, rhs)):
            value = sum(a * v for a, v in zip(row, x))
            if value > b or (i == 0 and value != b):
                return False
        return True

    optimum = min(
        sum(c * v for c, v in zip(costs, x))
        for x in itertools.product(range(2), repeat=len(costs))
        if feasible(x)
    )
    return costs, rows, rhs, feasible, optimum


def mps(costs, rows, rhs, power):
    lines = [
        "NAME scaled",
        "ROWS",
        " N obj",
        " E r0",
        " L r1",
        " L r2",
        " L r3",
        "COLUMNS",
    ]
    for j, c in enumerate(costs):
        lines.append(f" x{j} obj {c}")
        for i, row in enumerate(rows):
            lines.append(f" x{j} r{i} {row[j] * 2.0**power}")
    lines.append("RHS")
    lines.extend(f" b r{i} {b * 2.0**power}" for i, b in enumerate(rhs))
    lines.append("BOUNDS")
    lines.extend(f" BV b x{j}" for j in range(len(costs)))
    return "\n".join([*lines, "ENDATA", ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seeds", type=int, default=100)
    args = parser.parse_args()
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    output.writerow(["seed", "power", "optimum", "status", "outcome"])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.mps"
        point = Path(tmp) / "solution"
        for seed in range(args.seeds):
            costs, rows, rhs, feasible, optimum = instance(seed)
            for power in (-60, -30, 0, 30, 60):
                path.write_text(mps(costs, rows, rhs, power))
                point.unlink(missing_ok=True)
                result = subprocess.run(
                    [
                        args.binary,
                        "solve",
                        path,
                        "--method",
                        "milp",
                        "--time-limit",
                        "1",
                        "--node-limit",
                        "2048",
                        "--tolerance",
                        "1e-8",
                        "--solution",
                        point,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=3,
                    check=False,
                )
                fields = dict(
                    line.split(maxsplit=1) for line in result.stdout.splitlines()
                )
                status = fields["status"]
                outcome = "unresolved"
                if status == "Optimal":
                    values = dict(
                        line.split() for line in point.read_text().splitlines()
                    )
                    x = [float(values[f"x{j}"]) for j in range(len(costs))]
                    correct = (
                        all(v in (0, 1) for v in x)
                        and feasible(x)
                        and sum(c * v for c, v in zip(costs, x)) == optimum
                        and float(fields["objective"]) == optimum
                    )
                    outcome = "verified" if correct else "wrong"
                elif status == "Infeasible":
                    outcome = "wrong"
                output.writerow([seed, power, optimum, status, outcome])


if __name__ == "__main__":
    main()
