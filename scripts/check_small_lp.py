"""Audit LP answers on seeded two-variable LPs by exact rational vertex enumeration."""

import argparse
import csv
import itertools
import math
import random
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


def instance(seed):
    """Generate a nonempty bounded polygon. All MPS data are exactly representable."""
    rng = random.Random(seed)
    c, d = (rng.randint(-9, 9) for _ in range(2))
    x, y = (rng.randrange(11) for _ in range(2))
    rows = []
    for i in range(5):
        a, b = (rng.choice((-3, -2, -1, 1, 2, 3)) << rng.randrange(31) for _ in range(2))
        rhs = a * x + b * y + (0 if i < 2 else rng.randrange(11))
        rows.append((a, b, rhs))
    return (c, d), rows


def minimum(cost, rows):
    """Every optimum is attained at an intersection of two nonparallel edges."""
    c, d = cost
    edges = [*rows, (-1, 0, 0), (0, -1, 0), (1, 0, 10), (0, 1, 10)]
    values = []
    for (a, b, h), (p, q, k) in itertools.combinations(edges, 2):
        det = a * q - p * b
        if not det:
            continue
        x, y = h * q - k * b, a * k - p * h
        if det < 0:
            x, y, det = -x, -y, -det
        if all(u * x + v * y <= w * det for u, v, w in edges):
            values.append(Fraction(c * x + d * y, det))
    return min(values)


def mps(cost, rows):
    lines = ["NAME polygon", "ROWS", " N obj", *(f" L r{i}" for i in range(len(rows))), "COLUMNS"]
    for j, col in enumerate(("x", "y")):
        lines.append(f"    {col} obj {cost[j]}")
        lines.extend(f"    {col} r{i} {row[j]}" for i, row in enumerate(rows))
    lines.append("RHS")
    lines.extend(f"    rhs r{i} {row[2]}" for i, row in enumerate(rows))
    return "\n".join([*lines, "BOUNDS", " UP b x 10", " UP b y 10", "ENDATA", ""])


def candidates(binary, seeds, options):
    """Keep the CLI as a reference for the faster streaming example."""
    if options.batch:
        for start in range(seeds.start, seeds.stop, 512):
            chunk = range(start, min(start + 512, seeds.stop))
            cases = [instance(seed) for seed in chunk]
            models = "".join(mps(*case) for case in cases)
            run = subprocess.run([binary], input=models, capture_output=True, text=True,
                                 timeout=15, check=True)
            for seed, case, line in zip(chunk, cases, run.stdout.splitlines(), strict=True):
                status, objective = line.split("\t")
                yield seed, minimum(*case), status, float(objective), None
        return

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.mps"
        for seed in seeds:
            case = instance(seed)
            path.write_text(mps(*case))
            args = [binary, "solve", path, "--method", options.method,
                    "--precision", options.precision, "--tolerance", "1e-8",
                    "--iteration-limit", str(options.iteration_limit)]
            run = subprocess.run(args, capture_output=True, text=True, timeout=5, check=False)
            if run.returncode not in (0, 1):
                raise RuntimeError(f"seed {seed} failed: {run.stderr}")
            fields = dict(line.split(maxsplit=1) for line in run.stdout.splitlines())
            objective = float(fields.get("objective", "nan"))
            iterations = int(fields["iterations"].split()[0])
            yield seed, minimum(*case), fields["status"], objective, iterations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--seeds", type=int, default=500)
    parser.add_argument("--batch", action="store_true",
                        help="pass the audit_simplex example as binary to reuse each process")
    parser.add_argument("--method", choices=("simplex", "auto", "pdhg"), default="simplex")
    parser.add_argument("--precision", choices=("f32", "f64"), default="f64")
    parser.add_argument("--iteration-limit", type=int, default=4096)
    parser.add_argument("--iterations", action="store_true",
                        help="include reported iteration counts in the CLI audit")
    options = parser.parse_args()
    if options.batch and (options.method != "simplex" or options.precision != "f64"
                          or options.iteration_limit != 4096 or options.iterations):
        parser.error("--batch supports only the default simplex settings and output")
    if options.iteration_limit < 0:
        parser.error("expected a nonnegative iteration limit")
    if options.seeds < 1:
        parser.error("expected a positive seed count")
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    columns = ["seed", "optimum", "status", "objective", "error", "outcome"]
    output.writerow(columns + (["iterations"] if options.iterations else []))
    failed = False
    seeds = range(options.start, options.start + options.seeds)
    results = candidates(options.binary.resolve(), seeds, options)
    for seed, optimum, status, objective, iterations in results:
        error = (abs(Fraction(objective) - optimum) / max(1, abs(optimum))
                 if math.isfinite(objective) else math.inf)
        if status == "Optimal":
            outcome = "verified" if error <= Fraction(1, 10**8) else "wrong"
        else:
            outcome = "wrong" if status in ("Infeasible", "Unbounded") else "unresolved"
        failed |= outcome == "wrong"
        row = [seed, optimum, status, objective, float(error), outcome]
        output.writerow(row + ([iterations] if options.iterations else []))
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
