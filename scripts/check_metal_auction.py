# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Recompute the original f64 objective independently of the Metal auction."""

import argparse
import csv
from functools import cache
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.optimize import linear_sum_assignment


def matrix(size, label):
    def coefficients():
        state = int(label)
        for _ in range(size**2):
            state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
            yield (state >> 11) / (1 << 53)

    return np.fromiter(coefficients(), float).reshape(size, size)


@cache
def optimum(size, label):
    if label in ("cycle", "ties"):
        return 0.
    if label == "crowded":
        return float(size - 1)

    cost = matrix(size, label)
    return cost[linear_sum_assignment(cost)].sum()


def compare(worker):
    """Write the same dense costs to MPS and audit both trace routes."""
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow("size seed device status seconds max_violation objective_error checked".split())
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "assignment.mps"
        point = path.with_suffix(".point")
        for size in (64, 256, 708):
            for trial, seed in enumerate(("1", "7", "42", "97", "999", "30831")):
                cost = matrix(size, seed)
                with path.open("w") as out:
                    out.write("NAME assignment\nROWS\n N cost\n")
                    for i in range(2 * size):
                        out.write(f" E r{i}\n")
                    out.write("COLUMNS\n")
                    for i, value in enumerate(cost.flat):
                        out.write(f" x{i} cost {value} r{i // size} 1\n x{i} r{size + i % size} 1\n")
                    out.write("RHS\n")
                    for i in range(2 * size):
                        out.write(f" b r{i} 1\n")
                    out.write("ENDATA\n")
                for device in (("cpu", "wgpu") if trial % 2 == 0 else ("wgpu", "cpu")):
                    point.unlink(missing_ok=True)
                    gpu = device == "wgpu"
                    env = dict(os.environ, JKOPT_DEVICE=device, JKOPT_METHOD="pdhg" if gpu else "auto",
                               JKOPT_PRECISION="f32" if gpu else "f64")
                    proc = subprocess.run([worker, "lp", path, "12", "1e-4", "0", point],
                                          capture_output=True, text=True, timeout=30, check=True, env=env)
                    status = proc.stdout.split()[2]
                    with point.open() as stream:
                        seconds = float(next(stream))
                        x = np.empty_like(cost)
                        for i in range(size**2):
                            name, value = next(stream).split()
                            if name != f"x{i}":
                                raise ValueError(name)
                            x.flat[i] = float(value)
                    if not np.isfinite(x).all():
                        raise ValueError("nonfinite solution")
                    violation = max(-x.min(), *(abs(x.sum(axis=i) - 1).max() for i in (0, 1)))
                    ref = optimum(size, seed)
                    error = abs((cost * x).sum() - ref) / ref
                    checked = status == "Optimal" and max(violation, error) <= 1e-4
                    writer.writerow([size, seed, device, status, seconds, violation, error, checked])
                    sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, help="run CPU and wgpu comparisons instead of checking stdin")
    args = parser.parse_args()
    if args.trace:
        return compare(args.trace.resolve())
    data = sys.stdin.readlines()
    if any(line.startswith("# failed") for line in data):
        raise ValueError("auction reported failures")
    rows = csv.DictReader((line for line in data if not line.startswith("#")), delimiter="\t")
    errors = []
    observed = {}
    labels = ["1"] * 5 + ["7", "42", "97", "999", "30831", "ties", "crowded", "cycle"]
    for row in rows:
        n, trial = int(row["size"]), int(row["trial"])
        if trial != observed.get(n, 0) or row["case"] != labels[trial]:
            raise ValueError(("unexpected trial", row))
        observed[n] = trial + 1
        error = float(row["objective"]) - optimum(n, row["case"])
        gap = float(row["gap"])
        if not math.isfinite(error) or not -1e-10 <= error <= gap + 1e-10 or not -1e-10 <= gap <= 1e-4:
            raise ValueError((row, error))
        errors.append(abs(error))
    if not observed or set(observed.values()) != {len(labels)}:
        raise ValueError(("incomplete run", observed))
    print(f"{len(errors)} checked, maximum absolute objective difference {max(errors):.3g}")


if __name__ == "__main__":
    main()
