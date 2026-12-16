"""Audit tied dual pivots on unit boxes with planted boundary and interior points."""

import argparse
import csv
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import product
from pathlib import Path


def instance(n, width, seed, boundary):
    # Match the column sequence in tests/simplex.rs.
    rows = []
    cols = [[] for _ in range(n)]
    for i in range(3 * n // 4):
        row = []
        while len(row) < width:
            seed = (6364136223846793005 * seed + 1) % (1 << 64)
            j = (seed >> 32) % n
            if j not in row:
                row.append(j)
                cols[j].append(i)
        rhs = sum(j % 3 == 0 for j in row) if boundary else width // 2
        rows.append((row, rhs))
    lines = ["NAME ties", "ROWS", " N obj"]
    lines.extend(f" E r{i}" for i in range(len(rows)))
    lines.append("COLUMNS")
    for j, col in enumerate(cols):
        lines.append(f" x{j} obj 0")
        lines.extend(f" x{j} r{i} 1" for i in col)
    lines.append("RHS")
    lines.extend(f" rhs r{i} {b}" for i, (_, b) in enumerate(rows))
    lines.append("BOUNDS")
    lines.extend(f" UP b x{j} 1" for j in range(n))
    return "\n".join([*lines, "ENDATA", ""]), rows


def violation(path, n, rows):
    # Recover the exact binary64 words from the exported coordinates.
    values = {}
    for line in path.read_text().splitlines():
        key, value = line.split()
        if key in values:
            raise ValueError(f"duplicate coordinate {key}")
        values[key] = Fraction(float(value))
    if len(values) != n:
        raise ValueError("unexpected solution dimension")
    x = [values[f"x{j}"] for j in range(n)]
    miss = max(abs(sum(x[j] for j in row) - b) for row, b in rows)
    return max(miss, -min(x), max(x) - 1)


def solve(binary, model, n, rows):
    point = model.with_suffix(".tsv")
    point.unlink(missing_ok=True)
    run = subprocess.run(
        [
            binary,
            "solve",
            model,
            "--method",
            "simplex",
            "--iteration-limit",
            "4000",
            "--tolerance",
            "1e-8",
            "--solution",
            point,
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    fields = {
        parts[0]: parts[1]
        for line in run.stdout.splitlines()
        if len(parts := line.split()) >= 2
    }
    if run.returncode == 1 and fields.get("status") == "IterationLimit":
        return "IterationLimit", int(fields["iterations"]), "-"
    run.check_returncode()
    error = violation(point, n, rows)
    if (
        fields["status"] != "Optimal"
        or float(fields["objective"]) != 0
        or error > Fraction(1, 10**8)
    ):
        raise ValueError(
            f"invalid solution from {binary}: {fields}, absolute violation {float(error)}"
        )
    return "Optimal", int(fields["iterations"]), float(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "family",
            "columns",
            "width",
            "seed",
            "build",
            "status",
            "iterations",
            "max_violation",
        ]
    )
    with tempfile.TemporaryDirectory() as tmp:
        model = Path(tmp) / "ties.mps"
        for family, cases in [
            ("boundary", product([250, 350, 450], [8, 16], [2, 3, 4])),
            ("interior", product([80, 150, 240], [4, 8, 16], [0, 1, 2])),
        ]:
            for n, width, seed in cases:
                text, rows = instance(n, width, seed, family == "boundary")
                model.write_text(text)
                for label, binary in [
                    ("baseline", args.baseline),
                    ("jkopt", args.binary),
                ]:
                    if binary is not None:
                        writer.writerow(
                            [
                                family,
                                n,
                                width,
                                seed,
                                label,
                                *solve(binary, model, n, rows),
                            ]
                        )


if __name__ == "__main__":
    main()
