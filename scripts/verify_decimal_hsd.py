"""Check disputed MPS relaxations as written, with exact decimal input.

This benchmark replay accepts only the pinned decompressed models. All
minimize a single objective, have one RHS, no ranges or integer markers
and only LO, UP, MI and FX bounds. No solver or binary64 conversion is used.
"""

import argparse
import csv
import hashlib
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


INPUTS = {
    "84920a32bd57ec63069f1c48c8e7fdb870e5591bae103ae1f2581458be0534d4": "dws008-03_ub",
    "9689a1f79b9a7eb7b58eaa0fd2cc83bd2d6946fa353206ee54dcfeffb62ed10c": "dws012-02_ub",
    "125e80cbaee677d220193a54fb9e876224e36c70ecb139c369ae06374fce64a0": "atlanta-ip_ub",
}


def check(model, witness):
    data = model.read_bytes()
    name = INPUTS.get(hashlib.sha256(data).hexdigest())
    if not name:
        raise ValueError("expected a pinned, decompressed MPS file")
    x, d = {}, {}
    with witness.open() as stream:
        for kind, column, value in csv.reader(stream, delimiter="\t"):
            if kind not in ("x", "d"):
                raise ValueError("expected x or d")
            vector = x if kind == "x" else d
            if column in vector:
                raise ValueError(f"duplicate {kind} for {column}")
            vector[column] = Fraction(value)

    # Accumulate A x and A d directly from the column records.
    rows, rhs, lower, upper = {}, {}, {}, {}
    columns = set()
    point, slope = defaultdict(int), defaultdict(int)
    section = None
    for line in data.decode("ascii").splitlines():
        if line.startswith("*") or not line.strip():
            continue
        fields = line.split()
        if not line[0].isspace():
            section = fields[0]
        elif section == "ROWS":
            kind, row = fields
            rows[row] = kind
        elif section == "COLUMNS":
            col = fields[0]
            columns.add(col)
            if col in x or col in d:
                for row, token in zip(fields[1::2], fields[2::2], strict=True):
                    coefficient = Fraction(token)
                    point[row] += coefficient * x.get(col, 0)
                    slope[row] += coefficient * d.get(col, 0)
        elif section == "RHS":
            for row, token in zip(fields[1::2], fields[2::2], strict=True):
                rhs[row] = Fraction(token)
        elif section == "BOUNDS":
            kind, _, col = fields[:3]
            if kind == "MI":
                lower[col] = None
            if kind in ("LO", "FX"):
                lower[col] = Fraction(fields[3])
            if kind in ("UP", "FX"):
                upper[col] = Fraction(fields[3])
        else:
            raise ValueError(f"unexpected record in {section}")

    if (x.keys() | d.keys()) - columns:
        raise ValueError("unknown column")
    for col in columns:
        lo = lower.get(col, 0)
        if lo is not None and (x.get(col, 0) < lo or d.get(col, 0) < 0):
            raise ValueError(f"lower bound at {col}")
        if col in upper and (x.get(col, 0) > upper[col] or d.get(col, 0) > 0):
            raise ValueError(f"upper bound at {col}")

    for row, kind in rows.items():
        residual = point[row] - rhs.get(row, 0)
        if kind in ("E", "G") and (residual < 0 or slope[row] < 0):
            raise ValueError(f"row lower bound at {row}")
        if kind in ("E", "L") and (residual > 0 or slope[row] > 0):
            raise ValueError(f"row upper bound at {row}")
    [objective] = [row for row, kind in rows.items() if kind == "N"]
    if slope[objective] >= 0:
        raise ValueError("direction does not improve the objective")
    return name, slope[objective]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("witness", type=Path)
    args = parser.parse_args()
    model_name, change = check(args.model, args.witness)
    print(model_name, "decimal LP unbounded, objective slope", change)
