# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Independently verify capacity proofs on shuffled mixed-integer models."""

import argparse
import csv
import random
import sys
from itertools import groupby, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy
from compare_miplib import MANIFEST, unpack
from compare_roster import jkopt


def upper_bound(path, sizes):
    """Check a disjoint unit-row cover with exact integer arithmetic."""
    model = highspy.Highs()
    model.silent()
    if model.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError("could not parse model")
    model.ensureRowwise()
    p = model.getLp()
    if (
        p.sense_ != highspy.ObjSense.kMinimize
        or p.offset_ != 0
        or set(p.col_cost_) != {-1, 0}
    ):
        raise ValueError("unexpected objective")
    a = p.a_matrix_
    starts, idx, values = a.start_, a.index_, a.value_
    needed = {j for j, cost in enumerate(p.col_cost_) if cost == -1}
    total = 0
    bounds = p.row_upper_
    for width, capacity in sizes:
        for i, (start, end) in enumerate(pairwise(starts)):
            if end - start != width or bounds[i] != capacity:
                continue
            cols = set(idx[start:end])
            if (
                len(cols) == width
                and cols <= needed
                and all(v == 1 for v in values[start:end])
            ):
                needed -= cols
                total += capacity
    if needed:
        raise ValueError("disjoint capacity rows did not cover the objective")
    return total


def reorder(lines, seed):
    """Shuffle constraints and columns, retaining the integer markers."""
    rng = random.Random(seed)
    start = lines.index("COLUMNS\n")
    begin = next(i for i, s in enumerate(lines) if "INTORG" in s)
    end = next(i for i, s in enumerate(lines) if "INTEND" in s)
    rows = lines[2 : start - 1]
    rng.shuffle(rows)

    def shuffle(block):
        groups = ["".join(g) for _, g in groupby(block, key=lambda s: s.split()[0])]
        rng.shuffle(groups)
        return groups

    return "".join(
        lines[:2]
        + rows
        + lines[start - 1 : start + 1]
        + shuffle(lines[start + 1 : begin])
        + [lines[begin]]
        + shuffle(lines[begin + 1 : end])
        + lines[end:]
    )


def check_orders(binary, name, proof):
    with MANIFEST.open() as f:
        row = next(r for r in csv.DictReader(f, delimiter="\t") if r["name"] == name)
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["seed", "status", "objective", "bound", "gap", "solve_s", "wall_s"])
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "original.mps"
        if not unpack(row, source, 32 << 20):
            raise ValueError("model too large")
        optimum = proof(source)
        lines = source.read_text().splitlines(keepends=True)
        for seed in range(33):
            path = source
            if seed:
                path = Path(tmp) / f"order-{seed}.mps"
                path.write_text(reorder(lines, seed))
            result = jkopt(path, binary, 1)
            if result[:4] != ("Optimal", optimum, optimum, 0.0) or result[4] > 1:
                raise ValueError((seed, result))
            out.writerow([seed, *result])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    covers = {"neos-1171448": [(24, 3), (63, 8)], "neos-1171737": [(30, 5)]}
    parser.add_argument("--name", choices=covers, default="neos-1171448")
    args = parser.parse_args()
    check_orders(
        args.binary, args.name, lambda path: -upper_bound(path, covers[args.name])
    )
