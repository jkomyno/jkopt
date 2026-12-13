# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1"]
# ///
"""Verify zero-cost LP witnesses and the supportcase22 integer bound independently."""

import argparse
import math
import subprocess
import tempfile
from pathlib import Path

import highspy
from run_stress import ROOT, cases


def hundredths(value):
    scaled = round(100 * value)
    assert scaled / 100 == value
    return scaled


def verify(path, solution, denominator):
    # Read the original model with a separate MPS parser. No HiGHS solves.
    solver = highspy.Highs()
    solver.silent()
    assert solver.readModel(str(path)) == highspy.HighsStatus.kOk
    solver.ensureRowwise()
    lp = solver.getLp()
    assert lp.sense_ == highspy.ObjSense.kMinimize and lp.offset_ == 0
    assert all(lo == 0 for lo in lp.col_lower_)
    assert all(hi == 1 for hi in lp.col_upper_)
    assert all(c >= 0 for c in lp.col_cost_)

    point = {}
    for line in solution.read_text().splitlines():
        name, value = line.split()
        assert name not in point
        scaled = float(value) * denominator
        assert scaled.is_integer() and 0 <= scaled <= denominator
        point[name] = int(scaled)
    assert set(point) == set(lp.col_names_)
    x = [point[name] for name in lp.col_names_]
    priced = {j: 0 for j, c in enumerate(lp.col_cost_) if c > 0}
    assert all(x[j] == 0 for j in priced)

    a = lp.a_matrix_
    offsets, columns, values = a.start_, a.index_, a.value_
    sides = []
    for i, (lo, hi) in enumerate(zip(lp.row_lower_, lp.row_upper_, strict=True)):
        # Exact row arithmetic on the two pinned decimal datasets.
        terms = [
            (int(columns[k]), hundredths(float(values[k])))
            for k in range(offsets[i], offsets[i + 1])
            if columns[k] not in priced
        ]
        activity = sum(v * x[j] for j, v in terms)
        for sign, limit in [(1, lo), (-1, -hi)]:
            if math.isfinite(limit):
                rhs = hundredths(limit)
                assert sign * activity >= denominator * rhs, lp.row_names_[i]
                if priced and sum(min(0, sign * v) for _, v in terms) < rhs:
                    sides.append((i, [(j, sign * v) for j, v in terms], rhs))
    print(path.stem, lp.num_row_, "rows verified, LP optimum zero")

    if path.stem == "supportcase22":
        assert len(lp.integrality_) == lp.num_col_
        assert all(t == highspy.HighsVarType.kInteger for t in lp.integrality_)
        assert min(c for c in lp.col_cost_ if c > 0) == 1
        split = lp.col_names_.index("B2470(42)")
        assert split not in priced
        for bit in [0, 1]:
            conflict = refute(sides, priced | {split: bit})
            print("B2470(42) =", bit, "contradicts", lp.row_names_[conflict])
        print("Every integer solution costs at least one")


def refute(sides, fixed):
    # For each row a*x >= b, an endpoint losing more than the available
    # slack is impossible. A negative slack refutes this branch.
    while True:
        count = len(fixed)
        for i, terms, rhs in sides:
            slack = (
                sum(v * fixed[j] if j in fixed else max(v, 0) for j, v in terms) - rhs
            )
            if slack < 0:
                return i
            for j, v in terms:
                if j not in fixed and abs(v) > slack:
                    fixed[j] = int(v > 0)
        if count == len(fixed):
            raise ValueError("inconclusive integer proof")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions for verification")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    args = parser.parse_args()
    denominators = {"supportcase22": 2, "supportcase30": 256}
    with tempfile.TemporaryDirectory() as tmp:
        for row, path in cases("stress", 3, list(denominators), "milp"):
            point = Path(tmp) / path.stem
            subprocess.run(
                [
                    args.binary,
                    "solve",
                    path,
                    "--method",
                    "auto",
                    "--relax",
                    "--tolerance",
                    "1e-8",
                    "--solution",
                    point,
                    "--time-limit",
                    "1",
                ],
                timeout=15,
                check=True,
                stdout=subprocess.DEVNULL,
            )
            verify(path, point, denominators[row["name"]])


if __name__ == "__main__":
    main()
