# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay sparse trace witnesses independently on the binary64 LP relaxation."""

import argparse
import csv
import math
from fractions import Fraction
from pathlib import Path

import highspy

from verify_maros import restore_small_entries
from verify_rays import margin


def read_lp(mps, expected_nnz=None):
    """Keep finite binary64 endpoints and coefficients when reading an MPS."""
    highs = highspy.Highs()
    highs.silent()
    for option in ("infinite_bound", "infinite_cost", "large_matrix_value"):
        if highs.setOptionValue(option, math.inf) != highspy.HighsStatus.kOk:
            raise ValueError(f"could not disable {option} threshold")
    status = highs.readModel(str(mps))
    if status == highspy.HighsStatus.kError:
        raise ValueError("MPS read failed")
    if highs.getHessianNumNz() or highs.ensureRowwise() != highspy.HighsStatus.kOk:
        raise ValueError("expected a row-oriented linear model")
    lp = highs.getLp()
    if (expected_nnz is None and status == highspy.HighsStatus.kWarning) or (
        expected_nnz is not None and len(lp.a_matrix_.value_) != expected_nnz
    ):
        _, threshold = highs.getOptionValue("small_matrix_value")
        restore_small_entries(mps.read_bytes(), lp, threshold)
    return lp


def read_witness(path, rows, cols):
    with path.open() as stream:
        entries = list(csv.reader(stream, delimiter="\t"))
    kinds = {key for key, _, _ in entries}
    if not kinds or not (kinds == {"y"} or "d" in kinds <= {"q", "x", "d"}):
        raise ValueError("missing or mixed witness")
    values = {key: {} for key in kinds}
    sizes = {"y": rows, "x": cols, "d": cols, "q": 1}
    for key, index, value in entries:
        i = int(index)
        if not 0 <= i < sizes[key] or i in values[key]:
            raise ValueError(f"invalid or duplicate index {key} {i}")
        values[key][i] = int(value) if "q" in kinds else Fraction(float(value))
    return values


def check_bounds(lower, upper, values, scale):
    for i, (lo, hi) in enumerate(zip(lower, upper, strict=True)):
        value = values.get(i, 0)
        if (math.isfinite(lo) and value < scale * Fraction(lo)) or (
            math.isfinite(hi) and value > scale * Fraction(hi)
        ):
            raise ValueError(f"bound violation at {i}")


def paired_bounds(lp):
    """Sum nearby upper rows exactly, then isolate any open column."""
    a = lp.a_matrix_
    indices, data, ptr = a.index_, a.value_, a.start_
    lower, upper = list(lp.col_lower_), list(lp.col_upper_)
    rhs = lp.row_upper_
    recent = {}
    changed = False
    for i in range(lp.num_row_):
        if rhs[i] != 0:
            continue
        span = slice(ptr[i], ptr[i + 1])
        cols = tuple(indices[span])
        row = tuple(map(Fraction, data[span]))
        neighbors = recent.setdefault(cols, [])
        for t, other in reversed(neighbors):
            if i - t > 15:
                break
            slack = Fraction(0)
            target = None
            for j, a1, a2 in zip(cols, row, other, strict=True):
                c = a1 + a2
                if not c:
                    continue
                end = lower[j] if c > 0 else upper[j]
                if not math.isfinite(end):
                    if target is not None:
                        break
                    target = (j, c)
                else:
                    slack -= c * Fraction(end)
            else:
                if target is not None:
                    j, c = target
                    bound = slack / c
                    if c > 0:
                        v = float(bound)
                        upper[j] = min(upper[j], math.nextafter(v, math.inf) if v < bound else v)
                    else:
                        v = float(bound)
                        lower[j] = max(lower[j], math.nextafter(v, -math.inf) if v > bound else v)
                    changed = True
        neighbors.append((i, row))
    if not changed:
        raise ValueError("no finite pair bounds")
    lp.col_lower_, lp.col_upper_ = lower, upper


def check(lp, witness, paired):
    values = read_witness(witness, lp.num_row_, lp.num_col_)
    if "y" in values:
        y = [values["y"].get(i, 0) for i in range(lp.num_row_)]
        if paired:
            paired_bounds(lp)
        gap, passes = margin(lp, y)
        return "infeasible", gap, passes

    q = values["q"][0] if "q" in values else 1
    if q <= 0:
        raise ValueError("nonpositive denominator")
    a = lp.a_matrix_
    indices, data, ptr = a.index_, a.value_, a.start_
    for key, scale in (("x", q), ("d", 0)):
        vector = values.get(key, {})
        check_bounds(lp.col_lower_, lp.col_upper_, vector, scale)
        activities = {}
        for i in range(lp.num_row_):
            activities[i] = sum(
                Fraction(data[k]) * vector[indices[k]]
                for k in range(ptr[i], ptr[i + 1])
                if indices[k] in vector
            )
        check_bounds(lp.row_lower_, lp.row_upper_, activities, scale)
    costs = lp.col_cost_
    improvement = -int(lp.sense_) * sum(Fraction(costs[j]) * d for j, d in values["d"].items())
    if improvement <= 0:
        raise ValueError("direction does not improve the objective")
    return "unbounded", improvement, 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mps", type=Path)
    parser.add_argument("witness", type=Path)
    parser.add_argument("--paired", action="store_true", help="derive bounds from row pairs first")
    args = parser.parse_args()
    print(args.mps.stem, *check(read_lp(args.mps), args.witness, args.paired), sep="\t")


if __name__ == "__main__":
    main()
