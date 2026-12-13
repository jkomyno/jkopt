# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Re-read Netlib with HiGHS and check Farkas rays in exact binary rationals."""

import argparse
import csv
import hashlib
import math
from fractions import Fraction
from pathlib import Path

from compare_netlib import ROOT, load


def lower_price(lo, hi, price):
    if not price:
        return 0
    return price * Fraction(lo if price > 0 else hi)


def tighten(lp, lo, hi):
    """Prove implied bounds by isolating one variable in each inequality."""
    a = lp.a_matrix_
    ptr, indices, values = a.start_, a.index_, a.value_
    lower, upper = lp.row_lower_, lp.row_upper_
    for i in range(lp.num_row_):
        row = [
            (indices[k], Fraction(values[k]))
            for k in range(ptr[i], ptr[i + 1])
            if values[k]
        ]
        for sign, bound in ((1, lower[i]), (-1, -upper[i])):
            if not math.isfinite(bound):
                continue
            terms = []
            total = Fraction(0)
            missing = 0
            for j, coeff in row:
                v = sign * coeff
                endpoint = hi[j] if v > 0 else lo[j]
                term = v * endpoint if endpoint is not None else None
                terms.append((j, v, term))
                if term is None:
                    missing += 1
                else:
                    total += term
            for j, v, term in terms:
                if missing > int(term is None):
                    continue
                implied = (Fraction(bound) - total + (term or 0)) / v
                # Round outwards to bound denominator growth over repeated passes.
                scale = 1 << 40
                if v > 0:
                    new = Fraction(math.floor(implied * scale), scale)
                    if hi[j] is not None:
                        new = min(new, hi[j])
                    if lo[j] is None or new > lo[j]:
                        lo[j] = new
                else:
                    new = Fraction(math.ceil(implied * scale), scale)
                    if lo[j] is not None:
                        new = max(new, lo[j])
                    if hi[j] is None or new < hi[j]:
                        hi[j] = new


def margin(lp, y):
    """min yᵀb - max (Aᵀy)ᵀx over the original row and column boxes."""
    a = lp.a_matrix_
    ptr, indices, values = a.start_, a.index_, a.value_
    lower, upper = lp.row_lower_, lp.row_upper_
    lo, hi = lp.col_lower_, lp.col_upper_
    if len(y) != lp.num_row_:
        raise ValueError("wrong ray dimension")
    gap = Fraction(0)
    z = [Fraction(0)] * lp.num_col_
    for i, price in enumerate(y):
        if price:
            gap += lower_price(lower[i], upper[i], price)
            for j in range(ptr[i], ptr[i + 1]):
                z[indices[j]] -= price * Fraction(values[j])
    lo = [Fraction(v) if math.isfinite(v) else None for v in lo]
    hi = [Fraction(v) if math.isfinite(v) else None for v in hi]
    for step in range(9):
        if step:
            tighten(lp, lo, hi)
        value = gap
        for i, price in enumerate(z):
            endpoint = lo[i] if price > 0 else hi[i]
            if price and endpoint is None:
                break
            if price:
                value += price * endpoint
        else:
            if value > 0:
                return value, step
    raise ValueError("no strict separation")


def check(case, rays):
    name = case["name"]
    directory = ROOT / ".cache/benchmarks/infeasible"
    digest = hashlib.sha256((directory / f"{name}.mps").read_bytes()).hexdigest()
    if digest != case["mps_sha256"]:
        raise ValueError("unexpected MPS digest")
    _, lp = load(case, directory)
    y = []
    with (rays / f"{name}.tsv").open() as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        for expected, (row, value) in zip(lp.row_names_, rows, strict=True):
            if row != expected:
                raise ValueError(f"expected {expected!r}, got {row!r}")
            y.append(Fraction(float(value)))
    return margin(lp, y)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rays", type=Path)
    args = parser.parse_args()
    passed = count = 0
    print("name\tmargin\tpasses")
    with (ROOT / "benchmarks/infeasible.tsv").open() as f:
        for case in csv.DictReader(f, delimiter="\t"):
            count += 1
            try:
                gap, passes = check(case, args.rays)
                passed += int(gap > 0)
                print(case["name"], float(gap), passes, sep="\t")
            except (OSError, ValueError, OverflowError) as e:
                print(case["name"], e, sep="\t")
    print(f"Strict separation {passed}/{count}")
    return int(not count or passed != count)


if __name__ == "__main__":
    raise SystemExit(main())
