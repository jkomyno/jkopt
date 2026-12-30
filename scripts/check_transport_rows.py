# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Audit the residuals of the archived fixed-charge transportation model.

First minimize with only the shipment margins and opening gates. Fix any
support of paid lanes. The ordinary flow LP on this support has an integral
optimal vertex. If that vertex leaves any paid lane unused, its fee puts
the cost at least one minimum setup above the relaxed optimum.

Otherwise the vertex uses every paid lane. Its support is a forest. On a
cycle of positive shipments no upper bound can bind, since saturation
exhausts an endpoint. Alternating changes on the cycle would contradict
extremality. The margins determine a forest's flow uniquely. Thus below
that cost cutoff *every* feasible support, even with the extra rows,
must occur in the integer enumeration. Test the original binary64 rows
with exact rational arithmetic.
"""

import argparse
import csv
import hashlib
from fractions import Fraction
from math import inf
from pathlib import Path

import highspy as h
from check_transport import Case
from prove_transport import plans

MANIFEST = Path(__file__).resolve().parents[1] / "benchmarks/miplib.tsv"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with MANIFEST.open() as f:
        (record,) = (
            row
            for row in csv.DictReader(f, delimiter="\t")
            if row["name"] == "ran14x18-disj-8"
        )
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"],
        "different model archive",
    )
    model = h.Highs()
    model.silent()
    require(model.readModel(str(path)) == h.HighsStatus.kOk, "invalid MPS")
    model.ensureRowwise()
    p = model.getLp()
    n, m = 14, 18
    lanes = n * m
    require(
        p.sense_ == h.ObjSense.kMinimize
        and p.offset_ == 0
        and model.getModel().hessian_.dim_ == 0,
        "expected linear cost",
    )
    require(p.num_col_ == 2 * lanes and p.num_row_ > n + m + lanes, "unexpected shape")
    mat = p.a_matrix_
    indices = mat.index_
    entries = mat.value_
    rows = [
        {indices[z]: float(entries[z]) for z in range(a, b)}
        for a, b in zip(mat.start_[:-1], mat.start_[1:], strict=True)
    ]
    totals = []
    for i in range(n + m):
        total = p.row_lower_[i]
        require(p.row_upper_[i] == total == int(total) > 0, "unexpected margin")
        expected = {lanes + k: 1.0 for k in range(lanes) if i in (k // m, n + k % m)}
        require(rows[i] == expected, "unexpected margin coefficients")
        totals.append(int(total))
    charges = {}
    for k in range(lanes):
        i, j = divmod(k, m)
        cap = min(totals[i], totals[n + j])
        r = n + m + k
        require(
            p.row_lower_[r] == 0
            and p.row_upper_[r] == inf
            and rows[r] == {k: cap, k + lanes: -1},
            "unexpected gate",
        )
        require(
            p.col_lower_[k] == p.col_lower_[k + lanes] == 0
            and p.col_upper_[k] == 1
            and p.col_upper_[k + lanes] == cap,
            "unexpected bounds",
        )
        require(
            p.integrality_[k] == h.HighsVarType.kInteger
            and p.integrality_[k + lanes] == h.HighsVarType.kContinuous,
            "unexpected domains",
        )
        fixed, rate = p.col_cost_[k], p.col_cost_[k + lanes]
        require(fixed == int(fixed) > 0 and rate == int(rate), "nonintegral cost")
        charges[i, j] = int(fixed), int(rate)
    case = Case(tuple(totals[:n]), tuple(totals[n:]), charges, False)
    constraints = [
        (
            [(k, Fraction(a)) for k, a in row.items()],
            Fraction(float(lo)) if lo != -inf else None,
            Fraction(float(hi)) if hi != inf else None,
        )
        for row, lo, hi in zip(rows, p.row_lower_, p.row_upper_, strict=True)
    ]
    return case, constraints, int(record["objective"])


def audit(path):
    case, rows, target = read(path)
    fee = min(f for f, _ in case.prices.values())
    ceiling = target + fee - 1
    n, m = len(case.supply), len(case.demand)
    candidates = []
    for amount, plan in plans(case, ceiling, rounds=128):
        x = [0] * (2 * n * m)
        for (i, j), q in plan.items():
            k = i * m + j - n
            x[k] = int(q > 0)
            x[k + n * m] = q
        failures = []
        for row, lo, hi in rows:
            activity = sum(c * x[k] for k, c in row if x[k])
            if lo is not None and activity < lo:
                failures.append(lo - activity)
            if hi is not None and activity > hi:
                failures.append(activity - hi)
        candidates.append((amount, len(failures), max(failures, default=Fraction(0))))
    require(
        candidates and min(c[0] for c in candidates) == target,
        "incorrect relaxed reference",
    )
    return ceiling, sorted(candidates)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    limit, records = audit(parser.parse_args().archive)
    print("relaxed_optimum", records[0][0])
    print("cheapest_plans", sum(row[0] == records[0][0] for row in records))
    print("violated_rows", records[0][1])
    print("max_residual", float(records[0][2]))
    print("inclusive_cutoff", limit)
    print("plans", len(records))
    print("exactly_feasible", sum(row[1] == 0 for row in records))
    print("minimum_residual", float(min(row[2] for row in records)))
