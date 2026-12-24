# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Verify the noswot production bound and a matching point on parsed binary64 data."""

import hashlib
from fractions import Fraction
from itertools import combinations, product

import highspy

from check_milp import exact_dot, verify
from run_stress import ROOT
from report_miplib import reference_rows

MODEL = ROOT / ".cache/benchmarks/holdout/noswot.mps.gz"
POINT = ROOT / "benchmarks/results/solver-followup/noswot.tsv"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def upper_bound(lp):
    """Check all premises of the machine bound against the holdout matrix."""
    a = lp.a_matrix_
    rows = []
    for i in range(lp.num_row_):
        span = range(a.start_[i], a.start_[i + 1])
        rows.append({a.index_[k]: Fraction(a.value_[k]) for k in span})

    costs = {j: c for j, c in enumerate(lp.col_cost_) if c}
    require(lp.sense_ == highspy.ObjSense.kMinimize and lp.offset_ == 0
            and costs == {j: -1 for j in range(51, 100, 2)}, "unexpected objective")
    require(min(lp.col_lower_) >= 0 and len(lp.integrality_) >= 100
            and all(k == highspy.HighsVarType.kInteger for k in lp.integrality_[:100]),
            "expected integer production and switches")
    require(rows[102] == {j: 1 for j in range(61, 70, 2)} and lp.row_lower_[102] >= 5,
            "missing five-unit order")

    capacities = []
    for machine, horizon in enumerate([20, 20, 20, 20, 16]):
        jobs = []
        for kind, first in enumerate([1, 57, 104, 140, 166]):
            i = first + machine
            units = 51 + 10 * kind + 2 * machine
            start = 100 + 5 * kind + machine
            duration = rows[i][units]
            require(rows[i] == {units: duration, start: 1, units - 1: -horizon}
                    and lp.row_upper_[i] == 0 and lp.col_upper_[units - 1] == 1,
                    f"invalid capacity row {i + 1}")
            jobs.append((units, start, duration))

        # In each orientation, check the exact active inequality. A
        # nonnegative separation is needed even for two ordinary batches.
        changes = []
        for left, right in combinations(range(5), 2):
            u, v = jobs[left][1], jobs[right][1]
            pair = [i for i, row in enumerate(rows) if u in row and v in row]
            require(len(pair) == 2, f"missing order pair for starts {u + 1}, {v + 1}")
            shared = rows[pair[0]].keys() & rows[pair[1]].keys()
            order, = (j for j in shared if j < 50)
            require(lp.col_upper_[order] == 1, "order switch is not binary")
            first, second = sorted(pair, key=lambda i: rows[i][order], reverse=True)
            for i, kind, other, switch in [(first, right, u, 0), (second, left, v, 1)]:
                units, start, duration = jobs[kind]
                setup = -rows[i][units - 1]
                coefficient = rows[i][order]
                require(rows[i] == {order: coefficient, start: -1, other: 1,
                                    units: -duration, units - 1: -setup}
                        and setup >= 0 and lp.row_lower_[i] >= coefficient * switch,
                        f"invalid precedence row {i + 1}")
                if 1 in (left, right):
                    changes.append(setup)

        required = jobs[1][2]
        ordinary = min(time for k, (_, _, time) in enumerate(jobs) if k != 1)
        require(min(required, ordinary) > 0, "nonpositive duration")
        totals = []
        for count in range(horizon // required + 1):
            free = horizon - count * required - (min(changes) if count else 0)
            totals.append(count + max(0, free // ordinary))
        capacities.append(totals)

    # Enumerate allocations independently of the solver's dynamic program.
    return max(sum(caps[q] for caps, q in zip(capacities, allocation, strict=True))
               for allocation in product(*(range(len(c)) for c in capacities))
               if sum(allocation) >= 5)


def main():
    reader = highspy.Highs()
    reader.silent()
    require(reader.readModel(str(MODEL)) == highspy.HighsStatus.kOk, "cannot read noswot")
    reader.ensureRowwise()
    lp = reader.getLp()
    bound = upper_bound(lp)
    manifest = reference_rows(ROOT / "benchmarks/holdout.tsv", exact=True)
    reference, = (r for r in manifest if r["name"] == "noswot")
    with MODEL.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == reference["sha256"],
                "unexpected model archive")
    require(Fraction(reference["objective"]) == -bound, "unexpected exact reference")
    verify(MODEL, POINT, -bound, exact=True)

    # The general point checker permits small residuals. Require exact
    # feasibility and equality here to establish a matching upper bound.
    values = dict(line.split() for line in POINT.read_text().splitlines())
    x = [float(values[name]) for name in lp.col_names_]
    require(all(lo <= v <= hi for lo, v, hi in zip(lp.col_lower_, x, lp.col_upper_, strict=True)),
            "variable outside bounds")
    a = lp.a_matrix_
    for i in range(lp.num_row_):
        span = slice(a.start_[i], a.start_[i + 1])
        activity = exact_dot(a.value_[span], [x[j] for j in a.index_[span]])
        require(lp.row_lower_[i] <= activity <= lp.row_upper_[i], f"row {i + 1} violated")
    require(exact_dot(lp.col_cost_, x) == -bound, "point does not attain the bound")
    print(f"Exact optimum on the parsed model is {-bound}")


if __name__ == "__main__":
    main()
