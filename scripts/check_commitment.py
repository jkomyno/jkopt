# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "numpy==2.5.5",
#     "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Fix jkopt's switches and reoptimize continuous production with Clarabel."""

import argparse
import csv
import math
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import sparse

import compare_cblib as continuous
import compare_misocp as mixed


def evaluate(case, binary, directory):
    model, ids = mixed.load(case)
    reference = float(case["copt_objective"])
    options = SimpleNamespace(
        tolerance=1e-6, time_limit=1.0, node_limit=100000, device="cpu", precision="f64"
    )
    result = mixed.jkopt(binary, model, ids, "auto", options, directory)
    score = mixed.score(model, ids, result, reference, options)
    record = dict(
        name=case["name"], status=result.status, seconds=result.seconds,
        reference=reference, incumbent=score.objective, bound=score.bound,
        feasible=score.feasible, on_time=0 <= result.seconds <= options.time_limit,
    )
    if model.sign != 1 or model.c0 != 0:
        raise ValueError("expected an unshifted minimization")
    if not score.feasible or score.objective_error is None or score.objective_error > options.tolerance:
        return record

    switches = np.rint(result.x[ids])
    selector = sparse.csr_matrix(
        (np.ones(len(ids)), (np.arange(len(ids)), ids)), shape=(len(ids), model.c.size)
    )
    fixed = model._replace(
        a=sparse.vstack([model.a, selector], format="csr"),
        b=np.r_[model.b, -switches],
        con_cones=[*model.con_cones, ("L=", len(ids))],
    )
    tolerance = 1e-9
    status, solved, seconds, x, y = continuous.solve("clarabel", fixed, tolerance, 15.0)
    record.update(fixed_status=status, fixed_seconds=seconds)
    if not solved:
        return record
    linear, cone, dual, gap, cost = continuous.check(fixed, x, y)
    deviation = float(np.max(np.abs(x[ids] - switches)))
    dual_value = -fixed.b @ y
    record.update(
        linear=linear, cone=cone, dual=dual, gap=gap, switch_error=deviation,
        fixed_primal=cost, fixed_dual=dual_value,
        improvement=score.objective - cost, fixed_minus_reference=cost - reference,
        checked=record["on_time"] and 0 <= seconds <= 15.0
        and all(0 <= v <= tolerance for v in (linear, cone, dual, gap, deviation))
        and math.isfinite(cost) and math.isfinite(dual_value),
    )
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="release misocp harness")
    args = parser.parse_args()
    cases = [c for c in mixed.cases() if c["name"].startswith(("50_0_", "100_0_"))]
    if len(cases) != 10:
        raise ValueError("expected ten unit-commitment models")
    columns = (
        "name status seconds reference incumbent bound feasible on_time fixed_status "
        "fixed_seconds linear cone dual gap switch_error fixed_primal fixed_dual "
        "improvement fixed_minus_reference checked"
    ).split()
    output = csv.DictWriter(sys.stdout, columns, delimiter="\t", lineterminator="\n")
    output.writeheader()
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for case in cases:
            row = evaluate(case, args.binary.resolve(), Path(tmp))
            row.setdefault("checked", False)
            failures += int(not row["checked"])
            output.writerow(row)
            sys.stdout.flush()
    print(f"{len(cases)} schedules, {failures} failed checks", file=sys.stderr)
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
