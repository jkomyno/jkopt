# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "numpy==2.5.5",
#     "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Audit projected load capacities and reduced costs with exact fractions."""

import argparse
import csv
import io
import math
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

from check_dispatch_prices import audit, exact, fields


def check_run(record, lines):
    start, end, initial, horizon = map(int, record[:4])
    low, width, rise, fall, left, right, fixed, linear, square, fee, reported = map(
        exact, record[4:15]
    )
    count, shift = int(record[15]), exact(record[16])
    if not 0 <= start <= end <= horizon or initial not in (0, 1) or (initial and start):
        raise ValueError("invalid operating interval")
    if (
        min(width, square) <= 0
        or min(low, rise, fall, fee) < 0
        or shift
        or not 1 <= count <= horizon
    ):
        raise ValueError("invalid run data")
    rise = exact(math.nextafter(float(rise), math.inf))
    right = exact(math.nextafter(float(right), math.inf))
    curvature = square / exact(math.sqrt(2)) ** 2

    def minimum(p, lo, hi):
        slope = linear - p * width
        x = max(lo / width, min(hi / width, -slope / (2 * curvature)))
        return fixed - p * low + slope * x + curvature * x * x

    box = ramped = fee
    capacity = {}
    for hour in range(start, end):
        lo, hi, price, successor = map(exact, fields(lines, "slot", 4))
        lower = max(0, left - (hour + 1) * fall)
        upper = min(width, (right if initial else 0) + (hour - start) * rise)
        if end < horizon:
            upper = min(upper, (end - 1 - hour) * fall)
        if not (lo <= lower and hi >= upper and lo <= hi):
            raise ValueError("invalid power limit")
        capacity[hour] = low + upper

        box += minimum(price, lo, hi)
        ramped += minimum(price + successor - shift, lo, hi) - max(shift * rise, -shift * fall)
        shift = successor
    if shift:
        raise ValueError("nonzero terminal ramp price")
    reduced = max(box, ramped)
    zero = 0
    used = set()
    for _ in range(count):
        hour, premium, limit = fields(lines, "peak", 3)
        hour = int(hour)
        premium, limit = exact(premium), exact(limit)
        if hour in used or not 0 <= hour < horizon:
            raise ValueError("invalid peak period")
        used.add(hour)
        if premium < 0 or limit < capacity.get(hour, 0):
            raise ValueError("insufficient peak capacity or negative premium")
        reduced -= premium * limit
        zero += int(not premium)
    if reduced < reported:
        raise ValueError("overstated reduced cost")
    return count, end - start, zero, reduced - reported


def check_arcs(stream):
    lines = iter(stream)
    stats = {}
    for line in lines:
        if not line.startswith("arc "):
            continue
        record = line.split()[1:]
        if len(record) != 17:
            raise ValueError("incomplete run record")
        peaks, hours, zero, slack = check_run(record, lines)
        row = stats.setdefault(
            peaks,
            {
                "peaks": peaks,
                "runs": 0,
                "empty": 0,
                "hours": 0,
                "capacities": 0,
                "unpriced": 0,
                "margin": math.inf,
            },
        )
        row["runs"] += 1
        row["empty"] += int(hours == 0)
        row["hours"] += hours
        row["capacities"] += peaks
        row["unpriced"] += zero
        if hours:
            row["margin"] = min(row["margin"], slack)
    if not stats or any(not r["hours"] for r in stats.values()):
        raise ValueError("no nonempty runs recorded")
    for row in stats.values():
        row["margin"] = float(row["margin"])
    return list(stats.values())


def verify(binary, name):
    import compare_misocp as mixed

    case = next(c for c in mixed.cases() if c["name"] == name)
    model, ids = mixed.load(case)
    options = SimpleNamespace(
        tolerance=1e-6,
        time_limit=30.0,
        node_limit=100000,
        precision="f64",
        device="cpu",
    )
    trace = io.StringIO()
    with tempfile.TemporaryDirectory() as work:
        result = mixed.jkopt(
            binary, model, ids, "auto", options, Path(work), diagnostics=trace
        )
    score = mixed.score(model, ids, result, float(case["copt_objective"]), options)
    print(
        name,
        result.status,
        "on time",
        0 <= result.seconds <= options.time_limit,
        "feasible",
        score.feasible,
        "gap",
        score.gap,
        "reference error",
        score.reference_error,
        "strict",
        score.accepted,
        file=sys.stderr,
    )
    if not (
        result.status == "Optimal"
        and score.feasible
        and 0 <= result.seconds <= options.time_limit
        and all(
            x is not None and x <= options.tolerance
            for x in (score.gap, score.objective_error)
        )
    ):
        raise ValueError("no checked numerical closure")
    trace.seek(0)
    arcs = check_arcs(trace)
    trace.seek(0)
    schedules = audit(trace)
    return [
        {"case": name, "kind": "projected", **row, "strict": score.accepted}
        for row in arcs
    ] + [
        {
            "case": name,
            "kind": "fixed",
            "runs": sum(row["runs"] for row in schedules),
            "hours": sum(row["hours"] for row in schedules),
            "margin": min(row["margin"] for row in schedules),
            "schedules": len(schedules),
            "min_run_margin": min(row["min_run_margin"] for row in schedules),
            "strict": score.accepted,
        }
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "binary", type=Path, help="misocp built with trace-capacity and trace-dispatch"
    )
    parser.add_argument(
        "--case", action="append", choices=("50_0_2_w", "50_0_3_w", "50_0_5_w")
    )
    args = parser.parse_args()
    keys = [
        "case",
        "kind",
        "peaks",
        "schedules",
        "runs",
        "empty",
        "hours",
        "capacities",
        "unpriced",
        "margin",
        "min_run_margin",
        "strict",
    ]
    writer = csv.DictWriter(
        sys.stdout, keys, delimiter="\t", lineterminator="\n", restval="-"
    )
    writer.writeheader()
    for name in args.case or ("50_0_2_w", "50_0_3_w", "50_0_5_w"):
        writer.writerows(verify(args.binary.resolve(), name))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
