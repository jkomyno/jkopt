# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "numpy==2.5.5",
#     "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Recompute fixed-schedule lower bounds emitted by trace-dispatch.patch."""

import argparse
import csv
import io
import math
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace


def exact(number):
    return Fraction.from_float(float(number))


def fields(lines, tag, size):
    row = next(lines, "").split()
    if len(row) != size + 1 or row[0] != tag:
        raise ValueError(f"expected {tag} with {size} fields")
    return row[1:]


def price_run(lines, prices, previous):
    unit, start, end, *parameters = fields(lines, "run", 13)
    width, low, fixed, linear, square, rise, fall, fee, bound, shift = map(exact, parameters)
    start, end = int(start), int(end)
    if not previous.get(unit, 0) <= start < end <= len(prices):
        raise ValueError("invalid or overlapping on intervals")
    previous[unit] = end
    if width <= 0 or square <= 0 or shift or min(rise, fall, fee) < 0:
        raise ValueError("invalid run data")

    # Use the actual rounded cone coefficient and the solver's outward
    # ramp limit. At this multiplier the relaxed hours are independent.
    rise = exact(math.nextafter(float(rise), math.inf))
    curvature = square / exact(math.sqrt(2)) ** 2
    cost = Fraction()
    for t in range(start, end):
        lo, hi, successor = map(exact, fields(lines, "hour", 3))
        if not 0 <= lo <= hi:
            raise ValueError("empty output interval")
        price = prices[t] + successor - shift
        slope = linear - price * width
        x = max(lo / width, min(hi / width, -slope / (2 * curvature)))
        cost += fixed - price * low + slope * x + curvature * x**2
        cost -= max(shift * rise, -shift * fall)
        shift = successor
    if shift or cost < bound:
        raise ValueError(f"invalid boundary multiplier or overstated bound on unit {unit}")
    return cost + fee, cost - bound, end - start


def audit(stream):
    """Check each run, then the sum including startup and load terms."""
    lines = iter(stream)
    reports = []
    for line in lines:
        if not line.startswith("checked "):
            continue
        _, reported, target, node, count, horizon = line.split()
        bound = exact(reported)
        if int(horizon) < 1 or int(count) < 1:
            raise ValueError("empty schedule")
        prices = []
        cost = Fraction()
        for _ in range(int(horizon)):
            load, price = map(exact, fields(lines, "price", 2))
            prices.append(price)
            cost += load * price

        previous = {}
        hours = 0
        margin = math.inf
        for _ in range(int(count)):
            value, slack, duration = price_run(lines, prices, previous)
            cost += value
            hours += duration
            margin = min(margin, slack)
        if cost < bound:
            raise ValueError(f"overstated schedule bound at node {node}")
        reports.append(dict(node=int(node), target=target, reported=reported, runs=int(count),
                            hours=hours, margin=float(cost - bound), min_run_margin=float(margin)))
    if not reports:
        raise ValueError("no price diagnostics found, build with trace-dispatch.patch")
    return reports


def main():
    import compare_misocp as mixed

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="instrumented release misocp benchmark")
    parser.add_argument("--case", default="50_0_3_w")
    parser.add_argument("--trace", type=Path, help="also save the raw diagnostic stream")
    args = parser.parse_args()
    cases = {case["name"]: case for case in mixed.cases()}
    if args.case not in cases:
        parser.error("unknown MISOCP case")
    case = cases[args.case]
    model, ids = mixed.load(case)
    options = SimpleNamespace(
        tolerance=1e-6, time_limit=10., node_limit=100000, precision="f64", device="cpu"
    )
    trace = io.StringIO()
    with tempfile.TemporaryDirectory() as work:
        result = mixed.jkopt(args.binary.resolve(), model, ids, "auto", options, Path(work),
                             diagnostics=trace)
    if args.trace:
        args.trace.write_text(trace.getvalue())
    score = mixed.score(model, ids, result, float(case["copt_objective"]), options)
    if not score.accepted:
        raise ValueError(f"failed original check for {args.case} ({result.status})")
    trace.seek(0)
    reports = audit(trace)
    writer = csv.DictWriter(sys.stdout, reports[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(reports)
    print(f"{args.case} {result.nodes} nodes, {len(reports)} conditional bounds, "
          f"{sum(row['hours'] for row in reports)} hours", file=sys.stderr)


if __name__ == "__main__":
    main()
