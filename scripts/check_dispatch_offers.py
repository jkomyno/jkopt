# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "numpy==2.5.5",
#     "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Replay projected charges, generator limits and capacity-specific bounds."""

import argparse
import bisect
import csv
import io
import math
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

from check_dispatch_prices import exact, fields


def positive(text):
    n = int(text)
    if n <= 0:
        raise ValueError("expected a nonempty group")
    return n


def charges(lines, prices, count):
    free = base = 0
    for i in range(count):
        upper, *row = map(exact, fields(lines, "charge", 1 + 2 * len(prices)))
        caps = row[::2]
        if i == 0:
            baseline = caps
        total = 0
        for price, q, b, cost in zip(prices, caps, baseline, row[1::2], strict=True):
            if price < 0 or q < 0:
                raise ValueError("negative capacity or price")
            share = max(0, cost - price * q)
            if share and (q == b or price == 0):
                raise ValueError("charge on a baseline or unpriced capacity")
            free += price == 0
            base += q == b
            total += share
        if total > upper:
            raise ValueError("sum of projected charges exceeds the offer cost")
    return free, base


def curve(lines):
    price, demand, n = fields(lines, "curve", 3)
    capacities, costs = [], []
    for _ in range(positive(n)):
        q, cost = map(exact, fields(lines, "knot", 2))
        if capacities and (-q <= capacities[-1] or cost >= costs[-1]):
            raise ValueError("dominated or unordered cover point")
        capacities.append(-q)
        costs.append(cost)
    if exact(price) < 0:
        raise ValueError("negative premium")
    return exact(price), exact(demand), capacities, costs


def limits(lines, curves, floor, target, n, conditional):
    # Replace each offer by the cheapest one. Shifting demand by the
    # same amount preserves surplus and removes that unit's surcharge.
    seen = set()
    offers = queries = stronger = 0
    margin = math.inf
    for _ in range(n):
        unit, limit, count = fields(lines, "unit", 3)
        unit, limit = int(unit), exact(limit)
        if unit in seen or not 0 <= unit < n:
            raise ValueError("duplicate or unknown generator")
        seen.add(unit)
        best = target
        for i in range(positive(count)):
            if conditional:
                claim, *caps = map(exact, fields(lines, "offer", len(curves) + 1))
            else:
                caps = list(map(exact, fields(lines, "capacity", len(curves))))
            if i == 0:
                baseline = caps
            lower = floor
            for (p, d, xs, ys), q, b in zip(curves, caps, baseline, strict=True):
                residual = d - q + b
                k = bisect.bisect_right(xs, -residual)
                queries += 1
                if not k:
                    lower = target
                    break
                lower += max(0, ys[k - 1] - p * residual)
                if lower >= target:
                    break
            # A floor at or above the target only excludes the offer.
            # No value above that cutoff contributes to the search.
            if conditional and min(target, claim) > min(target, lower):
                raise ValueError("overstated cost at this capacity")
            best = min(lower, best)
            offers += 1
        if limit > best:
            raise ValueError("overstated cost of remaining units")
        stronger += limit > floor
        margin = min(margin, best - limit)
    return offers, queries, stronger, margin


def replay(stream):
    lines = iter(stream)
    groups = charges_seen = terms = free = base = 0
    roots = units = offers = queries = stronger = conditional = 0
    margin = math.inf
    for line in lines:
        tag, *values = line.split()
        if tag == "shares":
            n, count = map(positive, values[:2])
            prices = list(map(exact, values[2:]))
            if len(prices) != n:
                raise ValueError("incomplete price list")
            unpriced, baseline = charges(lines, prices, count)
            groups += 1
            charges_seen += count
            terms += n * count
            free += unpriced
            base += baseline
        elif tag in ("root", "conditional"):
            size, count, floor, target = values
            n = positive(count)
            curves = [curve(lines) for _ in range(positive(size))]
            a, b, c, gap = limits(
                lines, curves, exact(floor), exact(target), n, tag == "conditional"
            )
            if tag == "conditional":
                conditional += a
            roots += 1
            units += n
            offers += a
            queries += b
            stronger += c
            margin = min(margin, gap)
        else:
            raise ValueError(f"unexpected record {tag}")
    if not groups:
        raise ValueError("missing offer charges")
    return {
        "groups": groups,
        "charges": charges_seen,
        "terms": terms,
        "unpriced": free,
        "baseline": base,
        "roots": roots,
        "limits": units,
        "tightened": stronger,
        "offers": offers,
        "conditional": conditional,
        "queries": queries,
        "margin": float(margin) if roots else "-",
    }


def run(binary, name, order, checker=replay):
    import compare_misocp as mixed

    case = next(c for c in mixed.cases() if c["name"] == name)
    model, ids = mixed.load(case)
    m, columns, inverse = model, ids, None
    if order != "original":
        m, columns, inverse = mixed.permute_columns(model, ids, order)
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
            binary, m, columns, "auto", options, Path(work), diagnostics=trace
        )
    if inverse is not None and result.x is not None:
        result = result._replace(x=result.x[inverse])
    score = mixed.score(model, ids, result, float(case["copt_objective"]), options)
    if (
        not score.feasible
        or result.status not in ("Optimal", "NodeLimit")
        or not 0 <= result.seconds <= options.time_limit
        or score.objective_error is None
        or score.objective_error > options.tolerance
    ):
        raise ValueError(f"{name} {order} failed point check with {result.status}")
    trace.seek(0)
    counts = checker(trace)
    return dict(
        case=name,
        order=order,
        status=result.status,
        objective=result.objective,
        bound=result.bound,
        gap=score.gap,
        strict=score.accepted,
        **counts,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "binary", type=Path, help="misocp with the matching diagnostic patch"
    )
    parser.add_argument("--case", action="append")
    parser.add_argument("--order", action="append", help="original, reverse or seed")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--balance", action="store_true", help="check the hourly price corrections"
    )
    mode.add_argument(
        "--conditional", action="store_true", help="require a bound per capacity"
    )
    args = parser.parse_args()
    checker = replay
    if args.balance:
        from check_dispatch_balance import replay as checker

    writer = None
    total = 0
    for name in args.case or (f"50_0_{i}_w" for i in range(1, 6)):
        for order in args.order or ["original"]:
            row = run(args.binary.resolve(), name, order, checker)
            if args.conditional and row["offers"] != row["conditional"]:
                parser.error("build the diagnostic worker with trace-conditional.patch")
            if writer is None:
                writer = csv.DictWriter(
                    sys.stdout, row, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()
            total += row["shifted" if args.balance else "limits"]
    if not total:
        parser.error("no per-generator limits checked, include an overflowing model")


if __name__ == "__main__":
    main()
