# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay shared one-second timeouts with matched node caps."""

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

from report_miplib_progress import PANEL_ORDERS, ROOT, groups, manifest, mip


def limits(rows, *, half=False, typical=False):
    """Use 80% of the lowest count by default or replay the median workload."""
    by_name = defaultdict(list)
    for row in rows:
        by_name[row["name"]].append(row)
    result = {}
    for name, trials in by_name.items():
        if all(
            r["status"] == "TimeLimit"
            and mip.usable(r, "gap")
            and int(r["nodes"] or 0) > 0
            for r in trials
        ):
            counts = [int(r["nodes"]) for r in trials]
            cap = int(median(counts)) if typical else min(counts) * 4 // 5
            result[name] = max(1, cap // 2 if half else cap)
    return result


def options(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument(
        "results", type=Path, help="combined panel sweep with five pairs per layout"
    )
    parser.add_argument("--panel", choices=PANEL_ORDERS, default="compact")
    parser.add_argument("--names", nargs="+", help="only replay these shared timeouts")
    budget = parser.add_mutually_exclusive_group()
    budget.add_argument("--half", action="store_true", help="halve each frozen node cap")
    budget.add_argument(
        "--median", action="store_true", help="use median nodes rounded down"
    )
    budget.add_argument("--node-limit", type=int, help="override all selected node caps")
    parser.add_argument(
        "--rounds", type=int, default=5, help="pairs per model (default 5)"
    )
    parser.add_argument(
        "--seconds", type=float, default=1.0, help="time ceiling for each capped solve"
    )
    parser.add_argument("--order", help="reverse or an integer seed for both axes")
    args = parser.parse_args(argv)
    if (
        args.panel == "orion"
        and args.order
        and args.order not in PANEL_ORDERS["orion"]
        and args.node_limit is None
    ):
        parser.error("use --node-limit for orders outside the frozen sweep")
    if args.node_limit is not None and not 0 < args.node_limit < 2**64:
        parser.error("expected a positive 64-bit node limit")
    if args.rounds < 1:
        parser.error("expected at least one round")
    if not 0 < args.seconds < math.inf:
        parser.error("expected a positive finite time ceiling")
    if args.order not in (None, "reverse"):
        try:
            int(args.order)
        except ValueError:
            parser.error("order must be reverse or an integer seed")
    return parser, args


def main():
    from compare_miplib import compare

    parser, args = options()
    cases = manifest(args.panel)
    orders = PANEL_ORDERS[args.panel]
    trials = dict(groups(mip.read(args.results), cases, orders, 5))
    data = trials.get(args.order, trials["original"])
    caps = limits(data, half=args.half, typical=args.median)
    if args.names:
        missing = set(args.names) - caps.keys()
        if missing:
            parser.error(f"no matched node cap for {sorted(missing)}")
        caps = {name: caps[name] for name in args.names}
    if not caps:
        parser.error("no shared timeouts with measured gaps and node counts")
    out = None
    for repeat in range(1, args.rounds + 1):
        for index, (name, frozen) in enumerate(sorted(caps.items())):
            cap = args.node_limit or frozen
            case = cases[name]
            for result in compare(
                case,
                index + repeat,
                args.after.resolve(),
                args.seconds,
                args.seconds + 30,
                256 << 20,
                cache=ROOT / ".cache/benchmarks" / case["manifest"],
                baseline=args.before.resolve(),
                search_stats=True,
                baseline_stats=True,
                exact_points=True,
                node_limit=cap,
                row_order=args.order,
                column_order=args.order,
            ):
                row = {
                    "manifest": case["manifest"],
                    "round": repeat,
                    **result,
                    "row_order": args.order or "original",
                    "column_order": args.order or "original",
                    "node_limit": cap,
                }
                if out is None:
                    out = csv.DictWriter(
                        sys.stdout, row, delimiter="\t", lineterminator="\n"
                    )
                    out.writeheader()
                out.writerow(row)
                sys.stdout.flush()


if __name__ == "__main__":
    main()
