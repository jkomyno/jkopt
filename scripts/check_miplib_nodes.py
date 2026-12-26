# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay shared one-second timeouts from the compact panel with matched node caps."""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

from report_miplib_progress import ROOT, groups, manifest, mip


def limits(rows):
    """Reserve time for machine variation by using 80% of the smallest node count."""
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
            result[name] = max(1, min(int(r["nodes"]) for r in trials) * 4 // 5)
    return result


def main():
    from compare_miplib import compare

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument(
        "results", type=Path, help="combined compact sweep with five pairs"
    )
    args = parser.parse_args()
    cases = manifest("compact")
    [(order, data)] = groups(mip.read(args.results), cases, ["original"], 5)
    caps = limits(data)
    if not caps:
        parser.error("no shared timeouts with measured gaps and node counts")
    out = None
    for repeat in range(1, 6):
        for index, (name, cap) in enumerate(sorted(caps.items())):
            case = cases[name]
            for result in compare(
                case,
                index + repeat,
                args.after.resolve(),
                1.0,
                31.0,
                256 << 20,
                cache=ROOT / ".cache/benchmarks" / case["manifest"],
                baseline=args.before.resolve(),
                search_stats=True,
                baseline_stats=True,
                exact_points=True,
                node_limit=cap,
            ):
                row = {
                    "manifest": case["manifest"],
                    "round": repeat,
                    **result,
                    "row_order": order,
                    "column_order": order,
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
