"""Alternate two jkopt builds on all pinned MILPs and keep unsuccessful runs."""

import argparse
import csv
import statistics
import sys
from pathlib import Path

from run_stress import accepted, cases, measure, shifted_mean


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument("--trials", type=int, default=5)
    a = p.parse_args()
    if a.trials < 1 or not all(b.is_file() for b in (a.before, a.after)):
        p.error("expected two executable paths and positive trial count")
    columns = [
        "name",
        "trial",
        "build",
        "status",
        "accepted",
        "nodes",
        "iterations",
        "objective",
        "gap",
        "solve_s",
        "wall_s",
        "peak_mib",
    ]
    output = csv.DictWriter(
        sys.stdout,
        columns,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
        restval="-",
    )
    output.writeheader()
    scores = {"before": [], "after": []}
    for group in ("stress", "lots"):
        for row, path in cases(group, 3, None, "milp"):
            samples = {"before": [], "after": []}
            for i in range(a.trials):
                order = [("before", a.before), ("after", a.after)]
                if i % 2:
                    order.reverse()
                for label, binary in order:
                    r = measure(
                        [
                            binary,
                            "solve",
                            path,
                            "--method",
                            "milp",
                            "--node-limit",
                            "100000",
                            "--time-limit",
                            "1",
                            "--tolerance",
                            "1e-8",
                        ],
                        20.0,
                    )
                    ok = accepted(r, row, "milp", 1e-8, 1.0)
                    output.writerow(
                        r
                        | {
                            "name": row["name"],
                            "trial": i + 1,
                            "build": label,
                            "accepted": int(ok),
                        }
                    )
                    sys.stdout.flush()
                    samples[label].append(float(r["solve_s"]) if ok else 1.0)
            for label, times in samples.items():
                scores[label].append(statistics.median(times))
    for label, values in scores.items():
        print(
            f"{label} shifted geometric mean {shifted_mean(values):.8g} s",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
