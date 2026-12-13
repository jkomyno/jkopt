"""Compare automatic LP, fixed simplex work, and full integer search separately."""

import argparse
import csv
import sys
from pathlib import Path

from run_stress import cases, measure

# Iterations include bound flips. Freeze the amounts before comparing builds.
LIMITS = {
    "supportcase30": 7000,
    "nursesched-medium-hint03": 9500,
    "physiciansched3-3": 3500,
    "supportcase22": 400,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument(
        "--tree",
        action="store_true",
        help="compare integer search at one node and 100000 nodes only",
    )
    args = parser.parse_args()
    if args.trials < 1 or not all(b.is_file() for b in (args.before, args.after)):
        parser.error("expected two binary paths and positive trial count")
    out = csv.DictWriter(
        sys.stdout,
        [
            "name",
            "method",
            "trial",
            "build",
            "status",
            "nodes",
            "iterations",
            "objective",
            "bound",
            "primal",
            "dual",
            "gap",
            "solve_s",
            "wall_s",
            "peak_mib",
        ],
        delimiter="\t",
        lineterminator="\n",
        restval="-",
        extrasaction="ignore",
    )
    out.writeheader()
    builds = [("before", args.before), ("after", args.after)]
    for row, path in cases("stress", 3, list(LIMITS), "milp"):
        name = row["name"]
        methods = ("root", "milp") if args.tree else ("simplex", "auto", "milp")
        for method in methods:
            flags = [
                "--method",
                "milp" if method == "root" else method,
                "--tolerance",
                "1e-8",
            ]
            if method in ("root", "milp"):
                flags.extend(["--node-limit", "1" if method == "root" else "100000"])
            else:
                flags.append("--relax")
            if method == "simplex":
                flags.extend(
                    ["--iteration-limit", str(LIMITS[name]), "--time-limit", "3"]
                )
            else:
                flags.extend(["--time-limit", "1"])
            for trial in range(1, args.trials + 1):
                for label, binary in builds:
                    result = measure([binary, "solve", path, *flags], 20.0)
                    out.writerow(
                        result
                        | {
                            "name": name,
                            "method": method,
                            "trial": trial,
                            "build": label,
                        }
                    )
                    sys.stdout.flush()
                builds.reverse()


if __name__ == "__main__":
    main()
