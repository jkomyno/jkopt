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


# Constant-cost feasibility can change the relaxation algorithm entirely.
# Compare completion at one and two nodes there. Freeze MILP work elsewhere.
MILP_LIMITS = {
    "nursesched-medium-hint03": 11500,
    "physiciansched3-3": 5000,
    "supportcase22": 450,
}
NODE_LIMITS = {"root": "1", "child": "2", "milp": "100000", "fixed": "100000"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--trials", type=int, default=3)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--tree",
        action="store_true",
        help="compare integer search at one node and 100000 nodes only",
    )
    mode.add_argument(
        "--reopt",
        action="store_true",
        help="compare fixed MILP work or child completion, then full search",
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
            "first_incumbent_s",
            "violation",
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
        if args.reopt:
            methods = (
                ("fixed", "milp") if name in MILP_LIMITS else ("root", "child", "milp")
            )
        for method in methods:
            solver = "milp" if method in NODE_LIMITS else method
            flags = ["--method", solver, "--tolerance", "1e-8"]
            if solver == "milp":
                flags.extend(["--node-limit", NODE_LIMITS[method]])
            else:
                flags.append("--relax")
            if method in ("simplex", "fixed"):
                limits = LIMITS if method == "simplex" else MILP_LIMITS
                flags.extend(
                    ["--iteration-limit", str(limits[name]), "--time-limit", "3"]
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
