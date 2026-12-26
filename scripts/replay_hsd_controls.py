# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Replay the 77 feasible Netlib LPs from the HSD refinement study."""

import argparse
import csv
import math
import sys
import tempfile
from itertools import islice
from pathlib import Path

import trace_solvers
from check_network_optima import solve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=Path, nargs="+", help="release trace binaries")
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=60)
    parser.add_argument("--tolerance", type=float, nargs="+", default=[1e-8, 1e-4])
    parser.add_argument("--only", nargs="+", help="restrict to named Netlib cases")
    parser.add_argument(
        "--instructions", action="store_true", help="count full process work on macOS"
    )
    args = parser.parse_args()
    if args.rounds < 1 or not 0 < args.seconds < math.inf:
        parser.error("use positive rounds and a finite positive limit")
    if not all(0 < t < math.inf for t in args.tolerance):
        parser.error("use finite positive tolerances")
    if args.instructions and sys.platform != "darwin":
        parser.error("--instructions requires macOS time")

    fields = [
        "round",
        "build",
        "position",
        "name",
        "tolerance",
        "limit",
        "status",
        "iterations",
        "seconds",
        "objective",
        "primal",
        "dual",
        "gap",
        "ref_error",
        "verified",
    ]
    if args.instructions:
        fields.append("instructions")
    output = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    workers = list(enumerate(args.workers))
    count = passed = 0
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        cases = {
            case["name"]: (case, source)
            for case, source in islice(trace_solvers.cases("netlib", root), 77)
        }
        if len(cases) != 77:
            parser.error("incomplete Netlib panel")
        if args.only and set(args.only) - cases.keys():
            parser.error("unknown model in the 77-case panel")
        output.writeheader()
        for trial in range(1, args.rounds + 1):
            for i, name in enumerate(sorted(set(args.only or cases))):
                case, source = cases[name]
                path, _ = trace_solvers.prepare(case, source, root, 128 << 20)
                order = 1 if (trial + i) % 2 else -1
                for tol in args.tolerance:
                    for position, (build, worker) in enumerate(workers[::order], 1):
                        row = solve(
                            worker,
                            path,
                            case,
                            "hsd",
                            tol,
                            args.seconds,
                            instructions=args.instructions,
                        )
                        output.writerow(
                            dict(
                                row,
                                round=trial,
                                build=build,
                                position=position,
                                name=name,
                                tolerance=tol,
                                limit=args.seconds,
                            )
                        )
                        sys.stdout.flush()
                        count += 1
                        passed += row["verified"]
    print(f"{passed}/{count} verified, {count - passed} failed", file=sys.stderr)
    return int(passed != count)


if __name__ == "__main__":
    sys.exit(main())
