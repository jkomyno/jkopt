# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0"]
# ///
"""Repeat fleet trials using the checked optima in a panel TSV."""

import argparse
import csv
import sys
import tempfile
from pathlib import Path

import fleet
from replay_fleet import reverse, solve


def cases(panel):
    visited = set()
    with panel.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row.get("variant", "current") != "current":
                continue
            n = int(row["vehicles"])
            seed = int(row["seed"])
            order = int(row["reversed"])
            key = n, seed, order
            if n < 2 or order not in (0, 1) or key in visited:
                raise ValueError(f"invalid or repeated panel row {key}")
            visited.add(key)
            yield n, seed, order, int(row["reference"])
    if not visited:
        raise ValueError("empty panel")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument(
        "--panel", type=Path, default=Path("benchmarks/results/problems/fleet.tsv")
    )
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument(
        "--independent-jobs",
        type=int,
        help="use this many jobs with independent slots instead of five per vehicle with a shared pair",
    )
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("rounds must be positive")
    if args.independent_jobs is not None and args.independent_jobs < 1:
        parser.error("independent job count must be positive")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "variant",
            "round",
            "vehicles",
            "seed",
            "reversed",
            "reference",
            "status",
            "cost",
            "bound",
            "nodes",
            "seconds",
        ]
    )
    builds = [("a", args.before), ("b", args.after)]
    completed = timeouts = late = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "problem.mps"
        for n, seed, order, reference in cases(args.panel):
            jobs = args.independent_jobs or 5 * n
            case = fleet.generate(seed, n, jobs, 12)._replace(
                share_first_pair=args.independent_jobs is None
            )
            model = fleet.mps(case)
            path.write_text(reverse(model) if order else model)
            for trial in range(args.rounds):
                step = -1 if (seed + order + trial) % 2 else 1
                for label, binary in builds[::step]:
                    result = solve(binary, case, path, reference)
                    writer.writerow([label, trial, n, seed, order, reference, *result])
                    sys.stdout.flush()
                    completed += 1
                    timeouts += result[0] == "TimeLimit"
                    late += result[0] == "Optimal" and result[-1] > 0.25
    print(
        f"{completed} checked, {timeouts} timeouts, {late} late optima", file=sys.stderr
    )


if __name__ == "__main__":
    main()
