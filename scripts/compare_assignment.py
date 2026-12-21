# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare two MILP builds on planted assignments with signed resource loads."""

import argparse
import csv
import gzip
import hashlib
import math
import random
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from compare_miplib import FIELDS, compare


def generate(seed, slack):
    """Plant one feasible choice per group and use a constant zero objective."""
    groups, choices, resources = 36, 8, 52
    rng = random.Random(seed)
    planted = [rng.randrange(choices) for _ in range(groups)]
    loads = [0] * resources
    lines = ["NAME          assignment", "ROWS", " N  COST"]
    lines.extend(f" E  G{i}" for i in range(groups))
    lines.extend(f" E  R{i}" for i in range(resources))
    lines.append("COLUMNS")
    for j in range(groups * choices):
        group, choice = divmod(j, choices)
        lines.append(f"    X{j:<7}  G{group:<7}  1")
        for i in rng.sample(range(resources), 5):
            demand = rng.randrange(1, 6)
            if seed % 2 and rng.randrange(2):
                demand = -demand
            if choice == planted[group]:
                loads[i] += demand
            lines.append(f"    X{j:<7}  R{i:<7}  {-demand}")
    lines.extend(f"    Y{i:<7}  R{i:<7}  1" for i in range(resources))
    lines.append("RHS")
    lines.extend(f"    RHS1      G{i:<7}  1" for i in range(groups))
    lines.append("BOUNDS")
    lines.extend(f" BV BND1      X{j}" for j in range(groups * choices))
    for i, load in enumerate(loads):
        lines.append(f" LO BND1      Y{i:<7}  {load - slack}")
        lines.append(f" UP BND1      Y{i:<7}  {load + slack}")
    return "\n".join([*lines, "ENDATA", ""]).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--start", type=int, default=0, help="first generated seed")
    parser.add_argument("--count", type=int, default=24, help="seeds per slack value")
    parser.add_argument("--gap", type=float, help="shared MIP gap target (default legacy 1e-8)")
    args = parser.parse_args()
    if args.start < 0 or args.count < 1:
        parser.error("expected a nonnegative start and a positive count")
    if args.gap is not None and not (math.isfinite(args.gap) and args.gap > 0):
        parser.error("expected a positive finite gap")
    fields = FIELDS + (["target_gap"] if args.gap is not None else [])
    output = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    output.writeheader()
    with TemporaryDirectory() as tmp:
        cache = Path(tmp)
        for slack in range(3, 7):
            for seed in range(args.start, args.start + args.count):
                name = f"assignment-{slack}-{seed}"
                data = gzip.compress(generate(seed, slack), mtime=0)
                (cache / f"{name}.mps.gz").write_bytes(data)
                row = {
                    "name": name,
                    "sha256": hashlib.sha256(data).hexdigest(),
                    "development": "1",
                    "status": "opt",
                    "objective": "0",
                }
                for run in compare(
                    row,
                    seed,
                    args.after.resolve(),
                    0.25,
                    6,
                    1 << 20,
                    cache,
                    baseline=args.before.resolve(),
                    gap=args.gap,
                ):
                    output.writerow(run)
                    if run["check"] or run["status"] not in ("TimeLimit", "Optimal"):
                        raise ValueError(run)
                sys.stdout.flush()


if __name__ == "__main__":
    main()
