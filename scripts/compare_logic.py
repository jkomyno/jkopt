# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare minimum-cost binary assignments satisfying signed three-literal rows."""

import argparse
import csv
import gzip
import hashlib
import random
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from compare_miplib import FIELDS, HIGHS, compare


def instance(size, seed):
    rng = random.Random(seed)
    witness = [rng.randrange(2) for _ in range(size)]
    costs = [rng.randrange(1, 12) for _ in range(size)]
    clauses = []
    for _ in range(5 * size):
        columns = rng.sample(range(size), 3)
        clause = {j: rng.choice([True, False]) for j in columns}
        if not any(witness[j] == value for j, value in clause.items()):
            clause[columns[0]] = not clause[columns[0]]
        clauses.append(clause)
    return clauses, costs


def minimum(clauses, costs):
    """Enumerate assignments by simplifying clauses, independently of MPS and LPs."""

    def branch(active, bound):
        # Once satisfied, all remaining bits can stay zero at no cost.
        if not active:
            return 0
        j = next(iter(min(active, key=len)))
        for bit in (False, True):
            cost = bit * costs[j]
            if cost >= bound:
                continue
            remaining = []
            for row in active:
                if j not in row:
                    remaining.append(row)
                elif row[j] != bit:
                    if len(row) == 1:
                        break
                    shorter = row.copy()
                    del shorter[j]
                    remaining.append(shorter)
            else:
                bound = min(bound, cost + branch(remaining, bound - cost))
        return bound

    return branch(clauses, sum(costs) + 1)


def mps(clauses, costs):
    lines = ["NAME logic", "ROWS", " N cost"]
    lines.extend(f" G c{i}" for i in range(len(clauses)))
    lines.append("COLUMNS")
    for j, cost in enumerate(costs):
        lines.append(f" x{j} cost {cost}")
        for i, row in enumerate(clauses):
            if j in row:
                lines.append(f" x{j} c{i} {1 if row[j] else -1}")
    lines.append("RHS")
    for i, row in enumerate(clauses):
        lines.append(f" r c{i} {1 - sum(not v for v in row.values())}")
    lines.append("BOUNDS")
    lines.extend(f" BV b x{j}" for j in range(len(costs)))
    return "\n".join([*lines, "ENDATA", ""]).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--seeds", type=int, default=12)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--seconds", type=float, default=2)
    args = parser.parse_args()
    if not 0 < args.seconds < float("inf") or args.seeds < 1 or args.offset < 0:
        parser.error("expected positive budgets and a nonnegative seed offset")
    out = csv.DictWriter(sys.stdout, FIELDS, delimiter="\t", lineterminator="\n")
    out.writeheader()
    failed = False
    with TemporaryDirectory() as tmp:
        for size in (18, 30, 50, 70, 90):
            for seed in range(args.offset, args.offset + args.seeds):
                clauses, costs = instance(size, seed)
                name = f"logic-{size}-{seed}"
                data = gzip.compress(mps(clauses, costs), mtime=0)
                (Path(tmp) / f"{name}.mps.gz").write_bytes(data)
                row = {
                    "name": name,
                    "sha256": hashlib.sha256(data).hexdigest(),
                    "development": int(seed < 12),
                    "status": "opt",
                    "objective": str(minimum(clauses, costs)),
                }
                for run in compare(
                    row,
                    seed,
                    args.after.resolve(),
                    args.seconds,
                    args.seconds + 8,
                    1 << 20,
                    Path(tmp),
                    others=["baseline", HIGHS],
                    baseline=args.before.resolve(),
                ):
                    out.writerow(run)
                    failed |= bool(run["check"]) or run["status"] not in (
                        "Optimal",
                        "TimeLimit",
                    )
                sys.stdout.flush()
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
