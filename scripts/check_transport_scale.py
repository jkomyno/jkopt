# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Generate larger transportation problems and replay their integer optima."""

import argparse
import csv
import hashlib
import sys
from functools import cache
from pathlib import Path
from random import Random

import prove_transport
from check_transport import Case, mps

# Supplier count, buyer count, maximum offered quantity per supplier.
SHAPES = {
    "base": (7, 8, 12),
    "tens": (10, 11, 12),
    "more": (12, 13, 24),
    "many": (16, 16, 24),
    "sparse": (14, 18, 12),
    "low": (15, 13, 12),
    "tiny": (12, 14, 3),
    "heavy": (18, 16, 24),
}
ARCHIVE = (
    Path(__file__).resolve().parents[1] / "benchmarks/results/milp/transport/optima.tsv"
)
FIELDS = ("suite", "seed", "sha256", "objective")


def generate(seed, suite):
    rng = Random(seed)
    n, m, q = SHAPES[suite]
    supply = [rng.randint(max(1, q // 3), q) for _ in range(n)]
    # Ensure a positive demand at every buyer even in the smallest range.
    while sum(supply) < m:
        i = rng.randrange(n)
        if supply[i] < q:
            supply[i] += 1
    units = [i for i, v in enumerate(supply) for _ in range(v)]
    rng.shuffle(units)
    demand = [0] * m
    required = set()
    for k, i in enumerate(units):
        j = k if k < m else rng.randrange(m)
        demand[j] += 1
        required.add((i, j))
    # Preserve a feasible network, then draw prices independently.
    fees = {}
    for i in range(n):
        for j in range(m):
            if suite == "sparse" and (i, j) not in required and rng.random() < 0.8:
                continue
            fixed = rng.randint(1, 10) if suite == "low" else rng.randint(55, 250)
            rate = rng.randint(1, 10)
            fees[i, j] = (fixed, rate)
    return Case(tuple(supply), tuple(demand), fees, False)


def digest(case):
    return hashlib.sha256(mps(case).encode()).hexdigest()


def rows(path):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError("unexpected transportation reference columns")
        for r in reader:
            yield r["suite"], int(r["seed"]), r["sha256"], int(r["objective"])


@cache
def references(path=ARCHIVE):
    """Reuse verified values only when the entire generated MPS matches."""
    saved = {}
    if path.exists():
        for _, _, key, amount in rows(path):
            if key in saved:
                raise ValueError("duplicate transportation reference")
            saved[key] = amount
    return saved


def optimum(case):
    v = references().get(digest(case))
    return v if v is not None else prove_transport.optimum(case)


def replay(path):
    n = 0
    for suite, seed, key, amount in rows(path):
        instance = generate(seed, suite)
        if digest(instance) != key:
            raise ValueError(f"{suite}-{seed} data changed")
        # A claimed value supplies an inclusive search limit only.
        # Recover an attaining plan and exclude every cheaper plan.
        if prove_transport.optimum(instance, amount) != amount:
            raise ValueError(f"{suite}-{seed} incorrect objective")
        n += 1
    if not n:
        raise ValueError("no transportation references")
    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--replay", type=Path)
    mode.add_argument(
        "--range", nargs=2, metavar=("SEED", "COUNT"), action="append", type=int
    )
    args = parser.parse_args()
    if args.replay:
        print(f"Verified {replay(args.replay)} integer transportation optima")
        return
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(FIELDS)
    for start, count in args.range:
        if count <= 0:
            parser.error("count must be positive")
        for seed in range(start, start + count):
            for suite in SHAPES:
                case = generate(seed, suite)
                out.writerow((suite, seed, digest(case), prove_transport.optimum(case)))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
