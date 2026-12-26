# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Generate consecutive assignment objectives with independent integer optima."""

import argparse

import numpy as np
from scipy.optimize import linear_sum_assignment


def cases(size, count, seed, levels):
    rng = np.random.default_rng(seed)
    for _ in range(count):
        costs = rng.integers(1, levels + 1, (size, size), dtype=np.int32)
        row, col = linear_sum_assignment(costs)
        assert np.array_equal(row, np.arange(size))
        assert np.array_equal(np.sort(col), row)
        yield int(costs[row, col].sum(dtype=np.int64)), costs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, required=True)
    parser.add_argument("--pairs", type=int, default=16)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--levels", type=int, choices=[32, 65536], default=65536)
    args = parser.parse_args()
    if not 0 < args.size <= 32768 or args.pairs <= 0 or args.seed < 0:
        parser.error("need 1..32768 workers, a positive pair count and a nonnegative seed")
    for optimum, costs in cases(args.size, args.pairs, args.seed, args.levels):
        print(args.levels, optimum, end="")
        for row in costs:
            print("", " ".join(map(str, row.tolist())), end="")
        print()


if __name__ == "__main__":
    main()
