# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate completions with whole or half-unit bounds on disjoint signed sums."""

from itertools import combinations
from random import Random
from typing import NamedTuple

from mps_order import binary_mps


class Case(NamedTuple):
    scale: int
    need: int
    switches: list[int]
    prices: list[int]
    # Sign, scaled lower side and four integer columns for a pair of bills.
    pairs: list[tuple[int, int, list[int]]]


def generate(seed, suite):
    rng = Random(seed)
    scale = 1 if suite == "whole" else 2
    switches = [rng.randrange(6) for _ in range(6)]
    prices = [rng.randint(1, 7) for _ in range(6)]
    pairs = [
        (rng.choice([1, -1]), rng.randint(-scale, 2 * scale), rng.sample(range(6), 4))
        for _ in range(3)
    ]
    return Case(scale, 2 + seed % 3, switches, prices, pairs)


def optimum(case):
    """Enumerate the switches and each pair of remaining scaled quantities."""
    s = case.scale
    costs = []
    for chosen in combinations(range(6), case.need):
        bill = sum(case.switches[j] for j in chosen) * s
        for i, (sign, goal, cols) in enumerate(case.pairs):
            a, b, c, d = (int(j in chosen) for j in cols)
            left = max(0, 2 * s - (s + 1) * a - s * b)
            right = max(0, 2 * s - (s + 1) * c - s * d)
            bill += min(
                case.prices[2 * i] * x + case.prices[2 * i + 1] * y
                for x in range(left, 4 * s + 1)
                for y in range(right, 4 * s + 1)
                if x + sign * y >= goal
            )
        costs.append(bill)
    return min(costs) / s


def mps(case, order=None):
    rows = {"choose": ("E", case.need)}
    columns = {f"x{j}": {"obj": c, "choose": 1} for j, c in enumerate(case.switches)}
    bounds = dict.fromkeys(columns)
    for i, (sign, goal, cols) in enumerate(case.pairs):
        row = f"pair{i}"
        rows[row] = ("G", goal / case.scale)
        for k in range(2):
            j = 2 * i + k
            y, r = f"y{j}", f"load{j}"
            rows[r] = ("G", 2)
            bounds[y] = 4
            columns[y] = {"obj": case.prices[j], r: 1, row: sign if k else 1}
            columns[f"x{cols[k * 2]}"][r] = 1 + 1 / case.scale
            columns[f"x{cols[k * 2 + 1]}"][r] = 1
    return binary_mps("pairs", rows, columns, bounds, order)


def panel(suite, seed, count):
    for k in range(seed, seed + count):
        case = generate(k, suite)
        yield k, case, optimum(case)


if __name__ == "__main__":
    from compare_known_milp import panel_options, run_panel

    opts = panel_options(__doc__, ("whole", "half"), 174010)
    run_panel(opts, panel, mps, lambda case: {"selected": case.need})
