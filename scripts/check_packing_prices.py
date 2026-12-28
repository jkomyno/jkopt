# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check interrupted bounds against exhaustive multidimensional knapsack optima."""

from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Case(NamedTuple):
    costs: list[int]
    weights: list[list[int]]
    capacities: list[int]


def generate(seed, suite):
    rng = Random(seed)
    n = int(suite)
    m = rng.randint(2, 5)
    costs = [-rng.randint(1, 14) for _ in range(n)]
    weights = [[rng.randint(1, 10) for _ in range(n)] for _ in range(m)]
    return Case(costs, weights, [sum(row) // 2 for row in weights])


def optimum(case):
    def total(row, bits):
        return sum(v * x for v, x in zip(row, bits, strict=True))

    return min(
        total(case.costs, bits)
        for bits in product((0, 1), repeat=len(case.costs))
        if all(
            total(row, bits) <= cap
            for row, cap in zip(case.weights, case.capacities, strict=True)
        )
    )


def mps(case, order=None):
    rows = {f"cap{i}": ("L", rhs) for i, rhs in enumerate(case.capacities)}
    columns = {
        f"x{j}": {"obj": c, **{f"cap{i}": row[j] for i, row in enumerate(case.weights)}}
        for j, c in enumerate(case.costs)
    }
    return binary_mps("packing", rows, columns, dict.fromkeys(columns), order)


if __name__ == "__main__":
    opts = panel_options(__doc__, ("6", "8", "10"), 872019)
    run_panel(opts, seeded_panel(generate, optimum), mps, lambda case: {"rows": len(case.weights)})
