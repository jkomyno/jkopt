# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check interrupted bounds and unused capacity against exhaustive packing optima."""

from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Case(NamedTuple):
    costs: list[int]
    weights: list[list[int]]
    capacities: list[int]
    unused: tuple[int, ...] = ()


def generate(seed, suite):
    rng = Random(seed)
    if suite == "slacks":
        m = 1 + seed % 8
        weights = [[rng.randint(1, 12000) for _ in range(10)] for _ in range(m)]
        prices = tuple(rng.randint(0, 100) for _ in range(m))
        return Case([0] * 10, weights, [sum(row) // 2 for row in weights], prices)
    n = int(suite)
    m = rng.randint(2, 5)
    costs = [-rng.randint(1, 14) for _ in range(n)]
    weights = [[rng.randint(1, 10) for _ in range(n)] for _ in range(m)]
    return Case(costs, weights, [sum(row) // 2 for row in weights])


def optimum(case):
    def total(row, bits):
        return sum(v * x for v, x in zip(row, bits, strict=True))

    best = None
    for bits in product((0, 1), repeat=len(case.costs)):
        room = [
            cap - total(row, bits)
            for row, cap in zip(case.weights, case.capacities, strict=True)
        ]
        if min(room) >= 0:
            cost = total(case.costs, bits)
            if case.unused:
                cost += total(case.unused, room)
            best = cost if best is None else min(best, cost)
    return best


def mps(case, order=None):
    rows = {f"cap{i}": ("L", rhs) for i, rhs in enumerate(case.capacities)}
    columns = {
        f"x{j}": {"obj": c, **{f"cap{i}": row[j] for i, row in enumerate(case.weights)}}
        for j, c in enumerate(case.costs)
    }
    bits = dict.fromkeys(columns)
    for i, price in enumerate(case.unused):
        rows[f"cap{i}"] = ("E", case.capacities[i])
        columns[f"s{i}"] = {"obj": price, f"cap{i}": 1}
    return binary_mps("packing", rows, columns, bits, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, ("6", "8", "10", "slacks"), 872019)
    run_panel(opts, seeded_panel(generate, optimum), mps, lambda case: {"rows": len(case.weights)})
