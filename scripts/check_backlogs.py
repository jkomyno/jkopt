# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate delivery schedules with shared setup costs and backlogs."""

from math import inf
from random import Random
from typing import NamedTuple

from mps_order import binary_mps


class Supplier(NamedTuple):
    capacity: int
    fee: int
    rates: tuple[int, int]


class Period(NamedTuple):
    demand: tuple[int, int]
    penalty: tuple[int, int]
    suppliers: tuple[Supplier, ...]
    exclusive: bool = False


def generate(seed, suite):
    rng = Random(seed)

    def supplier():
        return Supplier(
            rng.randint(3, 6), rng.randint(4, 40), (rng.randint(1, 8), rng.randint(1, 8))
        )

    def offers():
        if suite == "single":
            return (supplier()._replace(capacity=7),)
        if suite == "exclusive":
            return tuple(supplier()._replace(capacity=6) for _ in range(2))
        return supplier(), supplier()

    return [
        Period(
            (rng.randint(1, 3), rng.randint(1, 3)),
            (rng.randint(1, 12), rng.randint(1, 12)),
            offers(),
            suite == "exclusive",
        )
        for _ in range(3 + seed % 3)
    ]


def optimum(periods):
    # With suppliers fixed, the balance matrix is a flow network. An
    # optimal integral shipment exists for these integral capacities.
    costs = {(0, 0): 0}
    for demand, penalty, suppliers, exclusive in periods:
        start = {(a + demand[0], b + demand[1]): v for (a, b), v in costs.items()}
        costs = start
        for cap, fee, rates in suppliers:
            # Exclusive alternatives start from the same unserved demand.
            after = costs.copy() if exclusive else {}
            for (a, b), cost in (start if exclusive else costs).items():
                for x in range(min(a, cap) + 1):
                    for y in range(min(b, cap - x) + 1):
                        bill = cost + rates[0] * x + rates[1] * y
                        if x or y:
                            bill += fee
                        left = (a - x, b - y)
                        after[left] = min(after.get(left, inf), bill)
            costs = after
        for a, b in costs:
            costs[a, b] += penalty[0] * a + penalty[1] * b
    return costs[0, 0]


def mps(periods, order=None):
    rows, cols, bounds = {}, {}, {}
    for t, (demand, penalty, suppliers, exclusive) in enumerate(periods):
        sign = 1 if t % 2 else -1
        for c in range(2):
            row, stock = f"d{t}_{c}", f"b{t}_{c}"
            rows[row] = ("E", sign * demand[c])
            cols[stock] = {"obj": penalty[c], row: sign}
            if t:
                cols[f"b{t - 1}_{c}"][row] = -sign
            if t + 1 == len(periods):
                bounds[stock] = 0
        for i, (cap, fee, rates) in enumerate(suppliers):
            key = f"{t}_{i}"
            gate, setup = "g" + key, "z" + key
            rows[gate] = ("L" if sign == 1 else "G", 0)
            cols[setup] = {"obj": fee, gate: -sign * cap}
            bounds[setup] = None
            if exclusive:
                choice, link = f"pick{t}", "link" + key
                rows[choice] = ("L" if sign == 1 else "G", sign)
                rows[link] = ("L", 0)
                cols[setup][link] = 1
                cols["r" + key] = {choice: sign, link: -1}
                bounds["r" + key] = None
            for c, rate in enumerate(rates):
                cols[f"x{key}_{c}"] = {"obj": rate, gate: sign, f"d{t}_{c}": sign}
    return binary_mps("backlogs", rows, cols, bounds, order)


def panel(suite, seed, count):
    for k in range(seed, seed + count):
        periods = generate(k, suite)
        yield k, periods, optimum(periods)


if __name__ == "__main__":
    from compare_known_milp import panel_options, run_panel

    opts = panel_options(__doc__, ("single", "shared", "exclusive"), 386275)
    run_panel(opts, panel, mps, lambda periods: {"periods": len(periods)})
