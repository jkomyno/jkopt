# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare fixed-charge transport with enumeration of integral shipments."""

from functools import cache
from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps


class Case(NamedTuple):
    supply: tuple[int, ...]
    demand: tuple[int, ...]
    prices: dict[tuple[int, int], tuple[int, int]]
    blocked: bool
    loose: bool = False


def generate(seed, suite):
    rng = Random(seed)
    supply = tuple(rng.randint(3, 6) for _ in range(4 + seed % 3))
    n = 3 + seed // 3 % 2
    total = sum(supply)
    demand = [total // n + int(j < total % n) for j in range(n)]
    for _ in range(n):
        i, j = rng.sample(range(n), 2)
        if demand[i] > 1 and demand[j] < total - max(supply):
            demand[i] -= 1
            demand[j] += 1
    prices = {
        (i, j): (rng.randint(1, 8 if suite == "freight" else 80), rng.randint(1, 10))
        for i in range(len(supply))
        for j in range(n)
    }
    return Case(supply, tuple(demand), prices, suite == "blocked", suite == "loose")


def optimum(case):
    # For any set of open lanes the integral margins admit an integral
    # optimal transportation plan. Enumerate every allocation by supplier.
    @cache
    def cost(i, remaining):
        if i == len(case.supply):
            return 0
        supply = case.supply[i]
        options = [range(min(q, supply) + 1) for q in remaining[:-1]]
        if case.blocked and i == 0:
            options[0] = range(1)
        best = float("inf")
        for amounts in product(*options):
            last = supply - sum(amounts)
            if not 0 <= last <= remaining[-1]:
                continue
            shipments = (*amounts, last)
            bill = 0
            for j, units in enumerate(shipments):
                if units:
                    setup, rate = case.prices[i, j]
                    bill += setup + rate * units
            rest = tuple(q - sent for q, sent in zip(remaining, shipments, strict=True))
            best = min(best, bill + cost(i + 1, rest))
        return best

    if sum(case.supply) != sum(case.demand):
        raise ValueError("unbalanced margins")
    return cost(0, case.demand)


def mps(case, order=None):
    rows = {f"s{i}": ("E", q) for i, q in enumerate(case.supply)}
    rows.update({f"d{j}": ("E", q) for j, q in enumerate(case.demand)})
    cols, bounds = {}, {}
    for (i, j), (setup, rate) in case.prices.items():
        x, y, gate = (f"{prefix}{i}_{j}" for prefix in "xyg")
        # The margins imply the smaller limit even when only total
        # supply appears in the gate and the flow has no explicit cap.
        cap = sum(case.supply) if case.loose else min(case.supply[i], case.demand[j])
        sign = 1 if (i + j) % 2 else -1
        rows[gate] = ("L" if sign == 1 else "G", 0)
        cols[x] = {"obj": setup, gate: -sign * cap}
        cols[y] = {"obj": rate, gate: sign, f"s{i}": 1, f"d{j}": 1}
        bounds[x] = None
        if not case.loose:
            bounds[y] = cap
    if case.blocked:
        rows["block"] = ("L", 0)
        cols["x0_0"]["block"] = 1
    return binary_mps("transport", rows, cols, bounds, order)


def panel(suite, seed, count):
    for k in range(seed, seed + count):
        case = generate(k, suite)
        yield k, case, optimum(case)


if __name__ == "__main__":
    from compare_known_milp import panel_options, run_panel

    opts = panel_options(__doc__, ("setup", "freight", "blocked", "loose"), 316800)
    run_panel(opts, panel, mps, lambda p: {"suppliers": len(p.supply), "buyers": len(p.demand)})
