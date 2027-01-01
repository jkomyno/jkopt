# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate small inventory cycles sharing fixed-cost suppliers."""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Period(NamedTuple):
    demand: int
    capacity: int
    unit: float
    setup: int
    holding: int
    supplier: int


class Case(NamedTuple):
    cycles: list[list[Period]]
    fees: list[int]
    suite: str


def generate(seed, suite):
    rng = Random(seed)
    cycles = []
    for k in range(2):
        periods = [
            Period(
                rng.randint(1, 3), rng.randint(4, 6), rng.randint(1, 20) / 4,
                rng.randint(1, 7), rng.randrange(3), (i + k) % 3,
            )
            for i in range(3 + (seed + k) % 2)
        ]
        if suite == "limited":
            periods[0] = periods[0]._replace(capacity=6)
        cycles.append(periods)
    return Case(cycles, [rng.randint(2, 13) for _ in range(3)], suite)


def plans(periods, limited):
    # Quantities are in half units. For a fixed set of switches, the
    # inventory inequalities are differences with integral right sides.
    # Enumerate every stock vector on this grid, including wraparound.
    levels = [range(p.capacity - p.demand + 1) for p in periods]
    for stock in product(*levels):
        orders = [p.demand + stock[i] - stock[i - 1] for i, p in enumerate(periods)]
        if min(orders) < 0 or (limited and orders[0] and orders[1]):
            continue
        cost = sum(
            (p.setup if x else 0) + (p.unit * x + p.holding * stock[i - 1]) / 2
            for i, (p, x) in enumerate(zip(periods, orders))
        )
        yield cost, frozenset(p.supplier for p, x in zip(periods, orders) if x)


def optimum(case):
    choices = (plans(stages, case.suite == "limited") for stages in case.cycles)
    return min(
        a + b + sum(case.fees[j] for j in left | right)
        for (a, left), (b, right) in product(*choices)
    )


def mps(case, order=None, *, exclusive=(), weight=1):
    rows = {}
    columns = {f"open{j}": {"obj": c} for j, c in enumerate(case.fees)}
    bounds = dict.fromkeys(columns)
    for k, periods in enumerate(case.cycles):
        limit = f"limit{k}"
        if case.suite == "limited":
            rows[limit] = ("L", 1)
        signs = [-1 if i % 2 == 0 else 1 for i in range(len(periods))]
        for i, p in enumerate(periods):
            key = f"{k}_{i}"
            previous = (i - 1) % len(periods)
            prev = f"bal{k}_{previous}"
            bal, cap, gate, link = ("bal" + key, "cap" + key, "gate" + key, "link" + key)
            direction = signs[i]
            rows[bal] = ("E", direction * p.demand / 2)
            rows[cap] = ("L", p.capacity / 2)
            rows[gate] = ("L", 0)
            rows[link] = ("G", 0)
            columns["s" + key] = {"obj": p.holding, bal: direction, prev: -signs[previous], cap: 1}
            columns["x" + key] = {"obj": p.unit, bal: direction, cap: 1, gate: 1, link: -1}
            columns[f"open{p.supplier}"][link] = p.capacity / 2
            setup = "y" + key
            columns[setup] = {"obj": p.setup, gate: -p.capacity / 2}
            bounds[setup] = None
            if limit in rows and i < 2:
                columns[setup][limit] = 1
    for i, group in enumerate(exclusive):
        name = f"choose{i}"
        sign = 1 if i % 2 == 0 else -1
        rows[name] = ("L" if sign == 1 else "G", sign)
        for j in group:
            columns[f"open{j}"][name] = sign
    if case.suite == "billed":
        rows["cost"] = ("E", 0)
        for terms in columns.values():
            unit = terms.pop("obj")
            terms["cost"] = -unit
            if weight != 1:
                # The bill and direct rates must recover each input in
                # exact arithmetic, including after binary64 parsing.
                direct = (1 - weight) * unit
                if Fraction(direct) + Fraction(weight) * Fraction(unit) != Fraction(unit):
                    raise ValueError("inexact split of inventory charges")
                terms["obj"] = Decimal.from_float(direct)
        columns["bill"] = {"cost": 1, "obj": Decimal.from_float(weight)}
    return binary_mps("cyclic", rows, columns, bounds, order)


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    opts = panel_options(__doc__, ("direct", "billed", "limited"), 193567)
    run_panel(opts, panel, mps, lambda case: {"suppliers": len(case.fees)})
