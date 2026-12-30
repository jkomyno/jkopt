# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare fixed-charge transport with enumeration of integral shipments."""

from functools import cache
from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("setup", "freight", "blocked", "loose")
EXTENDED = ("sparse", "capped", "signed", "regional")


class Case(NamedTuple):
    supply: tuple[int, ...]
    demand: tuple[int, ...]
    prices: dict[tuple[int, int], tuple[int, int]]
    blocked: bool
    loose: bool = False
    limits: dict[tuple[int, int], int] | None = None

    # The integer oracle works in original units. The writer applies
    # these factors to the quantities and unit tariffs respectively.
    flow_unit: float = 1
    price_unit: float = 1

    def cap(self, i, j):
        if (i, j) not in self.prices or (self.blocked and (i, j) == (0, 0)):
            return 0
        available = min(self.supply[i], self.demand[j])
        return available if not self.limits else self.limits.get((i, j), available)


def extended(seed, suite):
    # Plant a shipment only to establish feasible margins. Generate
    # prices afterward and enumerate the optimum independently.
    rng = Random(seed)
    many = suite == "regional"
    buyers = 3 if many else 3 + seed % 2
    suppliers = rng.randint(10, 14) if many else rng.randint(6, 9)
    supply = tuple(rng.randint(1, 3 if many else 5) for _ in range(suppliers))
    demand = [0] * buyers
    shipments = {}
    for i, available in enumerate(supply):
        for k in range(available):
            j = i % buyers if not k else rng.randrange(buyers)
            demand[j] += 1
            shipments[i, j] = shipments.get((i, j), 0) + 1
    prices = {}
    limits = {}
    for i, total in enumerate(supply):
        for j, need in enumerate(demand):
            units = shipments.get((i, j), 0)
            if not units and suite == "sparse" and rng.randrange(3):
                continue
            if suite == "capped":
                limits[i, j] = rng.randint(max(1, units), min(total, need))
            setup = rng.randint(0, 40 if many else 24)
            rate = rng.randint(-8 if suite == "signed" else 0, 14)
            prices[i, j] = setup, rate
    return Case(supply, tuple(demand), prices, False, many, limits or None)


def scaled(case, seed):
    """Change shipment and currency units without changing the open lanes.

    Scaling the flow, capacity and every margin by a common factor is
    reversible for continuous shipments. Multiply the setup charges by
    the same factor. A second factor scales the whole invoice.
    """
    rng = Random(seed)
    multiple = rng.randrange(17, 128, 2)
    volume = rng.choice([multiple, multiple / 8, multiple / 32, 1 / 16])
    unit = 1 / (1 << rng.randint(1, 6))
    return case._replace(flow_unit=volume, price_unit=unit)


def generate(seed, suite):
    if suite in EXTENDED:
        return extended(seed, suite)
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
    caps = [
        [case.cap(i, j) for j in range(len(case.demand))]
        for i in range(len(case.supply))
    ]

    @cache
    def cost(i, remaining):
        if i == len(case.supply):
            return 0
        supply = case.supply[i]
        options = [range(min(q, caps[i][j]) + 1) for j, q in enumerate(remaining[:-1])]
        best = float("inf")
        for amounts in product(*options):
            last = supply - sum(amounts)
            if not 0 <= last <= min(remaining[-1], caps[i][-1]):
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
    return cost(0, case.demand) * case.flow_unit * case.price_unit


def mps(case, order=None):
    volume = case.flow_unit
    rows = {f"s{i}": ("E", q * volume) for i, q in enumerate(case.supply)}
    rows.update({f"d{j}": ("E", q * volume) for j, q in enumerate(case.demand)})
    cols, bounds = {}, {}
    for (i, j), (setup, rate) in case.prices.items():
        x, y, gate = (f"{prefix}{i}_{j}" for prefix in "xyg")
        # The margins imply the smaller limit even when only total
        # supply appears in the gate and the flow has no explicit cap.
        cap = sum(case.supply) if case.loose else min(case.supply[i], case.demand[j])
        if case.limits:
            cap = case.limits.get((i, j), cap)
        cap *= volume
        setup *= volume * case.price_unit
        rate *= case.price_unit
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


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    opts = panel_options(__doc__, (*SUITES, *EXTENDED), 316800)
    run_panel(
        opts,
        panel,
        mps,
        lambda p: {"suppliers": len(p.supply), "buyers": len(p.demand)},
    )
