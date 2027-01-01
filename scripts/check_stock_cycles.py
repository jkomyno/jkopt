# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Inventory cycles with independent purchase, stock and shared fee decisions."""

from math import inf
from random import Random
from typing import NamedTuple

import check_cyclic_inventory as small
from check_cyclic_inventory import Case, Period

SUITES = (
    "direct", "limited", "billed", "rivals", "stores", "paired", "weekly",
    "spare", "mixed", "offset",
)
EXCLUSIVE = ("either", "overlap", "rotated")
SIGNED = ("rebates", "credits", "tariffs")
SPLIT = {"billing": "billed", "ceilings": "stores", "suppliers": "overlap"}


class Schedule(NamedTuple):
    model: Case
    exclusive: tuple[tuple[int, ...], ...] = ()
    weight: float = 1


def constrained(seed, suite):
    """Supplier zero can serve every third period, even if all others close."""
    rng = Random(seed + 317 * EXCLUSIVE.index(suite))
    fees = [rng.randint(2, 14) for _ in range(6)]
    cycles = []
    for _ in range(rng.randint(2, 4)):
        periods = [
            Period(
                rng.randint(1, 3), rng.randint(9, 12), rng.randint(1, 40) / 8,
                rng.randint(1, 6), rng.randrange(4),
                rng.randint(1, 5) if i % 3 else 0,
            )
            for i in range(3 * rng.randint(2, 4))
        ]
        cycles.append(periods)
        if suite == "rotated":
            k = rng.randint(1, len(periods) - 1)
            cycles.append(periods[k:] + periods[:k])
    if suite == "either":
        groups = ((1, 2), (3, 4))
    else:
        groups = ((1, 2, 3), (3, 4, 5))
    return Schedule(Case(cycles, fees, "billed" if suite == "overlap" else "direct"), groups)


def incentives(seed, suite):
    """Bounded orders can earn rebates and bounded stocks can earn credits."""
    rng = Random(seed + 571 * SIGNED.index(suite))
    if suite == "tariffs":
        schedule = constrained(seed, "rotated")
    else:
        schedule = Schedule(small.generate(seed, "direct"))

    # Apply different rates even to suppliers serving the same cycle.
    # Retain the original demands, capacities and all activation costs.
    for cycle in schedule.model.cycles:
        for i, p in enumerate(cycle):
            unit, holding = p.unit, p.holding
            if suite != "credits" and i % 2 == 0:
                unit = -rng.randint(1, 80) / 8
            if suite != "rebates" and i % 3 != 0:
                holding = -rng.randint(1, 8)
            cycle[i] = p._replace(unit=unit, holding=holding)
    return schedule


def generate(seed, suite):
    if suite in SPLIT:
        schedule = generate(seed, SPLIT[suite])
        rng = Random(seed + 401)
        # A leading change and one low bit make the product with an
        # odd rate wider than a double. Both parts fit in 60 bits.
        change = rng.choice((-1, 1)) * 2.0 ** -rng.randint(12, 21)
        return schedule._replace(weight=1 + change + 2.0**-52)
    if suite in SIGNED:
        return incentives(seed, suite)
    if suite in EXCLUSIVE:
        return constrained(seed, suite)
    if suite in ("direct", "limited", "billed"):
        return Schedule(small.generate(seed, suite))

    rng = Random(seed + 419 * SUITES.index(suite))
    count = 1 if suite == "spare" else rng.randrange(3, 7)
    fees = [rng.randint(2, 31) for _ in range(count)]
    cycles = []
    for _ in range(rng.randint(2, 5)):
        periods = []
        for t in range(rng.randrange(4, 11)):
            demand = rng.randint(1, 3)
            capacity = rng.randint(demand + (1 if suite == "stores" else 3), 12)
            price = rng.randint(1, 60) / 8
            holding = rng.randint(0, 3) if suite != "weekly" else 0
            j = t % count if suite == "rivals" else rng.randrange(count)
            periods.append(Period(demand, capacity, price, rng.randint(0, 10), holding, j))
        if suite in ("weekly", "mixed"):
            periods *= rng.randint(2, 5)
        cycles.append(periods)
        if suite in ("paired", "offset", "mixed"):
            k = rng.randrange(len(periods))
            other = periods[k:] + periods[:k]
            if suite == "offset":
                other[-1] = other[-1]._replace(unit=other[-1].unit + 1 / 8)
            cycles.append(other)
    kind = "billed" if suite in ("mixed", "stores", "offset") else "direct"
    return Schedule(Case(cycles, fees, kind))


def prices(periods):
    """Enumerate all half-unit stocks and purchase volumes, retaining supplier sets."""
    # With all switches fixed, each row bounds a stock or a difference
    # of stocks in half units. These integral bounds give integral vertices.
    # All charges have at most four fractional bits in this construction.
    best = {}
    last = periods[-1]
    for first in range(last.capacity - last.demand + 1):
        layer = {(first, 0): 0}
        for p in periods:
            after = {}
            for (s, opened), value in layer.items():
                for amount in range(max(0, p.demand - s), p.capacity - s + 1):
                    end = s + amount - p.demand
                    key = (end, opened | ((1 << p.supplier) if amount else 0))
                    cost = value + (p.unit * amount + p.holding * s) / 2
                    if amount:
                        cost += p.setup
                    if cost < after.get(key, inf):
                        after[key] = cost
            layer = after
        for (end, mask), cost in layer.items():
            if end == first:
                best[mask] = min(best.get(mask, inf), cost)
    return best


def optimum(schedule):
    case, exclusive = schedule.model, schedule.exclusive
    if case.suite == "limited":
        # This small family limits purchases within a cycle.
        return small.optimum(case)
    costs = {0: 0}
    for periods in case.cycles:
        choices = prices(periods)
        joined = {}
        for head, a in costs.items():
            for tail, b in choices.items():
                both = head | tail
                joined[both] = min(joined.get(both, inf), a + b)
        costs = joined
    groups = [sum(1 << j for j in group) for group in exclusive]
    return min(
        value + sum(fee for j, fee in enumerate(case.fees) if mask >> j & 1)
        for mask, value in costs.items()
        if all((mask & g).bit_count() <= 1 for g in groups)
    )


def mps(schedule, order=None):
    return small.mps(
        schedule.model, order, exclusive=schedule.exclusive, weight=schedule.weight
    )
