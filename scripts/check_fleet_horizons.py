# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate whole joint inventories on longer shared vehicle calendars."""

from fractions import Fraction
from math import lcm, prod
from random import Random

import numpy as np
from check_shared_vehicles import Date, Schedule, Truck, by_pool, loads, mps
from compare_known_milp import panel_options, run_panel, seeded_panel


def exact(data):
    """Minimum bill over both cargo classes, one load at a time.

    An axis tracks unserved units of each product for each customer.
    Shifting the whole table by a fixed load tries it from every
    admissible state. Stock is cumulative, so a single test per day
    rules out shipping from future supply. The generator bounds all
    demands and prices well below the int64 sentinel.
    """
    n, sizes, days, _ = data
    count = len(days[0].demand)
    best = np.zeros([1] * count, dtype=np.int64)
    pools = len(days[0].supply)
    left = [0] * pools
    for demand, penalty, supply, trucks in days:
        for i, q in enumerate(by_pool(demand, n, pools)):
            left[i] += supply[i] - q
        shape = tuple(q + d for q, d in zip(best.shape, demand))
        if prod(shape) > 4_000_000:
            raise ValueError(shape)
        # Keep paid stops and exclusive vehicle choices explicit.
        table = np.full(shape, 1 << 50, dtype=np.int64)
        table[tuple(slice(q, None) for q in demand)] = best
        for truck in trucks:
            after = table.copy()
            for load, pay in loads(truck, n, sizes, count):
                if any(v >= m for v, m in zip(load, shape)):
                    continue
                dest = after[tuple(slice(m - v) for v, m in zip(load, shape))]
                origin = table[tuple(slice(v, None) for v in load)]
                np.minimum(dest, origin + pay, out=dest)
            table = after
        positions = np.ogrid[tuple(slice(m) for m in shape)]
        for k, levels in enumerate(by_pool(positions, n, pools)):
            np.copyto(table, 1 << 50, where=levels + left[k] < 0)
        delay = sum(q * h for q, h in zip(positions, penalty))
        best = table + delay
    return int(best.min())


# Limit each of the six order axes to twelve states while varying
# the space left after each shipment and the price of waiting.
COMPETITION = ("heavy", "scarce", "equal")
SUITES = ("rolling", "changes", "partial", "bundles", *COMPETITION)


def competition(rng, suite):
    n = 3
    sizes = (1, 1) if suite == "equal" else (1, 2)
    caps = (2, 2) if suite == "scarce" else (2, 4)
    remaining = [11] * (2 * n)
    days = []
    for _ in range(6):
        demand = tuple(min(q, rng.randint(0, 3)) for q in remaining)
        remaining = [q - d for q, d in zip(remaining, demand, strict=True)]
        penalty = tuple(rng.randint(2, 35) for _ in demand)
        supply = (rng.randint(1, 6), rng.randint(1, 6))
        trucks = tuple(
            Truck(q, tuple(rng.randint(1, 65) for _ in range(n))) for q in caps
        )
        days.append(Date(demand, penalty, supply, trucks))
    return Schedule(n, sizes, days, False)


# Vary the number of vehicles independently of the size of each
# order book. The joint inventory fits even with up to 16 vehicles.
LONG = ("week", "split", "mixed", "dense")
SCALED = (*LONG, "heavy", "equal")


def scaled(data, seed):
    """Rescale all flows and stop prices by the same positive factor.

    Multiplying every continuous variable by this factor maps feasible
    schedules in both directions. All binary decisions stay unchanged.
    """
    factor = Random(seed).randrange(11, 83)
    days = []
    for day in data.days:
        trucks = tuple(
            Truck(factor * t.capacity, tuple(factor * x for x in t.fees))
            for t in day.trucks
        )
        demand = tuple(factor * x for x in day.demand)
        supply = tuple(factor * x for x in day.supply)
        days.append(Date(demand, day.penalty, supply, trucks))
    return data._replace(days=days), factor


def long_calendar(rng, suite):
    n = {"week": 4, "split": 3, "dense": 5, "mixed": 3}[suite]
    goods = 3 if suite == "mixed" else 2
    periods = 5 if suite == "dense" else rng.randint(7, 8)
    sizes = (2, 3) if suite == "split" else rng.choice(((1, 1), (1, 2)))
    units = 3 if suite == "week" else 2
    calendar = [[0] * (goods * n) for _ in range(periods)]
    for j in range(goods * n):
        for _ in range(units):
            calendar[rng.randrange(periods)][j] += 1
    days = []
    for demand in calendar:
        penalty = tuple(rng.randint(1, 15) for _ in demand)
        supply = (rng.randint(0, 5), rng.randint(0, 5))
        caps = (2, 4)
        if suite == "dense":
            caps = (2, 4, 2)
        elif suite == "split":
            caps = (rng.randint(2, 5), rng.randint(1, 3))
        trucks = tuple(
            Truck(q, tuple(rng.randint(3, 27) for _ in range(n))) for q in caps
        )
        days.append(Date(tuple(demand), penalty, supply, trucks))
    return Schedule(n, sizes, days, suite == "mixed")


BUSY = ("short", "both", "wide", "restocks", "market", "twins", "peak", "fees")
POOLS = ("separate", "later", "thin", "fractions", "four", "weights", "restock")


def inventory(rng, suite):
    """Give compatible products different stocks, sometimes arriving late."""
    n = 2
    periods = 4 if suite == "later" else 3
    count = 4 if suite == "four" else 3
    sizes = {
        "fractions": (2, 3),
        "thin": (1, 2),
        "four": (1, 2),
        "weights": (1, 2, 3),
        "restock": (2, 3, 1),
    }.get(suite, (1, 1))
    calendar = [[0] * (count * n) for _ in range(periods)]
    stocks = [[0] * count for _ in range(periods)]
    for j in range(count * n):
        units = rng.randint(1, 2 if max(sizes) > 1 else 4)
        for _ in range(units):
            calendar[rng.randrange(periods)][j] += 1
        for _ in range(rng.randint(int(suite != "thin"), units)):
            date = rng.randrange(periods) if suite in ("later", "restock") else 0
            stocks[date][j // n] += 1
    days = []
    for orders, arrivals in zip(calendar, stocks, strict=True):
        penalty = tuple(rng.randint(2, 39) for _ in orders)
        fee = tuple(rng.randint(6, 40) for _ in range(n))
        discount = tuple(rng.randint(1, v - 1) for v in fee)
        truck = Truck(rng.randint(2, 5), fee)
        cheap = Truck(rng.randint(1, truck.capacity), discount)
        trucks = (cheap, truck) if suite == "thin" else (cheap, truck, truck)
        days.append(Date(tuple(orders), penalty, tuple(arrivals), trucks))
    return Schedule(n, sizes, days, False)


def busy(rng, suite):
    """Four to six customers share scarce space on three or four dates."""
    n = {"market": 5, "twins": 6}.get(suite, 4)
    periods = 3 if suite in ("short", "both", "twins", "peak") else 4
    active = {"both": n, "market": 3, "fees": 3}.get(suite, 2)
    span = {4: (8, 10), 5: (5, 6), 6: (3, 4)}[n]
    if suite == "peak":
        span = (10, 12)
    # One busy class keeps many orders open. The lighter one still
    # competes to use each truck, but keeps full enumeration tractable.
    demand = [[0] * (2 * n) for _ in range(periods)]
    for j in range(2 * n):
        units = rng.randint(*span) if j < n else int(j < n + active)
        for _ in range(units):
            demand[rng.randrange(periods)][j] += 1
    stocks = (rng.randint(11, 26), rng.randint(2, 5))
    supplies = [stocks] + [(0, 0)] * (periods - 1)
    if suite == "restocks":
        now = tuple(rng.randint(1, count) for count in stocks)
        supplies[0] = now
        supplies[-2] = tuple(a - b for a, b in zip(stocks, now, strict=True))
    days = []
    for orders, arrivals in zip(demand, supplies, strict=True):
        penalty = tuple(rng.randint(1, 21) for _ in orders)
        fee = tuple(rng.randint(5, 35) for _ in range(n))
        discount = tuple(rng.randint(1, v - 1) for v in fee)
        truck = Truck(rng.randint(2, 3), fee)
        cheap = Truck(rng.randint(1, truck.capacity), discount)
        last = Truck(truck.capacity, discount) if suite == "fees" else truck
        days.append(Date(tuple(orders), penalty, arrivals, (cheap, truck, last)))
    return Schedule(n, (1, 1), days, False)


def generate(seed, suite):
    rng = Random(seed)
    if suite in BUSY:
        return busy(rng, suite)
    if suite in POOLS:
        return inventory(rng, suite)
    if suite in LONG:
        return long_calendar(rng, suite)
    if suite in COMPETITION:
        return competition(rng, suite)
    n = {"rolling": 3, "changes": 4, "partial": 2, "bundles": 2}[suite]
    goods = 3 if suite == "bundles" else 2
    periods = 4 if suite == "changes" else rng.randint(4, 6)
    sizes = (2, 3) if suite == "partial" else rng.choice(((1, 2), (2, 1), (1, 1)))
    remaining = [10] * (n * goods)
    days = []
    for _ in range(periods):
        demand = tuple(
            min(q, rng.randint(0, 3 if suite == "rolling" else 1)) for q in remaining
        )
        remaining = [q - a for q, a in zip(remaining, demand, strict=True)]
        penalty = tuple(rng.randint(1, 34) for _ in remaining)
        supply = (rng.randint(0, 5), rng.randint(0, 4))
        caps = (
            (rng.randint(1, 4), rng.randint(2, 5))
            if suite == "partial"
            else tuple(
                lcm(*sizes) * rng.randint(1, 2)
                for _ in range(3 if suite == "changes" else 2)
            )
        )
        trucks = tuple(
            Truck(q, tuple(rng.randint(2, 44) for _ in range(n))) for q in caps
        )
        days.append(Date(demand, penalty, supply, trucks))
    return Schedule(n, sizes, days, suite == "bundles")


def optimum(data):
    n, sizes, days, copies = data
    if len(sizes) == 2 and all(t.capacity % s == 0 for d in days for t in d.trucks for s in sizes):
        return exact(data)
    # Enumerate volume if the same truck can carry different unit
    # sizes or a fraction of an item. Keep all prices integral.
    common = lcm(*sizes)
    days_scaled = []
    for day in days:
        weights = [sizes[(i // n) % len(sizes)] for i in range(len(day.demand))]
        demand = tuple(q * w for q, w in zip(day.demand, weights, strict=True))
        penalty = tuple(
            b * (common // w) for b, w in zip(day.penalty, weights, strict=True)
        )
        supply = tuple(q * sizes[i % len(sizes)] for i, q in enumerate(day.supply))
        trucks = tuple(
            Truck(t.capacity, tuple(c * common for c in t.fees)) for t in day.trucks
        )
        days_scaled.append(Date(demand, penalty, supply, trucks))
    return Fraction(exact(Schedule(n, (1, 1), days_scaled, copies)), common)


if __name__ == "__main__":
    opts = panel_options("Longer vehicle calendars", (*SUITES, *LONG), 630851)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda model: {"days": len(model.days)},
    )
