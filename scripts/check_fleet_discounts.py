"""Paid deliveries with one scarce discount truck and two regular trucks."""

from math import lcm
from random import Random

import numpy as np
from check_shared_vehicles import Date, Schedule, Truck, by_class, mps as mps

SUITES = ("shared", "reduced", "market", "unequal", "late", "sparse")


def generate(seed, suite):
    rng = Random(seed + SUITES.index(suite) * 317741)
    count = {"market": 7, "late": 4, "sparse": 6}.get(suite, 5)
    sizes = {"unequal": (2, 3), "late": (1, 2)}.get(suite, (1, 1))
    dates = 4 if suite in ("late", "sparse") else 3
    demands = []
    for t in range(dates):
        low, high = (0, 7) if suite == "sparse" else (1, 8)
        if suite == "late" and t < 2:
            high = 4
        demands.append(tuple(rng.randint(low, high) for _ in range(2 * count)))
    stock = tuple(map(sum, zip(*(by_class(d, count) for d in demands), strict=True)))
    space = max(q * w for q, w in zip(stock, sizes, strict=True))
    days = []
    for t, demand in enumerate(demands):
        penalty = tuple(rng.randint(1, 36) for _ in demand)
        fee = tuple(rng.randint(45, 223) for _ in range(count))
        cheap = tuple(rng.randint(1, f // 2) for f in fee)
        cap = rng.randint(2, 6)
        if suite in ("sparse", "unequal", "late"):
            cap = rng.randint(1, 2)
        elif suite == "reduced":
            cap = rng.randint(1, 3)
        vehicles = (
            Truck(cap * lcm(*sizes), cheap),
            Truck(space + rng.randrange(3), fee),
            Truck(space + rng.randrange(3), fee),
        )
        days.append(Date(demand, penalty, stock if t == 0 else (0, 0), vehicles))
    return Schedule(count, sizes, days, False)


def optimum(data):
    """Enumerate all uses of each scarce truck in product units.

    Each class has enough opening stock and a dedicated regular truck
    able to carry it all. A regular visit can clear every order due,
    since delaying it only incurs further penalties. With visits and
    vehicle classes fixed, capacities are integral in product units.
    """
    n, sizes, days, _ = data
    if len(sizes) != 2 or not days or min(sizes) <= 0:
        raise ValueError("two cargo sizes and a nonempty calendar required")
    due = tuple(map(sum, zip(*(by_class(d.demand, n) for d in days), strict=True)))
    room = max(q * s for q, s in zip(due, sizes, strict=True))
    for t, d in enumerate(days):
        cheap, first, second = d.trucks
        if (
            len(d.demand) != 2 * n
            or min(d.penalty + d.demand + d.supply + cheap.fees + first.fees) < 0
            or (not t and any(q > a for q, a in zip(due, d.supply, strict=True)))
            or min(first.capacity, second.capacity) < room
            or first.fees != second.fees
            or cheap.capacity < 0
            or any(cheap.capacity % s for s in sizes)
        ):
            raise ValueError("outside the discount capacity family")
    # Nothing costs more at an optimum than leaving every order
    # unfilled. Invalid schedules stay above that bound.
    limit = 1 + sum(sum(d.penalty) * max(due) for d in days)
    scores = []
    for k, size in enumerate(sizes):
        # Enumerate upper limits by date. A customer may leave room
        # unused. Choosing zero on every date is always feasible.
        shape = tuple(d.trucks[0].capacity // size + 1 for d in days)
        loads = np.indices(shape, sparse=True)
        total = np.zeros(shape, dtype=np.int64)
        masks = np.arange(1 << len(days))
        visits = masks.reshape((-1,) + (1,) * len(days))
        for j in range(n):
            col = k * n + j
            # Try every subset of regular dates for each quantity
            # vector on the cheap trucks. A regular visit on a date
            # already using a cheap truck is unnecessary.
            bill = 0
            left = 0
            for t, day in enumerate(days):
                available = left + day.demand[col]
                regular = (visits & (1 << t)) != 0
                q = loads[t]
                left = np.where(regular, 0, available - q)
                invalid = (q > available) | (regular & (q > 0))
                fee = np.where(regular, day.trucks[1].fees[j], (q > 0) * day.trucks[0].fees[j])
                bill = np.where(invalid, limit, bill + fee + left * day.penalty[col])
            cost = bill.min(axis=0)
            # Split the available cheap capacity between this
            # customer and all the earlier ones.
            after = np.full(shape, limit, dtype=np.int64)
            for split in np.ndindex(shape):
                earlier = tuple(slice(0, d - q) for d, q in zip(shape, split, strict=True))
                target = tuple(slice(q, None) for q in split)
                np.minimum(after[target], total[earlier] + cost[split], out=after[target])
            total = after
        scores.append(total[tuple(np.where(masks & (1 << t), -1, 0) for t in range(len(days)))])
    # Reversing the second table complements the allowed dates.
    return int(np.min(scores[0] + scores[1][::-1]))
