"""Inventory allocation across large orders and shared vehicle visits."""

from random import Random

import numpy as np
from check_shared_vehicles import Date, Schedule, Truck, by_class, mps as mps

SUITES = ("shared", "sparse", "weighted", "surplus", "long")
EXTENDED = {"spread": 6, "week": 7, "early": 8, "busy": 8}


def generate(seed, suite):
    rng = Random(57319 * (*SUITES, *EXTENDED).index(suite) + seed)
    n = {"weighted": 4, "sparse": 5, "spread": 4}.get(suite, 3)
    count = {"long": 5, "surplus": 4, **EXTENDED}.get(suite, 3)
    sizes = rng.choice(((1, 2), (2, 3), (3, 5), (1, 1)))
    calendar = []
    # Vary when the last orders arrive. With sparse late orders a
    # visit can still earn savings on an earlier backlog.
    busy = suite in ("spread", "week", "busy")
    limits = (73, 110) if busy else (32, 54)
    remaining = [rng.randint(*limits) for _ in range(2 * n)]
    for t in range(count):
        q = tuple(min(rng.randint(0 if suite == "sparse" else 3, 22), a) for a in remaining)
        remaining = [a - x for a, x in zip(remaining, q, strict=True)]
        penalty = tuple(rng.randint(1, 50) for _ in q)
        calendar.append((q, penalty))
    wanted = tuple(map(sum, zip(*(by_class(q, n) for q, _ in calendar), strict=True)))
    stock = tuple(q + 2 if suite == "surplus" else rng.randint(q // 2, q) for q in wanted)
    room = max(q * s for q, s in zip(stock, sizes, strict=True))
    days = []
    rates = (159, 1480) if busy else (60, 800)
    for t, (q, penalty) in enumerate(calendar):
        fee = tuple(rng.randint(*rates) for _ in range(n))
        discount = tuple(rng.randint(f // 4, f - 1) for f in fee)
        prices = (
            Truck(room + rng.randrange(23), discount),
            Truck(room + rng.randrange(19), fee),
            Truck(room + rng.randrange(19), fee),
        )
        days.append(Date(q, penalty, stock if t == 0 else (0, 0), prices))
    return Schedule(n, sizes, days, False)


def optimum(data):
    """Enumerate visit dates and split the opening inventory exactly.

    Each regular vehicle can carry either class's entire stock. At a
    fixed assignment of discount vehicles one regular per class always
    suffices. For each customer, try all subsets of service dates. Each
    order is best served at its first available date. Price q units by
    taking the q largest savings, allowing unused stock. All quantities
    are integral at an optimum of this continuous allocation problem
    since demand and inventory are integral and no volume limit binds.
    """
    n, sizes, days, _ = data
    room = max(q * s for q, s in zip(days[0].supply, sizes, strict=True))
    for t, d in enumerate(days):
        cheap, regular, other = d.trucks
        if (
            (t and any(d.supply))
            or len(d.demand) != 2 * n
            or min(d.penalty) < 0
            or min(truck.capacity for truck in d.trucks) < room
            or regular.fees != other.fees
            or any(a > b for a, b in zip(cheap.fees, regular.fees, strict=True))
        ):
            raise ValueError("outside the opening inventory family")
    full = (1 << len(days)) - 1
    best = []
    for k in range(2):
        stock = days[0].supply[k]
        totals = np.zeros((full + 1, stock + 1), dtype=np.int64)
        masks = np.arange(full + 1)
        for j in range(n):
            col = k * n + j
            profit = np.zeros_like(totals)
            saved = [sum(d.penalty[col] for d in days[t:]) for t in range(len(days))]
            for visits in range(1, full + 1):
                savings = []
                later = 0
                price = np.zeros(full + 1, dtype=np.int64)
                for t in reversed(range(len(days))):
                    day = days[t]
                    if visits & (1 << t):
                        later = saved[t]
                        cheap, regular, _ = day.trucks
                        price += np.where(masks & (1 << t), cheap.fees[j], regular.fees[j])
                    savings += [later] * day.demand[col]
                earned = np.zeros(stock + 1, dtype=np.int64)
                available = sorted(savings, reverse=True)[:stock]
                earned[1:len(available) + 1] = np.cumsum(available)
                earned[len(available) + 1:] = earned[len(available)]
                np.maximum(profit, earned - price[:, None], out=profit)
            total = np.zeros_like(totals)
            for q in range(stock + 1):
                after = totals[:, :stock + 1 - q] + profit[:, q:q + 1]
                np.maximum(total[:, q:], after, out=total[:, q:])
            totals = total
        best.append(totals[:, -1])
    cost = sum(
        q * sum(d.penalty[j] for d in days[t:])
        for t, day in enumerate(days)
        for j, q in enumerate(day.demand)
    )
    # Reversing the mask axis assigns each discount vehicle to the
    # complementary class, independently on every date.
    return cost - int((best[0] + best[1][::-1]).max())
