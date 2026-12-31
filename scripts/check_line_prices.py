"""Produce larger competing production paths with checked exact optima.

Each item is solved independently by enumerating inventory transitions
with a common vector of capacity prices. Choose the shared capacities
afterwards so at least one such plan fits and every priced period is
full. Neither the prices nor the plan are included in the solver input.
"""

from fractions import Fraction
from random import Random
from typing import NamedTuple

import check_shared_lots as lots

SUITES = ("scarce", "finite", "ties")


class Example(NamedTuple):
    plan: lots.Plan
    prices: tuple[int | Fraction, ...]


def priced(stages, prices):
    """Minimum charged cost and line usage by period for a single item."""
    frontier = {0: (0, ())}
    for s, price in zip(stages, prices, strict=True):
        best = {}
        for start, (cost, loads) in frontier.items():
            for made in range(s.limit + 1):
                end = start + made - s.demand
                if not 0 <= end <= s.stock:
                    continue
                load = made + (s.time if made else 0)
                change = price * load + s.unit * made + s.holding * end
                value = cost + change + (s.setup if made else 0)
                if end not in best or value < best[end][0]:
                    best[end] = (value, loads + (load,))
        frontier = best
    return frontier[0]


def joint(stages, prices):
    cost = 0
    used = [0] * len(stages)
    for path in zip(*stages, strict=True):
        fee, loads = priced(path, prices)
        cost += fee
        for t, load in enumerate(loads):
            used[t] += load
    return cost, used


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown line pricing family {suite}")
    rng = Random(seed)
    n = rng.randint(6, 12)
    m = rng.randint(4, 9)
    prices = tuple(rng.choice((0, 0, 1, 2, 4)) for _ in range(n))
    paths = []
    for _ in range(m):
        demand = [rng.randint(0, 6) for _ in range(n)]
        demand[-1] += 1
        total = sum(demand)
        path = []
        for d in demand:
            limit = d + rng.randint(1, 5) if suite == "finite" else total
            stock = rng.randint(2, 8) if suite == "finite" else total
            if suite == "ties":
                setup = rng.choice((4, 8, 12))
                time = 2
                unit = 0
                hold = 1
            else:
                setup = rng.randrange(26)
                time = rng.randrange(4)
                unit = rng.randrange(6)
                hold = rng.randint(1, 4)
            path.append(lots.Stage(d, limit, stock, setup, unit, hold, time))
        paths.append(path)
    stages = tuple(zip(*paths, strict=True))
    _, used = joint(stages, prices)
    capacity = tuple(
        v if p else v + rng.randint(1, 8) for v, p in zip(used, prices, strict=True)
    )
    return Example(lots.Plan(stages, capacity, bool(seed % 2)), prices)


def optimum(example):
    plan, prices = example
    fee, used = joint(plan.stages, prices)
    for qty, limit, price in zip(used, plan.capacity, prices, strict=True):
        if price < 0 or qty > limit or price * (limit - qty):
            raise ValueError("the item optima do not certify these capacities")
        fee -= price * limit
    return fee


def mps(example, order=None):
    return lots.mps(example.plan, order)
