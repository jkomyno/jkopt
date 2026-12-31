"""Independent inventory enumeration for a shared production line.

For fixed binary setups the remaining quantities form a network with
integral capacities, so at least one optimum is integral. Keep the
minimum cost of each inventory vector. Within a date process one item
at a time, carrying used capacity as a separate axis. No price estimates
or assumptions about the order of setups enter this calculation.
"""

from functools import lru_cache
from random import Random

import numpy as np

from check_shared_lots import Plan, Stage, mps as mps

SUITES = ("steady", "changing", "advance", "rebates", "large", "crowded")
INF = 1 << 50


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown line balance case {suite}")
    rng = Random(seed)
    n = rng.randint(7, 12)
    m, scale, stock = {
        "large": (2, 5, 40),
        "crowded": (4, 1, 6),
    }.get(suite, (3, 1, 12))
    products = []
    capacity = [rng.randint(1, 12 * scale) for _ in range(n)]
    for _ in range(m):
        demand = [rng.randrange(8 * scale + 1) for _ in range(n)]
        demand[-1] += 1
        fee = rng.randint(9, 72) * scale
        time = rng.randint(0, 3 * scale)
        unit = rng.randrange(4)
        hold = rng.randint(1, 5)
        path = []
        prior = 0
        for t, d in enumerate(demand):
            if suite in ("advance", "changing", "rebates"):
                fee = rng.randrange(64)
                time = rng.randrange(4)
                unit = rng.randrange(9 if suite == "rebates" else 3)
                hold = rng.randrange(4) if suite == "rebates" else rng.randint(2, 5)
            # Shift some orders to make a feasible schedule. Only use
            # its loads to set capacities. Prices determine the optimum.
            carry = 0
            if t + 1 < n and suite == "advance":
                carry = rng.randint(0, min(demand[t + 1], 4))
            made = d + carry - prior
            capacity[t] += made + (time if made else 0)
            limit = max(made, d) + rng.randint(4 * scale, 10 * scale)
            path.append(Stage(d, limit, stock + rng.randrange(3), fee, unit, hold, time))
            prior = carry
        products.append(path)
    return Plan(
        tuple(zip(*products, strict=True)), tuple(max(k, 1) for k in capacity), bool(seed % 2)
    )


def supply(costs, axis, stage, capacity, width):
    """Shift the old inventory and used capacity by each legal order."""
    shape = list(costs.shape)
    shape[0] = capacity + 1
    shape[axis] = width
    best = np.full(shape, INF, dtype=np.int64)
    old = np.moveaxis(costs, axis, 1)
    new = np.moveaxis(best, axis, 1)
    for q in range(min(stage.limit, max(0, capacity - stage.time)) + 1):
        used = q + (stage.time if q else 0)
        charge = q * stage.unit + (stage.setup if q else 0)
        shift = q - stage.demand
        start = max(0, -shift)
        stop = min(old.shape[1], width - shift)
        if stop <= start:
            continue
        take = min(len(old), capacity + 1 - used)
        out = new[used : used + take, start + shift : stop + shift]
        np.minimum(out, old[:take, start:stop] + charge, out=out)
    return best


@lru_cache(maxsize=256)
def optimum(plan):
    m = len(plan.stages[0])
    costs = np.zeros((1,) * m, dtype=np.int64)
    for t, (items, capacity) in enumerate(zip(plan.stages, plan.capacity, strict=True)):
        line = costs[None]
        for j, stage in enumerate(items):
            # All charges are nonnegative, so there is no need to keep
            # unused stock after the last order is delivered.
            width = 1 if t + 1 == len(plan.stages) else 1 + stage.stock
            line = supply(line, j + 1, stage, capacity, width)
        costs = line.min(axis=0)
        for j, stage in enumerate(items):
            shape = [1] * m
            shape[j] = costs.shape[j]
            costs += stage.holding * np.arange(costs.shape[j]).reshape(shape)
    value = int(costs.item())
    if value >= INF:
        raise ValueError("no feasible production schedule")
    return value
