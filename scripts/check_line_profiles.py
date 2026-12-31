"""Generate independent price certificates for competing production paths.

A long horizon, a crowded line or uneven prices can change which
production plans tie. The capacities below follow from the independent
optima at known nonnegative prices. Only the resulting model reaches
the solver. The reference checks the line loads again before scoring.
"""

from random import Random

import check_line_prices as priced
import check_shared_lots as lots

SUITES = ("horizon", "crowded", "isolated", "tiered", "bursts")


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown line profile {suite}")
    rng = Random(seed)
    if suite == "horizon":
        n, m = rng.randint(14, 23), rng.randint(3, 7)
    elif suite == "crowded":
        n, m = rng.randint(5, 11), rng.randint(8, 16)
    else:
        n, m = rng.randint(7, 16), rng.randint(3, 10)
    if suite == "isolated":
        active = rng.sample(range(n), rng.randint(1, 2))
        prices = tuple(rng.randint(1, 10) if t in active else 0 for t in range(n))
    elif suite == "tiered":
        prices = tuple(rng.choice((0, 0, 1, 3, 10, 30, 100)) for _ in range(n))
    else:
        prices = tuple(rng.choice((0, 0, 2, 4, 8)) for _ in range(n))

    def item():
        base = rng.randint(2, 8)
        path = []
        for t in range(n):
            demand = rng.randint(0, 5)
            if suite == "bursts":
                demand = 0 if rng.randrange(3) else demand + base
            if t + 1 == n:
                demand += 1
            stock = rng.randint(1, 10)
            limit = demand + rng.randint(1, 7)
            if suite in ("crowded", "bursts"):
                setup = base * rng.choice((1, 2, 4))
                hold, unit = rng.randint(0, 2), rng.randint(0, 1)
            else:
                setup = rng.randint(0, 60)
                hold, unit = rng.randint(0, 6), rng.randint(0, 9)
            time = rng.randint(0, 4)
            path.append(lots.Stage(demand, limit, stock, setup, unit, hold, time))
        return path

    stages = tuple(zip(*(item() for _ in range(m)), strict=True))
    _, used = priced.joint(stages, prices)
    capacity = tuple(
        v if p else v + rng.randint(1, 10)
        for v, p in zip(used, prices, strict=True)
    )
    return priced.Example(lots.Plan(stages, capacity, bool(seed % 2)), prices)


def optimum(example):
    return priced.optimum(example)


def mps(example, order=None):
    return priced.mps(example, order)
