"""Long schedules with two periods of limited production capacity.

Condition on both line loads of one item and enumerate its inventory
states. Combine the item costs under both capacities. Every other
period has enough capacity even if every order hits its limit.
"""

from functools import lru_cache
from random import Random

import numpy as np

from check_shared_lots import Plan, Stage, mps as mps

SUITES = ("separate", "consecutive", "seasonal", "long")
INF = 1 << 50


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown bottleneck family {suite}")
    rng = Random(seed)
    n = rng.randint(23, 35) if suite == "long" else rng.randint(9, 17)
    m = rng.randint(7, 12) if suite == "long" else rng.randint(4, 9)
    first = rng.randrange(1, n // 2)
    last = first + 1 if suite == "consecutive" else rng.randrange(first + 2, n)
    paths = []
    for _ in range(m):
        fee = rng.randint(15, 85)
        unit = rng.randrange(3)
        hold = rng.randint(1, 5)
        time = rng.randrange(5)
        path = []
        for t in range(n):
            if suite == "seasonal":
                fee = rng.randint(1, 75)
                unit = rng.randrange(3)
                hold = rng.randint(2, 6)
                time = rng.randrange(5)
            demand = rng.randint(1 if t in (first, last) else 0, 7)
            # Even consecutive constrained periods can be supplied
            # from the preceding one if necessary.
            path.append(
                Stage(demand, rng.randint(21, 28), rng.randint(14, 25), fee, unit, hold, time)
            )
        paths.append(path)
    stages = tuple(zip(*paths, strict=True))
    capacities = []
    for t, items in enumerate(stages):
        if t in (first, last):
            load = sum(s.demand + s.time for s in items)
            capacities.append(rng.randint(max(1, load // 3), load))
        else:
            capacities.append(sum(s.limit + s.time for s in items))
    return Plan(stages, tuple(capacities), bool(seed % 2))


def profile(path, first, last):
    """Minimum item cost indexed by load at the two restricted dates."""
    # The last axis is inventory. Insert a line-load axis on each
    # restricted date. Work back from the end through the second date
    # to avoid carrying two load axes through the rest of the horizon.
    def step(t, cost, backwards):
        s = path[t]
        prior = 1 if t == 0 else 1 + path[t - 1].stock
        after = 1 if t + 1 == len(path) else 1 + s.stock
        end = np.arange(after)
        q = s.demand + end - np.arange(prior)[:, None]
        valid = (q >= 0) & (q <= s.limit)
        change = q * s.unit + s.setup * (q > 0) + end * s.holding
        load = q + s.time * (q > 0)
        if backwards:
            change, valid, load = change.T, valid.T, load.T
        price = cost[..., :, None] + np.where(valid, change, INF)
        if t not in (first, last):
            return price.min(axis=-2)
        out = np.full((s.limit + s.time + 1, price.shape[-1]), INF, dtype=np.int64)
        i, j = np.nonzero(valid)
        out[load[i, j], j] = price[i, j]
        return out

    left = np.zeros(1, dtype=np.int64)
    for t in range(last):
        left = step(t, left, False)
    right = np.zeros(1, dtype=np.int64)
    for t in range(len(path) - 1, last - 1, -1):
        right = step(t, right, True)
    return (left[:, None] + right).min(axis=-1)


@lru_cache(maxsize=256)
def optimum(plan):
    limited = [
        t
        for t, (items, k) in enumerate(zip(plan.stages, plan.capacity, strict=True))
        if sum(s.limit + s.time for s in items) > k
    ]
    if len(limited) != 2:
        raise ValueError("need exactly two constraining periods")
    a, b = limited
    n, m = plan.capacity[a] + 1, plan.capacity[b] + 1
    best = np.zeros((n, m), dtype=np.int64)
    for path in zip(*plan.stages, strict=True):
        costs = profile(path, a, b)[:n, :m]
        # An alternative using weakly less capacity on both days for
        # at most the same cost is enough. Keep only the improving cells.
        low = np.minimum.accumulate(np.minimum.accumulate(costs, axis=0), axis=1)
        keep = low < INF
        keep[1:] &= low[1:] < low[:-1]
        keep[:, 1:] &= low[:, 1:] < low[:, :-1]
        updated = np.full_like(best, INF)
        for i, j in zip(*np.nonzero(keep), strict=True):
            target = updated[i:, j:]
            np.minimum(target, best[: n - i, : m - j] + low[i, j], out=target)
        best = updated
    value = int(best[-1, -1])
    if value >= INF:
        raise ValueError("no feasible production schedule")
    return value
