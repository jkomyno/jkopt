"""Large production costs certified by enumerating every setup subset.

The reference fixes a subset for one product, assigns each demand to
its cheapest available source (including holding and capacity charges),
and compares all subsets. The generated inputs have room for a whole
product on any one of its production and stock arcs. The only coupling
is line capacity, and every date with a positive price must be full.
Only ordinary model rows are given to the solver.
"""

from functools import lru_cache
from random import Random

from check_line_prices import Example, mps as mps
from check_shared_lots import Plan, Stage

SUITES = ("irregular", "holding", "crowded", "wide")


def schedule(path, prices):
    n = len(path)
    total = sum(s.demand for s in path)
    if any(s.limit < total or s.stock < total for s in path):
        raise ValueError("the independent order enumeration needs unrestricted arcs")
    best = None
    for bits in range(1 << n):
        rate = source = None
        cost = 0
        loads = [0] * n
        for t, (s, price) in enumerate(zip(path, prices, strict=True)):
            if bits & (1 << t):
                cost += s.setup + s.time * price
                if rate is None or s.unit + price <= rate:
                    rate = s.unit + price
                    source = t
            if s.demand:
                if source is None:
                    break
                cost += s.demand * rate
                loads[source] += s.demand
            if source is not None:
                rate += s.holding
        else:
            if best is None or cost < best[0]:
                best = (cost, loads)
    if best is None:
        raise ValueError("uncovered demand")
    cost, loads = best
    # An unused free setup with no capacity charge can be omitted.
    return cost, [q + (s.time if q else 0) for q, s in zip(loads, path, strict=True)]


@lru_cache(maxsize=256)
def joint(rows, prices):
    if any(p < 0 for p in prices) or len(prices) != len(rows):
        raise ValueError("invalid line prices")
    used = [0] * len(prices)
    total = 0
    for path in zip(*rows, strict=True):
        cost, loads = schedule(path, prices)
        total += cost
        for t, load in enumerate(loads):
            used[t] += load
    return total, tuple(used)


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown setup pricing family {suite}")
    rng = Random(seed)
    m = {
        "irregular": rng.randint(3, 7),
        "holding": rng.randint(4, 8),
        "crowded": rng.randint(9, 14),
        "wide": rng.randint(17, 25),
    }[suite]
    n = rng.randint(6, 9)
    size = 59000 // (n * m)
    prices = tuple(rng.choice((0, 0, 1, 2, 3, 4)) for _ in range(n))
    products = []
    for _ in range(m):
        demand = [rng.randint(size // 4, size) if rng.randrange(5) else 0 for _ in range(n)]
        demand[-1] += 1
        total = sum(demand)
        stages = []
        for d in demand:
            unit = rng.randint(0, 2)
            hold = rng.randint(2, 6)
            if suite == "irregular":
                unit = rng.randint(0, 10)
                hold = rng.randrange(5)
            setup = rng.randint(size, 6 * size)
            stages.append(Stage(d, total, total, setup, unit, hold, rng.randrange(80)))
        products.append(stages)
    stages = tuple(zip(*products, strict=True))
    _, used = joint(stages, prices)
    capacity = tuple(
        q if p else q + rng.randint(200, 3000)
        for q, p in zip(used, prices, strict=True)
    )
    return Example(Plan(stages, capacity, bool(seed % 2)), prices)


def optimum(example):
    plan, prices = example
    value, used = joint(plan.stages, prices)
    for k, q, p in zip(plan.capacity, used, prices, strict=True):
        if q > k or p * (k - q):
            raise ValueError("the item optima do not certify these capacities")
        value -= p * k
    return value
