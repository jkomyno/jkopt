"""Large production costs certified by enumerating every setup subset.

The reference fixes a subset for one product, assigns each demand to
its cheapest available source (including holding and capacity charges),
and compares all subsets. The generated inputs have room for a whole
product on any one of its production and stock arcs. The only coupling
is line capacity, and every date with a positive price must be full.
Only ordinary model rows are given to the solver.
"""

from fractions import Fraction
from functools import lru_cache
from math import lcm
from random import Random

from check_line_prices import Example, mps as mps
from check_shared_lots import Plan, Stage

SUITES = ("irregular", "holding", "crowded", "wide", "fractional")


def schedule(path, prices):
    n = len(path)
    total = sum(s.demand for s in path)
    if any(s.limit < total or s.stock < total for s in path):
        raise ValueError("the independent order enumeration needs unrestricted arcs")
    # Multiply all charges by one common denominator, so even a
    # supporting price between grid points has exact comparisons.
    scale = lcm(*(p.denominator for p in prices))
    if scale != 1:
        prices = tuple(int(p * scale) for p in prices)
        path = tuple(
            s._replace(setup=s.setup * scale, unit=s.unit * scale, holding=s.holding * scale)
            for s in path
        )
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
    if scale != 1:
        cost = Fraction(cost, scale)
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
    sizes = {
        "irregular": rng.randint(3, 7),
        "holding": rng.randint(4, 8),
        "crowded": rng.randint(9, 14),
        "wide": rng.randint(17, 25),
    }
    if suite == "fractional":
        m = rng.randint(3, 25)
        n = rng.randint(5, 10)
        denominator = rng.randint(7, 1500)
        prices = tuple(
            Fraction(rng.randint(1, rng.randint(2, 20) * denominator), denominator)
            if rng.randrange(4)
            else 0
            for _ in range(n)
        )
    else:
        m = sizes[suite]
        n = rng.randint(6, 9)
        prices = tuple(rng.choice((0, 0, 1, 2, 3, 4)) for _ in range(n))
    size = 59000 // (n * m)
    products = []
    for _ in range(m):
        demand = [rng.randint(size // 4, size) if rng.randrange(5) else 0 for _ in range(n)]
        demand[-1] += 1
        total = sum(demand)
        stages = []
        for d in demand:
            unit = rng.randint(0, 2)
            hold = rng.randint(2, 6)
            if suite in ("irregular", "fractional"):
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
    if value.denominator != 1:
        raise ValueError("the supporting prices did not cancel exactly")
    return int(value)
