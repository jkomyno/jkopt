"""Generate long production paths with exact supporting capacity prices.

Price each product independently. Track the last open supplier in a
forward scan. A fixed supplier's delivery charge grows by the same
amount as every other existing supplier's charge. An order that takes
over from an earlier source can therefore keep serving demand until
the next switch. Ignore private limits for this lower bound, then
check a matching integral plan including all limits and shared dates.
Only the plan data go into the MPS file. The witness stays here.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import pairwise
from math import lcm
from random import Random
from typing import NamedTuple

from check_line_prices import mps as mps
from check_shared_lots import Plan, Stage

SUITES = ("irregular", "long", "seasonal", "restricted", "tied")
KINDS = ("lots", "units", "zero")
SIZES = {
    "short": ((5, 11), (3, 14)),
    "medium": ((12, 34), (3, 14)),
    "long": ((35, 64), (3, 14)),
    "dense": ((38, 64), (15, 32)),
}


class Example(NamedTuple):
    plan: Plan
    prices: tuple[int | Fraction, ...]
    orders: tuple[tuple[int, ...], ...] = ()


def supply(path, prices, rng=None):
    """Minimum relaxed cost and actual quantities by setup date."""
    scale = lcm(*(p.denominator for p in prices))
    toll = [int(p * scale) for p in prices]
    rates = [s.unit * scale + p for s, p in zip(path, toll, strict=True)]

    def choose():
        if rng is None:
            return min(states.values())
        best = min(cost for cost, _ in states.values())
        return rng.choice([pair for pair in states.values() if pair[0] == best])

    # For every possible last supplier store the minimum paid so far
    # and its sequence of openings. Before the first positive demand,
    # leaving every setup off is another feasible history.
    states = {None: (0, ())}
    for t, stage in enumerate(path):
        start = choose()
        if stage.demand:
            states.pop(None, None)
        fee = stage.setup * scale + toll[t] * stage.time
        states[t] = start[0] + fee, start[1] + (t,)
        for j, (cost, orders) in states.items():
            if j is not None:
                states[j] = cost + rates[j] * stage.demand, orders
                rates[j] += stage.holding * scale

    total, orders = choose()
    amounts = [0] * len(path)
    for start, end in pairwise((*orders, len(path))):
        amounts[start] = sum(s.demand for s in path[start:end])
    return Fraction(total, scale), amounts


@lru_cache(maxsize=64)
def joint(rows, prices, orders=()):
    if not rows or not rows[0] or len(rows) != len(prices) or any(p < 0 for p in prices):
        raise ValueError("invalid line prices")
    used = [0] * len(rows)
    total = 0
    limits = []
    if orders and len(orders) != len(rows[0]):
        raise ValueError("one schedule per product is required")
    for j, path in enumerate(zip(*rows, strict=True)):
        if any(min(s) < 0 for s in path):
            raise ValueError("the unrestricted price bound needs nonnegative data")
        bound, made = supply(path, prices)
        if orders:
            made = orders[j]
        stock = cost = 0
        caps = []
        for t, (s, q) in enumerate(zip(path, made, strict=True)):
            stock += q - s.demand
            if not (0 <= stock <= s.stock and 0 <= q <= s.limit):
                raise ValueError("production or storage limit exceeded")
            caps.append((q, stock))
            load = q + (s.time if q else 0)
            used[t] += load
            cost += s.unit * q + s.holding * stock + prices[t] * load
            if q:
                cost += s.setup
        if stock or cost != bound:
            raise ValueError("plan does not attain the price bound")
        total += cost
        limits.append(caps)
    return total, tuple(used), tuple(zip(*limits, strict=True))


def tied(seed, kind, periods, products):
    """Choose one of several cheapest plans before fixing line capacities."""
    if kind not in KINDS:
        raise ValueError(f"unknown tied orders {kind}")
    rng = Random(seed)
    n = rng.randint(*periods)
    m = rng.randint(*products)
    scale = rng.randint(800, 2000)
    prices = tuple(rng.randrange(5) for _ in range(n))
    paths = []
    used = [0] * n
    orders = []
    for _ in range(m):
        demand = [rng.choice((0, 1, 1, 2, 2, 3)) for _ in prices]
        demand[-1] += 1
        total = sum(demand)
        units = [0 if kind == "lots" else rng.randrange(3) for _ in prices]
        holding = [1 if kind == "lots" else rng.randrange(3) for _ in prices]
        # Use the same draws for the two variants with setup time.
        if kind == "zero":
            holding = [0] * n
        path = tuple(
            Stage(
                d, total, total, rng.choice((2, 4, 6, 8)), c, h,
                0 if kind == "lots" else rng.randrange(2),
            )
            for d, c, h in zip(demand, units, holding, strict=True)
        )
        _, made = supply(path, prices, rng)
        paths.append(path)
        orders.append(made)
        for t, q in enumerate(made):
            if q:
                used[t] += q + path[t].time
    for t, price in enumerate(prices):
        if not price:
            used[t] += rng.randrange(4)

    # A change in the volume unit scales fixed costs and setup
    # times too. Marginal prices stay in the same currency.
    scale = min(scale, 65535 // max(used))
    rows = tuple(
        tuple(
            Stage(
                s.demand * scale, s.limit * scale, s.stock * scale,
                s.setup * scale, s.unit, s.holding, s.time * scale,
            )
            for s in row
        )
        for row in zip(*paths, strict=True)
    )
    plan = Plan(rows, tuple(v * scale for v in used), bool(seed % 2))
    witness = tuple(tuple(q * scale for q in made) for made in orders)
    return Example(plan, prices, witness)


def generate(seed, suite):
    if suite not in SUITES:
        size, _, kind = suite.partition("-")
        if size not in SIZES:
            raise ValueError(f"unknown line horizon family {suite}")
        return tied(seed, kind, *SIZES[size])
    rng = Random(seed + SUITES.index(suite) * 1000003)
    length = {
        "irregular": (11, 16),
        "long": (17, 32),
        "seasonal": (41, 64),
        "restricted": (11, 32),
        "tied": (12, 35),
    }[suite]
    n = rng.randint(*length)
    m = rng.randint(3, 27)
    denominator = rng.randint(3, 1401)
    rates = 1 if suite == "irregular" else rng.randint(8, 191)
    if suite == "tied":
        prices = tuple(rng.randrange(5) * rates for _ in range(n))
    else:
        prices = tuple(
            Fraction(rng.randint(1, rng.randint(2, 20) * denominator) * rates, denominator)
            if rng.randrange(4)
            else 0
            for _ in range(n)
        )
    size = 54000 // (n * m)
    paths = []
    for _ in range(m):
        demand = [rng.randint(size // 4, size) if rng.randrange(5) else 0 for _ in range(n)]
        demand[-1] += 1
        total = sum(demand)
        path = []
        for d in demand:
            if suite == "tied":
                unit, hold, time = 0, rates, 0
                setup = rng.choice((2, 4, 8)) * rates * size
            else:
                unit = rng.randint(0, 10 * rates)
                hold = rng.randint(0, 4 * rates)
                setup = rng.randint(size, 6 * size) * rates
                time = rng.randrange(60)
            limit = total + rng.randint(0, total // 2)
            path.append(Stage(d, limit, limit, setup, unit, hold, time))
        paths.append(path)
    stages = tuple(zip(*paths, strict=True))
    _, used, caps = joint(stages, prices)
    if suite == "restricted":
        # Shrink private limits while retaining an optimal plan.
        stages = tuple(
            tuple(
                s._replace(limit=q + rng.randint(1, size), stock=h + rng.randint(1, size))
                for s, (q, h) in zip(row, bounds, strict=True)
            )
            for row, bounds in zip(stages, caps, strict=True)
        )
    capacity = tuple(
        q if p else q + rng.randint(1, 2 * size)
        for q, p in zip(used, prices, strict=True)
    )
    return Example(Plan(stages, capacity, bool(seed % 2)), prices)


def optimum(example):
    plan, prices, orders = example
    total, used, _ = joint(plan.stages, prices, orders)
    for load, capacity, p in zip(used, plan.capacity, prices, strict=True):
        if load > capacity or p * (capacity - load):
            raise ValueError("uncovered capacity or a toll on an unused unit")
        total -= capacity * p
    if total.denominator != 1:
        raise ValueError("fractional plan price")
    return int(total)
