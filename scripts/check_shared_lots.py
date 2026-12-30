"""Lot sizing with several products competing for capacity in each period."""

from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("prices", "setups", "storage", "shortages")


class Stage(NamedTuple):
    demand: int
    limit: int
    stock: int
    setup: int
    unit: int
    holding: int
    time: int


class Plan(NamedTuple):
    stages: tuple[tuple[Stage, ...], ...]
    capacity: tuple[int, ...]
    terminal: bool


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown shared production case {suite}")
    rng = Random(seed)
    products = 2 if suite == "prices" else rng.choice((2, 3))
    periods = rng.randint(4, 9)
    stock = [0] * products
    stages = []
    capacity = []
    for t in range(periods):
        now = []
        used = 0
        for j in range(products):
            fee = rng.randint(1, 4) if suite == "setups" else rng.randint(0, 2)
            limit = rng.randint(2, 7)
            if suite == "shortages" and t % 3 == 2:
                limit = 1
            ceiling = rng.randint(1, 3) if suite == "storage" else (5 if products == 2 else 3)
            # Sample feasible flows, then forget the production plan.
            made = rng.randint(0, limit)
            used += made + (fee if made else 0)
            available = made + stock[j]
            stock[j] = 0 if t == periods - 1 else rng.randint(0, min(ceiling, available))
            now.append(
                Stage(
                    available - stock[j],
                    limit,
                    ceiling,
                    rng.randint(0, 40),
                    rng.randint(0, 12) if suite == "prices" else rng.randrange(3),
                    rng.randint(0, 5),
                    fee,
                )
            )
        stages.append(tuple(now))
        capacity.append(max(1, used + rng.randrange(3)))
    return Plan(tuple(stages), tuple(capacity), bool(seed % 2))


def optimum(plan):
    """Enumerate all production vectors. A state is all end inventories.

    With the switches fixed, period capacities, production and stocks
    form a network with integral demands and bounds. An integral optimum
    therefore exists. Nonnegative costs allow discarding final surplus.
    """
    zero = (0,) * len(plan.stages[0])
    frontier = {zero: 0}
    for stages, capacity in zip(plan.stages, plan.capacity, strict=True):
        choices = []
        for made in product(*(range(s.limit + 1) for s in stages)):
            use = sum(q + (s.time if q else 0) for q, s in zip(made, stages))
            if use > capacity:
                continue
            cost = sum(s.unit * q + (s.setup if q else 0) for q, s in zip(made, stages))
            choices.append((made, cost))
        next_cost = {}
        for start, prior in frontier.items():
            for made, cost in choices:
                end = tuple(v + q - s.demand for v, q, s in zip(start, made, stages))
                if all(0 <= v <= s.stock for v, s in zip(end, stages)):
                    value = prior + cost + sum(v * s.holding for v, s in zip(end, stages))
                    next_cost[end] = min(next_cost.get(end, value), value)
        frontier = next_cost
    if zero not in frontier:
        raise ValueError("no feasible production schedule")
    return frontier[zero]


def mps(plan, order=None):
    rows, columns, bounds = {}, {}, {}
    n = len(plan.stages)
    for t, (stages, limit) in enumerate(zip(plan.stages, plan.capacity, strict=True)):
        capacity = f"line{t}"
        rows[capacity] = ("L", limit)
        for j, s in enumerate(stages):
            tag = f"{t}_{j}"
            gate, net = "open" + tag, "net" + tag
            rows[gate] = ("L", 0)
            rows[net] = ("E", s.demand)
            bit, amount = "y" + tag, "x" + tag
            columns[bit] = {gate: -s.limit}
            bounds[bit] = None
            if s.time:
                columns[bit][capacity] = s.time
            if s.setup:
                columns[bit]["obj"] = s.setup
            columns[amount] = {gate: 1, net: 1, capacity: 1}
            if s.unit:
                columns[amount]["obj"] = s.unit
            if t + 1 < n or plan.terminal:
                stock = "s" + tag
                columns[stock] = {net: -1}
                if t + 1 < n:
                    columns[stock][f"net{t+1}_{j}"] = 1
                if s.holding:
                    columns[stock]["obj"] = s.holding
                bounds[stock] = s.stock
    return binary_mps("shared", rows, columns, bounds, order)
