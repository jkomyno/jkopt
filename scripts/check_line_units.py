"""Change quantity units and perturb fixed prices independently.

Make a larger model from a small one by changing only the unit of
production, stock and time. A fixed price can change by an amount
unrelated to that unit. The reference uses the original small network
and charges the new price per whole unit. After fixing the switches,
that network has an integral optimum, including for continuous flows.
"""

from random import Random
from typing import NamedTuple

import check_bottlenecks as pair
import check_line_balance as joint
import check_shared_lots as tiny

SOURCES = {
    "prices": tiny,
    "shortages": tiny,
    "changing": joint,
    "large": joint,
    "rebates": joint,
    "separate": pair,
    "consecutive": pair,
    "long": pair,
}
SUITES = tuple(SOURCES)


class Example(NamedTuple):
    plan: tiny.Plan
    unit: int
    suite: str


def generate(seed, suite):
    if suite not in SOURCES:
        raise ValueError(f"unknown quantity unit case {suite}")
    plan = SOURCES[suite].generate(seed, suite)
    rng = Random(seed)
    peak = max(
        max(plan.capacity),
        max(sum(s.demand for s in path) for path in zip(*plan.stages, strict=True)),
        max(max(s) for row in plan.stages for s in row),
    )
    top = 65534 // peak
    unit = rng.choice([k for k in (7, 37, 128, 233, 1000, 2048, top) if 1 < k <= top])

    def expand(s):
        fee = s.setup * unit
        if seed % 2:
            fee += rng.randrange(2)
        return s._replace(
            demand=s.demand * unit,
            limit=s.limit * unit,
            stock=s.stock * unit,
            setup=fee,
            time=s.time * unit,
        )

    rows = tuple(tuple(expand(s) for s in row) for row in plan.stages)
    capacity = tuple(k * unit for k in plan.capacity)
    return Example(tiny.Plan(rows, capacity, plan.terminal), unit, suite)


def optimum(example):
    plan, unit, suite = example

    def small(amount):
        quotient, rest = divmod(amount, unit)
        if rest:
            raise ValueError("quantity outside the intended grid")
        return quotient

    def contract(s):
        return tiny.Stage(
            small(s.demand),
            small(s.limit),
            small(s.stock),
            s.setup,
            s.unit * unit,
            s.holding * unit,
            small(s.time),
        )

    rows = tuple(tuple(contract(s) for s in row) for row in plan.stages)
    capacity = tuple(small(k) for k in plan.capacity)
    return SOURCES[suite].optimum(tiny.Plan(rows, capacity, plan.terminal))


def mps(example, order=None):
    return tiny.mps(example.plan, order)
