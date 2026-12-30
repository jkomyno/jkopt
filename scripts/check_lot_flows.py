# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare direct and cumulative production balances against all inventory transitions."""

from random import Random
from typing import NamedTuple

import numpy as np
from compare_known_milp import panel_options, run_panel, seeded_panel
from generate_lots import Period
from mps_order import ordered_names

SUITES = ("narrow", "wide", "cumulative", "combined")
PRICE_SUITES = ("steady", "discounts", "intermittent", "bottlenecks")


class Plan(NamedTuple):
    periods: tuple[Period, ...]
    storage: tuple[int, ...]
    cumulative: bool
    totals: bool
    loose: bool


def optimum(plan):
    """Price all pairs of consecutive inventory levels, including zero production."""
    inf = 1 << 50
    costs = np.zeros(1, dtype=np.int64)
    for t, (stage, limit) in enumerate(zip(plan.periods, plan.storage, strict=True)):
        if t + 1 == len(plan.periods):
            limit = 0
        stock = np.arange(limit + 1, dtype=np.int64)[:, None]
        made = stage.demand + stock - np.arange(costs.size, dtype=np.int64)
        bill = (
            costs + made * stage.unit + stock * stage.holding + stage.setup * (made > 0)
        )
        bill[(made < 0) | (made > stage.capacity) | (costs >= inf)] = inf
        costs = np.min(bill, axis=1)
    if costs[0] >= inf:
        raise ValueError("no feasible plan")
    return int(costs[0])


def priced_plan(seed, suite):
    """Vary the cost of ordering early and the need to hold inventory."""
    rng = Random(seed)
    n = rng.choice((24, 36, 48, 60))
    ceiling = rng.randint(96, 240)
    demand = [rng.randint(0, 22) for _ in range(n)]
    common = rng.randint(0, 8)
    stages = []
    storage = []
    for t, amount in enumerate(demand):
        cap = rng.randint(ceiling, 2 * ceiling)
        limit = ceiling
        setup, unit, holding = rng.randint(10, 360), common, rng.randint(0, 5)
        if suite == "discounts":
            unit = rng.randint(0, 25)
        elif suite == "intermittent":
            if rng.randrange(3):
                amount = 0
            setup = rng.choice((0, 50, 100, 250))
            holding = rng.randint(0, 1)
        elif suite == "bottlenecks":
            # Room to supply each three-period block at its start, but
            # later production may cover only a fraction of demand.
            if t % 3:
                cap = rng.randint(0, amount // 2)
            limit = max(sum(demand[t + 1 : t + 3 - t % 3]), rng.randint(0, ceiling))
        storage.append(limit)
        stages.append(Period(amount, cap, setup, unit, holding))
    cumulative = bool(seed % 2)
    return Plan(
        tuple(stages),
        tuple(storage),
        cumulative,
        cumulative and seed % 4 == 1,
        seed % 3 == 0,
    )


def generate(seed, suite):
    if suite in PRICE_SUITES:
        return priced_plan(seed, suite)
    rng = Random(seed)
    wide = suite in ("wide", "combined")
    cumulative = suite in ("cumulative", "combined")
    horizon = (8, 12, 16, 24)[seed % 4]
    limit = (
        (128, 192, 256, 512, 768, 1024)[seed // 4 % 6]
        if wide
        else (7, 16, 31, 48, 96, 127)[seed // 4 % 6]
    )
    inventory = 0
    storage = []
    stages = []
    for t in range(horizon):
        space = limit if t == 0 else rng.randint(limit // 3, limit)
        capacity = rng.randint(max(2, limit // 8), limit)
        if t and t % 5 == 1:
            capacity = max(1, limit // 32)
        production = rng.randint(0, capacity)
        available = inventory + production
        inventory = rng.randint(0, min(space, available)) if t + 1 < horizon else 0
        demand = available - inventory
        stages.append(
            Period(
                demand,
                capacity,
                rng.randint(0, 500),
                rng.randint(0, 10),
                rng.randint(0, 4),
            )
        )
        storage.append(space)
    return Plan(
        tuple(stages),
        tuple(storage),
        cumulative,
        cumulative and seed % 3 != 0,
        seed % 2 == 0,
    )


def mps(plan, order=None):
    rows = {}
    bounds = {}
    cols = {}
    totals = [{}, {}]

    def row(name, sense, rhs, terms):
        rows[name] = (sense, rhs)
        for col, a in terms.items():
            cols.setdefault(col, {})[name] = a

    def price(group, col, rate):
        if rate:
            if plan.totals:
                totals[group][col] = rate
            else:
                cols[col]["cost"] = rate

    demand = 0
    for t, p in enumerate(plan.periods):
        switch, produce, carry = f"open{t}", f"make{t}", f"hold{t}"
        bounds[switch] = None
        bounds[produce] = p.capacity
        gate = p.capacity + int(plan.loose) * (100 + t)
        row(f"setup{t}", "L", 0, {produce: 1, switch: -gate})
        price(0, switch, p.setup)
        price(0, produce, p.unit)
        if plan.cumulative:
            demand += p.demand
            terms = {f"make{i}": 1 for i in range(t + 1)}
        else:
            demand = p.demand
            terms = {produce: 1}
            if t:
                terms[f"hold{t - 1}"] = 1
        if plan.cumulative or t + 1 < len(plan.periods):
            bounds[carry] = plan.storage[t]
            terms[carry] = -1
        row(f"balance{t}", "E", demand, terms)
        if carry in bounds:
            price(1, carry, p.holding)
            if plan.totals:
                row(f"nonneg{t}", "G", 0, {carry: 1})
    if plan.totals:
        for i, charges in enumerate(totals):
            row(f"sum{i}", "E", 0, {**charges, f"bill{i}": -1})
        row("total", "E", 0, {"bill0": 1, "bill1": 1, "expense": -1})
        cols["expense"]["cost"] = 1

    rnames, names = ordered_names(rows, cols, order)
    lines = ["NAME production", "ROWS", " N cost"]
    lines.extend(f" {rows[r][0]} {r}" for r in rnames)
    lines.append("COLUMNS")
    for j in names:
        lines.extend(f" {j} {r} {v}" for r, v in cols[j].items())
    lines.append("RHS")
    lines.extend(f" rhs {r} {rows[r][1]}" for r in rnames)
    lines.append("BOUNDS")
    for name, bound in bounds.items():
        lines.append(f" BV b {name}" if bound is None else f" UP b {name} {bound}")
    return "\n".join([*lines, "ENDATA", ""])


panel = seeded_panel(generate, optimum)


def dimensions(plan):
    return {
        "periods": len(plan.periods),
        "storage": max(plan.storage),
        "totals": int(plan.totals),
        "loose": int(plan.loose),
    }


if __name__ == "__main__":
    options = panel_options(__doc__, SUITES + PRICE_SUITES, 619201)
    run_panel(options, panel, mps, dimensions)
