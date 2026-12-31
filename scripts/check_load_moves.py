"""Assign jobs to alternative resources with unequal load changes.

Small instances have an exhaustive reference. Larger ones carry prices
and a feasible point to bound the number of moves we must enumerate.
Neither the prices nor the point is included in the solver input.
"""

from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import ordered_names

SUITES = (
    "pairs", "coupled", "priced", "wide", "transfers", "balanced", "compound", "overlap"
)


class Moves(NamedTuple):
    loads: tuple[tuple[int, ...], ...]
    limits: tuple[int, ...]
    costs: tuple[int, ...]
    prices: tuple[int, ...] = ()
    point: tuple[int, ...] = ()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown load family {suite}")
    rng = Random(seed)
    priced = suite not in ("pairs", "coupled", "compound")
    transfer = suite in ("transfers", "balanced")
    multiple = suite in ("compound", "overlap")
    if suite == "compound":
        m, n = rng.randint(4, 9), rng.randint(8, 12)
    elif suite == "overlap":
        m, n = rng.randint(7, 37), rng.randint(90, 640)
    elif suite == "wide":
        m, n = rng.randint(12, 64), rng.randint(550, 1700)
    elif transfer:
        m, n = rng.randint(8, 40), rng.randint(130, 800)
    elif priced:
        m, n = rng.randint(8, 24), rng.randint(120, 400)
    else:
        m, n = rng.randint(3, 7), rng.randint(8, 12)
    largest = rng.randint(15, 180) if transfer else 21
    if multiple:
        largest = rng.randint(8, 110)
    rows = [[0] * n for _ in range(m)]
    for j in range(n):
        i = j % m
        other, extra = rng.sample([k for k in range(m) if k != i], 2)
        rows[i][j] = -rng.randint(1, largest)
        rows[other][j] = rng.randint(1, largest)
        if suite in ("coupled", "priced", "wide") and rng.randrange(3) == 0:
            rows[extra][j] = rng.randint(1, 9)
        if multiple:
            # Each option can affect several sites. A job may use
            # two resources, release two, or do both at once.
            rest = [k for k in range(m) if k not in (i, other)]
            for k in rng.sample(rest, rng.randint(1, 2)):
                rows[k][j] = rng.choice((-1, 1)) * rng.randint(1, largest)
    loads = tuple(map(tuple, rows))
    x = tuple(rng.randrange(2) for _ in range(n))
    if priced:
        prices = tuple(rng.randint(0, 7) for _ in loads)
        if suite == "balanced":
            # Make the assignment tight at every site and give each
            # alternative a strictly positive loss at the given prices.
            limits = tuple(dot(row, x) for row in loads)
            costs = tuple(
                (1 - 2 * take) * rng.randint(1, largest) - dot(col, prices)
                for col, take in zip(zip(*loads), x)
            )
            return Moves(loads, limits, costs, prices, x)
        slack = tuple(rng.randint(0, 3) for _ in loads)
        limits = tuple(dot(row, x) + s for row, s in zip(loads, slack))
        free = set(rng.sample(range(n), rng.randint(8, 11)))
        gap = dot(prices, slack) + 9 * len(free)
        costs = []
        for j, col in enumerate(zip(*loads)):
            change = rng.randint(-9, 9) if j in free else (1 - 2 * x[j]) * (gap + rng.randint(1, 21))
            costs.append(change - dot(col, prices))
        return Moves(loads, limits, tuple(costs), prices, x)
    limits = tuple(dot(row, x) + rng.randint(0, 5) for row in loads)
    spread = 4 if suite == "compound" else 23
    costs = tuple(rng.randint(-spread, spread) for _ in x)
    return Moves(loads, limits, costs)


def optimum(model):
    loads, limits, costs, prices, point = model

    # Minimizing c x + p (A x - b) over the box gives a lower bound.
    # A move away from its minimizer costs at least the reduced price.
    # Keep every change that could tie or beat the feasible assignment.
    offset = 0
    if prices:
        if min(prices) < 0 or any(v not in (0, 1) for v in point) or any(
            dot(row, point) > b for row, b in zip(loads, limits, strict=True)
        ):
            raise ValueError("invalid load certificate")
        reduced = [c + dot(col, prices) for c, col in zip(costs, zip(*loads), strict=True)]
        bound = sum(min(c, 0) for c in reduced) - dot(limits, prices)
        gap = dot(costs, point) - bound
        free = [j for j, c in enumerate(reduced) if abs(c) <= gap]
        fixed = [v if abs(c) > gap else 0 for v, c in zip(point, reduced)]
        offset = dot(costs, fixed)
        limits = [b - dot(row, fixed) for b, row in zip(limits, loads)]
        loads = [[row[j] for j in free] for row in loads]
        costs = [costs[j] for j in free]

    return offset + min(
        dot(costs, x)
        for x in product((0, 1), repeat=len(costs))
        if all(dot(row, x) <= b for row, b in zip(loads, limits, strict=True))
    )


def mps(model, order=None):
    rows = {f"r{i}": b for i, b in enumerate(model.limits)}
    cols = {f"x{j}": {"obj": c} for j, c in enumerate(model.costs)}
    for r, row in zip(rows, model.loads, strict=True):
        for j, w in zip(cols, row, strict=True):
            if w:
                cols[j][r] = w
    loads, jobs = ordered_names(rows, cols, order)
    lines = ["NAME moves", "ROWS", " N obj"]
    lines.extend(f" L {r}" for r in loads)
    lines.append("COLUMNS")
    for j in jobs:
        lines.extend(f"    {j} {r} {v}" for r, v in cols[j].items())
    lines.append("RHS")
    lines.extend(f"    rhs {r} {rows[r]}" for r in loads)
    lines.append("BOUNDS")
    lines.extend(f" BV box {j}" for j in jobs)
    return "\n".join([*lines, "ENDATA", ""])
