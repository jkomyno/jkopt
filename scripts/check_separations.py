"""Exact controls for continuous coordinates with alternative separation rules.

After choosing one rule per group the constraints are difference bounds.
Every positive cycle is infeasible. Otherwise longest paths give the least
values for all coordinates at once, hence also the best nonnegative cost.
"""

from itertools import combinations, product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("delays", "lanes", "coupled", "fractional", "priority")
Arc = tuple[int, int, int]
Rule = tuple[Arc, ...]


class Case(NamedTuple):
    tails: tuple[int, ...]
    heights: tuple[int, ...]
    prices: tuple[int, ...]
    peak: int
    groups: tuple[tuple[Rule, ...], ...]
    scale: int


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown separation family {suite}")
    rng = Random(seed)
    line = suite in ("delays", "fractional", "priority")
    n = rng.randint(3, 5 if line else 4)
    scale = rng.choice((2, 4)) if suite == "fractional" else 1
    tails = tuple(rng.randint(1, 6) for _ in range(n))
    heights = () if line else tuple(rng.randint(2, 7) for _ in range(n))
    prices = tuple(rng.randint(1, 9) for _ in range(n + len(heights)))
    if suite == "priority":
        # The cost of the maximum can tie or be below a start cost.
        peak = rng.choice((min(prices), max(prices), 1))
    else:
        peak = rng.choice((1, 3, 10, 100)) * sum(prices)
    groups = []
    for i, j in combinations(range(n), 2):
        rules = []
        for a, b in ((i, j), (j, i)):
            distance = rng.randint(1, 5 * scale)
            rules.append(((a, b, distance),))
            if suite == "lanes":
                rules.append(((a + n, b + n, rng.randint(1, 4)),))
            elif suite == "coupled":
                # Closer starts are allowed with vertical clearance.
                rules.append(((a, b, 0), (a + n, b + n, rng.randint(1, 4))))
        rng.shuffle(rules)
        groups.append(tuple(rules))
    return Case(tails, heights, prices, peak, tuple(groups), scale)


def optimum(case):
    best = None
    n = len(case.tails)
    for choices in product(*case.groups):
        x = [0] * len(case.prices)
        for _ in range(len(x)):
            changed = False
            for rule in choices:
                for i, j, distance in rule:
                    if x[i] + distance > x[j]:
                        x[j] = x[i] + distance
                        changed = True
            if not changed:
                break
        else:
            continue
        if any(x[n + j] > case.scale * h for j, h in enumerate(case.heights)):
            continue
        peak = max(x[j] + d * case.scale for j, d in enumerate(case.tails))
        value = case.peak * peak + sum(p * v for p, v in zip(case.prices, x, strict=True))
        best = value if best is None else min(best, value)
    if best is None:
        raise ValueError("no feasible order")
    return best / case.scale


def mps(case, order=None):
    rows, bounds = {}, {}
    cols = {f"x{i}": {"obj": c} for i, c in enumerate(case.prices)}
    cols["peak"] = {"obj": case.peak}
    n = len(case.tails)
    for i, tail in enumerate(case.tails):
        row = f"finish{i}"
        rows[row] = ("G", tail)
        cols["peak"][row] = 1
        cols[f"x{i}"][row] = -1
    for i, height in enumerate(case.heights):
        bounds[f"x{i + n}"] = height

    # A least solution uses simple paths. Include one more distance to
    # disable every unchosen row even at the farthest pair of endpoints.
    largest = max(d for g in case.groups for rule in g for _, _, d in rule)
    limit = len(case.prices) * largest
    for i, group in enumerate(case.groups):
        pick = f"pick{i}"
        rows[pick] = ("E", 1)
        for j, rule in enumerate(group):
            name = f"rule{i}_{j}"
            cols[name] = {pick: 1}
            bounds[name] = None
            for k, (a, b, distance) in enumerate(rule):
                row = f"edge{i}_{j}_{k}"
                rows[row] = ("G", distance - limit)
                cols[f"x{a}"][row] = -case.scale
                cols[f"x{b}"][row] = case.scale
                cols[name][row] = -limit
    return binary_mps("separations", rows, cols, bounds, order)
