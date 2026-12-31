"""Two-dimensional disjunctions with exact, possibly off-grid optima.

Each choice of one rule per group gives a bounded polygon. Split it at
x + u = y + v so that the price of the maximum is affine on both pieces.
A minimum exists at a vertex. Intersecting all pairs of boundary lines
also covers singletons, segments and coincident faces.
"""

from fractions import Fraction
from itertools import combinations
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("slopes", "corners", "tradeoffs")
Face = tuple[int, int, int]
Rule = tuple[Face, ...]


class Case(NamedTuple):
    width: int
    height: int
    u: int
    v: int
    prices: tuple[int, int, int]
    groups: tuple[tuple[Rule, ...], ...]


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown affine family {suite}")
    rng = Random(seed)
    w, h = rng.randint(4, 10), rng.randint(4, 10)
    u, v = rng.randint(0, 4), rng.randint(0, 4)
    p, q = rng.randint(1, 9), rng.randint(1, 9)
    cost = rng.randint(1, max(p, q)) if suite == "tradeoffs" else rng.randint(1, 12) * (p + q)
    # Anchor one arm of each group at a common feasible point. The
    # remaining arms can intersect, overlap or have no feasible points.
    x, y = rng.randint(1, w - 1), rng.randint(1, h - 1)
    groups = []
    for _ in range(rng.randint(2, 4)):
        arms = []
        for j in range(rng.randint(2, 4)):
            rule = []
            for _ in range(2 if suite == "corners" else rng.randint(1, 2)):
                a = rng.choice((-4, -3, -2, -1, 1, 2, 3, 4))
                b = rng.randint(-4, 4)
                d = a * x + b * y - rng.randint(0, 3)
                if j:
                    d = a * rng.randint(0, w) + b * rng.randint(0, h) + rng.randint(-2, 2)
                rule.append((a, b, d))
            arms.append(tuple(rule))
        rng.shuffle(arms)
        groups.append(tuple(arms))
    return Case(w, h, u, v, (p, q, cost), tuple(groups))


def optimum(case):
    w, h, u, v, (p, q, cost), groups = case
    lines = {(1, 0, 0), (1, 0, w), (0, 1, 0), (0, 1, h), (1, -1, v - u)}
    lines.update(row for group in groups for rule in group for row in rule)
    best = None
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a * e - b * d
        if det == 0:
            continue
        x, y = c * e - b * f, a * f - c * d
        if det < 0:
            x, y, det = -x, -y, -det
        if not (0 <= x <= w * det and 0 <= y <= h * det):
            continue
        value = p * x + q * y + cost * max(x + u * det, y + v * det)
        if best is not None and value * best.denominator >= best.numerator * det:
            continue
        if all(
            any(all(i * x + j * y >= k * det for i, j, k in rule) for rule in group)
            for group in groups
        ):
            best = Fraction(value, det)
    if best is None:
        raise ValueError("no feasible intersection")
    return best


def mps(case, order=None):
    w, h, u, v, (p, q, cost), groups = case
    rows = {"tx": ("G", u), "ty": ("G", v)}
    cols = {"x": {"obj": p, "tx": -1}, "y": {"obj": q, "ty": -1},
            "t": {"obj": cost, "tx": 1, "ty": 1}}
    bounds = {"x": w, "y": h}
    for i, group in enumerate(groups):
        pick = f"pick{i}"
        rows[pick] = ("E", 1)
        for j, rule in enumerate(group):
            z = f"z{i}_{j}"
            cols[z] = {pick: 1}
            bounds[z] = None
            for k, (a, b, d) in enumerate(rule):
                # Deactivate the row over the entire continuous rectangle.
                limit = max(1, d - min(0, a * w) - min(0, b * h))
                row = f"f{i}_{j}_{k}"
                rows[row] = ("G", d - limit)
                cols[z][row] = -limit
                if a:
                    cols["x"][row] = a
                if b:
                    cols["y"][row] = b
    return binary_mps("affine", rows, cols, bounds, order)
