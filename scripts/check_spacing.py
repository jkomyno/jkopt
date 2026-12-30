"""Enumerate ordered subsets of jobs separated on one continuous line.

The reference places each admitted job at its earliest possible time in
the given order. Starting it later can only reduce the remaining options.
The solver sees the alternative orders as individual binary controls.
"""

from random import Random
from typing import NamedTuple

from mps_order import binary_mps


SUITES = ("tight", "staggered", "partial")


class Case(NamedTuple):
    prices: tuple[int, ...]
    windows: tuple[tuple[int, int], ...]
    distances: tuple[tuple[int, ...], ...]


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown spacing family {suite}")
    rng = Random(seed)
    n = rng.randint(4, 8)
    width = rng.randint(2, 8)
    start = rng.randint(0, 7)
    duration = width * (n - 1) - rng.randint(1, width)
    prices = tuple(rng.randint(1, 15) for _ in range(n))
    if suite == "tight":
        windows = ((start, start + duration),) * n
    else:
        windows = tuple(
            (start + rng.randint(0, width), start + duration + rng.randint(0, width))
            for _ in range(n)
        )
    distances = []
    for i in range(n):
        row = []
        for j in range(i):
            gap = width
            if suite == "partial":
                gap = rng.choice((0, 0, width, width + 1, 2 * width))
            row.append(gap)
        distances.append(tuple(row))
    return Case(prices, windows, tuple(distances))


def optimum(case):
    best = 0
    prefix = []

    def visit(remaining, value):
        nonlocal best
        best = min(value, best)
        if value - sum(case.prices[i] for i in remaining) >= best:
            return

        for i in remaining:
            lo, hi = case.windows[i]
            for j, t in prefix:
                lo = max(lo, t + case.distances[max(i, j)][min(i, j)])
            if lo <= hi:
                prefix.append((i, lo))
                visit(remaining - {i}, value - case.prices[i])
                prefix.pop()

    visit(set(range(len(case.prices))), 0)
    return best


def mps(case, order=None):
    rows, cols, bounds = {}, {}, {}
    for i, ((lo, hi), price) in enumerate(zip(case.windows, case.prices, strict=True)):
        rows[f"lo{i}"] = ("G", lo)
        rows[f"hi{i}"] = ("L", hi)
        cols[f"x{i}"] = {f"lo{i}": 1, f"hi{i}": 1}
        cols[f"take{i}"] = {"obj": -price}
        bounds[f"take{i}"] = None

    for i, distances in enumerate(case.distances):
        for j, gap in enumerate(distances):
            if not gap:
                continue
            pick = f"choose{i}_{j}"
            rows[pick] = ("L", 1)
            cols[f"take{i}"][pick] = 1
            cols[f"take{j}"][pick] = 1
            for a, b in ((i, j), (j, i)):
                row = f"gap{a}_{b}"
                name = f"before{a}_{b}"
                limit = case.windows[a][1] - case.windows[b][0]
                rows[row] = ("L", limit)
                cols[f"x{a}"][row] = 1
                cols[f"x{b}"][row] = -1
                cols[name] = {pick: -1, row: limit + gap}
                bounds[name] = None
    return binary_mps("spacing", rows, cols, bounds, order)
