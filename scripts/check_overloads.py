"""Assign each job once and charge each bin for excess resource use."""

from fractions import Fraction
from functools import cache
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("repeated", "different", "decimal", "crowded")


class Capacity(NamedTuple):
    limit: int
    loads: tuple[int, ...]


class Case(NamedTuple):
    bins: list[tuple[Capacity, ...]]
    scale: int


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown overload suite {suite}")
    rng = Random(seed)
    m, n = ((4, 6), (4, 7), (5, 9), (5, 10), (6, 11))[seed % 5]
    scale = {"repeated": 1, "different": 4, "decimal": 100, "crowded": 1}[suite]
    centers = [rng.randint(3, 10) for _ in range(n)]
    bins = []
    for j in range(m):
        if suite == "repeated" and j % 2:
            bins.append(bins[-1])
            continue
        limits = []
        for _ in range(1 + rng.randrange(3)):
            limit = rng.randint(4 * scale, 12 * scale)
            loads = tuple(rng.randint(1, c * scale + 4 * scale) for c in centers)
            if suite == "crowded":
                # Jobs sharing an unusually cheap bin can favor triples.
                loads = tuple(
                    1 if j == 0 and i < 3 else x + 8 if i < 3 else x
                    for i, x in enumerate(loads)
                )
            limits.append(Capacity(limit, loads))
        bins.append(tuple(limits))
    return Case(bins, scale)


def optimum(case):
    """Consider every nonempty subset at each bin, including triples and larger sets."""
    n = len(case.bins[0][0].loads)
    costs = []
    for rows in case.bins:
        price = [0] * (1 << n)
        for limit, loads in rows:
            used = [0]
            for w in loads:
                used.extend([v + w for v in used])
            for i, v in enumerate(used):
                price[i] += max(0, v - limit)
        costs.append(price)

    @cache
    def best(i, remaining):
        if i == len(costs) - 1:
            return costs[i][remaining]
        later = len(costs) - i - 1
        value = None
        take = remaining
        while take:
            rest = remaining ^ take
            if rest.bit_count() >= later:
                score = costs[i][take] + best(i + 1, rest)
                if value is None or value > score:
                    value = score
            take = (take - 1) & remaining
        if value is None:
            raise ValueError("too few jobs")
        return value

    return Fraction(best(0, (1 << n) - 1), case.scale)


def mps(case, order=None):
    rows = {}
    cols = {}
    bits = {}
    n = len(case.bins[0][0].loads)
    for i in range(n):
        rows[f"j{i}"] = ("E", 1)
    for b, limits in enumerate(case.bins):
        rows[f"b{b}"] = ("G", 1)
        for i in range(n):
            key = f"x{b}_{i}"
            bits[key] = None
            cols[key] = {f"j{i}": 1, f"b{b}": 1}
        for k, (limit, loads) in enumerate(limits):
            row = f"r{b}_{k}"
            rows[row] = ("L", limit / case.scale)
            cols[f"s{b}_{k}"] = {"obj": 1, row: -1}
            for i, w in enumerate(loads):
                cols[f"x{b}_{i}"][row] = w / case.scale
    return binary_mps("overload", rows, cols, bits, order)
