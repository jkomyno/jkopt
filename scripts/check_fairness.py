"""Maximize the least recipient utility under indivisible assignments."""

from fractions import Fraction
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("ties", "sparse", "quarter", "contested")
LARGE = ("common", "distinct", "scarce")


class Case(NamedTuple):
    values: tuple[tuple[int, ...], ...]
    scale: int


def generate(seed, suite):
    if suite not in SUITES + LARGE:
        raise ValueError(f"unknown allocation family {suite}")
    rng = Random(seed)
    n = rng.randint(5, 9)
    people = rng.choice((2, 3, 4))
    if suite in LARGE:
        n = rng.randint(11, 18)
        people = 3
    scale = 4 if suite == "quarter" else 1
    items = []
    for i in range(n):
        low, high = (1, 4) if suite == "ties" else (1, 12)
        values = [rng.randint(low, high) for _ in range(people)]
        if suite == "sparse":
            for j in range(people):
                if rng.randrange(3) == 0:
                    values[j] = 0
        if suite == "contested" and i < 2:
            values = [rng.randint(17, 26) for _ in range(people)]
        if suite == "common":
            values = [values[0]] * people
        if suite == "scarce" and i % 4:
            values[0] = rng.randrange(4)
        items.append(tuple(values))
    return Case(tuple(items), scale)


def optimum(case):
    """Keep the highest last utility for each vector of other utilities."""
    k = len(case.values[0]) - 1
    states = {(0,) * k: 0}
    for values in case.values:
        next_states = {}
        for prefix, last in states.items():
            for j, value in enumerate(values):
                new = prefix
                tail = last
                if j == k:
                    tail += value
                else:
                    new = prefix[:j] + (prefix[j] + value,) + prefix[j + 1 :]
                next_states[new] = max(next_states.get(new, -1), tail)
        states = next_states
    return -Fraction(max(min(*x, y) for x, y in states.items()), case.scale)


def mps(case, order=None):
    rows = {}
    cols = {"z": {"obj": -1}}
    bits = {}
    for j in range(len(case.values[0])):
        rows[f"u{j}"] = ("G", 0)
        cols["z"][f"u{j}"] = -1
    for i, values in enumerate(case.values):
        rows[f"i{i}"] = ("E", 1)
        for j, value in enumerate(values):
            key = f"x{i}_{j}"
            bits[key] = None
            cols[key] = {f"i{i}": 1}
            if value:
                cols[key][f"u{j}"] = value / case.scale
    return binary_mps("fairness", rows, cols, bits, order)
