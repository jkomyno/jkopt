# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Labelled partitions and absolute deviations with independent optima."""

from functools import cache
from itertools import combinations, product
from random import Random
from typing import NamedTuple

import check_peak_partitions as peaks
import check_proportions as shares

SUITES = ("groups", "shares", "rounding")
PARTITIONS = ("varied", "twins", "balanced")


class Groups(NamedTuple):
    sizes: tuple[int, ...]
    weights: list[list[int]]


class Balanced(NamedTuple):
    sizes: tuple[int, ...]
    weights: list[list[int]]
    value: int


class Assignments(NamedTuple):
    model: shares.Problem
    witness: list[int] | None


def generate(seed, suite):
    if suite == "balanced":
        sizes = ((5, 5, 5), (4, 4, 4, 4), (5, 4, 4, 4), (4,) * 5, (3, 4, 4, 4, 4))
        shape = sizes[seed % len(sizes)]
        weights, value = peaks.instance(seed, shape, 5 + seed // len(sizes) % 18)
        return Balanced(shape, weights, value)
    if suite in ("varied", "twins"):
        rng = Random(seed)
        sizes = rng.choice(((3,) * 4, (2, 3, 3, 3), (2,) * 5, (3, 2, 2, 2, 2)))
        dimensions = rng.randint(2, 24)
        count = sum(sizes)
        weights = [[rng.randrange(20) for _ in range(dimensions)] for _ in range(count)]
        if suite == "twins":
            for j in range(1, count, 3):
                weights[j] = weights[j - 1].copy()
        rng.shuffle(weights)
        return Groups(sizes, weights)
    if suite == "groups":
        rng = Random(seed)
        sizes = rng.choice(((2, 3), (2, 2, 2), (3, 2, 2), (2, 4, 2)))
        dimensions = rng.randint(2, 9)
        weights = [
            [rng.randrange(10) for _ in range(dimensions)] for _ in range(sum(sizes))
        ]
        return Groups(sizes, weights)
    if suite not in ("rounding", "shares"):
        raise ValueError(f"unknown grouping {suite}")
    large = suite == "rounding"
    bins = 5 + seed % 6 if large else 3 + seed % 2
    jobs = bins * 2 if large else 4 + seed // 2 % 4
    model, plan = shares.generate(seed, bins, jobs, large)
    return Assignments(model, plan if large else None)


def partitions(sizes, jobs):
    """Enumerate groupings with at most one exceptional size, listed first."""
    if len(sizes) == 1:
        yield (jobs,)
        return
    # Groups after an exceptional first one have the same size, so the
    # first remaining job can be used to distinguish the next group.
    fixed = int(sizes.count(sizes[0]) == len(sizes))
    for rest in combinations(jobs[fixed:], sizes[0] - fixed):
        group = jobs[:fixed] + rest
        others = tuple(j for j in jobs if j not in group)
        for tail in partitions(sizes[1:], others):
            yield (group, *tail)


def partition_cost(case):
    @cache
    def totals(group):
        return tuple(map(sum, zip(*(case.weights[j] for j in group), strict=True)))

    def cost(plan):
        rows = (totals(group) for group in plan)
        return sum(max(0, max(col) - 2) for col in zip(*rows, strict=True))

    return min(map(cost, partitions(case.sizes, tuple(range(len(case.weights))))))


def optimum(case):
    if isinstance(case, Balanced):
        # The generator fills one group to T and all others to T-1 per
        # resource. The rounded mean gives a matching lower bound.
        m = len(case.sizes)
        value = sum(
            (sum(col) + m - 1) // m - 2 for col in zip(*case.weights, strict=True)
        )
        if value != case.value:
            raise ValueError("the resource means do not justify the planted value")
        return value
    if isinstance(case, Assignments):
        if case.witness is None:
            return shares.exhaustive(case.model)
        bound = shares.lower(case.model)
        if bound <= 0 or bound != shares.cost(case.model, case.witness):
            raise ValueError("the rounding bound has no matching assignment")
        return bound

    if len(case.sizes) >= 4:
        return partition_cost(case)

    # Compare every labelled placement with the prescribed sizes.
    jobs = len(case.weights)
    groups = range(len(case.sizes))
    best = None
    for where in product(groups, repeat=jobs):
        if any(where.count(i) != case.sizes[i] for i in groups):
            continue
        cost = 0
        for loads in zip(*case.weights, strict=True):
            totals = [0] * len(groups)
            for i, load in zip(where, loads, strict=True):
                totals[i] += load
            cost += max(0, max(totals) - 2)
        if best is None or cost < best:
            best = cost
    if best is None:
        raise ValueError("no feasible partition")
    return best


def mps(case):
    if isinstance(case, Assignments):
        return shares.mps(case.model)
    return peaks.mps(case.weights, case.sizes)
