# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Labelled partitions and absolute deviations with independent optima."""

from itertools import product
from random import Random
from typing import NamedTuple

import check_peak_partitions as peaks
import check_proportions as shares

SUITES = ("groups", "shares", "rounding")


class Groups(NamedTuple):
    sizes: tuple[int, ...]
    weights: list[list[int]]


class Assignments(NamedTuple):
    model: shares.Problem
    witness: list[int] | None


def generate(seed, suite):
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


def optimum(case):
    if isinstance(case, Assignments):
        if case.witness is None:
            return shares.exhaustive(case.model)
        bound = shares.lower(case.model)
        if bound <= 0 or bound != shares.cost(case.model, case.witness):
            raise ValueError("the rounding bound has no matching assignment")
        return bound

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
