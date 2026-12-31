"""Exact controls for alternative dependencies with positive increments.

Each active rule requires one quantity to cover a positive constant
plus a weighted sum of other nonnegative quantities. Input weights
are positive integers. A directed cycle is impossible, even though
the quantities themselves are continuous. In a topological order the
least solution for a fixed choice is obtained by forward substitution.
"""

from graphlib import CycleError, TopologicalSorter
from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("sums", "bundles")


class Requirement(NamedTuple):
    target: int
    extra: int
    inputs: tuple[tuple[int, int], ...]


class Case(NamedTuple):
    caps: tuple[int, ...]
    tails: tuple[int, ...]
    prices: tuple[int, ...]
    peak: int
    groups: tuple[tuple[tuple[Requirement, ...], ...], ...]


def least(n, rules):
    graph = TopologicalSorter()
    by_output = [[] for _ in range(n)]
    for rule in rules:
        graph.add(rule.target, *(i for i, _ in rule.inputs))
        by_output[rule.target].append(rule)
    x = [0] * n
    try:
        for j in graph.static_order():
            for rule in by_output[j]:
                x[j] = max(x[j], rule.extra + sum(c * x[i] for i, c in rule.inputs))
    except CycleError:
        return None
    return x


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown dependency family {suite}")
    rng = Random(seed)
    n = rng.randint(4, 7)
    groups, witness = [], []
    for _ in range(rng.randint(3, 6)):
        members = rng.sample(range(n), rng.randint(3, 4))
        arms = []
        # One arm per group follows a common acyclic ordering.
        for j in range(rng.randint(2, 3)):
            target = max(members) if j == 0 else rng.choice(members)
            others = [i for i in members if i != target]
            rules = []
            for _ in range(2 if suite == "bundles" else 1):
                sources = rng.sample(others, rng.randint(2, len(others)))
                pairs = tuple((i, rng.choice((1, 1, 2))) for i in sources)
                rules.append(Requirement(target, rng.randint(1, 5), pairs))
            if j == 0:
                witness.extend(rules)
            arms.append(tuple(rules))
        rng.shuffle(arms)
        groups.append(tuple(arms))
    caps = tuple(x + rng.randint(2, 15) for x in least(n, witness))
    tails = tuple(rng.randint(0, 7) for _ in range(n))
    prices = tuple(rng.randint(1, 15) for _ in range(n))
    return Case(caps, tails, prices, rng.randint(1, 100), tuple(groups))


def optimum(case):
    best = None
    for arms in product(*case.groups):
        rules = (r for arm in arms for r in arm)
        x = least(len(case.caps), rules)
        if x is None or any(v > c for v, c in zip(x, case.caps, strict=True)):
            continue
        peak = max(v + t for v, t in zip(x, case.tails, strict=True))
        cost = sum(v * c for v, c in zip(x, case.prices, strict=True))
        value = case.peak * peak + cost
        best = value if best is None else min(best, value)
    if best is None:
        raise ValueError("no feasible choices")
    return best


def mps(case, order=None):
    rows, cols, bounds = {}, {"t": {"obj": case.peak}}, {}
    for i, cost in enumerate(case.prices):
        link = f"link{i}"
        rows[link] = ("G", case.tails[i])
        cols["t"][link] = 1
        cols[f"x{i}"] = {"obj": cost, link: -1}
        bounds[f"x{i}"] = case.caps[i]
    for i, group in enumerate(case.groups):
        pick = f"pick{i}"
        rows[pick] = ("E", 1)
        for j, arm in enumerate(group):
            z = f"z{i}_{j}"
            cols[z] = {pick: 1}
            bounds[z] = None
            for k, (output, extra, inputs) in enumerate(arm):
                limit = extra + sum(a * case.caps[u] for u, a in inputs)
                row = f"r{i}_{j}_{k}"
                rows[row] = ("G", extra - limit)
                cols[z][row] = -limit
                cols[f"x{output}"][row] = 1
                for u, a in inputs:
                    cols[f"x{u}"][row] = -a
    return binary_mps("dependencies", rows, cols, bounds, order)
