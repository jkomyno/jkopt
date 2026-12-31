"""Small integer allocation models with overlapping groups of three.

Each continuous variable pays the larger of two affine surcharges
and zero. Enumerating all allocations checks the optimum independently
of any graph ordering or elimination in the solver.
"""

from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("hub", "fan", "pieces", "mixed")


class Group(NamedTuple):
    items: tuple[int, int, int]
    weights: tuple[int, int, int]
    limit: int
    pair: tuple[int, int]
    charges: tuple[tuple[int, int, int], ...]
    price: int


class Allocation(NamedTuple):
    domains: tuple[tuple[int, int], ...]
    costs: tuple[int, ...]
    groups: tuple[Group, ...]
    budget: int | None


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown group pattern {suite}")
    rng = Random(seed)
    n = 6 if suite == "pieces" else rng.randint(4, 7)
    lows = [rng.randint(-5, 3) for _ in range(n)]
    domains = tuple((l, l + rng.randint(2, 3)) for l in lows)
    values = tuple(rng.randint(l, u) for l, u in domains)

    def signed():
        return rng.choice((-7, -4, -1, 2, 3, 5))

    costs = tuple(signed() for _ in range(n))
    if suite == "pieces":
        triples = [(0, 1, 2), (3, 4, 5)]
    else:
        pairs = [(0, 1)]
        triples = []
        for j in range(2, n):
            if suite == "hub":
                a, b = 0, 1
            elif suite == "fan":
                a, b = 0, j - 1
            else:
                a, b = rng.choice(pairs)
            triples.append((a, b, j))
            pairs.extend(((a, j), (b, j)))

    groups = []
    for items in triples:
        weights = (signed(), signed(), signed())
        limit = sum(w * values[j] for j, w in zip(items, weights, strict=True))
        pair = tuple(rng.sample(items, 2))
        charges = tuple((signed(), signed(), rng.randint(-7, 7)) for _ in range(2))
        groups.append(Group(items, weights, limit, pair, charges, rng.randint(1, 7)))
    model = Allocation(domains, costs, tuple(groups), None)
    if seed % 3 == 0:
        model = model._replace(budget=minimum(model) - rng.randint(1, 9))
    return model


def minimum(model):
    best = None
    for x in product(*(range(l, h + 1) for l, h in model.domains)):
        cost = sum(a * b for a, b in zip(model.costs, x, strict=True))
        for group in model.groups:
            used = sum(x[j] * w for j, w in zip(group.items, group.weights, strict=True))
            if used > group.limit:
                break
            j, k = group.pair
            amount = max(a * x[j] + b * x[k] + c for a, b, c in group.charges)
            cost += group.price * max(0, amount)
        else:
            if best is None or cost < best:
                best = cost
    if best is None:
        raise ValueError("the planted allocation was lost")
    return best


def optimum(model):
    cost = minimum(model)
    if model.budget is not None and cost > model.budget:
        return None
    return cost


def mps(model, order=None):
    rows = {}
    columns = {f"x{i}": {"obj": c} for i, c in enumerate(model.costs)}
    bounds = dict(zip(columns, model.domains, strict=True))
    for i, group in enumerate(model.groups):
        label, extra = f"g{i}", f"s{i}"
        rows[label] = ("L", group.limit)
        for j, w in zip(group.items, group.weights, strict=True):
            columns[f"x{j}"][label] = w
        columns[extra] = {"obj": group.price}
        j, k = group.pair
        for t, (a, b, c) in enumerate(group.charges):
            r = f"f{i}_{t}"
            rows[r] = ("L", -c)
            columns[f"x{j}"][r] = a
            columns[f"x{k}"][r] = b
            columns[extra][r] = -1
    if model.budget is not None:
        rows["budget"] = ("L", model.budget)
        for column in columns.values():
            column["budget"] = column["obj"]
    return binary_mps("local", rows, columns, bounds, order)
