"""Minimum cost cover with a spending limit and signed side constraints."""

from itertools import combinations
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("links", "groups", "ties")


class Cover(NamedTuple):
    prices: tuple[int, ...]
    required: int
    # Each row has an integral upper side, possibly negative.
    limits: tuple[tuple[tuple[int, ...], int], ...]
    budget: int
    total: bool
    slacks: bool


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown costed cover {suite}")
    rng = Random(seed)
    rows = []
    if suite == "links":
        vertices = rng.randint(5, 7)
        pairs = list(combinations(range(vertices), 2))
        n = len(pairs)
        required = vertices + rng.randrange(3)
        # Keep a spanning cycle feasible, then consider other edges.
        witness = {i for i, (a, b) in enumerate(pairs) if (b - a) % vertices in (1, vertices - 1)}
        witness.update(rng.sample(sorted(set(range(n)) - witness), required - vertices))
        for vertex in range(vertices):
            rows.append((tuple(-int(vertex in e) for e in pairs), -2))
        for triangle in combinations(range(vertices), 3):
            edges = [pairs.index(edge) for edge in combinations(triangle, 2)]
            for negative in edges:
                if rng.randrange(2):
                    continue
                row = [0] * n
                for j in edges:
                    row[j] = -1 if j == negative else 1
                if sum(row[j] for j in witness) <= 1:
                    rows.append((tuple(row), 1))
    else:
        n = rng.randint(12, 19)
        required = rng.randint(3, 7)
        witness = set(rng.sample(range(n), required + rng.randrange(2)))
        for _ in range(rng.randint(5, 15)):
            row = tuple(-rng.choice((0, 0, 1, 1, 3)) for _ in range(n))
            limit = sum(row[j] for j in witness)
            if limit < 0:
                rows.append((row, limit + rng.randrange(min(3, -limit))))

    for _ in range(rng.randint(n, 2 * n)):
        positive, negative = rng.randint(2, 4), rng.randint(1, 3)
        row = [0] * n
        for k, j in enumerate(rng.sample(range(n), positive + negative)):
            row[j] = 1 if k < positive else -1
        limit = max(sum(row[j] for j in witness), rng.randrange(positive))
        if limit < positive:
            rows.append((tuple(row), limit))
    prices = tuple(rng.randint(1, 4 if suite == "ties" else 85) for _ in range(n))
    budget = sum(prices[j] for j in witness) + rng.randrange(12)
    return Cover(prices, required, tuple(rows), budget, bool(seed & 1), bool(seed & 2))


def optimum(model):
    """Enumerate subsets by increasing price and check the original rows."""
    n = len(model.prices)
    order = sorted(range(n), key=model.prices.__getitem__)
    best = model.budget + 1
    chosen = []

    def visit(i, cost):
        nonlocal best
        if len(chosen) >= model.required and all(
            sum(row[j] for j in chosen) <= hi for row, hi in model.limits
        ):
            best = cost
            return
        need = max(1, model.required - len(chosen))
        for k in range(i, n - need + 1):
            if cost + sum(model.prices[j] for j in order[k : k + need]) >= best:
                break
            j = order[k]
            chosen.append(j)
            visit(k + 1, cost + model.prices[j])
            chosen.pop()

    visit(0, 0)
    if best > model.budget:
        raise ValueError("no cover within the spending limit")
    return best


def mps(model, order=None):
    rows = {"count": ("G", model.required), "price": ("L", model.budget)}
    columns = {f"x{j}": {"count": 1, "price": p} for j, p in enumerate(model.prices)}
    bounds = {key: None for key in columns}
    if model.total:
        rows["price"] = ("E", 0)
        columns["total"] = {"obj": 1, "price": -1}
        bounds["total"] = model.budget
    else:
        for j, value in enumerate(model.prices):
            columns[f"x{j}"]["obj"] = value
    for i, (terms, limit) in enumerate(model.limits):
        key = f"side{i}"
        rows[key] = ("E" if model.slacks else "L", limit)
        for j, v in enumerate(terms):
            if v:
                columns[f"x{j}"][key] = v
        if model.slacks:
            columns[f"s{i}"] = {key: 1}
            bounds[f"s{i}"] = limit - sum(min(v, 0) for v in terms)
    return binary_mps("cover", rows, columns, bounds, order)
