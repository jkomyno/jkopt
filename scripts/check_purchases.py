"""Choice of binary routes or resource bundles with purchases in whole lots.

The reference enumerates simple paths and prices the resulting load on
each resource independently. Some formulations have a bit per directed
arc and allow extra cycles. Deleting a cycle respects conservation,
can only decrease load and leaves purchased capacity feasible.
"""

from itertools import combinations, pairwise, product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("menus", "bundles", "paths", "links", "zones", "direct", "tiers", "uniform")


NETWORKS = ("bridge", "coupled", "regional", "direct-cost", "multiple", "one-lot")


class Offer(NamedTuple):
    size: int
    price: int  # quarter units
    limit: int


class Market(NamedTuple):
    orders: list[int]
    offers: list[list[Offer]]
    choices: list[list[tuple[int, ...]]]
    endpoints: list[tuple[int, int]]
    edges: list[tuple[int, int]]
    suite: str
    coupled: bool


def paths(edges, source, target):
    def visit(i, seen, route):
        if i == target:
            yield route
            return
        for k, (a, b) in enumerate(edges):
            if i in (a, b):
                j = b if i == a else a
                if j not in seen:
                    yield from visit(j, seen | {j}, (*route, k))

    return list(visit(source, {source}, ()))


def generate(seed, suite):
    large = suite in NETWORKS
    coupled = large and suite != "bridge"
    if large:
        suite = {
            "bridge": "links",
            "coupled": "links",
            "regional": "zones",
            "direct-cost": "direct",
            "multiple": "tiers",
            "one-lot": "uniform",
        }[suite]
    if suite not in SUITES:
        raise ValueError(f"unknown capacity family {suite}")
    rng = Random(seed)
    orders = [
        rng.randint(1, 12)
        for _ in range(rng.randint(6, 8) if large else rng.randint(4, 6))
    ]
    choices, endpoints, edges = [], [], []
    if suite in ("menus", "bundles"):
        resources = rng.randint(4, 9)
        for _ in orders:
            size = 1 if suite == "menus" else rng.randint(2, 3)
            groups = list(combinations(range(resources), size))
            choices.append(rng.sample(groups, rng.randint(2, 4)))
    else:
        n = rng.randint(10, 15) if large else rng.randint(4, 6)
        cycle = list(pairwise(range(n))) + [(0, n - 1)]
        chords = sorted(set(combinations(range(n), 2)) - set(cycle))
        edges = cycle + rng.sample(chords, rng.randint(int(large), 2))
        resources = len(edges)
        for _ in orders:
            source, target = rng.sample(range(n), 2)
            endpoints.append((source, target))
            choices.append(paths(edges, source, target))

    offers = []
    for _ in range(resources):
        size = rng.randint(3, 10)
        unit = rng.randint(7, 45)
        rate = size * unit - rng.randint(1, unit * 2)
        lot = Offer(size, rate, (sum(orders) + size - 1) // size)
        if suite in ("menus", "uniform"):
            offers.append([lot])
        elif suite == "tiers":
            offers.append([Offer(2, unit * 2, 2), Offer(size + 1, rate + unit, 3), lot])
        else:
            offers.append([Offer(1, unit, rng.randint(1, size + 2)), lot])
    return Market(orders, offers, choices, endpoints, edges, suite, coupled)


def prices(offers, maximum):
    # Enumerate every combination including overbuying. Larger
    # installed quantities also cover every smaller demand.
    table = [float("inf")] * (maximum + 1)
    for amounts in product(*(range(v.limit + 1) for v in offers)):
        supply = min(maximum, sum(y * v.size for y, v in zip(amounts, offers)))
        cost = sum(y * v.price for y, v in zip(amounts, offers))
        table[supply] = min(table[supply], cost)
    for k in reversed(range(maximum)):
        table[k] = min(table[k], table[k + 1])
    return table


def optimum(model):
    tables = [prices(v, sum(model.orders)) for v in model.offers]
    best = float("inf")
    for routes in product(*model.choices):
        load = [0] * len(tables)
        for amount, route in zip(model.orders, routes):
            for r in route:
                load[r] += amount
        best = min(best, sum(t[k] for t, k in zip(tables, load)))
    return best / 4


def mps(model, order=None):
    rows = {f"r{i}": ("L", 0) for i in range(len(model.offers))}
    columns, bounds = {}, {}
    if model.suite in ("menus", "bundles", "paths"):
        for j, choices in enumerate(model.choices):
            rows[f"pick{j}"] = ("E", 1)
            for k, choice in enumerate(choices):
                x = f"x{j}_{k}"
                columns[x] = {f"pick{j}": 1}
                columns[x].update({f"r{i}": model.orders[j] for i in choice})
                bounds[x] = None
    else:
        for j, (source, target) in enumerate(model.endpoints):
            for i, (a, b) in enumerate(model.edges):
                for u, v in ((a, b), (b, a)):
                    if u == target or v == source:
                        continue
                    x = f"x{j}_{u}_{v}"
                    for h in (u, v):
                        rows[f"f{j}_{h}"] = ("E", int(h == source) - int(h == target))
                    columns[x] = {
                        f"f{j}_{u}": 1,
                        f"f{j}_{v}": -1,
                        f"r{i}": model.orders[j],
                    }
                    bounds[x] = None

    for i, offers in enumerate(model.offers):
        bill = "obj"
        if model.suite != "direct":
            group = i // 2 if model.suite == "zones" else i
            bill = f"b{group}"
            rows[bill] = ("E", 0)
            columns[f"c{group}"] = {bill: -1, "obj": 1}
        for k, offer in enumerate(offers):
            y = f"y{i}_{k}"
            columns[y] = {bill: offer.price / 4, f"r{i}": -offer.size}
            bounds[y] = (0, offer.limit)
    if model.coupled:
        # A route crosses the boundary of each of its endpoints at
        # least once. These redundant bounds share purchase columns.
        vertices = {v for edge in model.edges for v in edge}
        for v in sorted(vertices):
            demand = sum(
                k for k, ends in zip(model.orders, model.endpoints) if v in ends
            )
            if demand == 0:
                continue
            row = f"g{v}"
            rows[row] = ("G", demand)
            for i, edge in enumerate(model.edges):
                if v in edge:
                    for k, offer in enumerate(model.offers[i]):
                        columns[f"y{i}_{k}"][row] = offer.size
    return binary_mps("CAPACITY", rows, columns, bounds, order)
