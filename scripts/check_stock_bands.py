"""Integer stock balances in different units, with priced extra capacity.

Enumerate consecutive stock pairs independently of the row scaling,
column order and signs used in the MPS file. Some models add a budget
below the minimum cost to test an infeasibility claim.
"""

from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("whole", "scaled", "signed", "bands", "long")


class Link(NamedTuple):
    unit: int
    rates: tuple[int, int]
    offsets: tuple[int, int]
    limit: int
    supply: int
    usage: int
    spare: int
    demand: int
    prices: tuple[int, int, int]
    scales: tuple[float, float]


class Flow(NamedTuple):
    stocks: tuple[tuple[int, int], ...]
    links: tuple[Link, ...]
    terminal: int
    budget: int | None


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown stock balance {suite}")
    rng = Random(seed)
    n = rng.randint(10, 15) if suite == "long" else rng.randint(4, 8)
    base = [rng.randint(14, 38) for _ in range(n + 1)]
    stocks = tuple((v - rng.randint(2, 12), v + rng.randint(2, 15)) for v in base)
    links = []
    for x, y in zip(base[:-1], base[1:], strict=True):
        unit = rng.choice((3, 4, 5, 7, 8, 10, 12, 16))
        rate = rng.randint(1, unit - 1)
        if suite == "signed":
            rate = rng.choice((-rate, unit + rate))
        rates = (rate, rate)
        width = 0
        if suite == "bands":
            rates = (rate, rate + rng.choice((-1, 0, 1)))
            width = rng.randrange(unit)
        limit = rng.randint(7, 23)
        flow = rng.randint(1, limit - 1)
        shift = unit * (y - flow)
        offsets = (shift - rates[0] * x - width, shift - rates[1] * x + width)
        supply, usage, spare = rng.randint(7, 18), rng.randint(2, 11), rng.randint(1, 6)
        demand = supply * x - usage * flow + rng.randint(-15, spare * x)
        prices = (rng.randint(5, 32), rng.randint(1, 19), rng.randint(1, 9))
        scales = (1, 1)
        if suite != "whole":
            scale = rng.choice((-0.125, -0.5, 0.25, 0.0625))
            scales = (scale, rng.choice((-4, -0.25, 0.125, 3))) if suite == "bands" else (scale, scale)
        links.append(Link(unit, rates, offsets, limit, supply, usage, spare, demand, prices, scales))

    example = Flow(stocks, tuple(links), rng.randint(1, 17), None)
    if seed % 2:
        example = example._replace(budget=minimum(example) - rng.randint(1, 17))
    return example


def minimum(example):
    costs = {x: 0 for x in range(example.stocks[0][0], example.stocks[0][1] + 1)}
    for link, (lo, hi) in zip(example.links, example.stocks[1:], strict=True):
        next_costs = {}
        for x, before in costs.items():
            low, high = (a * x + b for a, b in zip(link.rates, link.offsets, strict=True))
            for y in range(lo, hi + 1):
                # low <= unit * (y - flow) <= high. Both the flow price
                # and the capacity needed for it are nondecreasing.
                flow = max(0, y - high // link.unit)
                if flow > link.limit or link.unit * (y - flow) < low:
                    continue
                extra = max(0, link.demand - link.supply * x + link.usage * flow)
                if extra > link.spare * x:
                    continue
                a, b, c = link.prices
                price = before + a * x + b * flow + c * extra
                if y not in next_costs or price < next_costs[y]:
                    next_costs[y] = price
        costs = next_costs
    return min(price + x * example.terminal for x, price in costs.items())


def optimum(example):
    price = minimum(example)
    if example.budget is not None and price > example.budget:
        return None
    return price


def mps(example, order=None):
    rows = {}
    columns = {f"x{i}": {} for i in range(len(example.stocks))}
    bounds = dict(zip(columns, example.stocks, strict=True))
    for t, link in enumerate(example.links):
        x, y, move, extra = f"x{t}", f"x{t + 1}", f"q{t}", f"e{t}"
        lower, upper = f"d{t}", f"u{t}"
        rows[lower], rows[upper] = ("G", link.demand), ("L", 0)
        a, b, c = link.prices
        columns[x].update({"obj": a, lower: link.supply, upper: -link.spare})
        columns[move] = {"obj": b, lower: -link.usage}
        columns[extra] = {"obj": c, lower: 1, upper: 1}
        bounds[move] = (0, link.limit)
        sides = list(zip(link.rates, link.offsets, link.scales, strict=True))
        for k, (rate, offset, scale) in enumerate(sides):
            if sides[0] == sides[1]:
                if k:
                    break
                sense = "E"
            else:
                sense = "G" if (k == 0) == (scale > 0) else "L"
            name = f"b{t}_{k}"
            rows[name] = (sense, offset * scale)
            if rate:
                columns[x][name] = -rate * scale
            columns[y][name] = link.unit * scale
            columns[move][name] = -link.unit * scale
    columns[f"x{len(example.links)}"]["obj"] = example.terminal
    if example.budget is not None:
        rows["budget"] = ("L", example.budget)
        for column in columns.values():
            column["budget"] = column["obj"]
    return binary_mps("flow", rows, columns, bounds, order)
