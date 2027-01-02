# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check paid stops on shared vehicles with two incompatible classes."""

from math import inf, lcm
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("shared", "grouped", "copies", "uniform", "towns", "regional")


class Truck(NamedTuple):
    capacity: int
    fees: tuple[int, ...]


class Date(NamedTuple):
    demand: tuple[int, ...]
    penalty: tuple[int, ...]
    supply: tuple[int, ...]
    trucks: tuple[Truck, ...]


class Schedule(NamedTuple):
    customers: int
    sizes: tuple[int, ...]
    days: list[Date]
    copies: bool


def generate(seed, suite):
    rng = Random(seed)
    sizes = (rng.choice((1, 2)), rng.choice((2, 3)))
    if suite == "uniform":
        sizes = (1, 1)
    step = lcm(*sizes)
    n = {"towns": 3, "regional": 4}.get(suite, 2)
    goods = 3 if suite in ("grouped", "copies") else 2
    days = []
    dates = 2 if suite == "regional" else rng.randint(2, 3)
    for _ in range(dates):
        demand = tuple(
            rng.randint(0, 4 - goods if n == 2 else 1) for _ in range(n * goods)
        )
        penalty = tuple(rng.randint(2, 25) for _ in demand)
        supply = (rng.randint(0, 5), rng.randint(0, 4))
        trucks = tuple(
            Truck(step * rng.randint(1, 2), tuple(rng.randint(5, 38) for _ in range(n)))
            for _ in range(rng.randint(1, 2 if n > 2 else 3))
        )
        days.append(Date(demand, penalty, supply, trucks))
    return Schedule(n, sizes, days, suite == "copies")


def loads(truck, n, sizes, count):
    # Once the stops and the class per truck are fixed, shipments form
    # a network with integral capacities in units of that class.
    if len(sizes) != 2:
        raise ValueError("convert each product to volume before loading trucks")
    for family, size in enumerate(sizes):
        if truck.capacity % size:
            raise ValueError("the enumeration requires integral vehicle capacity")
        members = range(family * n, count, 2 * n)
        streams = [i + j for i in members for j in range(n)]

        def fill(at, remaining, load, streams):
            if at == len(streams):
                if any(load):
                    pay = sum(
                        fee for j, fee in enumerate(truck.fees) if any(load[j::n])
                    )
                    yield tuple(load), pay
                return
            j = streams[at]
            for q in range(remaining + 1):
                load[j] = q
                yield from fill(at + 1, remaining - q, load, streams)
            load[j] = 0

        yield from fill(0, truck.capacity // size, [0] * count, streams)


def by_pool(q, n, pools):
    # Products alternate between two vehicle classes. They can draw
    # on either class-wide stocks or distinct stocks per product.
    return [sum(v for j, v in enumerate(q) if (j // n) % pools == k) for k in range(pools)]


def by_class(q, n):
    return by_pool(q, n, 2)


def optimum(data):
    n, sizes, days, _ = data
    count = len(days[0].demand)
    cost = {(0,) * count: 0}
    pools = len(days[0].supply)
    left = [0] * pools
    for demand, penalty, supply, trucks in days:
        for i, q in enumerate(by_pool(demand, n, pools)):
            left[i] += supply[i] - q
        cost = {
            tuple(a + b for a, b in zip(u, demand, strict=True)): v
            for u, v in cost.items()
        }
        for truck in trucks:
            after = cost.copy()
            for load, pay in loads(truck, n, sizes, count):
                for outstanding, v in cost.items():
                    if any(q > a for q, a in zip(load, outstanding, strict=True)):
                        continue
                    key = tuple(a - q for a, q in zip(outstanding, load, strict=True))
                    after[key] = min(after.get(key, inf), v + pay)
            cost = after
        cost = {
            u: v + sum(a * b for a, b in zip(u, penalty, strict=True))
            for u, v in cost.items()
            if all(a + b >= 0 for a, b in zip(by_pool(u, n, pools), left, strict=True))
        }
    return min(cost.values())


def mps(data, order=None):
    n, sizes, days, copies = data
    rows, cols, bounds = {}, {}, {}
    for t, (demand, penalty, supply, trucks) in enumerate(days):
        sign = 1 if t % 2 else -1
        for k, rhs in enumerate(supply):
            origin = f"pool{t}_{k}"
            rows[origin] = ("E", -sign * rhs)
            cols[f"h{t}_{k}"] = {origin: -sign}
            if t:
                cols[f"h{t - 1}_{k}"][origin] = sign
        for j, q in enumerate(demand):
            row = f"order{t}_{j}"
            rows[row] = ("E", sign * q)
            cols[f"b{t}_{j}"] = {row: sign, "obj": penalty[j]}
            if t:
                cols[f"b{t - 1}_{j}"][row] = -sign
        for v, (capacity, fees) in enumerate(trucks):
            name = f"{t}_{v}"
            limit = "truck" + name
            choice = "choice" + name
            rows[limit] = ("L", 0)
            rows[choice] = ("L" if sign > 0 else "G", sign)
            cols["open" + name] = {limit: -capacity}
            bounds["open" + name] = None
            for k in range(2):
                mode = f"mode{name}_{k}"
                rows[mode] = ("L", 0)
                cols["use" + mode] = {mode: -capacity, choice: sign}
                bounds["use" + mode] = None
            for j, fee in enumerate(fees):
                visit = f"visit{name}_{j}"
                rows[visit] = ("L", 0)
                cols["z" + visit] = {visit: -capacity, "obj": fee}
                bounds["z" + visit] = None
            for j in range(len(demand)):
                k = (j // n) % 2
                size = sizes[(j // n) % len(sizes)]
                qty = f"x{name}_{j}"
                cols[qty] = {
                    limit: size,
                    f"mode{name}_{k}": size,
                    f"visit{name}_{j % n}": size,
                    f"order{t}_{j}": sign,
                    f"pool{t}_{(j // n) % len(supply)}": -sign,
                }
                if copies:
                    link = "link" + qty
                    rows[link] = ("L", 0)
                    cols[qty][link] = size
                    cols["flag" + qty] = {link: -capacity}
                    bounds["flag" + qty] = None
    if copies:
        for row, (kind, side) in list(rows.items()):
            if kind == "E":
                continue
            rows["copy" + row] = ("G" if kind == "L" else "L", -side)
            for column in cols.values():
                if row in column:
                    column["copy" + row] = -column[row]
    return binary_mps("fleet", rows, cols, bounds, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 591721)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda model: {"days": len(model.days)},
    )
