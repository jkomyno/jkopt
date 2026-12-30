# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate customer loads on vehicles with indivisible space and divisible goods."""

from fractions import Fraction
from itertools import accumulate, product
from math import inf
from random import Random

from check_shared_vehicles import Date, Schedule, Truck, mps
from compare_known_milp import panel_options, run_panel, seeded_panel

SUITES = ("fractional", "limited", "grouped", "convoys", "staggered")


def generate(seed, suite):
    rng = Random(seed)
    n = rng.randint(5, 7)
    days = []
    sizes = (rng.choice((2, 3)), rng.choice((2, 3, 4)))
    goods = 3 if suite == "grouped" else 2
    periods = 3 if suite == "staggered" else 2
    for t in range(periods):
        demand = tuple(rng.randint(0, 1) for _ in range(goods * n))
        penalty = tuple(rng.randint(5, 32) for _ in demand)
        supply = tuple(
            rng.randint(0, 3) if suite == "limited" else rng.randint(3, 8)
            for _ in sizes
        )
        if suite == "convoys":
            capacity = (1, 3, 4)
        elif suite == "staggered":
            capacity = (1, 2)
        else:
            capacity = (rng.randint(2, 4), rng.randint(3, 6))
        trucks = tuple(
            Truck(q, tuple(rng.randint(1, 17) + i * 2 for _ in range(n)))
            for i, q in enumerate(capacity)
        )
        days.append(Date(demand, penalty, supply, trucks))
    return Schedule(n, sizes, days, suite == "grouped")


def offers(data, k, j):
    """Minimum customer bill for each vector of occupied spaces.

    Each opening is charged once regardless of how many compatible
    products it carries. Multiplying prices by the class size keeps
    every cost integral, including when a single unit is split.
    """
    n, size = data.customers, data.sizes[k]
    items = range(k * n + j, len(data.days[0].demand), 2 * n)
    table = {}
    loads = []

    def fill(t, v, bill, outstanding):
        if t == len(data.days):
            key = tuple(loads)
            table[key] = min(bill, table.get(key, inf))
            return
        day = data.days[t]
        if v == 0:
            outstanding = tuple(
                q + day.demand[i] * size
                for q, i in zip(outstanding, items, strict=True)
            )
        if v == len(day.trucks):
            delay = sum(
                q * day.penalty[i] for q, i in zip(outstanding, items, strict=True)
            )
            fill(t + 1, 0, bill + delay, outstanding)
            return
        truck = day.trucks[v]
        for amounts in product(
            *(range(min(truck.capacity, q) + 1) for q in outstanding)
        ):
            used = sum(amounts)
            if used > truck.capacity:
                continue
            left = tuple(q - x for q, x in zip(outstanding, amounts, strict=True))
            loads.append(used)
            fill(t, v + 1, bill + (size * truck.fees[j] if used else 0), left)
            loads.pop()

    fill(0, 0, 0, (0,) * len(items))
    return table


def class_costs(data, k):
    """Keep the cheapest assignment for each set of vehicles in use."""
    capacity = tuple(v.capacity for d in data.days for v in d.trucks)
    if len(capacity) > 16:
        raise ValueError("too many vehicles for subset enumeration")
    stock = tuple(accumulate(d.supply[k] * data.sizes[k] for d in data.days))
    ends = tuple(accumulate(len(d.trucks) for d in data.days))
    # Pack independent bounded coordinates into bytes. Subtraction
    # preserves every high bit exactly when all loads fit. Add the
    # cumulative shipment at each deadline as an extra coordinate.
    limits = (*capacity, *stock)
    if max(limits) >= 128:
        raise ValueError("capacities must fit in seven bits")
    mask = int.from_bytes(bytes([128]) * len(limits), "little")
    space = mask + int.from_bytes(bytes(limits), "little")
    costs = {0: 0}
    for j in range(data.customers):
        after = {}
        for loads, fee in offers(data, k, j).items():
            used = (*loads, *(sum(loads[:end]) for end in ends))
            if any(q > cap for q, cap in zip(used, limits, strict=True)):
                continue
            increment = int.from_bytes(bytes(used), "little")
            left = space - increment
            for key, price in costs.items():
                if (left - key) & mask != mask:
                    continue
                target = key + increment
                after[target] = min(after.get(target, inf), price + fee)
        costs = after
    result = [inf] * (1 << len(capacity))
    for key, price in costs.items():
        subset = sum(1 << v for v in range(len(capacity)) if (key >> (8 * v)) & 127)
        result[subset] = min(result[subset], price)
    return result


def optimum(data):
    """Return the exact cost as a rational number.

    With the vehicle and fee switches fixed, each class is a network
    of stock, delivery and unfilled demand in volume units. Integral
    capacities give an integral optimum in these units. Enumerate
    every volume split, including repeated stops. A vehicle belongs
    to at most one class, and it may stay idle.
    """
    a, b = (class_costs(data, k) for k in range(2))
    # For every assignment to the first class, the other class may
    # use any subset of the remaining vehicles.
    full = len(a) - 1
    for i in range(full.bit_length()):
        bit = 1 << i
        for m in range(1, len(a)):
            if m & bit:
                b[m] = min(b[m], b[m ^ bit])
    x, y = data.sizes
    return Fraction(
        min(price * y + b[full ^ m] * x for m, price in enumerate(a)), x * y
    )


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 530749)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda model: {"days": len(model.days)},
    )
