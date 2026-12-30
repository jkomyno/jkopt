# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check deliveries with shared dispatch fees, incompatible loads and scarce stock."""

from itertools import product
from math import inf
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("shared", "mixed", "separate", "families", "pooled")


class Vehicle(NamedTuple):
    capacity: int
    fee: int
    exclusive: bool


class Period(NamedTuple):
    demand: tuple[int, ...]
    penalty: tuple[int, ...]
    stock: tuple[int, ...]
    vehicles: tuple[Vehicle, ...]


def generate(seed, suite):
    rng = Random(seed)
    if suite in ("families", "pooled"):
        n = rng.randint(3, 4)
        pools = 2 if suite == "pooled" else 1
        return [
            Period(
                tuple(rng.randint(0, 2) for _ in range(n)),
                tuple(rng.randint(1, 15) for _ in range(n)),
                tuple(rng.randint(0, 6) for _ in range(pools)),
                tuple(
                    Vehicle(
                        rng.randint(2, 5),
                        rng.randint(2, 35),
                        pools == 2 or rng.choice((True, False)),
                    )
                    for _ in range(rng.randint(1, 2))
                ),
            )
            for _ in range(rng.randint(2, 4))
        ]
    periods = []
    for _ in range(rng.randint(3, 6)):
        vehicles = tuple(
            Vehicle(
                rng.randint(2, 7),
                rng.randint(5, 40),
                suite == "separate" or (suite == "mixed" and rng.choice((True, False))),
            )
            for _ in range(rng.randint(1, 3))
        )
        stock = (
            (rng.randint(0, 3), rng.randint(1, 5))
            if suite == "separate"
            else (rng.randint(0, 6),)
        )
        periods.append(
            Period(
                (rng.randint(0, 4), rng.randint(1, 4)),
                (rng.randint(1, 12), rng.randint(1, 12)),
                stock,
                vehicles,
            )
        )
    return periods


def optimum(periods):
    # With a mode fixed, each vehicle draws from one stock pool.
    # This leaves an integral network flow. Enumerate entire loads
    # directly, independent of the order in which units are delivered.
    n = len(periods[0].demand)
    pools = len(periods[0].stock)
    costs = {(0,) * n: 0}
    left = [0] * pools
    for demand, penalty, stock, vehicles in periods:
        if pools == 2 and not all(v.exclusive for v in vehicles):
            raise ValueError("separate stock requires exclusive vehicles")
        for i, qty in enumerate(stock):
            left[i] += qty - sum(demand[i::pools])
        costs = {
            tuple(a + b for a, b in zip(q, demand, strict=True)): bill
            for q, bill in costs.items()
        }
        for capacity, fee, exclusive in vehicles:
            loads = [
                load
                for load in product(range(capacity + 1), repeat=n)
                if 0 < sum(load) <= capacity
                and not (exclusive and any(load[::2]) and any(load[1::2]))
            ]
            after = costs.copy()
            for q, bill in costs.items():
                for load in loads:
                    if any(x > y for x, y in zip(load, q, strict=True)):
                        continue
                    remaining = tuple(a - b for a, b in zip(q, load, strict=True))
                    after[remaining] = min(after.get(remaining, inf), bill + fee)
            costs = after
        costs = {
            q: bill + sum(a * b for a, b in zip(q, penalty, strict=True))
            for q, bill in costs.items()
            if all(left[i] + sum(q[i::pools]) >= 0 for i in range(pools))
        }
    return min(costs.values())


def mps(periods, order=None):
    rows, cols, bounds = {}, {}, {}
    for t, (demand, penalty, stock, vehicles) in enumerate(periods):
        sign = 1 if t % 2 else -1
        for k, rhs in enumerate(stock):
            supply = f"s{t}_{k}"
            rows[supply] = ("E", -sign * rhs)
            cols[f"h{t}_{k}"] = {supply: -sign}
            if t:
                cols[f"h{t - 1}_{k}"][supply] = sign
        for k, q in enumerate(demand):
            balance = f"d{t}_{k}"
            rows[balance] = ("E", sign * q)
            cols[f"b{t}_{k}"] = {"obj": penalty[k], balance: sign}
            if t:
                cols[f"b{t - 1}_{k}"][balance] = -sign
        for i, (cap, fee, exclusive) in enumerate(vehicles):
            suffix = f"{t}_{i}"
            gate, choice = "g" + suffix, "c" + suffix
            rows[gate] = ("L" if sign > 0 else "G", 0)
            cols["z" + suffix] = {"obj": fee, gate: -sign * cap}
            bounds["z" + suffix] = None
            if exclusive:
                rows[choice] = ("L" if sign > 0 else "G", sign)
            for k in range(len(demand)):
                flow = "x" + suffix + f"_{k}"
                cols[flow] = {
                    gate: sign,
                    f"d{t}_{k}": sign,
                    f"s{t}_{k % len(stock)}": -sign,
                }
                if exclusive:
                    mode = "m" + suffix + f"_{k % 2}"
                    link = "l" + suffix + f"_{k}"
                    rows[link] = ("L", 0)
                    cols.setdefault(mode, {choice: sign})[link] = -cap
                    bounds[mode] = None
                    cols[flow][link] = 1
    return binary_mps("supply", rows, cols, bounds, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 807341)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda model: {"periods": len(model)},
    )
