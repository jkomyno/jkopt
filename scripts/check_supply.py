# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check deliveries with shared dispatch fees, incompatible loads and scarce stock."""

from math import inf
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("shared", "mixed", "separate")


class Vehicle(NamedTuple):
    capacity: int
    fee: int
    exclusive: bool


class Period(NamedTuple):
    demand: tuple[int, int]
    penalty: tuple[int, int]
    stock: tuple[int, ...]
    vehicles: tuple[Vehicle, ...]


def generate(seed, suite):
    rng = Random(seed)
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
    # Once the binary choices are fixed, shipments form a flow network.
    # A shared pool feeds vehicles before the demand streams split. With
    # separate pools each vehicle can serve only one stream. Integral
    # capacities therefore admit an optimal integral shipment.
    costs = {(0, 0): 0}
    left = right = 0
    for (da, db), (pa, pb), stock, vehicles in periods:
        if len(stock) == 2:
            if not all(v.exclusive for v in vehicles):
                raise ValueError("separate stock requires exclusive vehicles")
            left += stock[0] - da
            right += stock[1] - db
        else:
            left += stock[0] - da - db
        costs = {(a + da, b + db): v for (a, b), v in costs.items()}
        for capacity, fee, exclusive in vehicles:
            after = costs.copy()
            for (a, b), v in costs.items():
                for x in range(min(a, capacity) + 1):
                    for y in range(min(b, capacity - x) + 1):
                        if (not x and not y) or (x and y and exclusive):
                            continue
                        i, j = a - x, b - y
                        if len(stock) == 1:
                            if left + i + j < 0:
                                continue
                        elif left + i < 0 or right + j < 0:
                            continue
                        after[i, j] = min(after.get((i, j), inf), v + fee)
            costs = after
        for a, b in costs:
            costs[a, b] += pa * a + pb * b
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
            for k in range(2):
                flow = "x" + suffix + f"_{k}"
                cols[flow] = {
                    gate: sign,
                    f"d{t}_{k}": sign,
                    f"s{t}_{k % len(stock)}": -sign,
                }
                if exclusive:
                    mode = "m" + suffix + f"_{k}"
                    link = "l" + suffix + f"_{k}"
                    rows[link] = ("L", 0)
                    cols[mode] = {choice: sign, link: -cap}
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
