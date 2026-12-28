# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Vary fixed charges, response sets, capacity rows and convex load prices."""

from random import Random
from typing import NamedTuple

from compare_known_milp import highs_objective, panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Routes(NamedTuple):
    rows: dict
    cols: dict
    binary: dict
    demands: int
    responses: int
    resources: int


def generate(seed, suite):
    rng = Random(seed)
    rows, cols, binary = {}, {}, {}
    feeding = rng.randint(1, 3)
    demands = feeding + rng.randint(1, 4)
    responses = rng.randint(1, 4)
    resources = rng.randint(3, 10)
    amounts = [rng.randint(3, 18) for _ in range(demands)]
    total = sum(amounts)
    primary, branches = [], []

    def gated(name, fee, cost, cap):
        gate, switch = "g" + name, "s" + name
        rows[gate] = ("L", 0)
        cols[name] = {gate: 1}
        cols[switch] = {gate: -cap}
        if cost:
            cols[name]["obj"] = cost
        if fee:
            cols[switch]["obj"] = fee
        binary[switch] = None

    for i, qty in enumerate(amounts):
        names = [f"p{i}_{j}" for j in range(rng.randint(2, 4))]
        primary.append(names)
        demand = f"d{i}"
        rows[demand] = ("E", qty)
        for j, name in enumerate(names):
            gated(
                name,
                rng.randint(1, 9),
                rng.randint(0, 20) / 8,
                rng.choice([qty, total]),
            )
            cols[name][demand] = 1
        if suite == "split" and i == 0:
            rows["limit"] = ("L", qty - 0.5)
            cols[names[0]]["limit"] = 1
            cols[names[0]]["obj"] = 0.125
            for name in names[1:]:
                cols[name]["obj"] = rng.randint(5, 9)
        elif rng.choice([True, False]):
            key = f"pack{i}"
            rows[key] = ("L", 3)
            for name in names:
                cols["s" + name][key] = 2

    for k in range(responses):
        names = [f"b{k}_{t}" for t in range(rng.randint(2, 4))]
        branches.append(names)
        balance, choice = f"r{k}", f"c{k}"
        rows[balance] = ("E", 0)
        rows[choice] = ("E", 1)
        for routes in primary[:feeding]:
            for name in rng.sample(routes, rng.randint(1, len(routes) - 1)):
                cols[name][balance] = -1
        for name in names:
            gated(name, 0, rng.randint(0, 8) / 16, total)
            cols[name][balance] = 1
            cols["s" + name][choice] = 1

    for z in range(resources):
        usage = {}
        for routes in [*primary, rng.choice(branches)]:
            for name in rng.sample(routes, rng.randint(1, len(routes))):
                usage[name] = rng.choice([0.5, 1, 2])
        peak = f"z{z}"
        cols[peak] = {"obj": rng.randint(1, 4) / 2}
        if rng.randrange(2):
            # Leave a feasible packing by allowing at least the load
            # when all demands and responses take their last route.
            safe = sum(q * usage.get(g[-1], 0) for q, g in zip(amounts, primary))
            safe += sum(amounts[:feeding]) * max(usage.get(g[-1], 0) for g in branches)
            cap = f"u{z}"
            rows[cap] = ("L", max(safe, total * rng.randint(2, 6) / 4))
            for name, value in usage.items():
                cols[name][cap] = value
        slopes = [1 / 32, 1 / 8, 1 / 4, 1]
        intercept = 0
        for j, slope in enumerate(slopes[: rng.randint(2, 4)]):
            if j:
                intercept -= (slope - slopes[j - 1]) * total * j / 2
            key = f"t{z}_{j}"
            rows[key] = ("G", intercept)
            cols[peak][key] = 1
            for name, value in usage.items():
                cols[name][key] = -slope * value
    for key, (kind, rhs) in list(rows.items()):
        if rng.randrange(2):
            rows[key] = ({"L": "G", "G": "L", "E": "E"}[kind], -rhs)
            for col in cols.values():
                if key in col:
                    col[key] *= -1
    return Routes(rows, cols, binary, demands, responses, resources)


def mps(model, order=None):
    return binary_mps("routes", model.rows, model.cols, model.binary, order)


def dimensions(case):
    return {
        "demands": case.demands,
        "responses": case.responses,
        "resources": case.resources,
    }


if __name__ == "__main__":
    opts = panel_options(__doc__, ("mixed", "split"), 470231)
    panel = seeded_panel(generate, lambda model: highs_objective(mps(model)))
    run_panel(opts, panel, mps, dimensions, reference_field="highs_objective")
