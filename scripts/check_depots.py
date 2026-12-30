# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Benchmark delivery choices against independent assignments and visit orders."""

from functools import cache
from itertools import pairwise, permutations, product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Distribution(NamedTuple):
    loads: list[int]
    capacity: list[int]
    opening: list[int]
    handling: list[list[int]]
    costs: list[dict[tuple[int, int], int]]
    reserves: bool = False


def generate(seed, suite):
    rng = Random(seed)
    n = rng.randint(3, 7)
    depots = rng.randint(1, 3)
    fleet = rng.randint(2, 3)
    sparse = suite in ("sparse", "sparse-reserves")
    loads = [rng.randint(1, 3) if sparse else 1 for _ in range(n)]
    opening = [rng.randint(5, 65) for _ in range(depots)]
    handling = [[rng.randint(0, 15) for _ in loads] for _ in opening]
    points = [(rng.randint(0, 40), rng.randint(0, 40)) for _ in range(n + depots)]
    order = rng.sample(range(n), n)
    capacity, costs = [], []
    for k in range(fleet):
        group = order[k::fleet]
        capacity.append(sum(loads[i] for i in group) + rng.randrange(2))
        keep = set(pairwise(group))
        factor = rng.randint(1, 3)
        entry = [rng.randint(0, 6) for _ in points]
        edges = {}
        for u, (x, y) in enumerate(points):
            for v, (a, b) in enumerate(points):
                if u == v:
                    continue
                if sparse:
                    if u < n and v < n and (u, v) not in keep and rng.randrange(3) == 0:
                        continue
                    edges[u, v] = factor * (abs(x - a) + abs(y - b)) + entry[v]
                elif u < n or v < n:
                    edges[u, v] = rng.randint(1, 85)
        costs.append(edges)
    return Distribution(
        loads, capacity, opening, handling, costs, suite.endswith("-reserves")
    )


def optimum(case):
    # Assign customers to vans, then choose the open sites and minimize
    # each nonempty trip independently. In sparse cases a return via
    # another site cannot beat a direct return by the triangle inequality.
    n = len(case.loads)
    fleet = range(len(case.costs))
    sites = range(len(case.opening))
    infinity = float("inf")

    @cache
    def trip(k, customers, d):
        prices = case.costs[k]
        depot = n + d
        return sum(case.handling[d][i] for i in customers) + min(
            sum(prices.get(edge, infinity) for edge in pairwise((depot, *order, depot)))
            for order in permutations(customers)
        )

    best = infinity
    for assignment in product(fleet, repeat=n):
        trips = [tuple(i for i, v in enumerate(assignment) if v == k) for k in fleet]
        if any(sum(case.loads[i] for i in trips[k]) > case.capacity[k] for k in fleet):
            continue
        for mask in range(1, 1 << len(sites)):
            opened = [d for d in sites if mask & (1 << d)]
            cost = sum(case.opening[d] for d in opened)
            cost += sum(
                min(trip(k, trips[k], d) for d in opened) for k in fleet if trips[k]
            )
            best = min(cost, best)
    if best == infinity:
        raise ValueError("no feasible delivery plan")
    return best


def mps(case, order=None):
    n = len(case.loads)
    rows, cols = {}, {}
    for i in range(n):
        rows[f"visit{i}"] = ("E", 1)
    for mask in range(1, 1 << n):
        rows[f"enter{mask}"] = ("G", 1)
    for d, fee in enumerate(case.opening):
        row = f"open{d}"
        rows[row] = ("L", 0)
        cols[f"z{d}"] = {"obj": fee, row: -n}
        for i, charge in enumerate(case.handling[d]):
            column = {row: 1}
            if charge:
                column["obj"] = charge
            cols[f"y{d}_{i}"] = column
    for k, prices in enumerate(case.costs):
        rows[f"load{k}"] = ("L", case.capacity[k])
        rows[f"back{k}"] = ("L", 1)
        for i in range(n + len(case.opening)):
            rows[f"flow{k}_{i}"] = ("E", 0)
        for d in range(len(case.opening)):
            # Reserving a van for an extra job consumes a service slot at
            # this site. It is optional and saves no money. Every original
            # plan extends with zero reserves, so the optimum is unchanged.
            if case.reserves:
                cols[f"reserve{k}_{d}"] = {f"serve{k}_{d}_{i}": 1 for i in range(n)}
            for i in range(n):
                trigger = f"serve{k}_{d}_{i}"
                rows[trigger] = ("L", 1)
                cols[f"y{d}_{i}"][trigger] = -1
        for (u, v), cost in prices.items():
            col = {f"flow{k}_{u}": 1, f"flow{k}_{v}": -1}
            if cost:
                col["obj"] = cost
            if u < n:
                col[f"visit{u}"] = 1
                col[f"load{k}"] = case.loads[u]
                if v >= n:
                    col[f"back{k}"] = 1
                for d in range(len(case.opening)):
                    col[f"serve{k}_{d}_{u}"] = 1
            else:
                for i in range(n):
                    col[f"serve{k}_{u - n}_{i}"] = 1
            if v < n:
                for mask in range(1, 1 << n):
                    if (mask >> v) & 1 and not (mask >> u) & 1:
                        col[f"enter{mask}"] = 1
            cols[f"x{k}_{u}_{v}"] = col
    return binary_mps("distribution", rows, cols, dict.fromkeys(cols), order)


if __name__ == "__main__":
    opts = panel_options(
        __doc__, ["dense", "sparse", "dense-reserves", "sparse-reserves"], 386195
    )
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {
            "customers": len(case.loads),
            "depots": len(case.opening),
            "vehicles": len(case.costs),
        },
    )
