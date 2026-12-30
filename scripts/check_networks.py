# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Exercise peak-load design on new demand matrices, degrees and link types."""

from itertools import permutations
from random import Random
from typing import NamedTuple

from compare_known_milp import highs_objective, panel_options, run_panel, seeded_panel
from mps_order import binary_mps

CYCLES = ("sparse", "islands", "idle", "residual")


class Network(NamedTuple):
    demand: list[list[int]]
    degree: int
    whole: int


def generate(seed, suite):
    rng = Random(seed)
    if suite in CYCLES:
        n = 4 + seed % 5
        vertices = list(range(n))
        rng.shuffle(vertices)
        if suite == "islands":
            split = rng.randint(2, n - 2)
            groups = [vertices[:split], vertices[split:]]
        elif suite == "idle":
            groups = [vertices[: rng.randint(2, n - 1)]]
        else:
            groups = [vertices]
        demand = [[0] * n for _ in range(n)]
        for group in groups:
            for i, u in enumerate(group):
                # Include one-way traffic and sites with no outgoing demand.
                if i:
                    a, b = rng.sample((u, group[i - 1]), 2)
                    demand[a][b] = rng.randint(1, 60)
                for v in group:
                    if u != v and rng.randrange(5) == 0:
                        demand[u][v] = rng.randint(1, 60)
        whole = n - int(suite == "residual" or (suite != "sparse" and seed % 2))
        return Network(demand, 1, whole)
    if suite == "cycle":
        n = 3 + seed % 5
        degree, whole = 1, n
    else:
        n = 4 + seed % 2
        degree = 1 + seed // 2 % (n - 2)
        whole = rng.randrange(1, n)
    return Network(
        [[rng.randint(1, 15) if t != s else 0 for t in range(n)] for s in range(n)],
        degree,
        whole,
    )


def mps(model, order=None):
    demand, degree, whole = model
    vertices = range(len(demand))
    rows = {f"{side}{j}": ("E", degree) for side in "io" for j in vertices}
    cols = {"peak": {"obj": 1}}
    bounds = {}
    for u in vertices:
        for v in vertices:
            if u == v:
                continue
            edge = f"x{u}_{v}"
            load = f"l{u}_{v}"
            cap = f"c{u}_{v}"
            bounds[edge] = None if u < whole else 1
            cols[edge] = {f"o{u}": 1, f"i{v}": 1}
            rows[cap] = ("L", 0)
            rows[load] = ("E", 0)
            cols["peak"][cap] = -1
            cols[f"a{u}_{v}"] = {cap: 1, load: -1}
            for s in vertices:
                if s == v:
                    continue
                gate = f"g{s}_{u}_{v}"
                rows[gate] = ("G", 0)
                cols[edge][gate] = max(1, sum(demand[s]))
                balance = f"d{s}_{v}"
                rows[balance] = ("E", -demand[s][v])
                flow = {load: 1, gate: -1, balance: -1}
                if s != u:
                    flow[f"d{s}_{u}"] = 1
                cols[f"f{s}_{u}_{v}"] = flow
    return binary_mps("network", rows, cols, bounds, order)


def route(successors, shipments):
    """Follow each shipment separately. Reject a design if its path loops."""
    load = [0] * len(successors)
    for start, destination, amount in shipments:
        u = start
        while u != destination:
            load[u] += amount
            u = successors[u]
            if u == start:
                return None
    return max(load)


def optimum(model):
    n = len(model.demand)
    if model.degree == 1 and model.whole >= n - 1:
        # The last sender is forced by the integer residual in each column.
        # Enumerate every permutation without self loops, including disjoint
        # cycles. This oracle uses neither component detection nor pricing.
        shipments = [
            (i, j, q)
            for i, row in enumerate(model.demand)
            for j, q in enumerate(row)
            if q
        ]
        return min(
            peak
            for successor in permutations(range(n))
            if all(i != j for i, j in enumerate(successor))
            if (peak := route(successor, shipments)) is not None
        )

    return highs_objective(mps(model))


def dimensions(case):
    return {"vertices": len(case.demand), "degree": case.degree, "whole": case.whole}


if __name__ == "__main__":
    opts = panel_options(__doc__, ("cycle", "mixed", *CYCLES), 94031)
    field = "exact" if opts.suite != "mixed" else "highs_objective"
    run_panel(
        opts, seeded_panel(generate, optimum), mps, dimensions, reference_field=field
    )
