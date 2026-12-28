# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Enumerate fixed-charge networks with per-unit freight rates."""

from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Arc(NamedTuple):
    tail: int
    head: int
    limit: int
    rate: int
    fee: int


class Case(NamedTuple):
    demand: tuple[int, ...]
    arcs: tuple[Arc, ...]


def generate(seed, suite):
    rng = Random(seed)
    n = 3 + seed % 4
    ends = []
    demand = [0] * n
    for i in range(n - 1):
        a, b = (i, i + 1) if rng.getrandbits(1) else (i + 1, i)
        ends.append((a, b))
        demand[a] -= 1
        demand[b] += 1
    # Extra arcs may be parallel, antiparallel or skip several vertices.
    ends.extend(rng.sample(range(n), 2) for _ in range(3 + seed % 2))
    total = sum(d for d in demand if d > 0)

    def edge(a, b):
        cap = rng.randint(1, total)
        limit = total if suite == "loose" else cap
        return Arc(a, b, limit, rng.randint(0, 9), rng.randint(0, 21))

    return Case(tuple(demand), tuple(edge(*e) for e in ends))


def optimum(case):
    # For fixed switches an integral flow optimum exists. Enumerate flows
    # off the path. The balance of each prefix fixes its last path flow.
    if sum(case.demand):
        raise ValueError("unbalanced demand")
    cut = len(case.demand) - 1
    path, other = case.arcs[:cut], case.arcs[cut:]
    best = None
    for free in product(*(range(e.limit + 1) for e in other)):
        rest = list(case.demand)
        for e, value in zip(other, free):
            rest[e.tail] += value
            rest[e.head] -= value
        need = 0
        flows = []
        for i, e in enumerate(path):
            need += rest[i]
            value = need if e.head == i else -need
            if not 0 <= value <= e.limit:
                break
            flows.append(value)
        else:
            cost = sum(e.fee + e.rate * x for e, x in zip(case.arcs, (*flows, *free)) if x)
            if best is None or cost < best:
                best = cost
    if best is None:
        raise ValueError("no feasible flow")
    return best


def mps(case, order=None):
    rows = {f"node{i}": ("E", d) for i, d in enumerate(case.demand)}
    cols, bounds = {}, {}
    for j, edge in enumerate(case.arcs):
        gate, x, y = f"gate{j}", f"x{j}", f"y{j}"
        rows[gate] = ("L", 0)
        cols[x] = {"obj": edge.rate, f"node{edge.tail}": -1, f"node{edge.head}": 1, gate: 1}
        cols[y] = {"obj": edge.fee, gate: -edge.limit}
        bounds[x] = edge.limit
        bounds[y] = None
    return binary_mps("freight", rows, cols, bounds, order)


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    opts = panel_options(__doc__, ("loose", "tight"), 116307)
    run_panel(opts, panel, mps, lambda case: {"vertices": len(case.demand)})
