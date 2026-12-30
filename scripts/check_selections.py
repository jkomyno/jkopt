# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Choose a fixed number of items under two-sided resource constraints."""

from itertools import combinations
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps

SUITES = ("roles", "balances", "payments")
LIMITS = ("cover", "conflicts", "targets")


class Resource(NamedTuple):
    weights: tuple[int, ...]
    lower: int
    upper: int
    scale: int


class Selection(NamedTuple):
    count: int
    prices: tuple[int, ...]
    resources: tuple[Resource, ...]
    budget: tuple[int, int] | None


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown selection class {suite}")
    rng = Random(seed)
    n = rng.randint(16, 22)
    count = rng.randint(3, 5)
    prices = tuple(rng.randint(1, 80) for _ in range(n))
    witness = rng.sample(range(n), count)
    resources = []
    for _ in range(rng.randint(5, 14)):
        if suite == "roles":
            roles = rng.sample(range(n), rng.randint(3, n - 2))
            weights = tuple(int(j in roles) for j in range(n))
            width = 2
        else:
            weights = tuple(rng.randint(-6, 6) for _ in range(n))
            width = 14
        total = sum(weights[j] for j in witness)
        lo = total - rng.randrange(width)
        hi = lo + rng.randint(max(1, total - lo), width)
        resources.append(Resource(weights, lo, hi, rng.choice((-7, -2, 1, 3))))
    budget = None
    if suite == "payments":
        amount = sum(prices[j] for j in witness)
        budget = amount - rng.randint(0, 20), amount + rng.randint(1, 30)
    return Selection(count, prices, tuple(resources), budget)


def limits(seed, suite):
    """Choose capacities independently of any proposed assignment."""
    rng = Random(seed)
    n = rng.randint(10, 16)
    count = n // 2
    prices = tuple(rng.randint(-8, 25) for _ in range(n))
    resources = []
    if suite == "cover":
        count -= 1
        for _ in range(n + 4):
            support = rng.sample(range(n), max(2, n // 4))
            weights = tuple(int(j in support) for j in range(n))
            resources.append(Resource(weights, 1, len(support), rng.choice((-3, 5))))
    elif suite == "conflicts":
        edges = list(combinations(range(n), 2))
        for edge in rng.sample(edges, rng.randint(n, 2 * n)):
            weights = tuple(int(j in edge) for j in range(n))
            resources.append(Resource(weights, 0, 1, rng.choice((-2, 1))))
    elif suite == "targets":
        count = rng.randint(3, n - 3)
        for _ in range(3):
            weights = tuple(rng.randint(-5, 5) for _ in range(n))
            low = rng.randint(-4, 3)
            resources.append(Resource(weights, low, low + 1, rng.choice((-7, 3))))
    else:
        raise ValueError(f"unknown capacity family {suite}")
    return Selection(count, prices, tuple(resources), None)


def minimum(case):
    # Enumerate sets in the physical units, independent of the model's
    # auxiliary variables, signs, row multipliers and column ordering.
    best = None
    for chosen in combinations(range(len(case.prices)), case.count):
        value = sum(case.prices[j] for j in chosen)
        if best is not None and value >= best:
            continue
        if case.budget and not case.budget[0] <= value <= case.budget[1]:
            continue
        if all(
            r.lower <= sum(r.weights[j] for j in chosen) <= r.upper
            for r in case.resources
        ):
            best = value
    return best


def optimum(case):
    best = minimum(case)
    if best is None:
        raise ValueError("infeasible selection")
    return best


def mps(case, order=None):
    rows = {"choose": ("E", case.count)}
    cols, bounds = {}, {}
    for j, price in enumerate(case.prices):
        name = f"x{j}"
        cols[name] = {"choose": 1}
        bounds[name] = None
        if case.budget:
            cols[name]["sum"] = price
        else:
            cols[name]["obj"] = price
    for i, (weights, lo, hi, unit) in enumerate(case.resources):
        # Alternate slack and surplus so each limit is sometimes
        # implicit in a variable bound and sometimes explicit in a row.
        row, slack = f"resource{i}", f"s{i}"
        rows[row] = ("E", unit * (lo if i % 2 else hi))
        for j, weight in enumerate(weights):
            if weight:
                cols[f"x{j}"][row] = weight * unit
        cols[slack] = {row: -unit if i % 2 else unit}
        bounds[slack] = hi - lo
    if case.budget:
        lo, hi = case.budget
        rows["sum"] = ("E", 0)
        cols["total"] = {"obj": 1, "sum": -1}
        bounds["total"] = hi
    text = binary_mps("selection", rows, cols, bounds, order)
    if case.budget:
        text = text.replace("ENDATA", f" LO bnd total {lo}\nENDATA")
    return text


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 919393)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda c: {"items": len(c.prices), "resources": len(c.resources)},
    )
