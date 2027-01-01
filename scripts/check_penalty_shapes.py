# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Cross-check irregular step and linear penalties against HiGHS.

Cycle through one, two and three arbitrary signed coordinates, then
two larger threshold systems. Additional inequalities can invalidate
an optimum of the relaxed cover. The scattered suite uses arbitrary
signs with no required common column on larger systems of switches.
No optimum or witness is planted.
"""

from random import Random
from typing import NamedTuple

from compare_known_milp import highs_objective, panel_options, run_panel, seeded_panel
from mps_order import binary_mps, ordered_names


class Case(NamedTuple):
    dimensions: int
    rows: dict
    columns: dict
    bounds: dict


def generate(seed, suite):
    if suite not in ("signed", "scattered"):
        raise ValueError(suite)
    rng = Random(seed)
    kind = seed % 5 if suite == "signed" else 3 + seed % 2
    width = kind + 1 if kind < 3 else rng.randint(4, 8)
    size = rng.randint(6, 14)
    limits = [rng.randint(2, 8) for _ in range(width)]
    capacity = sum(limits) + 10
    shared = [f"x{j}" for j in range(width)]
    columns = {x: {"obj": 0} for x in shared}
    bounds = dict(zip(shared, limits, strict=True))
    rows = {}
    for i in range(size):
        if kind < 3 or suite == "scattered":
            normal = [rng.choice((-1, 0, 1)) for _ in shared]
            if not any(normal):
                normal[rng.randrange(width)] = rng.choice((-1, 1))
        else:
            sign = 1 if i < 2 or (i >= 4 and rng.getrandbits(1)) else -1
            normal = [sign * rng.getrandbits(1) for _ in shared]
            normal[0] = -sign
        step = kind >= 3 or i < 4 or rng.getrandbits(1)
        margin = rng.randint(-2 if kind < 3 or suite == "scattered" else 1, 6)
        name = f"p{i}"
        flipped = rng.getrandbits(1)
        direction = 1 - 2 * flipped
        if step:
            lo = rng.randint(-3, 4) if kind < 3 else 0
            hi = lo + 1
            bounds[name] = (lo, hi) if lo else None
        else:
            lo, hi = 0, capacity
            bounds[name] = hi
        price = rng.randint(1, 70) * rng.choice((0.25, 1, 1.5))
        columns[name] = {"obj": direction * price}
        coefficient = (capacity if step else 1) * direction
        rhs = margin + coefficient * (hi if flipped else lo)
        for k in range(1 + int(rng.random() < 0.25)):
            row = f"r{i}x{k}"
            scale = rng.choice((-12, -8, -3, -1, 1, 2, 7, 9))
            rows[row] = ("G" if scale > 0 else "L", rhs * scale)
            for x, value in zip(shared, normal, strict=True):
                if value:
                    columns[x][row] = value * scale
            columns[name][row] = coefficient * scale

    if kind == 4 or seed % 4 == 0:
        pick = rng.randrange(width)
        rows["limit"] = ("G", rng.randint(1, limits[pick]))
        columns[shared[pick]]["limit"] = 1
    # Charge every step and use the full linear capacities to make
    # a feasible point even at the largest possible shortfall.
    equations, names = ordered_names(rows, columns, seed)
    return Case(
        width,
        {r: rows[r] for r in equations},
        {j: columns[j] for j in names},
        bounds,
    )


def mps(case, order=None):
    return binary_mps("penalties", case.rows, case.columns, case.bounds, order)


def optimum(case):
    return highs_objective(mps(case))


if __name__ == "__main__":
    opts = panel_options(__doc__, ("signed", "scattered"), 93286925)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {"shared": case.dimensions, "rows": len(case.rows)},
        reference_field="highs",
        counters=True,
    )
