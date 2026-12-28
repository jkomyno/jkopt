# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare demand splits using enumeration or an independently planted optimum.

Small instances have priced nonnegative integer shortfalls. Larger instances
have a known exact balance and therefore a zero lower bound. No solution is
passed to either solver. Vary density, signs, capacities and equality encodings.
"""

from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Balance(NamedTuple):
    loads: list[list[int]]
    totals: list[int]
    prices: list[int]
    signs: list[int]
    paired: list[bool]
    planted: list[int]


def generate(seed, suite):
    rng = Random(seed)
    if suite == "small":
        m, n = rng.randint(2, 5), rng.randint(7, 15)
    elif suite == "wide":
        m, n = rng.randint(7, 9), rng.randint(64, 76)
    else:
        m = rng.randint(4, 7)
        n = rng.randint(8 * m - 3, 9 * m + 2)
    maximum = rng.choice([12, 19, 31] if suite == "small" else [48, 71, 99, 123])
    low = rng.choice([0, 1, -maximum // 3])
    loads = [[rng.randint(low, maximum) for _ in range(n)] for _ in range(m)]
    for j in range(n):
        if not any(row[j] for row in loads):
            rng.choice(loads)[j] = 1
    planted = rng.sample(range(n), rng.randint(2 * n // 5, 3 * n // 5))
    totals = [sum(row[j] for j in planted) for row in loads]
    prices = []
    if suite in ("small", "priced"):
        prices = [rng.randint(1, 4) for _ in range(m)]
    if suite == "small":
        for i in range(m):
            totals[i] += rng.choice([0, 0, 1, 3])
    signs = [rng.choice([-1, 1]) for _ in loads]
    paired = [rng.choice([True, False]) for _ in loads]
    return Balance(loads, totals, prices, signs, paired, planted)


def optimum(case):
    if not case.prices or len(case.loads[0]) > 15:
        # The planted assignment meets every demand exactly and costs
        # are nonnegative. Check the witness before accepting this bound.
        if any(
            sum(row[j] for j in case.planted) != total
            for row, total in zip(case.loads, case.totals, strict=True)
        ):
            raise ValueError("invalid planted assignment")
        return 0
    best = None
    room = case.totals.copy()
    for mask in range(1 << len(case.loads[0])):
        # Gray code changes the assignment of just one customer.
        if mask:
            j = (mask & -mask).bit_length() - 1
            sign = 1 if mask & (2 << j) else -1
            for i, row in enumerate(case.loads):
                room[i] += sign * row[j]
        if min(room) >= 0:
            value = sum(r * p for r, p in zip(room, case.prices, strict=True))
            if best is None or value < best:
                best = value
    if best is None:
        raise ValueError("infeasible generated instance")
    return best


def mps(case, order=None):
    rows = {"off": ("L", 0)}
    cols = {"disabled": {"off": 1, "obj": 1}}
    binary = {"disabled": None}
    for j in range(len(case.loads[0])):
        name = f"b{j}"
        cols[name] = {}
        binary[name] = None
    for i, loads in enumerate(case.loads):
        sign = case.signs[i]
        if case.prices:
            cols[f"s{i}"] = {"obj": case.prices[i]}
        forms = [("G", sign), ("G", -sign)] if case.paired[i] else [("E", sign)]
        for k, (kind, coef) in enumerate(forms):
            row = f"r{i}_{k}"
            rows[row] = (kind, coef * case.totals[i])
            if case.prices:
                cols[f"s{i}"][row] = coef
            for j, load in enumerate(loads):
                if load:
                    cols[f"b{j}"][row] = coef * load
    return binary_mps("balance", rows, cols, binary, order)


def dimensions(case):
    return {
        "customers": len(case.loads[0]),
        "demands": len(case.loads),
        "pairs": sum(case.paired),
    }


if __name__ == "__main__":
    opts = panel_options(__doc__, ("small", "priced", "split", "wide"), 501132)
    run_panel(opts, seeded_panel(generate, optimum), mps, dimensions)
