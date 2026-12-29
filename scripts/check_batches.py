# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare mixed-batch schedules with exhaustive feasible production counts."""

from itertools import combinations, product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import ordered_names


class Machine(NamedTuple):
    horizon: int
    times: tuple[int, ...]
    changes: tuple[int, ...]
    limits: tuple[int, ...]


class Case(NamedTuple):
    machines: tuple[Machine, ...]
    demand: int


def generate(seed, suite):
    rng = Random(seed)
    machines = []
    for _ in range(rng.randint(2, 5)):
        n = rng.randint(2, 4)
        horizon = rng.randint(8, 19)
        times = tuple(rng.randint(2, 6) for _ in range(n))
        changes = tuple(rng.randint(1, 4) for _ in range(n))
        caps = tuple(horizon // v for v in times)
        if suite == "limited":
            caps = tuple(rng.randint(1, cap) for cap in caps)
        machines.append(Machine(horizon, times, changes, caps))
    return Case(tuple(machines), rng.randint(1, sum(m.limits[0] for m in machines)))


def optimum(case):
    totals = {(0, 0)}
    for m in case.machines:
        choices = set()
        for q in product(*(range(v + 1) for v in m.limits)):
            # Every active product except the last incurs its changeover.
            # Try every possible last product independently of the solver.
            used = sum(a * b for a, b in zip(m.times, q, strict=True))
            extra = [c for c, n in zip(m.changes, q, strict=True) if n]
            if not extra or any(
                used + sum(extra) - last <= m.horizon for last in extra
            ):
                choices.add((q[0], sum(q)))
        totals = {(a + x, b + y) for a, b in totals for x, y in choices}
    return -max(n for k, n in totals if k >= case.demand)


def mps(case, order=None):
    rows = {"demand": ("G", case.demand)}
    cols = {}
    bounds = {}
    for i, m in enumerate(case.machines):
        names = []
        big = m.horizon + max(m.changes)
        for j, t in enumerate(m.times):
            unit, active, start = (f"{c}{i}_{j}" for c in "uas")
            names.append((unit, active, start))
            finish = f"f{i}_{j}"
            rows[finish] = ("L", 0)
            cols[unit] = {"obj": -1, finish: t}
            if j == 0:
                cols[unit]["demand"] = 1
            cols[active] = {finish: -m.horizon}
            cols[start] = {finish: 1}
            bounds[unit] = f" UI bnd {unit} {m.limits[j]}"
            bounds[active] = f" BV bnd {active}"
        for j, k in combinations(range(len(names)), 2):
            flag = f"z{i}_{j}_{k}"
            bounds[flag] = f" BV bnd {flag}"
            cols[flag] = {}
            for first, last, sign in ((j, k, 1), (k, j, -1)):
                row = f"r{i}_{first}_{last}"
                rows[row] = ("G", 0 if sign == 1 else -big)
                unit, active, start = names[first]
                cols[flag][row] = sign * big
                cols[unit][row] = -m.times[first]
                cols[active][row] = -m.changes[first]
                cols[start][row] = -1
                cols[names[last][2]][row] = 1

    equations, columns = ordered_names(rows, cols, order)
    lines = ["NAME batches", "ROWS", " N obj"]
    lines.extend(f" {rows[r][0]} {r}" for r in equations)
    lines.append("COLUMNS")
    lines.extend(f"    {v} {r} {c}" for v in columns for r, c in cols[v].items())
    lines.append("RHS")
    lines.extend(f"    rhs {r} {rows[r][1]}" for r in equations)
    lines.append("BOUNDS")
    lines.extend(bounds[v] for v in columns if v in bounds)
    return "\n".join([*lines, "ENDATA", ""])


if __name__ == "__main__":
    opts = panel_options(__doc__, ["ordinary", "limited"], 735113)
    run_panel(
        opts,
        seeded_panel(generate, optimum),
        mps,
        lambda case: {"machines": len(case.machines), "demand": case.demand},
    )
