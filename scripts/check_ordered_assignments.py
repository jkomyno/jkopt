# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check ordered assignments against exhaustive permutations and a split-cycle control."""

from itertools import pairwise, permutations
from random import Random
from typing import NamedTuple


class Case(NamedTuple):
    jobs: int
    cost: dict[tuple[int, int], int]
    split: bool


def generate(seed, suite):
    rng = Random(seed)
    n = 4 + seed % 5
    # Remove a matching of transitions but keep the consecutive sequence.
    skip = rng.randrange(2, n) if suite == "sparse" else None
    cost = {}
    for u in range(n + 1):
        for v in range(n + 1):
            if u == v or (u < n and v < n and (v - u) % n == skip):
                continue
            cost[u, v] = rng.randrange(-90, 141)
    if suite == "split":
        cost[0, 1] = cost[1, 0] = -10000
    return Case(n, cost, suite == "split")


def optimum(case):
    n, cost, split = case

    def sequence(first):
        best = None
        for perm in permutations(range(first, n)):
            path = list(pairwise((n, *perm, n)))
            if all(edge in cost for edge in path):
                value = sum(cost[edge] for edge in path)
                best = value if best is None else min(best, value)
        return best

    whole = sequence(0)
    # Only the two relaxed transitions can form a separate cycle.
    if split:
        return min(whole, cost[0, 1] + cost[1, 0] + sequence(2))
    return whole


def mps(case, order=None):
    n, cost, split = case
    rows = {f"{side}{i}": ("E", 1) for side in "ab" for i in range(n + 1)}
    cols = {f"t{i}": {} for i in range(n)}
    for (u, v), c in cost.items():
        name = f"x{u}_{v}"
        cols[name] = {"obj": c, f"a{u}": 1, f"b{v}": 1}
        if u < n and v < n:
            row = f"r{u}_{v}"
            rows[row] = ("L", n if split and {u, v} == {0, 1} else n - 1)
            cols[name][row] = n
            cols[f"t{u}"][row] = 1
            cols[f"t{v}"][row] = -1

    names, equations = list(cols), list(rows)
    if order == "reverse":
        names.reverse()
        equations.reverse()
    elif order not in (None, "original"):
        rng = Random(int(order))
        rng.shuffle(equations)
        rng.shuffle(names)
    lines = ["NAME sequence", "ROWS", " N obj"]
    lines.extend(f" {rows[r][0]} {r}" for r in equations)
    lines.append("COLUMNS")
    for j in names:
        lines.extend(f"    {j} {r} {v}" for r, v in cols[j].items())
    lines.append("RHS")
    lines.extend(f"    rhs {r} {rows[r][1]}" for r in equations)
    lines.append("BOUNDS")
    for j in names:
        lines.append(f" BV bnd {j}" if j.startswith("x") else f" UP bnd {j} {n}")
    return "\n".join([*lines, "ENDATA", ""])


def panel(suite, seed, count):
    for k in range(seed, seed + count):
        case = generate(k, suite)
        yield k, case, optimum(case)


if __name__ == "__main__":
    from compare_known_milp import panel_options, run_panel

    opts = panel_options(__doc__, ("dense", "sparse", "split"), 753900)
    run_panel(opts, panel, mps, lambda case: {"jobs": case.jobs})
