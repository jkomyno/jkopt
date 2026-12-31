"""Choose orders that can be shipped in full cases on each line.

The reference scans all subsets. The MPS uses binary admissions and
integer case counts and hides the subset used to choose the remainders.
"""

from random import Random
from typing import NamedTuple

from mps_order import ordered_names

SUITES = ("pairs", "varied", "overlap")


class Line(NamedTuple):
    items: tuple[tuple[int, int], ...]
    pack: int
    stock: int


class Orders(NamedTuple):
    costs: tuple[int, ...]
    lines: tuple[Line, ...]


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown case family {suite}")
    rng = Random(seed)
    n = rng.randint(8, 12)
    costs = tuple(rng.randint(-12, 12) for _ in range(n))
    mask = rng.randrange(1 << n)
    lines = []
    for i in range(n if suite == "overlap" else n + 4):
        pack = rng.choice((2, 3, 4, 5)) if suite == "varied" else 2
        order = i % n
        others = rng.sample([j for j in range(n) if j != order], rng.randint(2, 5))
        items = [(order, 1)]
        for j in others:
            items.append((j, rng.randint(1, 4) if suite != "overlap" else 1))
        stock = -sum(w for j, w in items if mask & (1 << j)) % pack
        lines.append(Line(tuple(items), pack, stock))
    return Orders(costs, tuple(lines))


def optimum(model):
    best = None
    for mask in range(1 << len(model.costs)):
        for items, pack, stock in model.lines:
            amount = stock + sum(w for j, w in items if mask & (1 << j))
            if amount % pack:
                break
        else:
            cost = sum(c for j, c in enumerate(model.costs) if mask & (1 << j))
            best = cost if best is None else min(cost, best)
    if best is None:
        raise ValueError("unshippable order panel")
    return best


def mps(model, order=None):
    rows = {}
    cols = {f"x{j}": {"obj": c} for j, c in enumerate(model.costs)}
    bounds = {j: f" BV box {j}" for j in cols}
    for i, (items, pack, stock) in enumerate(model.lines):
        row, cases = f"line{i}", f"z{i}"
        rows[row] = -stock
        for j, w in items:
            cols[f"x{j}"][row] = w
        cols[cases] = {row: -pack}
        limit = (stock + sum(w for _, w in items)) // pack
        bounds[cases] = f" UI box {cases} {limit}"
    equations, names = ordered_names(rows, cols, order)
    lines = ["NAME fullcases", "ROWS", " N obj"]
    lines.extend(f" E {r}" for r in equations)
    lines.append("COLUMNS")
    for j in names:
        lines.extend(f"    {j} {r} {v}" for r, v in cols[j].items())
    lines.append("RHS")
    lines.extend(f"    rhs {r} {rows[r]}" for r in equations)
    lines.append("BOUNDS")
    lines.extend(bounds[j] for j in names)
    return "\n".join([*lines, "ENDATA", ""])
