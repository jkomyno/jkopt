# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check assignment bounds when each bin targets a share of the total load.

Each job can supply a different amount depending on its destination.
Small cases enumerate assignments directly. Larger cases have a positive
optimum certified by an unavoidable rounding loss for every odd total.
"""

from fractions import Fraction
from itertools import pairwise, product
from random import Random
from typing import NamedTuple

UNIT = 64


class Problem(NamedTuple):
    parts: list[int]
    capacity: list[int]
    weights: list[list[int]]


def cost(p, choices):
    if len(choices) != len(p.weights):
        raise ValueError("one destination per job is required")
    counts = [0] * len(p.parts)
    loads = [0] * len(p.parts)
    for w, i in zip(p.weights, choices, strict=True):
        counts[i] += 1
        if counts[i] > p.capacity[i]:
            return None
        loads[i] += w[i]
    total = sum(loads)
    d = sum(p.parts)
    return Fraction(
        sum(abs(d * q - r * total) for q, r in zip(loads, p.parts, strict=True)),
        d * UNIT,
    )


def exhaustive(p):
    choices = product(range(len(p.parts)), repeat=len(p.weights))
    return min(v for z in choices if (v := cost(p, z)) is not None)


def distribute(parts, total):
    """Minimize the total rounding error at a given integer total.

    Moving one unit toward the target from outside its floor and ceiling
    cannot increase the error. Among rounded loads, increasing a floor to
    its ceiling costs D minus twice its remainder. Take the cheapest ones.
    """
    d = sum(parts)
    loads = [t * total // d for t in parts]
    order = sorted(range(len(parts)), key=lambda i: parts[i] * total % d, reverse=True)
    for i in order[: total - sum(loads)]:
        loads[i] += 1
    return loads, sum(abs(d * q - r * total) for q, r in zip(loads, parts, strict=True))


def lower(p):
    """Every assignment has odd total, so just the odd residues can occur."""
    d = sum(p.parts)
    if (
        d % 2
        or any(len({v % 2 for v in row}) != 1 for row in p.weights)
        or sum(row[0] for row in p.weights) % 2 != 1
    ):
        raise ValueError("an odd total must be guaranteed")
    return Fraction(min(distribute(p.parts, r)[1] for r in range(1, d, 2)), d * UNIT)


def split(rng, total, count):
    cuts = [0, *sorted(rng.sample(range(1, total), count - 1)), total]
    return [b - a for a, b in pairwise(cuts)]


def generate(seed, bins, jobs, large):
    rng = Random(seed)
    d = rng.choice([16, 32, 64]) if bins <= 6 else rng.choice([32, 64])
    parts = split(rng, d, bins)
    choices = [i % bins for i in range(jobs)]
    rng.shuffle(choices)
    counts = [choices.count(i) for i in range(bins)]
    capacity = [c + rng.randrange(1 + jobs // bins) for c in counts]
    if not large:
        weights = [[rng.randrange(1, 65) for _ in range(bins)] for _ in range(jobs)]
        if seed % 3 == 0:
            weights[0][choices[0]] = 0
        return Problem(parts, capacity, weights), choices
    best = min(range(1, d, 2), key=lambda r: distribute(parts, r)[1])
    loads, _ = distribute(parts, best + d * rng.randint(5, 11))
    chunks = [split(rng, q, n) for q, n in zip(loads, counts, strict=True)]
    weights = []
    for destination in choices:
        q = chunks[destination].pop()
        row = [2 * rng.randint(1, 44) + q % 2 for _ in range(bins)]
        row[destination] = q
        weights.append(row)
    return Problem(parts, capacity, weights), choices


def mps(p, order=None):
    d = sum(p.parts)
    scale = d * UNIT
    rows = {}
    columns = {}
    bits = set()
    for i, r in enumerate(p.parts):
        rows[f"share{i}"] = ("E", 0)
        rows[f"cap{i}"] = ("L", p.capacity[i])
        for sign, prefix in ((1, "over"), (-1, "under")):
            columns[f"{prefix}{i}"] = {"obj": 1, f"share{i}": sign}
    for j, w in enumerate(p.weights):
        rows[f"job{j}"] = ("E", 1)
        for i, v in enumerate(w):
            name = f"x{j}_{i}"
            bits.add(name)
            col = {f"job{j}": 1, f"cap{i}": 1}
            for h, r in enumerate(p.parts):
                if v:
                    col[f"share{h}"] = v * (r - d * int(i == h)) / scale
            columns[name] = col
    rnames = list(rows)
    names = list(columns)
    if order == "reverse":
        names.reverse()
        rnames.reverse()
    elif order not in (None, "original"):
        rng = Random(int(order))
        rng.shuffle(rnames)
        rng.shuffle(names)
    lines = [
        "NAME shares",
        "ROWS",
        " N obj",
        *(f" {rows[r][0]} {r}" for r in rnames),
        "COLUMNS",
    ]
    for name in names:
        lines.extend(f"    {name} {k} {v}" for k, v in columns[name].items())
    lines.extend(
        [
            "RHS",
            *(f"    rhs {r} {rows[r][1]}" for r in rnames),
            "BOUNDS",
            *(f" BV bnd {name}" for name in names if name in bits),
            "ENDATA",
            "",
        ]
    )
    return "\n".join(lines)


def panel(suite, seed, count):
    for i in range(count):
        large = suite == "rounding"
        bins = 5 + i % 6 if large else 3 + i % 2
        jobs = bins * 2 if large else 4 + i // 2 % 4
        p, witness = generate(seed + i, bins, jobs, large)
        if large:
            optimum = lower(p)
            if optimum <= 0 or cost(p, witness) != optimum:
                raise ValueError("missing optimal witness")
        else:
            optimum = exhaustive(p)
        yield seed + i, p, optimum


def dimensions(case):
    return {"jobs": len(case.weights), "bins": len(case.parts)}


if __name__ == "__main__":
    from compare_known_milp import panel_options, run_panel

    opts = panel_options(__doc__, ("small", "rounding"), 910001)
    run_panel(opts, panel, mps, dimensions)
