"""Switch networks with independent optima from forward bounds.

All endpoints and changes are small dyadic numbers. For fixed switches,
each edge limits a later vertex. Propagating the largest reachable value
in index order produces a simultaneous assignment or a violated bound.
Only the MPS writer knows the order in which the solver sees the graph.
"""

from itertools import combinations
from random import Random
from typing import NamedTuple

from mps_order import binary_mps


class Case(NamedTuple):
    count: int
    caps: list[float]
    edges: list[tuple[int, int, int | None, float, float, float]]
    suite: str


PATHS = (
    "chain",
    "short-hops",
    "merged",
    "junction",
    "motif",
    "sparse",
    "islands",
    "tiers",
)
BRANCHED = (
    "branch",
    "ladder",
    "tree",
    "diamonds",
    "braid",
    "varied",
    "stepped",
    "powers",
    "unpriced",
    "signed",
)
MESH = ("layers", "bypass", "parallel")


def successors(rng, i, width, suite):
    gap = width - i
    if suite == "short-hops":
        return [i + rng.randrange(1, min(3, gap))]
    if suite == "junction":
        return [min(width - 1, i + 5 - (i % 5)) if i % 7 else i + 1]
    if suite == "merged":
        return [i + rng.randrange(1, min(6, gap))]
    if suite == "islands" and i % 15 == 14 and i + 2 < width:
        return []
    if suite in PATHS or suite in ("varied", "stepped"):
        return [i + 1]
    if suite == "tree":
        return [2 * i + 1, 2 * i + 2]
    if suite == "diamonds":
        return [i + 1, i + 2] if i % 3 == 0 else [i + 3 - i % 3]
    if suite == "ladder":
        return [i + 2, i + 1] if i % 2 == 0 else [i + 2]
    if suite == "branch":
        return rng.sample(range(i + 1, width), min(gap - 1, rng.randint(1, 3)))
    if suite == "layers":
        return list(range((i // 3 + 1) * 3, (i // 3 + 2) * 3))
    if suite == "parallel":
        return [i + 1] * rng.randint(1, 3)
    if suite == "bypass":
        return [i + 1, i + 3, i + 7]
    if gap >= 3 and rng.randrange(3) == 0:
        return [i + 1, i + rng.randint(2, min(6, gap - 1))]
    return [i + 1]


def generate(seed, suite):
    if suite in PATHS:
        seed += 211 * PATHS.index(suite)
    elif suite in BRANCHED:
        seed += 557 * BRANCHED.index(suite)
    else:
        seed += 659 * MESH.index(suite)
    rng = Random(seed)
    n = rng.randrange(7, 14)
    width = rng.randrange(3 * n, 7 * n)
    gain = rng.choice([0.5, 1.0, 2.0, 4.0, 8.0])
    caps = [gain * rng.randrange(4, 43) / 8.0 for _ in range(width)]
    arcs = []
    choices = list(range(n))
    rng.shuffle(choices)
    for i in range(width - 1):
        for v in successors(rng, i, width, suite):
            if v >= width:
                continue
            k = choices.pop() if choices else rng.randrange(n)
            if suite == "motif" and i >= n:
                k = arcs[-rng.randint(1, min(4, len(arcs)))][2]
            if suite == "sparse" and i >= n and rng.randrange(3) == 0:
                k = None
            if suite == "tiers" and i >= n:
                k = i // 3 % n
            scale = 1
            if suite in ("varied", "powers", "signed"):
                scale = rng.choice([0.25, 0.5, 1.0, 2.0, 4.0])
            if suite in ("stepped", "unpriced"):
                scale = rng.randint(1, 7) / 4
            if suite == "unpriced" and i > n and rng.randrange(4) == 0:
                k = None
            if suite in MESH:
                scale = rng.randint(1, 13) / 8
            rhs = (
                (rng.randint(0, 6) if k is None else rng.randint(-7, 1))
                * gain
                * scale
                / 8
            )
            unit = (
                rng.choice([0.5, -1.0, 2.0, -3.0, 5.0])
                if suite == "signed" or suite in MESH
                else 1
            )
            arcs.append((i, v, k, rhs, gain * scale, unit))
    caps[0] = gain / 4
    return Case(n, caps, arcs, suite)


def optimum(case):
    for cost in range(case.count + 1):
        for js in combinations(range(case.count), cost):
            opened = set(js)
            high = case.caps.copy()
            for u, v, j, rhs, gain, _ in case.edges:
                limit = high[u] + rhs + gain * (j in opened)
                if limit < 0:
                    break
                high[v] = min(high[v], limit)
            else:
                return cost
    raise AssertionError("opening every switch is feasible")


def mps(case, order=None):
    columns = {f"x{i}": {"obj": 1} for i in range(case.count)}
    bounds = dict.fromkeys(columns)
    for i, cap in enumerate(case.caps):
        columns[f"p{i}"] = {}
        bounds[f"p{i}"] = cap
    rows = {}
    for i, (u, v, j, rhs, gain, unit) in enumerate(case.edges):
        name = f"a{i}"
        rows[name] = ("L" if unit > 0 else "G", rhs * unit)
        columns[f"p{u}"][name] = -unit
        columns[f"p{v}"][name] = unit
        if j is not None:
            columns[f"x{j}"][name] = -gain * unit
    return binary_mps("walks", rows, columns, bounds, order)
