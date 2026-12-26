"""Small LPs with exact feasible controls or an explicit proof of contradiction."""

import random
from fractions import Fraction
from itertools import product
from math import gcd

GRAPH_PANELS = ("graph", "graph-transfer")
PANELS = ("wide", "balanced", "zero", "boxed", "over", "large", *GRAPH_PANELS)
FEASIBLE = tuple(name for name in PANELS if name != "wide")


def wide(n, kind, bound):
    """The slack columns make x = 0 feasible. Increasing z alone reduces cost."""
    lines = ["NAME wide", "ROWS", " N COST", *(f" E R{i}" for i in range(n)), "COLUMNS"]
    previous = {"cycle": -1, "positive": 1, "weighted": -0.75, "band": -1}[kind]
    for i in range(n):
        lines.append(f" X{i} R{i} 1 R{(i - 1) % n} {previous}")
        if kind == "band":
            lines.append(f" X{i} R{(i - 2) % n} 0.5")
    lines.extend(f" S{i} R{i} 0.5" for i in range(n))
    lines.extend([" Z COST -1", "RHS", *(f" B R{i} 1" for i in range(n)), "BOUNDS"])
    lines.extend(f" UP B X{i} {bound}" for i in range(n))
    return "\n".join([*lines, "ENDATA", ""])


def balanced(n, a, b, conflict):
    """Positive row weights grow geometrically and then fall back to their start."""
    lo, hi = [a] * (n // 2) + [b] * (n // 2), [b] * (n // 2) + [a] * (n // 2)
    lines = [
        "NAME impossible",
        "ROWS",
        " N COST",
        *(f" G R{i}" for i in range(n)),
        "COLUMNS",
    ]
    for i in range(n):
        lines.append(f" X{i} R{i} {lo[i]} R{(i - 1) % n} {-hi[i - 1]}")
    # Unit right-hand sides sum to a strict contradiction. A*x with x=1 is feasible.
    lines.append("RHS")
    for i in range(n):
        lines.append(f" B R{i} {1 if conflict else lo[i] - hi[i]}")
    return "\n".join([*lines, "ENDATA", ""])


def weighted(n, style, delta, boxed):
    """Sum the adjacent-pair inequalities and the final row to obtain 0 >= delta."""
    if style == "linear":
        w = [i + 1 for i in range(n)]
    elif style == "periodic":
        w = [i % 4 + 1 for i in range(n)]
    else:
        w = [(i * 7 + 3) % 13 + 1 for i in range(n)]
    rhs = 1.5 if boxed else 1
    lines = [
        "NAME coverage",
        "ROWS",
        " N COST",
        *(f" G R{i}" for i in range(n + 1)),
        "COLUMNS",
    ]
    for i in range(n):
        cost = w[i] + w[i - 1]
        lines.append(f" X{i} R{i} 1 R{(i - 1) % n} 1")
        lines.append(f" X{i} R{n} {-cost}" + (f" COST {cost}" if boxed else ""))
    lines.extend(
        [
            "RHS",
            *(f" B R{i} {rhs}" for i in range(n)),
            f" B R{n} {delta - rhs * sum(w)}",
        ]
    )
    if boxed:
        lines.extend(["BOUNDS", *(f" UP BOX X{i} 1" for i in range(n))])
    return "\n".join([*lines, "ENDATA", ""]), rhs * sum(w) if boxed else 0


def dimensions(large):
    if large:
        for i, (n, factor, dense) in enumerate(product((97, 257, 389), (2, 3), (0, 1))):
            yield n, n * factor, factor * 2 * (1 + dense), i % 2
    else:
        for n, r, dense, mixed in product((12, 24, 48), (3, 4, 6), (0, 1), (0, 1)):
            degree = r * 2 if dense else (r + 1) // 2 * 2
            yield n, n * r // 2, degree, mixed


def tall(n, m, degree, mixed, conflict):
    """Build paired LPs where tightening a single row destroys feasibility."""
    rng = random.Random(n + 101 * m + 100003 * degree + 1000003 * mixed)
    order = list(range(m))
    rng.shuffle(order)
    weights = [rng.choice([1, 2, 3, 4]) for _ in range(m)]
    prices = [rng.randrange(5) for _ in range(m)]
    point = [Fraction(rng.choice((1, 3)), 4) for _ in range(n)]
    signs = [-1 if mixed and rng.randrange(2) else 1 for _ in range(m)]
    ray = [w * s for w, s in zip(weights, signs, strict=True)]
    rhs = [Fraction(0)] * m
    optimum = Fraction(0)
    lines = ["NAME coverage", "ROWS", " N COST"]
    lines.extend((" G" if s > 0 else " L") + f" R{i}" for i, s in enumerate(signs))
    lines.append("COLUMNS")
    for j in range(n):
        slots = [order[(j * degree + t) % m] for t in range(degree)]
        rng.shuffle(slots)
        # Half of each column contributes +12 to the ray product and half -12.
        column = []
        for t, i in enumerate(slots):
            a = signs[i] * (12 // weights[i]) * (1 if t < degree // 2 else -1)
            column.append((i, a))
            rhs[i] += a * point[j]
        if sum(a * ray[i] for i, a in column) != 0:
            raise ValueError("invalid row weights")
        cost = sum(a * signs[i] * prices[i] for i, a in column)
        optimum += point[j] * cost
        if cost:
            lines.append(f" X{j} COST {cost}")
        lines.extend(f" X{j} R{i} {a}" for i, a in sorted(column))
    if optimum != sum(prices[i] * signs[i] * rhs[i] for i in range(m)):
        raise ValueError("inconsistent supporting price")
    if conflict:
        index = rng.randrange(m)
        rhs[index] += signs[index] * Fraction(1, 8)
    margin = sum(ray[i] * rhs[i] for i in range(m))
    if (conflict and margin <= 0) or (not conflict and margin != 0):
        raise ValueError("incorrect separation margin")
    lines.append("RHS")
    lines.extend(f" B R{i} {float(v)}" for i, v in enumerate(rhs) if v)
    lines.extend(["BOUNDS", *(f" UP BOX X{j} 1" for j in range(n))])
    return "\n".join([*lines, "ENDATA", ""]), float(optimum)


def graph(n, unit, chords, shift, *, transfer):
    """Shift a row bound on a connected graph with exactly cancelling row prices."""
    seed, distance, radius = (1730471, 3, 15) if transfer else (991369, 2, 7)
    rng = random.Random((seed * n + unit) * 2 + chords)
    weights = [unit, unit + 1]
    weights.extend(unit + rng.randrange(2, 4 * unit) for _ in range(n - 2))
    rng.shuffle(weights)
    signs = [rng.choice((-1, 1)) for _ in range(n)]
    order = list(range(n))
    rng.shuffle(order)
    edges = [(order[i - 1], order[i]) for i in range(n)]
    if chords:
        edges.extend((order[i], order[(i + distance) % n]) for i in range(0, n, 2))
    rng.shuffle(edges)
    lines = ["NAME dependency", "ROWS", " N COST"]
    lines.extend((" G" if s > 0 else " L") + f" R{i}" for i, s in enumerate(signs))
    lines.append("COLUMNS")
    rhs = [0.0] * n
    for j, (a, b) in enumerate(edges):
        divisor = gcd(weights[a], weights[b])
        left = signs[a] * (weights[b] // divisor)
        right = -signs[b] * (weights[a] // divisor)
        lines.extend((f" X{j} R{a} {left}", f" X{j} R{b} {right}"))
        x = rng.randint(-radius, radius) / 8
        rhs[a] += left * x
        rhs[b] += right * x
    hit = rng.randrange(n)
    rhs[hit] += signs[hit] * shift
    margin = sum(signs[i] * weights[i] * Fraction(rhs[i]) for i in range(n))
    if margin != weights[hit] * Fraction(shift):
        raise ValueError("incorrect graph separation margin")
    lines.append("RHS")
    lines.extend(f" B R{i} {v}" for i, v in enumerate(rhs) if v)
    lines.append("BOUNDS")
    lines.extend(f" FR BOX X{j}" for j in range(len(edges)))
    return (len(edges), n, 2 * len(edges)), "\n".join([*lines, "ENDATA", ""])


def cases(panel, *, feasible=False):
    """Yield the name, original shape, MPS text and known cost for feasible cases."""
    if panel == "wide" and not feasible:
        for n, kind, b in product(
            (17, 33, 65, 257), ("cycle", "positive", "weighted", "band"), (0.25, 0.5)
        ):
            shape = 2 * n + 1, n, (4 if kind == "band" else 3) * n
            yield f"wide-{n}-{kind}-{b}", shape, wide(n, kind, b), None
    elif panel == "balanced":
        if feasible:
            for n, a in product((4, 8, 16, 24, 32, 64), (1, 2)):
                yield (
                    f"balanced-feasible-{n}-{a}",
                    (n, n, 2 * n),
                    balanced(n, a, 3, False),
                    0,
                )
        else:
            for n, a, b in (
                (6, 1, 3),
                (8, 2, 3),
                (10, 1, 3),
                (12, 3, 4),
                (14, 1, 3),
                (16, 2, 3),
            ):
                yield f"balanced-{n}", (n, n, 2 * n), balanced(n, a, b, True), None
    elif panel in ("zero", "boxed"):
        styles = ("linear", "periodic", "scrambled")
        for n, style, delta in product(
            (11, 19, 25, 37), styles, (0,) if feasible else (1, 2)
        ):
            text, cost = weighted(n, style, delta, panel == "boxed")
            name = f"{panel}-{n}-{style}-{delta}"
            yield name, (n, n + 1, 3 * n), text, cost if feasible else None
    elif panel in ("over", "large"):
        for n, m, d, mixed in dimensions(panel == "large"):
            text, cost = tall(n, m, d, mixed, not feasible)
            name = f"{panel}-{n}-{m}-{d}-{mixed}"
            yield name, (n, m, n * d), text, cost if feasible else None
    elif panel in GRAPH_PANELS:
        transfer = panel == "graph-transfer"
        if transfer:
            prefix, sizes = "transfer", (7, 13, 19)
            units = (11, 19, 43, 127, 997, 2053)
        else:
            prefix, sizes = "dependency", (6, 10, 18)
            units = (5, 31, 73, 137, 313, 769, 4093)
        twins = (("-boundary", 0.0), ("-interior", -(2**-22)))
        shifts = twins if feasible else (("", 1.0),)
        for n, unit, chords, (suffix, shift) in product(sizes, units, (0, 1), shifts):
            shape, text = graph(n, unit, chords, shift, transfer=transfer)
            name = f"{prefix}-{n}-{unit}-{chords}{suffix}"
            yield name, shape, text, 0 if feasible else None
    else:
        raise ValueError("no such panel")
