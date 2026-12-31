"""Generate mixed models with large slacks and exact binary64 witnesses.

The continuous rows are constructed around a dyadic point. A separate
enumeration drops all rows touching continuous variables and checks that
the point attains the best cost in the resulting binary relaxation.
Only the model data are written to the MPS file.
"""

from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

# Shared coordinates, resource equations, maximum support, odd factors.
SHAPES = (
    (6, 10, 2, (3, 5, 7)),
    (8, 24, 3, (3, 7)),
    (10, 36, 4, (3, 5, 7)),
    (14, 60, 5, (5, 7, 11)),
    (18, 96, 6, (3, 5, 7)),
    (20, 86, 5, (11, 13)),
    (24, 128, 6, (5, 7, 13)),
    (30, 112, 4, (3, 5, 7)),
    (32, 144, 6, (3, 5, 7, 11)),
)
MIXED = (
    (3, 5, 7, 9, 15),
    (9, 25),
    (3, 9),
    (3, 5, 7),
    (5, 7, 11),
    (3, 5, 7),
    (3, 5, 7, 11),
    (15, 21, 35),
    (3, 5, 7, 11, 13),
)
PANELS = ("slack-grid", "slack-factors", "slack-counts", "slack-blocks")


class Case(NamedTuple):
    rows: dict
    columns: dict
    bounds: dict
    lower: dict
    scale: int
    witness: dict


def suites(panel):
    if panel not in PANELS:
        raise ValueError(f"unknown slack panel {panel}")
    return tuple(f"{panel.removeprefix('slack-')}-{i}" for i in range(len(SHAPES)))


def choices(rng, family, shape):
    """Build the binary part and a candidate set of chosen switches."""
    count = rng.randint(4, 9)
    bits = list(range(count))
    if family == "grid":
        costs = rng.sample(range(-26, 65), count)
        take = rng.randint(1, count - 1)
        cols = {f"z{j}": {"choose": 1, "obj": c} for j, c in enumerate(costs)}
        chosen = set(sorted(bits, key=costs.__getitem__)[:take])
        return {"choose": ("E", take)}, cols, chosen

    signs = rng.choices((-1, 1), k=count)
    costs = rng.sample(range(-100, 120), count)
    charges = [s * c for s, c in zip(signs, costs, strict=True)]
    cols = {f"z{j}": {"obj": c} for j, c in enumerate(charges)}
    chosen = {j for j, c in enumerate(charges) if c < 0}
    take = rng.randint(1, count - 1)
    side = rng.choice(("E", "G", "L"))
    if family == "factors":
        groups = [bits]
    else:
        rng.shuffle(bits)
        if family == "counts":
            mid = count // 2
            groups = [bits[:mid], bits[mid:]][: 2 - shape % 3]
        else:
            parts = rng.choice((3, 4))
            groups = [bits[i::parts] for i in range(parts)]

    rows = {}
    for i, group in enumerate(groups):
        if family != "factors":
            side = rng.choice(("E", "G", "L"))
            take = rng.randint(0, len(group))
        label = "choose" if family == "factors" else f"count{i}"
        cheap = sum(costs[j] < 0 for j in group)
        size = {"E": take, "G": max(take, cheap), "L": min(take, cheap)}[side]
        selected = set(sorted(group, key=costs.__getitem__)[:size])
        shift = sum(signs[j] < 0 for j in group)
        rows[label] = (side, take - shift)
        for j in group:
            if family == "factors":
                cols[f"z{j}"] = {label: signs[j], "obj": charges[j]}
            else:
                cols[f"z{j}"][label] = signs[j]
            if (j in selected) ^ (signs[j] < 0):
                chosen.add(j)
            else:
                chosen.discard(j)
    return rows, cols, chosen


def generate(seed, suite):
    family, number = suite.rsplit("-", 1)
    shape = int(number)
    if suite not in suites(f"slack-{family}"):
        raise ValueError(f"unknown slack suite {suite}")
    rng = Random(seed + 73 * shape)
    n, m, width, factors = SHAPES[shape]
    n += rng.randint(-1, 1)
    simple = family == "grid"
    if not simple:
        factors = MIXED[shape]
    if family == "blocks":
        # A separate distribution for additional selection groups.
        # Change the number of equations, sparsity and slack factors.
        n = rng.randint(8, 41)
        m = rng.randint(2 * n, 4 * n)
        width = rng.randint(2, 8)
        factors = rng.choice(((9, 15, 27), (7, 21, 49), (5, 11, 25), (3, 13, 39)))

    rows, cols, chosen = choices(rng, family, shape)
    count = len(cols)
    bounds = {name: None for name in cols}
    scale = 1 << (32 if simple else 24)
    witness = {f"z{j}": scale * (j in chosen) for j in range(count)}
    base = [rng.randrange(520, 1010) for _ in range(n)]
    delta = [rng.randrange(1, 16) for _ in range(n)]
    if shape in (1, 3, 5):
        for j in range(0, n, 3):
            base[j] = -base[j]
    lower = {}
    for j in range(n):
        name = f"x{j}"
        cols[name] = {}
        lower[name] = base[j]
        bounds[name] = base[j] + rng.randint(1, 4)
        witness[name] = base[j] * scale + delta[j]

    for i in range(m):
        label = f"v{i}"
        pivot = rng.choice(factors)
        unit = rng.choice((-2, -1, 1, 2))
        value = (
            rng.randint(140_000_000, 180_000_000)
            if simple
            else rng.randint(9_000_000, 480_000_000)
        )
        rhs = pivot * value * scale
        indices = {i % n}
        while len(indices) < (width if i < n else rng.randint(2, width)):
            indices.add(rng.randrange(n))
        for j in sorted(indices):
            a = rng.choice((-4, -2, -1, 1, 2, 4)) * rng.randint(1, 4)
            a *= 1 << (11 if simple else rng.randint(8, 14))
            cols[f"x{j}"][label] = unit * a
            rhs += a * witness[f"x{j}"]
        for j in rng.sample(range(count), rng.randint(1, 3)):
            c = rng.randrange(-30, 31) * 10_000 + 7
            cols[f"z{j}"][label] = unit * c
            rhs += c * witness[f"z{j}"]
        cols[f"s{i}"] = {label: unit * pivot}
        witness[f"s{i}"] = value * scale
        rhs *= unit
        side = rhs / scale
        if side * scale != rhs:
            raise ValueError("the side is not representable in binary64")
        rows[label] = ("E", side)

    return Case(rows, cols, bounds, lower, scale, witness)


def satisfies(side, value, rhs):
    return {"E": value == rhs, "L": value <= rhs, "G": value >= rhs}[side]


def optimum(case):
    """Check all rows in integer units and bound the cost by enumeration."""
    rows, columns, bounds, lower, scale, witness = case
    bits = []
    terms = {r: [] for r in rows}
    activities = dict.fromkeys(rows, 0)
    cost = 0
    for name, column in columns.items():
        value = witness[name]
        if (value / scale) * scale != value:
            raise ValueError("inexact witness")
        if name in bounds and bounds[name] is None:
            if value not in (0, scale):
                raise ValueError("nonbinary switch")
            bits.append(name)
        elif (
            value < lower.get(name, 0) * scale
            or name in bounds
            and value > bounds[name] * scale
            or column.get("obj", 0) != 0
        ):
            raise ValueError("invalid continuous variable")
        for r, a in column.items():
            if r == "obj":
                cost += a * value
            else:
                terms[r].append((name, a))
                activities[r] += a * value

    pure = []
    for r, (side, rhs) in rows.items():
        numerator, denominator = rhs.as_integer_ratio()
        if not satisfies(side, activities[r] * denominator, numerator * scale):
            raise ValueError(f"witness fails {r}")
        if all(j in bits for j, _ in terms[r]):
            pure.append((terms[r], side, rhs))

    # No assumption about signs, disjoint supports or tight rows.
    best = None
    for assignment in product((0, 1), repeat=len(bits)):
        x = dict(zip(bits, assignment, strict=True))
        if all(
            satisfies(side, sum(a * x[j] for j, a in term), rhs)
            for term, side, rhs in pure
        ):
            value = sum(columns[j].get("obj", 0) * x[j] for j in bits)
            best = value if best is None else min(best, value)
    if best is None or best * scale != cost:
        raise ValueError("the feasible cost and relaxation bound differ")
    return best


def mps(case, order=None):
    text = binary_mps("near", case.rows, case.columns, case.bounds, order)
    bounds = "".join(f" LO bnd {j} {v}\n" for j, v in case.lower.items())
    return text.replace("ENDATA", bounds + "ENDATA")
