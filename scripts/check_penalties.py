"""Penalized threshold inequalities with independently checked optima.

Small models use a grid in the two weights and the threshold. In larger
models each block has a discrete lower bound, attained simultaneously
by the recorded weights. The solver gets only the inequalities.
"""

from itertools import product
from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SMALL = ("votes", "margins", "hinges", "bills")
GROUPS = ("stars", "shared", "cycles", "uneven")


class Row(NamedTuple):
    columns: frozenset[int]
    sign: int
    margin: int
    cost: int
    linear: bool = False


class Case(NamedTuple):
    width: int
    limit: int
    rows: list[Row]
    flip: set[int]
    lower: int
    witness: tuple[int, ...]


def loss(row, point):
    score = sum(point[j] for j in row.columns) - point[-1]
    short = max(0, row.margin - row.sign * score)
    return row.cost * (short if row.linear else int(short > 0))


def small(rng, suite):
    rows = []
    limit = rng.randint(4, 8)
    size = rng.randint(5, 18)
    hard = size if suite in ("votes", "margins") else rng.randint(4, size - 1)
    for i in range(size):
        cols = frozenset(j for j in range(2) if rng.getrandbits(1))
        sign = 1 if i < 2 else -1 if i < 4 else rng.choice((-1, 1))
        margin = 1 if suite in ("votes", "hinges") else rng.randint(1, limit)
        rows.append(Row(cols, sign, margin, rng.randint(1, 40), i >= hard))
    flip = {i for i in range(hard) if rng.getrandbits(1)}
    return Case(2, limit, rows, flip, 0, ())


def groups(rng, suite):
    rows = []
    weights = []
    lower = 0
    count = rng.randint(4, 10)
    mixed = suite in ("cycles", "uneven")
    for g in range(count):
        j = len(weights)
        if mixed and g > 0 and (suite == "cycles" or rng.getrandbits(1)):
            # The two positive supports and two negative supports
            # have equal sums. At least one of the four must pay.
            costs = rng.sample(range(1, 51), 4)
            supports = [(0, 1), (2, 3), (0, 2), (1, 3)]
            for i, pair in enumerate(supports):
                cols = frozenset(j + a for a in pair)
                rows.append(Row(cols, 1 if i < 2 else -1, 1, costs[i]))
            lower += min(costs)
            options = ((0, 0, 2, 2), (2, 2, 0, 0), (4, 0, 4, 0), (0, 4, 0, 4))
            weights.extend(options[costs.index(min(costs))])
        else:
            # One positive must pay or every opposing superset must.
            costs = [rng.randint(1, 15) for _ in range(rng.randint(1, 9))]
            one = rng.randint(1, 2 * sum(costs))
            rows.append(Row(frozenset({j}), 1, 1, one))
            rows.extend(Row(frozenset({j}), -1, 1, c) for c in costs)
            lower += min(one, sum(costs))
            weights.append(4 if one > sum(costs) else 0)

    width = len(weights) + rng.randint(2, 10)
    weights.extend([0] * (width - len(weights)))
    for i, row in enumerate(rows):
        if row.sign < 0:
            # Adding nonnegative terms to the negative supports can
            # only strengthen the lower bound. Keep the witness valid.
            paid = suite == "shared" and loss(row, (*weights, 3))
            pool = [j for j, x in enumerate(weights) if not x or paid]
            extra = rng.sample(pool, rng.randint(0, len(pool)))
            rows[i] = row._replace(columns=row.columns.union(extra))
    rng.shuffle(rows)
    flip = {i for i in range(len(rows)) if rng.getrandbits(1)}
    return Case(width, 5, rows, flip, lower, (*weights, 3))


def generate(seed, suite):
    rng = Random(seed + 1511 * (SMALL + GROUPS).index(suite))
    return small(rng, suite) if suite in SMALL else groups(rng, suite)


def optimum(case):
    def value(point):
        return sum(loss(r, point) for r in case.rows)

    shift = sum(case.rows[i].cost for i in case.flip)
    if case.witness:
        if len(case.witness) != case.width + 1 or any(
            x < 0 or x > case.limit for x in case.witness
        ):
            raise ValueError("the point is outside the box")
        if value(case.witness) != case.lower:
            raise ValueError("the point misses the group bound")
        return case.lower - shift

    # Every square minor of the score normals (a,b,-1), a,b in
    # {0,1}, and box faces is 0 or ±1. The loss is affine inside
    # each cell and can only improve on reaching a threshold.
    return min(map(value, product(range(case.limit + 1), repeat=3))) - shift


def mps(case, order=None):
    rows, columns, bounds = {}, {}, {}
    for j in range(case.width + 1):
        key = f"x{j}"
        bounds[key] = case.limit
        columns[key] = {"obj": 0}
    amount = (case.width + 2) * case.limit
    for i, r in enumerate(case.rows):
        name, bit = f"r{i}", f"p{i}"
        scale = (1 + i % 7) * (-1 if i % 2 else 1)
        rhs = r.margin - (amount if i in case.flip else 0)
        rows[name] = ("G" if scale > 0 else "L", scale * rhs)
        for j in sorted(r.columns):
            columns[f"x{j}"][name] = scale * r.sign
        columns[f"x{case.width}"][name] = -scale * r.sign
        direction = -1 if i in case.flip else 1
        bounds[bit] = amount if r.linear else None
        columns[bit] = {
            "obj": direction * r.cost,
            name: scale * direction * (1 if r.linear else amount),
        }
    return binary_mps("penalties", rows, columns, bounds, order)
