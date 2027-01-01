"""Equal-cost switch covers with independent cardinality witnesses.

Small systems use exhaustive subsets. In larger systems the initial
requirements certify a lower bound before rows and columns are shuffled.
Disjoint groups and overlapping cycles use different lower bounds.
A feasible set attains each one. The solver receives just the MPS.
"""

from itertools import combinations
from random import Random
from typing import NamedTuple

from mps_order import binary_mps


class Case(NamedTuple):
    n: int
    rows: list[tuple[dict[int, int], int]]
    flip: set[int]
    suite: str
    witness: set[int] | None = None
    groups: int = 0


SMALL = ("uniform", "weighted", "affine", "unequal", "dense", "rare", "two", "tiers")


def small(seed, suite):
    rng = Random(seed + 317 * SMALL.index(suite))
    n = rng.randrange(9, 15)
    target = rng.randint(2, n // 2 + 1)
    m = rng.randint(n // 2, 2 * n)
    high = {
        "uniform": 1,
        "weighted": 8,
        "affine": 6,
        "unequal": 17,
        "dense": 7,
        "rare": 3,
        "two": 2,
        "tiers": 71,
    }[suite]
    rows = []
    for _ in range(m):
        size = rng.randint(
            (2 * n // 3 if suite == "dense" else 2), n if suite != "rare" else 4
        )
        weight = {j: rng.randint(1, high) for j in rng.sample(range(n), size)}
        rhs = rng.randint(1, max(1, sum(weight.values()) * target // n))
        rows.append((weight, rhs))
    flip = (
        {i for i in range(n) if rng.choice((True, False))}
        if suite in ("affine", "tiers", "unequal")
        else set()
    )
    return Case(n, rows, flip, suite)


GROUPED = (
    "buckets",
    "shared",
    "dense-buckets",
    "coupled",
    "loose",
    "twice",
    "prices",
    "levels",
    "broad",
    "regions",
)


def grouped(seed, suite):
    rng = Random(seed + 733 * GROUPED.index(suite))
    g = rng.randint(4, 8) if suite not in ("broad", "regions") else rng.randint(8, 12)
    sizes = [rng.randint(5, 11) for _ in range(g)]
    n = sum(sizes)
    pool = list(range(n))
    rng.shuffle(pool)
    witness = set()
    rows = []
    for k in sizes:
        members = pool[:k]
        del pool[:k]
        count = rng.randint(1, k // 2)
        witness.update(members[:count])
        unit = rng.randint(1, 10) if suite == "prices" else 1
        rows.append((dict.fromkeys(members, unit), count * unit))
    if suite == "twice":
        rng.shuffle(sizes)
        pool = list(range(n))
        rng.shuffle(pool)
        for k in sizes:
            members = pool[:k]
            del pool[:k]
            d = len(set(members) & witness)
            if d:
                rows.append((dict.fromkeys(members, 1), d))
    for _ in range(n * (2 if suite in ("coupled", "regions", "levels") else 1)):
        high = (
            1
            if suite in ("buckets", "shared", "regions")
            else 2
            if suite in ("twice", "loose")
            else 9
        )
        size = (
            rng.randint(3, 14)
            if suite not in ("dense-buckets", "broad")
            else rng.randint(n // 5, 2 * n // 3)
        )
        w = {i: rng.randint(1, high) for i in rng.sample(range(n), size)}
        d = sum(v for j, v in w.items() if j in witness)
        if suite in ("buckets", "loose", "levels"):
            d -= rng.randint(0, max(1, d // 3))
        if d > 0:
            rows.append((w, d))
    flip = (
        {i for i in range(n) if rng.choice((True, False))}
        if suite in ("shared", "prices", "levels", "regions")
        else set()
    )
    return Case(n, rows, flip, suite, witness, g)


# The repeat entries use independent seeds for the same distributions.
OVERLAP = (
    "triples",
    "balanced",
    "noisy",
    "rounded",
    "weighted-groups",
    "tight",
    "hubs",
    "thin",
    "tight-repeat",
    "tall",
    "weighted-repeat",
    "weak",
)


def overlap(seed, suite):
    rng = Random(seed + 413 * OVERLAP.index(suite))
    g = rng.choice([5, 7, 9, 11])
    size = rng.randint(4, 8)
    n = size * g
    witness = set()
    rows = []
    order = list(range(n))
    rng.shuffle(order)
    for i in range(g):
        witness.update(order[i * size : i * size + rng.randint(1, size // 2)])
    for i in range(g):
        group = order[i * size : (i + 1) * size]
        width = 2 if suite != "triples" else 3
        support = [
            order[((i + j) % g) * size + k] for j in range(width) for k in range(size)
        ]
        weights = {j: 1 for j in support}
        if suite in ("weighted-repeat", "weighted-groups"):
            weights.update(dict.fromkeys(group, 2))
        d = sum(w for j, w in weights.items() if j in witness)
        if i == 0 and suite == "rounded":
            d -= 1
        rows.append((weights, d))
    counts = {"tall": 3, "weak": 0.25, "thin": 0.5}
    for i in range(int(n * counts.get(suite, 1))):
        high = (
            1
            if suite in ("balanced", "rounded", "noisy", "hubs", "weak")
            else 2
            if suite in ("weighted-repeat", "triples", "weighted-groups")
            else 9
        )
        members = rng.sample(range(n), rng.randint(3, 14))
        if suite == "hubs":
            members.append(order[i % 3])
        weights = {j: rng.randint(1, high) for j in members}
        d = sum(v for j, v in weights.items() if j in witness)
        if suite not in ("balanced", "tight", "tall", "tight-repeat"):
            d -= rng.randint(0, max(1, d // 3))
        if d > 0:
            rows.append((weights, d))
    flip = {i for i in range(n) if rng.choice((True, False))}
    return Case(n, rows, flip, suite, witness, g)


LINKED = ("regular", "ragged", "double", "weighted-links", "layers", "loose-links")


def linked(seed, suite):
    """Random regular incidence graphs, including unequal group sizes."""
    rng = Random(seed + 1013 * LINKED.index(suite))
    g = rng.randint(6, 12)
    degree = rng.randint(2, 5)
    size = rng.randint(5, 9)
    sizes = [
        rng.randint(4, 10) if suite in ("ragged", "weighted-links") else size
        for _ in range(g)
    ]
    n = sum(sizes)
    pool = list(range(n))
    rng.shuffle(pool)
    groups = []
    witness = set()
    for count in sizes:
        members = pool[:count]
        del pool[:count]
        groups.append(members)
        witness.update(members[: rng.randint(1, count // 2)])

    # Swap the endpoints of two edges, preserving every degree.
    # Diagonal edges remain so each column can carry a second unit
    # on exactly one row without changing the aggregate certificate.
    links = [[(i + j) % g for j in range(degree)] for i in range(g)]
    for _ in range(8 * g * degree):
        a, b = rng.sample(links, 2)
        i, j = rng.randrange(1, degree), rng.randrange(1, degree)
        if a[i] not in b and b[j] not in a:
            a[i], b[j] = b[j], a[i]
    rows = []
    for i, neighbors in enumerate(links):
        w = {
            j: 2 if k == i and suite in ("double", "weighted-links") else 1
            for k in neighbors
            for j in groups[k]
        }
        rows.append((w, sum(w[j] for j in witness & w.keys())))

    high = 9 if suite in ("layers", "weighted-links") else 2
    for _ in range(n):
        cols = rng.sample(range(n), rng.randint(3, 14))
        w = {j: rng.randint(1, high) for j in cols}
        d = sum(w[j] for j in witness & w.keys())
        if suite != "layers":
            d -= rng.randint(0, max(1, d // (2 if suite == "loose-links" else 3)))
        if d > 0:
            rows.append((w, d))
    flip = {i for i in range(n) if rng.choice((True, False))}
    return Case(n, rows, flip, suite, witness, g)


def generate(seed, suite):
    if suite in SMALL:
        return small(seed, suite)
    if suite in GROUPED:
        return grouped(seed, suite)
    if suite in LINKED:
        return linked(seed, suite)
    if suite in OVERLAP:
        return overlap(seed, suite)
    raise ValueError(f"unknown cover suite {suite}")


def minimum(case):
    if case.witness is None:
        for k in range(case.n + 1):
            for selected in combinations(range(case.n), k):
                if all(sum(w.get(j, 0) for j in selected) >= d for w, d in case.rows):
                    return k
        raise AssertionError("all enabled")

    if case.suite in GROUPED:
        seen = set()
        cost = 0
        for w, d in case.rows[: case.groups]:
            if w.keys() & seen:
                raise ValueError("the bound needs disjoint supports")
            seen.update(w)
            cost += (d + max(w.values()) - 1) // max(w.values())
    else:
        # Sum the first inequalities. Any one selected switch can pay
        # at most its total coefficient, even if it serves many groups.
        weights = [0] * case.n
        demand = 0
        for a, d in case.rows[: case.groups]:
            demand += d
            for j, w in a.items():
                weights[j] += w
        maximum = max(weights)
        cost = (demand + maximum - 1) // maximum
    if len(case.witness) != cost or any(
        sum(v for j, v in a.items() if j in case.witness) < d for a, d in case.rows
    ):
        raise ValueError("witness does not attain the lower bound")
    return cost


def optimum(case):
    return minimum(case) - len(case.flip)


def mps(case, order=None):
    columns = {f"x{j}": {"obj": -1 if j in case.flip else 1} for j in range(case.n)}
    rows = {}
    for i, (w, d) in enumerate(case.rows):
        name = f"r{i}"
        sign = (-1) ** i
        d -= sum(v for j, v in w.items() if j in case.flip)
        rows[name] = ("G" if sign > 0 else "L", sign * d)
        for j, c in w.items():
            columns[f"x{j}"][name] = sign * (-c if j in case.flip else c)
    return binary_mps("cover", rows, columns, dict.fromkeys(columns), order)
