"""Binary choices on trees with signed prices and optional global quotas.

The independent reference enumerates masks within each vertex and combines
the child tables by exact count. The flat MPS contains no tree metadata.
"""

from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("rewards", "ranges", "reserves")


Limit = tuple[tuple[int, ...], int]


class Tree(NamedTuple):
    parents: tuple[int, ...]
    prices: tuple[tuple[int, ...], ...]
    limits: tuple[tuple[Limit, ...], ...]
    lower: int
    upper: int


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown tree family {suite}")
    rng = Random(seed)
    parents = []
    prices = []
    witness = []
    limits = []
    n = 0
    target = rng.randint(55, 105)
    while n < target:
        i = len(prices)
        parent = -1 if i == 0 else rng.randrange(i)
        parents.append(parent)
        width = rng.randint(2, 4)
        prices.append(tuple(rng.randint(-9, 15) for _ in range(width)))
        active = rng.randint(1, (1 << width) - 2)
        witness.append(tuple((active >> j) & 1 for j in range(width)))
        block = witness[i] + (witness[parent] if i else ())
        rows = []

        def limit(a, b):
            value = sum(v * x for v, x in zip(a, block, strict=True))
            bound = max(value, b)
            if bound < sum(max(v, 0) for v in a):
                rows.append((tuple(a), bound))

        # Require a nonempty proper subset at each vertex.
        pad = [0] * (len(block) - width)
        limit([-1] * width + pad, -1)
        limit([1] * width + pad, width - 1)
        if i:
            for _ in range(rng.randint(2, 5)):
                child = rng.sample(range(width), rng.randint(1, 2))
                source = rng.sample(range(width, len(block)), rng.randint(1, 2))
                coefficients = [0] * len(block)
                for j in child + source:
                    coefficients[j] = rng.choice((-3, -2, -1, 1, 2, 3))
                limit(coefficients, rng.randint(-2, 0))
        limits.append(tuple(rows))
        n += width

    count = sum(map(sum, witness))
    if suite == "rewards":
        lower, upper = 0, n
    elif suite == "ranges":
        lower, upper = count - rng.randrange(3), count + rng.randrange(3)
    else:
        lower, upper = count, n
    return Tree(tuple(parents), tuple(prices), tuple(limits), lower, upper)


def optimum(tree):
    children = [[] for _ in tree.parents]
    for i, parent in enumerate(tree.parents[1:], 1):
        if not 0 <= parent < i:
            raise ValueError("a child must follow its parent")
        children[parent].append(i)

    def visit(i):
        fees = tree.prices[i]
        options = {}
        for mask in range(1 << len(fees)):
            cost = sum(v for j, v in enumerate(fees) if mask >> j & 1)
            options[mask] = {mask.bit_count(): cost}

        for k in children[i]:
            subtree = visit(k)
            width = len(tree.prices[k])
            for mask, local in options.items():
                attached = {}
                for other, costs in subtree.items():
                    if feasible(tree.limits[k], (mask << width) | other):
                        for count, value in costs.items():
                            attached[count] = min(attached.get(count, value), value)
                combined = {}
                for left, base in local.items():
                    for right, extra in attached.items():
                        key, value = left + right, base + extra
                        if key <= tree.upper:
                            combined[key] = min(combined.get(key, value), value)
                options[mask] = combined
        return options

    return min(
        value
        for mask, costs in visit(0).items()
        if feasible(tree.limits[0], mask)
        for count, value in costs.items()
        if tree.lower <= count <= tree.upper
    )


def feasible(rows, mask):
    return all(
        sum(v for j, v in enumerate(a) if mask >> j & 1) <= b
        for a, b in rows
    )


def mps(tree, order=None):
    rows = {}
    groups = []
    columns = {}
    for i, fees in enumerate(tree.prices):
        keys = [f"x{len(columns) + j}" for j in range(len(fees))]
        groups.append(keys)
        columns.update((k, {"obj": v}) for k, v in zip(keys, fees, strict=True))
        joint = keys + (groups[tree.parents[i]] if i else [])
        for a, bound in tree.limits[i]:
            key = f"r{len(rows)}"
            rows[key] = ("L", bound)
            for name, value in zip(joint, a, strict=True):
                if value:
                    columns[name][key] = value

    for name, sense, rhs in (("minimum", "G", tree.lower), ("maximum", "L", tree.upper)):
        if (sense == "G" and rhs > 0) or (sense == "L" and rhs < len(columns)):
            rows[name] = (sense, rhs)
            for column in columns.values():
                column[name] = 1
    return binary_mps("tree", rows, columns, dict.fromkeys(columns), order)
