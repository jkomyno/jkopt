"""Price-limited selections with local cover and adjacent group constraints.

The reference enumerates all masks in each group and keeps the cheapest
prefix for every last mask and total count. Group boundaries are absent
from the MPS file and can vary within a single instance.
"""

from itertools import accumulate
from random import Random
from typing import NamedTuple

import check_costed_covers as covers

SUITES = ("rings", "overlap", "handoffs")


class Chain(NamedTuple):
    widths: tuple[int, ...]
    model: covers.Cover


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown adjacent cover {suite}")
    rng = Random(seed)
    widths = []
    while sum(widths) < 70 + seed % 19:
        widths.append(rng.choice((5, 7) if suite == "rings" else (5, 6, 7, 8)))
    n = sum(widths)
    rows = []
    witness = set()
    groups = []
    for left, width in zip(accumulate(widths, initial=0), widths):
        group = list(range(left, left + width))
        rng.shuffle(group)
        witness.update(group[::2])
        groups.append(group)

    def limit(terms, high):
        row = [0] * n
        for j, v in terms:
            row[j] = v
        upper = max(high, sum(row[j] for j in witness))
        if upper < sum(max(0, v) for v in row):
            rows.append((tuple(row), upper))

    for i, group in enumerate(groups):
        if suite == "rings":
            for j, col in enumerate(group):
                limit([(group[j - 1], -1), (col, -1)], -1)
        else:
            for _ in range(len(group) + 2):
                size = rng.randint(2, 4)
                subset = rng.sample(group, size)
                weight = 3 if suite == "overlap" else 1
                limit([(j, -rng.randint(1, weight)) for j in subset], -rng.randint(1, size))
        if not i:
            continue
        previous = groups[i - 1]
        for _ in range(2 * len(group) if suite == "handoffs" else 3):
            source, target = previous, group
            if rng.randrange(2):
                source, target = target, source
            a, b = rng.sample(source, 2)
            c, d = rng.sample(target, 2)
            if rng.randrange(2):
                limit([(a, 1), (b, 1), (c, -1)], 1)
            else:
                limit([(a, 1), (c, -1), (d, -1)], 0)

    maximum = 5 if suite == "handoffs" else 39
    prices = tuple(rng.randint(1, maximum) for _ in range(n))
    budget = sum(prices[j] for j in witness) + rng.randrange(4, 20)
    model = covers.Cover(
        prices, len(witness) - rng.randrange(0, 4), tuple(rows),
        budget, bool(seed & 1), bool(seed & 2)
    )
    return Chain(tuple(widths), model)


def optimum(chain):
    """Apply each row once, when its last variable enters the prefix."""
    model = chain.model
    if sum(chain.widths) != len(model.prices):
        raise ValueError("group sizes disagree with the cost vector")
    constraints = [[] for _ in chain.widths]
    ends = list(accumulate(chain.widths))
    for row, hi in model.limits:
        support = [(j, v) for j, v in enumerate(row) if v]
        i = next(i for i, end in enumerate(ends) if support[-1][0] < end)
        first = ends[i - 2] if i > 1 else 0
        if support[0][0] < first:
            raise ValueError("nonadjacent group constraint")
        edge = support[0][0] < ends[i] - chain.widths[i]
        terms = [(j - first, v) for j, v in support]
        constraints[i].append((edge, terms, hi))

    # Keys before a step are the previous group masks. Each maps
    # saturated counts to the minimum cost of a feasible prefix.
    states = {0: {0: 0}}
    for i, width in enumerate(chain.widths):
        prev = chain.widths[i - 1] if i else 0
        prices = model.prices[ends[i] - width : ends[i]]
        local = [(row, rhs) for edge, row, rhs in constraints[i] if not edge]
        crossing = [(row, rhs) for edge, row, rhs in constraints[i] if edge]
        following = {}
        for mask in range(1 << width):
            high = mask << prev
            if not fits(high, local):
                continue
            cost = sum(p for j, p in enumerate(prices) if mask >> j & 1)
            count = mask.bit_count()
            best = {}
            for other, options in states.items():
                if not fits(high | other, crossing):
                    continue
                for k, v in options.items():
                    total = min(model.required, k + count)
                    if cost + v < best.get(total, model.budget + 1):
                        best[total] = cost + v
            if best:
                following[mask] = best
        states = following

    return min(opts[model.required] for opts in states.values() if model.required in opts)


def fits(mask, rows):
    return all(
        sum(v for j, v in terms if mask >> j & 1) <= hi for terms, hi in rows
    )


def mps(chain, order=None):
    return covers.mps(chain.model, order)
