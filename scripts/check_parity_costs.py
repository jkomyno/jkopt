"""Generate affine binary costs with independently enumerated optima.

A coordinate is a private bit plus a parity of shared inputs, modulo
two. Fix the shared inputs arbitrarily. Each block can still choose
every one of its coordinate vectors. The reference enumerates those
vectors directly, without using the gate graph or row equations.
"""

from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("small", "dense", "overlap", "bridges", "aggregate", "fanout")


class Block(NamedTuple):
    width: int
    # Charge, chosen coordinates and the desired parity.
    terms: tuple[tuple[int, int, int], ...]


class Case(NamedTuple):
    seed: int
    suite: str
    shared: int
    blocks: tuple[Block, ...]


def generate(seed, suite):
    if suite not in SUITES:
        raise ValueError(f"unknown parity suite {suite}")
    rng = Random(5011 * SUITES.index(suite) + seed)
    if suite == "dense":
        widths = [rng.randint(10, 13)]
    elif suite in ("overlap", "bridges", "fanout"):
        widths = [rng.randint(4, 8) for _ in range(rng.randint(4, 6))]
    else:
        widths = [rng.randint(3, 5), rng.randint(3, 5)]
    shared = rng.randint(12, 16) if suite in ("overlap", "fanout") else 0
    blocks = []
    for width in widths:
        masks = [1 << i for i in range(width)]
        masks += [rng.randrange(1, 1 << width) for _ in range(4 * width)]
        terms = tuple(
            (rng.randint(1, 29), mask, rng.randrange(2)) for mask in masks
        )
        blocks.append(Block(width, terms))
    return Case(seed, suite, shared, tuple(blocks))


def optimum(case):
    def cost(terms, x):
        return sum(
            c for c, mask, desired in terms if (mask & x).bit_count() % 2 != desired
        )

    return sum(
        min(cost(block.terms, bits) for bits in range(1 << block.width))
        for block in case.blocks
    )


def mps(case):
    rng = Random(case.seed + 798233)
    rows, columns, bounds = {}, {}, {}

    def variable(binary=False):
        name = f"v{len(columns)}"
        columns[name] = {}
        bounds[name] = None if binary else 1
        return name

    def row(terms, side, equal=False):
        name = f"r{len(rows)}"
        scale = rng.choice((-8, -3, -1, 1, 2, 5))
        rows[name] = ("E" if equal else "L" if scale > 0 else "G", side * scale)
        for j, value in terms:
            columns[j][name] = scale * value

    def copy(x, invert):
        y = variable()
        row(((y, 1), (x, 1 if invert else -1)), int(invert), True)
        return y

    def gate(x, y, invert=False):
        z = variable()
        # Exclude precisely the four assignments of the wrong parity.
        for corner in range(8):
            if corner.bit_count() % 2 != invert:
                terms = (
                    (j, 1 if corner & (1 << k) else -1)
                    for k, j in enumerate((x, y, z))
                )
                row(terms, corner.bit_count() - 1)
        return z

    def parity(inputs, invert=False):
        rng.shuffle(inputs)
        while len(inputs) > 2:
            inputs.insert(0, gate(inputs.pop(), inputs.pop()))
        return gate(*inputs, invert)

    tails = []
    for _ in range(case.shared):
        u = variable(True)
        tails.append(gate(tails[-1], u) if tails else u)
    bills = []
    first = []
    for block in case.blocks:
        basis = [variable(True) for _ in range(block.width)]
        if tails:
            basis[0] = gate(basis[0], tails[-1])
            for i in range(1, len(basis)):
                basis[i] = gate(basis[i], rng.choice(tails))
        first.append(basis[0])
        for c, mask, desired in block.terms:
            inputs = [v for i, v in enumerate(basis) if mask & (1 << i)]
            if len(inputs) == 1:
                output = copy(inputs[0], desired)
            else:
                output = parity(inputs, desired)
            # Paired complements keep the output unchanged, even
            # when the intermediate copy has the opposite phase.
            if case.suite == "fanout":
                for _ in range(rng.randrange(1, 4)):
                    flip = rng.randrange(2)
                    output = copy(copy(output, flip), flip)
            bills.append((output, c))
    if case.suite == "bridges":
        for x, y in zip(first, first[1:]):
            c = rng.randint(1, 19)
            bills.extend([(gate(x, y), c), (gate(y, x), -c)])
    if case.suite == "aggregate":
        total = variable()
        bounds[total] = sum(c for _, c in bills)
        row([(total, -1), *bills], 0, True)
        columns[total]["obj"] = 1
    else:
        for j, value in bills:
            columns[j]["obj"] = value
    return binary_mps("costs", rows, columns, bounds, case.seed)
