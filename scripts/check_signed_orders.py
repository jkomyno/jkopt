"""Signed trails and overlapping menu counts with bounded resource orders."""

from itertools import product
from random import Random

from mps_order import binary_mps

SUITES = ("signed", "mixed", "counts")
FEES = ("allowances", "deficits", "credits")
RETURNS = ("returns", "transfers", "offsets")


def component(rng, signed):
    if signed:
        n = rng.randint(3, 5)
        extra = rng.randint(1, 4)
        width = n - 1 + extra
        a = [[0] * width for _ in range(n)]
        for j in range(n - 1):
            a[j][j] = rng.choice((-1, 1)) if j == 0 else -a[j][j - 1]
            a[j + 1][j] = rng.choice((-1, 1))
        b = [sum(row) for row in a]
        for j in range(n - 1, width):
            left, right = rng.sample(range(n), 2)
            a[left][j] = rng.choice((-1, 1))
            a[right][j] = rng.choice((-1, 1))
        return list(zip(["E"] * n, b, a))
    width = rng.randint(3, 6)
    count = rng.randint(1, 2)
    rows = [("E", count, [1] * width)]
    for _ in range(rng.randint(1, 4)):
        coeff = [rng.choice((-1, 0, 1)) for j in range(width)]
        if any(coeff):
            rows.append((rng.choice("ELLGG"), sum(coeff[:count]), coeff))
    return rows


def priced(rng, suite):
    # Use one group with direct inclusion rewards or fees. Each
    # extra count admits an independently planted feasible set.
    n = rng.randint(5, 11)
    r = rng.randint(2, 6)
    count = rng.randint(1, n - 1)
    bits = sorted(rng.sample(range(n), count))
    rules = [("E", count, [1] * n)]
    for _ in range(rng.randint(1, 6)):
        a = [rng.choice([-1, 1, 0, 0]) for _ in range(n)]
        if any(a):
            rules.append((rng.choice("ELG"), sum(a[j] for j in bits), a))
    fees = [rng.randint(-90, 80) for _ in range(n)]
    resources = []
    loads = []
    for _ in range(r):
        row = [rng.randint(0, 6) for _ in range(n)]
        if not any(row):
            row[0] = 1
        credit = (
            rng.randint(1, 9)
            if suite == "allowances"
            else rng.randint(-7, -1)
            if suite == "deficits"
            else rng.randint(-7, 9)
        )
        size = rng.randint(1, 9)
        limit = max(1, (sum(row) - credit + size - 1) // size)
        menu = [(size, rng.randint(2, 90), limit)]
        for _ in range(rng.randint(0, 3)):
            menu.append((rng.randint(1, 8), rng.randint(0, 90), rng.randint(1, 4)))
        resources.append((credit, menu, rng.choice([1, -1])))
        loads.append(row)
    return [(rules, list(zip(*loads)), [0] * n, fees)], resources


def returns(rng, suite):
    # Replacing a resource can save stock at the old location while
    # consuming it at the new one. The limit of the first offer still
    # covers the largest possible load after any of these sign changes.
    kind = {"returns": "allowances", "transfers": "deficits", "offsets": "credits"}[suite]
    groups, resources = priced(rng, kind)
    rules, loads, flip, fees = groups[0]
    changes = []
    for row in loads:
        values = list(row)
        active = [i for i, v in enumerate(values) if v]
        if len(active) >= 2:
            rng.shuffle(active)
            count = 1 if suite == "returns" else rng.randrange(1, len(active))
            for i in active[:count]:
                values[i] *= -1
        changes.append(tuple(values))
    return [(rules, changes, flip, fees)], resources


def generate(seed, suite):
    rng = Random(seed)
    if suite in RETURNS:
        return returns(rng, suite)
    if suite in FEES:
        return priced(rng, suite)
    if suite not in SUITES:
        raise ValueError(f"unknown signed order suite {suite}")
    m = rng.randint(3, 7)
    groups = []
    maximum = [0] * m
    for g in range(rng.randint(2, 5)):
        rules = component(rng, suite == "signed" or suite == "mixed" and g % 2 == 0)
        loads = []
        flip = []
        for _ in rules[0][2]:
            row = [0] * m
            for i in rng.sample(range(m), rng.randint(1, 3)):
                row[i] = rng.randint(1, 7)
                maximum[i] += row[i]
            loads.append(row)
            flip.append(rng.randint(0, 1))
        groups.append((rules, loads, flip, [0] * len(loads)))
    offers = []
    for end in maximum:
        credit = rng.randint(-6, 7)
        size = rng.randint(2, 12)
        options = [
            (size, rng.randint(1, 180), max(1, (end - credit + size - 1) // size))
        ]
        for _ in range(rng.randint(0, 2)):
            options.append((rng.randint(1, 9), rng.randint(1, 97), rng.randint(1, 5)))
        offers.append((credit, options, rng.choice((-1, 1))))
    return groups, offers


def valid(bits, kind, side, terms):
    lhs = sum(a * x for a, x in zip(terms, bits))
    if kind == "E":
        return lhs == side
    return lhs >= side if kind == "G" else lhs <= side


def optimum(model):
    groups, offers = model
    tables = []
    for credit, menu, _ in offers:
        options = []
        for vector in product(*(range(hi + 1) for _, _, hi in menu)):
            cost = sum(v * fee for v, (_, fee, _) in zip(vector, menu))
            supply = credit + sum(v * size for v, (size, _, _) in zip(vector, menu))
            options.append((cost, supply))
        tables.append(sorted(options))
    possible = []
    # Enumerate complete bit vectors within each count block, then
    # every combination across blocks and every order size.
    for rules, loads, _, fees in groups:
        choices = []
        for bits in product([0, 1], repeat=len(loads)):
            if all(valid(bits, *row) for row in rules):
                choices.append(
                    (
                        sum(x * c for x, c in zip(bits, fees)),
                        [
                            sum(a * x for a, x in zip(column, bits))
                            for column in zip(*loads)
                        ],
                    )
                )
        possible.append(choices)
    best = float("inf")
    for choice in product(*possible):
        direct, usage = zip(*choice)
        price = sum(direct)
        for load, table in zip(zip(*usage), tables):
            need = sum(load)
            price += next(c for c, capacity in table if capacity >= need)
        best = min(price, best)
    return best / 8


def mps(model, order=None):
    groups, offers = model
    rows = {}
    columns = {}
    bounds = {}
    sides = [r for r, _, _ in offers]
    for g, (rules, loads, flip, fees) in enumerate(groups):
        for j, load in enumerate(loads):
            x = f"x{g}_{j}"
            columns[x] = {"obj": fees[j] / 8} if fees[j] else {}
            bounds[x] = None
            for k, v in enumerate(load):
                if v:
                    sides[k] -= v * flip[j]
                    columns[x][f"d{k}"] = offers[k][2] * v * (1 - 2 * flip[j])
        for r, (kind, side, coeff) in enumerate(rules):
            row = f"g{g}_{r}"
            for j, a in enumerate(coeff):
                if a:
                    side -= flip[j] * a
                    columns[f"x{g}_{j}"][row] = a * (1 - 2 * flip[j])
            rows[row] = (kind, side)
    for k, (_, menu, sign) in enumerate(offers):
        row = f"d{k}"
        rows[row] = ("L" if sign > 0 else "G", sides[k] * sign)
        for t, (size, fee, hi) in enumerate(menu):
            j = f"y{k}_{t}"
            columns[j] = {row: -sign * size, "obj": fee / 8}
            bounds[j] = (0, hi)
    return binary_mps("BIDIRECT", rows, columns, bounds, order)
