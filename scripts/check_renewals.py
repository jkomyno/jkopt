# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare fleet replacement schedules with exact enumeration on small integer data.

Two equipment classes serve a common load. Class A also has a minimum.
Class B has a maximum and lower shortage cost. Every period can sell old
equipment and buy new equipment within its spending limit.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import ordered_names


class Class(NamedTuple):
    initial: tuple[int, ...]
    capacity: int
    maintenance: tuple[int, ...]
    resale: tuple[int, ...]
    purchase: int
    fixed: int
    limit: int
    profile: tuple[int, ...] = ()

    def outputs(self):
        return self.profile or (self.capacity,) * len(self.maintenance)


class Period(NamedTuple):
    demand: int
    minimum: int
    maximum: int
    rates: tuple[int, int]
    budget: int
    allowance: int | None = None


class Case(NamedTuple):
    classes: tuple[Class, Class]
    periods: tuple[Period, ...]


def transitions(c, stock):
    """Enumerate every sale count, including forced retirement, and every purchase."""
    ranges = [range(n + 1) for n in stock[:-1]]
    ranges.append([stock[-1]])
    for sales in product(*ranges):
        income = sum(v * q for v, q in zip(c.resale, sales, strict=True))
        kept = tuple(n - q for n, q in zip(stock[:-1], sales[:-1], strict=True))
        for buy in range(c.limit + 1):
            after = (buy, *kept)
            maintenance = sum(v * q for v, q in zip(c.maintenance, after, strict=True))
            spend = maintenance - income + buy * c.purchase + (c.fixed if buy else 0)
            yield after, spend, sum(v * q for v, q in zip(c.outputs(), after, strict=True))


def shortage(period, a, b):
    """Try every allowed second-class shortage before paying the first class."""
    prices = []
    for y in range(period.maximum - b + 1):
        x = max(0, period.minimum - a, period.demand - a - b - y)
        if period.allowance is None or x <= period.allowance:
            prices.append(x * period.rates[0] + y * period.rates[1])
    return min(prices, default=None)


def optimum(case):
    @cache
    def changes(g, stock):
        return list(transitions(case.classes[g], stock))

    @cache
    def short(t, a, b):
        return shortage(case.periods[t], a, b)

    # Merge only identical inventories. Keep all ages, including
    # states that look uneconomical under this period's prices.
    start = tuple((*c.initial, 0) for c in case.classes)
    current = {start: 0}
    for t, period in enumerate(case.periods):
        following = {}
        for (u, v), cost in current.items():
            for new_u, x, a in changes(0, u):
                for new_v, y, b in changes(1, v):
                    if x + y > period.budget:
                        continue
                    fee = short(t, a, b)
                    if fee is None:
                        continue
                    prev = following.get((new_u, new_v))
                    if prev is None or prev > cost + fee:
                        following[new_u, new_v] = cost + fee
        current = following
    return Fraction(min(current.values()), 64)


def generate(seed, suite):
    rng = Random(seed)
    short = suite == "small"
    life = (2 + seed % 2, 2 + seed // 2 % 2) if short else (3 + seed % 2, 4)
    classes = []
    for g, n in enumerate(life):
        limit = (1 + rng.randrange(2)) if short else 1
        initial = tuple(rng.randint(1, 2) for _ in range(n - 1))
        maintenance = tuple(sorted(rng.randint(1, 6) for _ in range(n)))
        resale = tuple(sorted((rng.randint(2, 13) for _ in range(n)), reverse=True))
        capacity = rng.randint(3, 7) - g
        purchase = rng.randint(14, 21)
        fixed = rng.randint(1, 6)
        profile = ()
        if suite == "ageing":
            # A higher output may exceed the second class's hard cap.
            # Include nonmonotone profiles and different service lives.
            profile = tuple(rng.randint(1, 8) for _ in range(n))
        classes.append(Class(initial, capacity, maintenance, resale, purchase, fixed, limit, profile))
    periods = []
    for _ in range((3 if short else 5) + seed % 3):
        minimum = rng.randint(4, 17)
        maximum = rng.randint(2, 12)
        demand = minimum + maximum + rng.randint(-2, 4)
        prices = rng.randint(6, 12), rng.randint(1, 5)
        budget = rng.randint(9, 36)
        allowance = None
        if suite == "capped":
            # Keeping one item at each age in class A, buying one
            # replacement and selling all of B is always feasible.
            c = classes[0]
            full = c.capacity * len(c.maintenance)
            minimum = full - rng.randrange(2 * c.capacity)
            demand = minimum + maximum
            allowance = 1
            keep = c.purchase + c.fixed + sum(c.maintenance)
            if periods:
                keep -= c.resale[-1]
            budget = keep + rng.randrange(5)
        periods.append(Period(demand, minimum, maximum, prices, budget, allowance))
    return Case(tuple(classes), tuple(periods))


def mps(case, order=None):
    rows = {}
    cols = {}
    limits = {}

    def row(name, sense, rhs, terms):
        assert name not in rows
        rows[name] = (sense, rhs)
        for col, value in terms.items():
            cols.setdefault(col, {})[name] = value

    prior = [[], []]
    for t, period in enumerate(case.periods):
        money = {}
        load = {}
        for g, c in enumerate(case.classes):
            key = f"{g}_{t}"
            buy, flag, slack = f"b{key}", f"f{key}", f"s{key}"
            limits[buy] = c.limit
            limits[flag] = 1
            limits[slack] = max(period.demand, period.minimum, period.maximum)
            if g == 0 and period.allowance is not None:
                limits[slack] = period.allowance
            cols[slack] = {"obj": period.rates[g] / 64}
            row(f"fix{key}", "L", 0, {buy: 1, flag: -c.limit})
            money.update({buy: c.purchase, flag: c.fixed})
            active = [f"a{key}_{i}" for i in range(len(c.maintenance))]
            row(f"start{key}", "E", 0, {active[0]: 1, buy: -1})
            limits[active[0]] = c.limit
            for i in range(len(prior[g]) if t else len(c.initial)):
                sell = f"r{key}_{i}"
                money[sell] = -c.resale[i]
                terms = {sell: 1}
                if t:
                    terms[prior[g][i]] = -1
                    limit = limits[prior[g][i]]
                else:
                    limit = c.initial[i]
                limits[sell] = limit
                if i + 1 < len(active):
                    terms[active[i + 1]] = 1
                    limits[active[i + 1]] = limit
                row(f"stock{key}_{i}", "E", 0 if t else limit, terms)
            money.update(zip(active, c.maintenance, strict=True))
            service = dict(zip(active, c.outputs(), strict=True))
            service[slack] = 1
            bound = period.maximum if g else period.minimum
            row(f"group{key}", "L" if g else "G", bound, service)
            load.update(service)
            prior[g] = active
        row(f"serve{t}", "G", period.demand, load)
        row(f"spend{t}", "L", period.budget, money)

    for g, history in enumerate(prior):
        for i, col in enumerate(history):
            final = f"dispose{g}_{i}"
            limits[final] = limits[col]
            row(f"end{g}_{i}", "E", 0, {col: 1, final: -1})
    rnames, names = ordered_names(rows, cols, order)
    lines = ["NAME renewal", "ROWS", " N obj"]
    lines.extend(f" {rows[r][0]} {r}" for r in rnames)
    lines.extend(["COLUMNS", "    MK1 'MARKER' 'INTORG'"])
    for name in names:
        lines.extend(f"    {name} {k} {v}" for k, v in cols[name].items())
    lines.extend(["    MK2 'MARKER' 'INTEND'", "RHS"])
    lines.extend(f"    rhs {r} {rows[r][1]}" for r in rnames)
    lines.append("BOUNDS")
    lines.extend(f" UP bnd {name} {limits[name]}" for name in names)
    lines.extend(["ENDATA", ""])
    return "\n".join(lines)


panel = seeded_panel(generate, optimum)


def dimensions(case):
    life_a, life_b = (len(c.maintenance) for c in case.classes)
    return {"periods": len(case.periods), "life_a": life_a, "life_b": life_b}


SUITES = ("small", "longer", "capped", "ageing")


if __name__ == "__main__":
    opts = panel_options(__doc__, SUITES, 971501)
    run_panel(opts, panel, mps, dimensions)
