"""Check archived renewal optima and infeasibility with decimal and binary64 inputs.

For an optimum, check the exported integer vector against every row and
exclude every strictly cheaper schedule. For infeasibility, rule out even
cost-free schedules. Enumerate every affordable pair of purchases.
The relaxation keeps the initial inventory limits and drops later limits on
retention and resale. Consequently, surplus units can always be sold.
"""

import argparse
import csv
import gzip
import hashlib
import math
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import accumulate, product
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
DATA = {
    "crna": ("miplib", "neos-2657525-crna"),
    "brda": ("transfer", "neos-2652786-brda"),
    "aoos": ("holdout", "neos-2626858-aoos"),
    "coxs": ("unseen", "neos-2656603-coxs"),
}


class Model(NamedTuple):
    name: str
    rows: dict[str, str]
    coeff: dict[str, dict[str, str]]
    rhs: dict[str, str]
    bounds: dict[str, list[int]]
    cost: str


def parse(case):
    """Read the fixed MPS layout of the digest-checked minimization inputs."""
    group, name = DATA[case]
    with (ROOT / "benchmarks" / f"{group}.tsv").open() as fp:
        record = next(
            r for r in csv.DictReader(fp, delimiter="\t") if r["name"] == name
        )
    blob = (ROOT / ".cache/benchmarks" / group / f"{name}.mps.gz").read_bytes()
    if hashlib.sha256(blob).hexdigest() != record["sha256"]:
        raise ValueError("input digest mismatch")
    rows, coeff, rhs, bounds = {}, defaultdict(dict), {}, {}
    integer = False
    section = None
    for line in gzip.decompress(blob).decode().splitlines():
        if not line.strip() or line.startswith("*"):
            continue
        tokens = line.split()
        if not line[0].isspace():
            section = tokens[0]
        elif section == "ROWS":
            sense, row = tokens
            if row in rows or sense not in ("N", "E", "G", "L"):
                raise ValueError("unexpected row")
            rows[row] = sense
        elif section == "COLUMNS":
            col, row, number = tokens
            if row == "'MARKER'":
                if number not in ("'INTORG'", "'INTEND'"):
                    raise ValueError("unexpected marker")
                integer = number == "'INTORG'"
                continue
            if not integer or col in coeff[row]:
                raise ValueError("noninteger or repeated column")
            # Unspecified integer bounds inside these markers default to binary.
            bounds.setdefault(col, [0, 1])
            coeff[row][col] = number
        elif section == "RHS":
            _, row, number = tokens
            if row in rhs:
                raise ValueError("duplicate right-hand side")
            rhs[row] = number
        elif section == "BOUNDS":
            kind, _, col, number = tokens
            if kind not in ("LO", "UP"):
                raise ValueError("unrecognized bounds")
            bounds[col][int(kind == "UP")] = int(number)
        else:
            raise ValueError(section)
    (cost,) = [r for r, k in rows.items() if k == "N"]
    if (
        Q(rhs.get(cost, 0))
        or set(coeff) != set(rows)
        or any(lo < 0 or lo > hi for lo, hi in bounds.values())
    ):
        raise ValueError("unsupported objective or columns")
    return Model(name, rows, dict(coeff), rhs, bounds, cost)


def score(data, values, reader):
    _, rows, coeff, rhs, bounds, cost = data
    if set(values) != set(bounds):
        raise ValueError("different variable sets")
    for col, (lo, hi) in bounds.items():
        if not lo <= values[col] <= hi or not values[col].is_integer():
            raise ValueError("integer or bound violation")

    def activity(row):
        return sum(values[j] * reader(a) for j, a in coeff[row].items()) - reader(
            rhs.get(row, "0")
        )

    for row, sense in rows.items():
        value = activity(row)
        if (sense in ("E", "G") and value < 0) or (sense in ("E", "L") and value > 0):
            raise ValueError(f"{row} {float(value)}")
    return activity(cost)


def require(cond):
    if not cond:
        raise ValueError("unsupported equipment model")


class Equipment(NamedTuple):
    initial: tuple
    cap: tuple
    maintenance: tuple
    credit: tuple
    unit: int
    setup: int
    limit: int
    capacity: tuple
    shortage: int
    fee: int
    demand: int


def period(data, t, reader, price):
    """Derive one relaxation period, checking the identities used in the proof.

    The first 60 rows are four groups of 15, one per period. They encode
    spending, total load, minimum class A load and maximum class B load.
    Rows 61 through 328 supply initial stocks, age transitions, retirements,
    purchases and setup implications. The final disposal rows are redundant
    for a lower bound. The original point check includes them.
    """
    _, rows, coeff, rhs, bounds, cost = data

    def key(r):
        return f"R{r:04d}"

    def integer(r):
        value = reader(rhs.get(key(r), "0"))
        require(value.is_integer())
        return int(value)

    def terms(r):
        return {j: reader(a) for j, a in coeff[key(r)].items()}

    def active(g, t):
        group = terms(31 + 15 * g + t)
        m = terms(1 + t)
        return sorted((j for j in group if j not in coeff[cost]), key=m.__getitem__)

    def extra(r, known):
        row = terms(r)
        require(rows[key(r)] == "E" and all(row.pop(j) == q for j, q in known.items()))
        ((j, a),) = row.items()
        return j, a

    classes = []
    funds = terms(1 + t)
    budget = reader(rhs[key(1 + t)])
    require(rows[key(1 + t)] == "L" and rows[key(16 + t)] == "G")
    # Work in integer multiples of an exact common monetary unit.
    scale = math.lcm(budget.denominator, *(x.denominator for x in funds.values()))

    def pay(j):
        return int(funds.pop(j) * scale)

    total = terms(16 + t)
    for g in range(2):
        r = 31 + 15 * g + t
        row = terms(r)
        require(rows[key(r)] == ("G", "L")[g])
        for j, q in row.items():
            require(total.pop(j) == q)
        (shortage,) = (j for j in row if j in price)
        require(row.pop(shortage) == 1)
        require(all(v.is_integer() and v > 0 for v in row.values()))
        items = active(g, t)
        require(len(items) == 7)
        maintenance = tuple(map(pay, items))
        require(min(maintenance) >= 0 and sorted(maintenance) == list(maintenance))
        buyrow = 271 + 15 * g + t
        buy, sign = extra(buyrow, {items[0]: 1})
        require(sign == -1 and integer(buyrow) == 0)
        unit = pay(buy)
        setup = 0
        if t:
            fixed = 301 + 14 * g + t - 1
            q = terms(fixed)
            require(rows[key(fixed)] == "L" and integer(fixed) == 0 and q.pop(buy) > 0)
            ((flag, factor),) = q.items()
            require(factor < 0 and bounds[flag][1] == 1)
            setup = pay(flag)
        require(unit > 0 and setup >= 0)
        credits = []
        initial = []
        if not t:
            for age in range(6):
                first = 61 + 6 * g + age
                j, sign = extra(first, {items[age + 1]: 1})
                require(sign == 1)
                require(integer(first) >= 0)
                initial.append(integer(first))
                credits.append(-pay(j))
            initial.append(0)
            credits.append(0)
        else:
            old = active(g, t - 1)
            for age in range(7):
                if age < 6:
                    link = 73 + 84 * g + 14 * age + t - 1
                    j, sign = extra(link, {old[age]: 1, items[age + 1]: -1})
                else:
                    link = 241 + 15 * g + t - 1
                    j, sign = extra(link, {old[age]: 1})
                require(sign == -1 and integer(link) == 0)
                credits.append(-pay(j))
        require(min(credits) >= 0 and sorted(credits, reverse=True) == credits)
        limit = min(bounds[buy][1], bounds[items[0]][1])
        cap = tuple(bounds[j][1] for j in items[1:]) if t == 0 else ()
        classes.append(
            Equipment(
                tuple(initial),
                cap,
                maintenance,
                tuple(credits),
                unit,
                setup,
                limit,
                tuple(int(row[j]) for j in items),
                bounds[shortage][1],
                price.pop(shortage),
                integer(r),
            )
        )
    require(not total and all(x >= 0 for x in funds.values()))
    return classes, int(budget * scale), integer(16 + t)


def undominated(states, prefix=(True, True)):
    """Match units of either class from youngest to oldest at no higher cost.

    A younger unit has at least the resale value and no greater maintenance
    cost at every later age. Where changing service can break a future
    load limit, demand each specific age instead.
    """

    # Sort low cost first and larger cumulative counts first on ties.
    # Bit j is set at threshold q if retained schedule j can supply
    # at least q units up to this age.
    def key(item):
        (u, v), paid = item
        a = tuple(accumulate(u)) if prefix[0] else u
        b = tuple(accumulate(v)) if prefix[1] else v
        return -paid, (a[-1], b[-1], *a[:-1], *b[:-1])

    if not states:
        return {}
    count = sum(map(len, next(iter(states))))
    table = [defaultdict(int) for _ in range(count)]
    out = {}
    for stock, paid in sorted(states.items(), key=key, reverse=True):
        _, limits = key((stock, paid))
        covered = -1
        for counts, q in zip(table, limits, strict=True):
            covered &= counts[q]
            if not covered:
                break
        if covered:
            continue
        bit = 1 << len(out)
        for counts, q in zip(table, limits, strict=True):
            for i in range(q + 1):
                counts[i] |= bit
        out[stock] = paid
    return out


def advance(classes, budget, needed, current, target, prefix):
    a, b = classes

    @cache
    def changes(g, prior):
        c = classes[g]
        cap = c.cap or prior[:-1]
        offer = []
        fresh = c.unit + c.maintenance[0]
        sell_all = sum(x * q for x, q in zip(prior, c.credit, strict=True))
        for hold in product(
            *(range(min(u, v) + 1) for u, v in zip(prior[:-1], cap, strict=True))
        ):
            cash = sell_all - sum(
                q * (o + m)
                for q, o, m in zip(hold, c.credit[:-1], c.maintenance[1:], strict=True)
            )
            held = sum(q * v for q, v in zip(hold, c.capacity[1:], strict=True))
            for buy in range(c.limit + 1):
                units = held + buy * c.capacity[0]
                if g and units > c.demand:
                    break
                if not g and units + c.shortage < c.demand:
                    continue
                bill = buy * fresh + (c.setup if buy else 0) - cash
                offer.append((bill, units, (buy, *hold)))
        return sorted(offer)

    @cache
    def fee(one, two):
        prices = []
        for x in range(a.shortage + 1):
            if one + x < a.demand:
                continue
            y = max(0, needed - one - two - x)
            if y + two <= b.demand and y <= b.shortage:
                prices.append(a.fee * x + b.fee * y)
        return min(prices, default=target)

    out = {}
    accepted = 0
    for (first, second), paid in current.items():
        right = changes(1, second)
        if not right:
            continue
        for pa, one, m in changes(0, first):
            if pa + right[0][0] > budget:
                break
            for pb, two, n in right:
                if pa + pb > budget:
                    break
                accepted += 1
                cost = paid + fee(one, two)
                if cost < target and cost < out.get((m, n), target):
                    out[m, n] = cost
    return undominated(out, prefix), accepted, len(out)


def prove(data, reader, incumbent):
    """Exclude any better schedule, or all schedules if no point is supplied."""
    fees = {j: reader(v) for j, v in data.coeff[data.cost].items()}
    require(min(fees.values()) >= 0)
    if incumbent is None:
        prices = dict.fromkeys(fees, 0)
        target = 1
    else:
        scale = math.lcm(incumbent.denominator, *(x.denominator for x in fees.values()))
        prices = {j: int(a * scale) for j, a in fees.items()}
        target = int(scale * incumbent)
    periods = [period(data, t, reader, prices) for t in range(15)]
    # Only switch to a younger unit when it can cover at least as
    # much minimum load, or exactly as much capped load, for all ages.
    prefix = (
        all(sorted(a.capacity, reverse=True) == list(a.capacity) for (a, _), _, _ in periods),
        all(len(set(b.capacity)) == 1 for (_, b), _, _ in periods),
    )
    states = {tuple(group.initial for group in periods[0][0]): 0}
    trace = []
    for classes, limit, demand in periods:
        require(classes[0].shortage == 1)
        states, visits, reached = advance(classes, limit, demand, states, target, prefix)
        trace.append((visits, reached, len(states)))
    if states:
        raise ValueError("the relaxation admits a schedule below the cutoff")
    return trace


def binary64(text):
    return Q(float(text))


def point(lines):
    values = {}
    for line in lines:
        j, v = line.split()
        if j in values:
            raise ValueError("duplicate solution column")
        values[j] = Q(v)
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--points",
        type=Path,
        default=ROOT / "benchmarks/results/climb/renewal-points",
        help="directory containing crna.tsv and brda.tsv from jkopt solve --solution",
    )
    parser.add_argument(
        "--case",
        choices=tuple(DATA),
        action="append",
        help="repeat to select multiple cases (default crna and brda)",
    )
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "name",
            "input",
            "columns",
            "rows",
            "cost",
            "objective",
            "transitions",
            "distinct",
            "retained",
        ]
    )
    for name in args.case or ("crna", "brda"):
        data = parse(name)
        values = None
        if name in ("crna", "brda"):
            values = point((args.points / f"{name}.tsv").read_text().splitlines())
        for kind, reader in [("decimal", Q), ("binary64", binary64)]:
            obj = score(data, values, reader) if values is not None else None
            trace = prove(data, reader, obj)
            writer.writerow(
                [
                    data.name,
                    kind,
                    len(data.bounds),
                    len(data.rows) - 1,
                    str(obj) if obj is not None else "infeasible",
                    float(obj) if obj is not None else "",
                    *(
                        ",".join(map(str, series))
                        for series in zip(*trace, strict=True)
                    ),
                ]
            )


if __name__ == "__main__":
    main()
