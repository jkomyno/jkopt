"""Prove the Nidda optimum with a partition in u-v and exact integer pricing."""

import argparse
import csv
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

from check_shared_products import (
    LIMIT,
    K,
    N,
    active,
    column,
    fixed,
    model,
    published,
    require,
)

HEADER = [
    "coefficients",
    "lo",
    "hi",
    "vertex",
    "price_a",
    "price_b",
    "denominator",
    "visits",
]


def integers(row):
    """Choose one positive unit for an entire row, including its constant."""
    scale = math.lcm(*(x.denominator for x in row))
    return [x.numerator * (scale // x.denominator) for x in row]


def budgets(p):
    for row, bound in zip(p.rows[:2], p.rhs[:2], strict=True):
        yield integers([bound, *(row.get(i + 203, 0) for i in range(N))])


def planes(p, point, weights, lo, hi):
    """Charge at most one unit to each loss, using at most K units in total."""
    if lo <= point[0] <= hi:
        d = point[0]
    else:
        d = (lo + hi) / 2
        weights = [Q(0)] * N
        for _, i, _ in active(p, point[203:], max(0, d), max(0, -d))[:K]:
            weights[i] = Q(1)
    require(
        min(weights) >= 0 and max(weights) <= 1 and sum(weights) <= K, "invalid support"
    )
    constant = [Q(0), p.costs[0], p.costs[1]]
    net = []
    for i, weight in enumerate(weights):
        # The chosen loss for b_i=0 may differ from that for b_i=1.
        values = []
        for bit in (0, 1):
            choices = [*p.losses(i, bit), (Q(0), Q(0), Q(0))]
            row = max(
                choices, key=lambda a: a[0] + a[1] * max(0, d) + a[2] * max(0, -d)
            )
            values.append([weight * x for x in row])
        for j in range(3):
            constant[j] += values[0][j]
        costs = [p.costs[i + 203], p.costs[i + 103], p.costs[i + 153]]
        net.append([costs[j] + values[1][j] - values[0][j] for j in range(3)])
    return [constant, *net]


def corners(lo, hi):
    # The box 0 <= u,v <= LIMIT clipped by lo <= u-v <= hi is a
    # trapezoid on either side of zero. Repeated vertices are harmless.
    require(-LIMIT <= lo < hi <= LIMIT and lo * hi >= 0, "invalid interval")
    for d in (lo, hi):
        yield max(0, d), max(0, -d)
        yield LIMIT + min(0, d), LIMIT - max(0, d)


def costs(support, target, u, v):
    values = [c + a * u + b * v for c, a, b in support]
    values[0] -= target
    return integers(values)


def propose(c, a, b):
    """Choose prices at a vertex. The verifier accepts any nonnegative prices."""
    best = None
    price = (0, 0, 1)
    lines = list(zip(c[1:], a[1:], b[1:], strict=True))
    lines.extend([(0, 1, 0), (0, 0, 1)])
    for i, (k, x, y) in enumerate(lines):
        for l, s, t in lines[:i]:
            den = x * t - y * s
            if not den:
                continue
            u, v = y * l - t * k, s * k - x * l
            if den < 0:
                u, v, den = -u, -v, -den
            if u < 0 or v < 0:
                continue
            bound = c[0] * den - u * a[0] - v * b[0]
            for j in range(1, len(c)):
                delta = c[j] * den + u * a[j] + v * b[j]
                if delta < 0:
                    bound += delta
            if best is None or bound * price[2] > best * den:
                best = bound
                price = (u, v, den)
                if bound >= 0:
                    break
        if best is not None and best >= 0:
            break
    g = math.gcd(*price)
    return tuple(x // g for x in price)


def certify(c, a, b, price):
    """Test c[0] + c[1:]·x >= 0 for all binary x satisfying both upper rows."""
    u, v, den = price
    require(u >= 0 and v >= 0 and den > 0, "invalid price")
    value, r, s = c[0], -a[0], -b[0]
    changes = []
    for z, x, y in zip(c[1:], a[1:], b[1:], strict=True):
        delta = z * den + u * x + v * y
        if delta < 0:
            value, r, s = value + z, r + x, s + y
            changes.append((-delta, -z, -x, -y))
        else:
            changes.append((delta, z, x, y))
    changes.sort()
    # The cheapest priced vector is the origin of this enumeration.
    # Every additional flip has a nonnegative penalty. Once the priced
    # value reaches zero, all feasible descendants meet the target.
    visits = 0

    def visit(i, z, x, y):
        nonlocal visits
        bound = z * den + u * x + v * y
        if bound >= 0:
            return True
        visits += 1
        if visits > 50_000 or (x <= 0 and y <= 0 and z < 0):
            return False
        for j in range(i, len(changes)):
            penalty, dz, dx, dy = changes[j]
            if bound + penalty >= 0:
                break
            if not visit(j + 1, z + dz, x + dx, y + dy):
                return False
        return True

    return visits if visit(0, value, r, s) else None


def partition(p, point, weights, mode):
    a, b = budgets(p)
    target = p.audit(point)[0]
    stack = [(Q(0), Q(LIMIT)), (Q(-LIMIT), Q(0))]
    count = 0
    while stack:
        lo, hi = stack.pop()
        count += 1
        require(count <= 4096 and hi - lo > Q(1, 2**70), "incomplete partition")
        support = planes(p, point, weights, lo, hi)
        rows = []
        for i, (u, v) in enumerate(corners(lo, hi)):
            c = costs(support, target, u, v)
            price = propose(c, a, b)
            visits = certify(c, a, b, price)
            if visits is None:
                mid = (lo + hi) / 2
                stack.extend([(mid, hi), (lo, mid)])
                break
            rows.append((mode, lo, hi, i, *price, visits))
        else:
            yield from rows


def replay(p, point, weights, mode, rows):
    """Rebuild the four minorants for every interval and check complete coverage."""
    target, integrality, violation, _ = p.audit(point)
    require(integrality == violation == 0, "invalid upper bound")
    a, b = budgets(p)
    require(len(rows) % 4 == 0, "partial vertex list")
    edge = -LIMIT
    for start in range(0, len(rows), 4):
        lo, hi = Q(rows[start][1]), Q(rows[start][2])
        require(lo == edge, "gap or overlap")
        support = planes(p, point, weights, lo, hi)
        for i, (u, v) in enumerate(corners(lo, hi)):
            name, l, h, k, *rest = rows[start + i]
            require(
                name == mode and Q(l) == lo and Q(h) == hi and int(k) == i,
                "wrong vertex",
            )
            c = costs(support, target, u, v)
            count = certify(c, a, b, tuple(map(int, rest[:3])))
            require(count is not None and count == int(rest[3]), "unproved corner")
        edge = hi
    require(edge == LIMIT, "incomplete coverage")
    return target


def read_hint(lines):
    """Read a jkopt point as a starting assignment for exact reconstruction."""
    values = [None] * 253
    for row in csv.reader(lines, delimiter="\t"):
        require(len(row) == 2, "expected column and value")
        name, value = row
        j = column(name)
        require(values[j] is None, "duplicate column")
        values[j] = Q(value)
    require(None not in values, "incomplete point")
    require(set(values[-N:]) <= {0, 1}, "nonbinary assignment")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--solutions", type=Path, help="published solution archive")
    source.add_argument("--hint", type=Path, help="jkopt two-column solution TSV")
    parser.add_argument(
        "--replay", type=Path, help="check a saved price table without optimization"
    )
    args = parser.parse_args()
    if args.hint:
        with args.hint.open() as stream:
            hint = read_hint(stream)
    else:
        hint = list(published(args.solutions))[1]
    modes = ("decimal", "binary64")
    if args.replay:
        with args.replay.open() as stream:
            reader = csv.reader(stream, delimiter="\t")
            require(next(reader) == HEADER, "unexpected header")
            saved = list(reader)
        require(
            all(len(r) == len(HEADER) and r[0] in modes for r in saved),
            "invalid proof row",
        )
    else:
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
    for mode in modes:
        p = model(mode == "binary64")
        point, weights = fixed(p, hint)
        if args.replay:
            rows = [r for r in saved if r[0] == mode]
        else:
            rows = list(partition(p, point, weights, mode))
        target = replay(p, point, weights, mode, rows)
        if not args.replay:
            writer.writerows(rows)
        print(
            mode,
            len(rows) // 4,
            "intervals,",
            sum(int(r[-1]) for r in rows),
            "subsets visited, cost",
            target,
            float(target),
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
