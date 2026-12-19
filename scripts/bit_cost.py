"""Exact arithmetic controls and certificate cost experiments on integral LPs."""

from fractions import Fraction as F
from functools import lru_cache
from math import gcd, lcm

from grid_certificate import require


@lru_cache(maxsize=256)
def reciprocal(d, bits):
    return (1 << bits) // d


def divide(n, d, bits):
    """Floor using shifts, or a cached reciprocal and at most one correction."""
    require(0 <= n < 1 << bits and d > 0, "reciprocal domain")
    if d & (d - 1) == 0:
        return n >> (d.bit_length() - 1)
    q = n * reciprocal(d, bits) >> bits
    return q + int(n - q * d >= d)


def interval(t, k):
    a = divide(abs(t.numerator) << k, t.denominator, t.numerator.bit_length() + k + 1)
    b = a + int(a * t.denominator != abs(t.numerator) << k)
    return (a, b) if t >= 0 else (-b, -a)


def dual_bound(problem, y, e, k):
    """Enclose row prices on a binary grid. Bound all residuals outward."""
    c, offset, rows, boxes = problem
    lower = [c.get(j, 0) << k for j in range(len(boxes))]
    upper = lower.copy()
    value = offset << k

    def support(l, u, a, b):
        if (a < 0 and u is None) or (b > 0 and l is None):
            return None
        return min(t * (l if t > 0 else u) if t else 0 for t in (a, b))

    for (row, l, u), v in zip(rows, y, strict=True):
        if not v:
            continue
        a, b = interval(F(v, e), k)
        term = support(l, u, a, b)
        if term is None:
            return None
        value += term
        for j, t in row.items():
            lower[j] -= max(t * a, t * b)
            upper[j] -= min(t * a, t * b)
    for (l, u), a, b in zip(boxes, lower, upper, strict=True):
        term = support(l, u, a, b)
        if term is None:
            return None
        value += term
    return F(value, 1 << k)


def isolate(lo, hi, cap):
    """Conditional on a proven cap on the reduced optimal value denominator."""
    require(cap > 0 and lo <= hi, "invalid objective interval")
    if (hi - lo) * cap * cap >= 1:
        return None
    t = ((hi + lo) / 2).limit_denominator(cap)
    return t if lo <= t <= hi else None


def crt_dot(row, x):
    """Signed reconstruction from pairwise coprime moduli until M>2*bound."""
    bound = sum(abs(t * x[j]) for j, t in row.items())
    z, m = 0, 1
    r = (1 << 30) - 1
    while m <= 2 * bound:
        if gcd(m, r) == 1:
            residue = sum((t % r) * (x[j] % r) for j, t in row.items()) % r
            z += m * ((residue - z) * pow(m, -1, r) % r)
            m *= r
        r -= 2
    return z if 2 * z <= m else z - m


def varint(t):
    return max(1, (t.bit_length() + 6) // 7)


def zig(t):
    return varint(2 * t if t >= 0 else -2 * t - 1)


def encoding(x, d, local):
    # Dense or indexed nonzeros, one mode byte, dimensions from the LP.
    if not local:
        parts = [(v, d) for v in x]
        header = 1 + varint(d)
        costs = [zig(v) for v in x]
    else:
        parts = [(v // g, d // g) for v in x for g in [gcd(v, d)]]
        table = {v: i for i, v in enumerate(sorted({b for _, b in parts}))}
        header = 1 + varint(len(table)) + sum(map(varint, table))
        costs = [zig(v) + varint(table[b]) for v, b in parts]
    sparse = varint(sum(v != 0 for v in x))
    last = -1
    for j, v in enumerate(x):
        if v:
            sparse += varint(j - last) + costs[j]
            last = j
    return parts, header + min(sum(costs), sparse)


def compile_rows(rows, parts, d, local):
    # Prepared row-local scales. Equality with the input rational vector is
    # established by exact cross multiplication during conversion.
    plan = []
    peak = ops = wide = 0
    for a, l, u in rows:
        scale = (
            lcm(*(parts[j][1] // gcd(t, parts[j][1]) for j, t in a.items()))
            if local
            else d
        )
        terms = []
        bound = 0
        for j, t in a.items():
            v, b = parts[j]
            if not v:
                continue
            factor = gcd(t, b) if local else 1
            t //= factor
            b //= factor
            w = v * (scale // b) if local else v
            require(w * b == v * scale, "bad conversion")
            terms.append((t, w))
            bound += abs(t * w)
            ops += 1
        left = None if l is None else l * scale
        right = None if u is None else u * scale
        width = 1 + max(bound, scale, abs(left or 0), abs(right or 0)).bit_length()
        peak = max(peak, width)
        wide += int(width > 64)
        plan.append((terms, left, right))
    return plan, peak, ops, wide


def replay(plan):
    for terms, l, u in plan:
        v = sum(t * w for t, w in terms)
        if (l is not None and v < l) or (u is not None and v > u):
            return False
    return True


def dominates(a, b):
    return all(x <= y for x, y in zip(a, b, strict=True)) and a != b


def frontier(costs):
    return [i for i, c in enumerate(costs) if not any(dominates(v, c) for v in costs)]
