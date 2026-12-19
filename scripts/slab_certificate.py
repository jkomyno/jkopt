"""Independent exact replay for coordinate projections on a certified LP face."""

import json
from collections import defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path

from grid_certificate import forced, model, require


def face(data):
    eq, _ = forced(data)
    _, _, rows, boxes = model(data["name"])
    for a, b in eq[:-1]:
        if len(a) == 1:
            j, t = next(iter(a.items()))
            if t and b % t == 0:
                boxes[j] = (b // t, b // t)
                continue
        rows.append((a, b, b))
    return eq, rows, boxes


def support(rows, boxes, j, sign, weights):
    """Bound sign*x[j] from below. Pay for every residual using the box."""
    residual = defaultdict(int, {j: sign})
    value = Fraction(0)
    for i, num, den in weights:
        require(
            all(type(v) is int for v in (i, num, den))
            and 0 <= i < len(rows)
            and den > 0
            and num != 0,
            "invalid multiplier",
        )
        a, lo, hi = rows[i]
        side = lo if num > 0 else hi
        if side is None:
            return None
        y = Fraction(num, den)
        value += y * side
        for k, t in a.items():
            residual[k] -= y * t
    for k, t in residual.items():
        if t:
            side = boxes[k][0 if t > 0 else 1]
            if side is None:
                return None
            value += t * side
    return sign * value


def objective_scale(eq):
    a, b = eq[-1]
    m = gcd(*a.values())
    return m // gcd(m, b) if m else 1


def simplest(lo, hi):
    """Return the least positive denominator in a closed rational interval."""
    require(lo <= hi, "empty projection")
    low, high = 0, min(lo.denominator, hi.denominator)
    center = (lo + hi) / 2
    while low + 1 < high:
        mid = (low + high) // 2
        if lo <= center.limit_denominator(mid) <= hi:
            high = mid
        else:
            low = mid
    return high


def bracket(lo, hi, m, k):
    """Check that the interval admits m/k but no smaller denominator."""
    if k <= 0 or not lo * k <= m <= hi * k or gcd(m, k) != 1:
        return False
    if k == 1:
        return True
    q = pow(m, -1, k)
    p = (q * m - 1) // k
    return 0 < q < k and q * m - k * p == 1 and p < q * lo and (k - q) * hi < m - p


def check(data):
    eq, rows, boxes = face(data)
    g = objective_scale(eq)
    d = data["dx"]
    require(d % g == 0, "objective scale")
    if d == g:
        return g, None
    j, left, right = data["projection"]
    require(type(j) is int and 0 <= j < len(boxes), "invalid index")
    lo = support(rows, boxes, j, 1, left)
    hi = support(rows, boxes, j, -1, right)
    require(lo is not None and hi is not None and lo <= hi, "invalid interval")
    require(bracket(g * lo, g * hi, data["x"][j], d // g), "invalid Farey bracket")
    return g, (j, str(lo), str(hi))


if __name__ == "__main__":
    with Path("benchmarks/results/slab-proofs.jsonl").open() as stream:
        seen = {}
        for data in map(json.loads, stream):
            require(data["name"] not in seen, "duplicate")
            seen[data["name"]] = data
            print(data["name"], data["dx"], check(data))

    require(len(seen) == 7, "incomplete minima")
    with Path("benchmarks/results/slab-block.jsonl").open() as stream:
        pending = {
            (name, d) for name in ("supportcase14", "supportcase16") for d in (4, 5)
        }
        for data in map(json.loads, stream):
            name, d = data["name"], data["dx"]
            pending.remove((name, d))
            base = seen[name]
            require(
                base["dx"] == 3 and data["y"] == base["y"] and data["dy"] == base["dy"],
                "inconsistent block",
            )
            forced(data)
            j = base["projection"][0]
            require(data["x"][j] == 1 and base["x"][j] == 1, "unexpected numerator")
            print(name, "block", d, "coordinate", j, "numerator", data["x"][j])
    require(not pending, "missing block terms")
