"""Independently enclose the decimal CBF optimum of the quadratic shipping panel.

Run after compare_misocp.py --fetch-only. Uses only Python's standard library.
No solution, objective or branch decision from either solver enters the search.
"""

import csv
import gzip
import hashlib
from fractions import Fraction
from pathlib import Path

import cbf

ROOT = Path(__file__).resolve().parents[1]
UNIT = 10**12


def read_network(case):
    path = ROOT / ".cache/benchmarks/misocp" / (case["cblib"] + ".cbf.gz")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != case["sha256"]:
        raise ValueError(f"{path}: digest mismatch")
    p, integer = cbf.read_mixed(gzip.decompress(data).decode(), number=Fraction)
    n = len(integer)
    m, rem = divmod(p.n - n - 1, 3 * n)
    k = n * m
    if (rem or p.sense != "MIN" or p.c0 or integer != list(range(k, k + n))
            or p.var_cones != [("L+", p.n - 1), ("L=", 1)]
            or p.con_cones != [("L=", 1), ("L-", k), ("L=", k + m)]
            + [("QR", 3)] * k + [("L-", n)]):
        raise ValueError("unrecognized domains")

    # Check every row against the original QR coordinates before eliminating
    # flow, epigraph and scale variables. Reject additional side constraints.
    rows = []
    perspective = any(i == k + m + 1 and j == k for i, j, _ in p.a)
    for t in range(k):
        site, client = divmod(t, m)
        h = 2 * k + n + t
        r = 1 + k + m + t
        cone = 1 + 2 * k + m + 3 * t
        rows.extend([(1 + t, t, 1), (1 + t, k + site, -1), (1 + k + client, t, 1),
                     (r, h, 2), (cone, h, 1), (cone + 1, k + n + t, 1), (cone + 2, t, 1)])
        if perspective:
            rows.append((r, k + site, -1))
    rows.extend((p.m - n + i, k + i, 1) for i in range(n))
    shifts = [(1 + k + t, -1) for t in range(m + (0 if perspective else k))]
    shifts.extend((p.m - n + i, -1) for i in range(n))
    if sorted(rows) != sorted(p.a) or sorted(p.b) != shifts:
        raise ValueError("unexpected constraints")
    c = dict(p.c)
    if len(c) != len(p.c) or sorted(c) != list(range(k, 2 * k + n)) or min(c.values()) <= 0:
        raise ValueError("unexpected objective")
    f = [c[i] * UNIT for i in integer]
    if any(v.denominator != 1 for v in f):
        raise ValueError("fixed cost outside scale")
    weights = [[UNIT / c[k + n + i*m + j] for j in range(m)] for i in range(n)]
    return list(map(int, f)), weights


def enclose(fixed, weights):
    """Bound each opening subset with integer divisions and a single fixed tangent."""
    n = len(fixed)
    floor = [[int(v) for v in row] for row in weights]
    ceil = [[v + 1 for v in row] for row in floor]
    if min(map(min, floor)) <= 0:
        raise ValueError("increase UNIT")
    all_sites = frozenset(range(n))

    def totals(sites, table):
        return [sum(col) for col in zip(*(table[i] for i in sites))]

    def upper(sites):
        return sum(fixed[i] for i in sites) + sum(UNIT**2 // v + 1 for v in totals(sites, floor))

    # Obtain an upper bound by repeatedly dropping a site. Every subset
    # remaining after screening is checked, regardless of this initial choice.
    sites = all_sites
    best = upper(sites)
    while len(sites) > 1:
        cost, i = min((upper(sites - {i}), i) for i in sites)
        if cost >= best:
            break
        best, sites = cost, sites - {i}

    z = [UNIT**2 // v for v in totals(sites, floor)]
    # For any t>0, 1/t >= 2z - t*z². Prices rounded toward minus infinity.
    prices = [f - sum(w * v*v for w, v in zip(row, z)) // UNIT**2 - 1
              for f, row in zip(fixed, ceil)]
    order = sorted(all_sites, key=lambda i: -abs(prices[i]))
    lower = best
    checked = 0
    stack = [(0, 2 * sum(z) + sum(min(0, p) for p in prices), frozenset())]
    while stack:
        depth, bound, chosen = stack.pop()
        if bound >= best:
            continue
        if depth == n:
            if chosen:
                checked += 1
                value = sum(fixed[i] for i in chosen) + sum(UNIT**2 // v for v in totals(chosen, ceil))
                lower = min(lower, value)
                if value < best:
                    best = min(best, upper(chosen))
            continue
        i = order[depth]
        stack.append((depth + 1, bound + max(0, -prices[i]), chosen))
        stack.append((depth + 1, bound + max(0, prices[i]), chosen | {i}))
    return lower, best, checked


if __name__ == "__main__":
    print("name\tlower\tupper\tsubsets_evaluated")
    with (ROOT / "benchmarks/misocp.tsv").open() as manifest:
        for case in csv.DictReader(manifest, delimiter="\t"):
            if case["name"].startswith("uflquad-"):
                lo, hi, count = enclose(*read_network(case))
                print(case["name"], lo / UNIT, hi / UNIT, count, sep="\t", flush=True)
