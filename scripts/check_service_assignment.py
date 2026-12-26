"""Enclose the service optima directly from the decimal CBF archives.

Run after compare_misocp.py --fetch-only. No solver points, bounds, or
reference objectives are inputs. Only the standard library is needed.
"""

import csv
import gzip
import hashlib
import math
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import cbf

ROOT = Path(__file__).resolve().parents[1]
UNIT = 10**17


def units(value):
    scaled = value * UNIT
    if scaled.denominator != 1 or scaled <= 0:
        raise ValueError("expected a positive coefficient on the decimal grid")
    return int(scaled)


def read_service(case):
    data = (ROOT / ".cache/benchmarks/misocp" / (case["cblib"] + ".cbf.gz")).read_bytes()
    if hashlib.sha256(data).hexdigest() != case["sha256"]:
        raise ValueError("archive digest mismatch")
    p, integer = cbf.read_mixed(gzip.decompress(data).decode(), number=Fraction)
    strong = case["name"].startswith("sssd-strong-")
    n, rem = divmod(len(integer) - 24, 8)
    gate = 8 * n
    start = n + 9
    if (rem or n <= 0 or p.n != gate + 129 or p.sense != "MIN" or p.c0
            or integer != list(range(gate + 24))
            or p.var_cones != [("L+", gate + 56), ("L=", 1), ("L+", 72)]
            or p.con_cones != [("L=", start), ("L-", 32), ("L=", 72)]
            + [("QR", 3)] * 24 + [("L-", gate + 24)]):
        raise ValueError("unexpected service domains")

    # Rebuild every coefficient, including inactive tiers and the two
    # versions of the first rotated coordinate. Check the original QR rows.
    a = {(r, j): v for r, j, v in p.a}
    costs = sorted(p.c)
    if [j for j, _ in costs] != list(range(gate + 32)):
        raise ValueError("unexpected service objective")
    c = [units(v) for _, v in costs]
    weights = [a[1, 8*i] for i in range(n)]
    rows = []
    shifts = [(9 + i, -1) for i in range(n + 8)]
    rates, fees = [], []
    for s in range(8):
        for i, w in enumerate(weights):
            j = 8*i + s
            rows.extend([(s + 1, j, w), (9 + i, j, 1)])
        t = gate + 24 + s
        choices = []
        for k in range(3*s, 3*s + 3):
            y, u, h = gate + k, gate + 32 + k, gate + 57 + k
            rate = -a[s + 1, u]
            choices.append((units(rate), c[y]))
            r = start + 32 + k
            q = start + 104 + 3*k
            rows.extend([(s + 1, u, -rate), (start + s, y, 1), (start + 8 + k, u, 1),
                         (start + 8 + k, y, -1), (r, t, -1), (r, u, 1), (r, h, 2),
                         (r + 24, t, -1), (r + 24, h + 24, 1), (r + 48, t, -1),
                         (r + 48, h + 48, 1), (q, h + 24, 1), (q + 1, h, 1), (q + 2, h + 48, 1)])
            if strong:
                rows.append((r + 24, y, -1))
            else:
                shifts.append((r + 24, -1))
        fastest = max(rate for rate, _ in choices)
        cheapest = min(fee for _, fee in choices)
        if (fastest, cheapest) not in choices:
            raise ValueError("no dominant tier")
        rates.append(fastest)
        fees.append(cheapest)
    for j in integer:
        rows.append((start + 176 + j, j, 1))
        shifts.append((start + 176 + j, -1))
    if sorted(rows) != sorted(p.a) or sorted(shifts) != sorted(p.b):
        raise ValueError("unexpected service constraints")
    return list(map(units, weights)), rates, fees, c[-8:], [c[i:gate:8] for i in range(8)]


def groups(weights, rate, fee, delay, costs, price, floor, room):
    """Enumerate all groups inside the budget using exact integer comparisons."""
    result = {}
    stack = [(0, 0, 0, 0)]
    while stack:
        first, mask, load, extra = stack.pop()
        if load >= rate or extra > room:
            continue
        value = (fee + delay*load // (rate-load) if mask else 0) - price*load + extra - floor
        if value <= room:
            result[mask] = value
        elif price*(rate-load)**2 <= delay*rate:
            # Beyond the minimum, additional jobs can only raise this cost.
            continue
        for i in range(first, len(weights)):
            stack.append((i+1, mask | (1 << i), load + weights[i], extra + costs[i]))
    return result


def cover(tables, n, room):
    # Reprice each job while preserving the sum for every exact cover.
    for _ in range(6):
        for i in range(n):
            bit = 1 << i
            differences = []
            for t in tables:
                if not t:
                    return None
                yes = min((v for a, v in t.items() if a & bit), default=None)
                no = min((v for a, v in t.items() if not a & bit), default=None)
                if yes is not None and no is not None:
                    differences.append(yes - no)
            if len(differences) >= 2:
                a, b = sorted(differences)[:2]
                adjustment = (a + b) // 2
                room -= adjustment
                for t in tables:
                    for mask in t:
                        if mask & bit:
                            t[mask] -= adjustment
        for t in tables:
            least = min(t.values())
            room -= least
            for mask in t:
                t[mask] -= least
        tables = [{a: v for a, v in t.items() if v <= room} for t in tables]

    # Dynamic programming over unions of disjoint groups. Keep only the
    # largest remaining budget for a given union, regardless of site order.
    if room < 0:
        return None
    limit = min(room, max(1, room // 128))
    while True:
        remaining = {0: limit}
        for t in sorted(tables, key=len):
            updated = {}
            for mask, value in t.items():
                if value > limit:
                    continue
                for used, budget in remaining.items():
                    if not used & mask and value <= budget:
                        key = mask | used
                        updated[key] = max(updated.get(key, -1), budget - value)
            remaining = updated
        rest = remaining.get((1 << n) - 1)
        if rest is not None:
            return room - limit + rest
        if limit == room:
            return None
        limit = min(room, 2 * limit)


def enclose(weights, rates, fees, delays, costs):
    spare = sum(rates) - sum(weights)
    if spare <= 0:
        raise ValueError("insufficient total capacity")
    # Any nonnegative integer load price works. A near-tangent reduces
    # the number of groups to check. Each job pays its cheapest direct cost.
    price = sum(math.isqrt(r*d) for r, d in zip(rates, delays))**2 // spare**2
    direct = list(map(min, zip(*costs)))
    floors = [min(0, f - d - price*r + math.isqrt(4*d*price*r)) if price*r > d else 0
              for r, d, f in zip(rates, delays, fees)]
    base = sum(floors) + sum(direct) + price*sum(weights)
    room = max(1, base // 512, sum(fees) // len(rates))
    for _ in range(16):
        tables = [groups(weights, r, f, d, [v-a for v, a in zip(row, direct)], price, floor, room)
                  for r, f, d, row, floor in zip(rates, fees, delays, costs, floors)]
        rest = cover(tables, len(weights), room)
        if rest is not None:
            lower = base + room - rest
            # One integer division per open site rounded the delay down.
            return lower, lower + len(rates)
        room += max(1, room // 3)
    raise ValueError("no full cover inside the search budget")


if __name__ == "__main__":
    print("name\tlower\tupper")
    with (ROOT / "benchmarks/misocp.tsv").open() as manifest:
        for case in csv.DictReader(manifest, delimiter="\t"):
            if case["name"].startswith("sssd-"):
                lo, hi = enclose(*read_service(case))
                print(case["name"], Decimal(lo)/UNIT, Decimal(hi)/UNIT, sep="\t", flush=True)
