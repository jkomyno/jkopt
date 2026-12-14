# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay the three M17 lower bounds with integer arithmetic on pinned inputs."""

import csv
import itertools
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy
from compare_miplib import MANIFEST, unpack

# Independent dual witnesses, indexed by zero-based setup period.
# Any nonnegative integers suffice for validity. Prices absent here are zero.
PRICES = {
    "exp-1-500-5-5": {
        2: 1088,
        5: 418,
        7: 660,
        10: 553,
        13: 126,
        16: 959,
        20: 82,
        25: 479,
        29: 136,
        32: 771,
        34: 141,
        42: 931,
        43: 1554,
        46: 824,
        47: 18,
    },
    "lotsize": {
        3: 4284,
        4: 2086,
        5: 5152,
        7: 809,
        8: 3298,
        11: 9883,
        12: 15333,
        13: 4575,
        15: 19606,
        19: 7588,
        21: 3101,
        22: 603,
        30: 2580,
        31: 7791,
        37: 6844,
        39: 3586,
        40: 783,
        45: 4828,
        51: 1669,
        52: 7512,
        53: 47,
        54: 8773,
        60: 7235,
        61: 4490,
        69: 245,
        71: 22755,
        76: 2558,
        81: 5995,
        86: 6453,
        87: 9391,
        91: 1021,
        93: 14704,
        106: 3358,
        108: 9761,
        110: 2799,
        113: 104,
        115: 641,
        118: 715,
    },
}


def require(ok):
    if not ok:
        raise ValueError("input or witness failed verification")


def read(name):
    with MANIFEST.open() as src:
        row = next(r for r in csv.DictReader(src, delimiter="\t") if r["name"] == name)
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "instance.mps"
        model = highspy.Highs()
        model.silent()
        require(unpack(row, path, 128 << 20))
        require(model.readModel(str(path)) != highspy.HighsStatus.kError)
        model.ensureRowwise()
        lp = model.getLp()
    require(lp.offset_ == 0 and lp.sense_ == highspy.ObjSense.kMinimize)
    require(all(x == 0 for x in lp.col_lower_))
    require(all(c >= 0 and float(c).is_integer() for c in lp.col_cost_))
    a = lp.a_matrix_
    starts, cols, values = a.start_, a.index_, a.value_
    rows = []
    for i in range(lp.num_row_):
        terms = {cols[k]: values[k] for k in range(starts[i], starts[i + 1])}
        require(len(terms) == starts[i + 1] - starts[i])
        rows.append(terms)
    integer = {
        j
        for j, kind in enumerate(lp.integrality_)
        if kind == highspy.HighsVarType.kInteger
    }
    require(
        all(
            u <= 1
            for j, u in enumerate(lp.col_upper_)
            if j in integer and lp.col_cost_[j] > 0
        )
    )
    return rows, lp.row_lower_, lp.row_upper_, integer, list(map(int, lp.col_cost_))


def packing():
    rows, lo, hi, integer, cost = read("neos-3381206-awhea")
    weights = [45, 36, 31, 14]
    prices = [2, 2, 1, 0]
    n = 475
    require(integer == set(range(5 * n)) and cost == [1] * n + [0] * (4 * n))
    for j in range(n):
        terms = {(k + 1) * n + j: w for k, w in enumerate(weights)}
        require(rows[4 + j] == {j: -100, **terms} and hi[4 + j] == 0)
    for k in range(4):
        require(rows[k] == {(k + 1) * n + j: 1 for j in range(n)})
        require(lo[k] == hi[k] == int(lo[k]))
    # Verify the per-bin inequality even without local item upper bounds.
    for x in itertools.product(*(range(100 // w + 1) for w in weights)):
        if sum(a * b for a, b in zip(x, weights)) <= 100:
            require(sum(a * b for a, b in zip(x, prices)) <= 4)
    return (sum(int(lo[i]) * v for i, v in enumerate(prices)) + 3) // 4


def interval_minimum(demand, unit, setup, forward, back, quota):
    # Enumerate all intervals and sources directly. A basic flow with
    # redundant upper bounds is a forest with one producer per interval.
    n = len(demand)
    dp = [[0] * (quota + 1)] + [[10**30] * (quota + 1) for _ in range(n)]
    for start in range(n):
        for source in range(start, n):
            spent = source - start if quota else 0
            if spent > quota:
                break
            cost = setup[source] + sum(
                demand[i] * (unit[source] + sum(back[i:source]))
                for i in range(start, source)
            )
            for last in range(source, n):
                cost += demand[last] * (unit[source] + sum(forward[source:last]))
                for b in range(spent, quota + 1):
                    dp[last + 1][b] = min(dp[last + 1][b], dp[start][b - spent] + cost)
    return dp[n][quota]


def production(name, prices):
    rows, lo, hi, integer, c = read(name)
    limited = name == "lotsize"
    n = 120 if limited else 50
    require(all(0 <= i < n and v >= 0 for i, v in prices.items()))
    total = -sum(prices.values())
    slots = [{} for _ in range(n)]
    for k in range(5):
        x = 120 * k if limited else 198 * k
        y = 1790 + x if limited else x + 50
        f = 1195 + 119 * k if limited else x + 100
        b = 600 + 119 * k if limited else x + 149
        first = 120 * k if limited else 100 * k
        demand = []
        for i in range(n):
            terms = {x + i: 1}
            if i:
                terms.update({f + i - 1: 1, b + i - 1: -1})
            if i < n - 1:
                terms.update({f + i: -1, b + i: 1})
            r = first + i
            require(rows[r] == terms and lo[r] == hi[r] == int(lo[r]) > 0)
            demand.append(int(lo[r]))
            slots[i][y + i] = 1

        capacity = sum(demand)

        def link(row, flow, gate, total_demand=capacity):
            require(gate in integer and hi[row] == 0)
            require(rows[row] == {flow: 1, gate: -total_demand})

        for i in range(n):
            link((600 + x if limited else first + n) + i, x + i, y + i)
        if limited:
            base = 2390 + 119 * k
            require(
                rows[1795 + k] == {base + i: 1 for i in range(119)}
                and hi[1795 + k] == 12
            )
            for i in range(119):
                link(1200 + 119 * k + i, b + i, base + i)
        total += interval_minimum(
            demand,
            c[x : x + n],
            [c[y + i] + prices.get(i, 0) for i in range(n)],
            c[f : f + n - 1],
            c[b : b + n - 1],
            12 if limited else 0,
        )
    for i, terms in enumerate(slots):
        r = (1800 if limited else 500) + i
        require(rows[r] == terms and hi[r] == 1)
    return total


if __name__ == "__main__":
    bounds = {"neos-3381206-awhea": packing()}
    bounds.update({name: production(name, prices) for name, prices in PRICES.items()})
    require(
        bounds
        == {"neos-3381206-awhea": 453, "exp-1-500-5-5": 65887, "lotsize": 1480195}
    )
    for name, bound in bounds.items():
        print(name, bound)
