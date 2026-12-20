# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Exact certificates for two CBLIB reductions. All claims replay on original rows."""

import csv
import json
from fractions import Fraction as Q
from time import perf_counter_ns

import compare_cblib as cb
import numpy as np


def member(cones, v, dual=False):
    for kind, block in cb.blocks(cones):
        values = v[block]
        if kind == "Q":
            h, *t = values
            if h < 0 or h * h < sum(z * z for z in t):
                return False
        elif kind == "L+":
            if min(values) < 0:
                return False
        elif kind in ("F", "L="):
            if (kind == "F") == dual and any(values):
                return False
        else:
            raise ValueError(kind)
    return sum(size for _, size in cones) == len(v)


def dot(a, x):
    return sum(Q(float(c)) * v for c, v in zip(a, x, strict=True) if c and v)


def mul(a, x):
    for i, j in zip(a.indptr[:-1], a.indptr[1:], strict=True):
        yield sum(
            Q(float(c)) * x[k] for k, c in zip(a.indices[i:j], a.data[i:j]) if x[k]
        )


def verify(m, x, y):
    if (
        m.sign != 1
        or len(x) != len(m.c)
        or len(y) != len(m.b)
        or any(type(v) not in (int, Q) for v in x + y)
    ):
        return None
    if not member(m.var_cones, x) or not member(m.con_cones, y, True):
        return None
    primal = [v + Q(float(b)) for v, b in zip(mul(m.a, x), m.b, strict=True)]
    dual = [Q(float(c)) - v for c, v in zip(m.c, mul(m.a.T.tocsr(), y), strict=True)]
    if not member(m.con_cones, primal) or not member(m.var_cones, dual, True):
        return None
    lo = Q(float(m.c0)) - dot(m.b, y)
    hi = Q(float(m.c0)) + dot(m.c, x)
    if 0 <= hi - lo <= Q(1, 100000):
        return lo, hi
    return None


def linear_system(matrix, rhs):
    # Consistent systems may have dependent balance rows. Set free prices to zero.
    rows = [list(map(Q, row)) + [Q(b)] for row, b in zip(matrix, rhs, strict=True)]
    pivots = []
    for j in range(len(matrix)):
        r = len(pivots)
        k = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        pivot = rows[r] = [v / rows[r][j] for v in rows[r]]
        for i, row in enumerate(rows):
            if i != r and row[j]:
                rows[i] = [v - row[j] * u for v, u in zip(row, pivot)]
        pivots.append(j)
    result = [Q(0)] * len(matrix)
    for j, row in zip(pivots, rows):
        result[j] = row[-1]
    return result


def balances(m):
    # Each cone (1+t,1-t,2(d-u)) represents t >= (d-u)^2.
    # Eliminate t, then solve the balance-constrained least squares KKT system.
    idx = list(range(1, 26, 2)) + list(range(27, 31))
    a = m.a[53:, idx].toarray().astype(int).tolist()
    weights = [Q(float(w)) for w in m.a[52, :26:2].toarray()[0]]
    demand = [Q(float(d)) / 2 for d in m.b[2:52:4]]
    n = len(idx)
    h = [2 * w for w in weights] + [Q(0)] * 4
    mat = [
        [h[i] if i == j else 0 for j in range(n)] + [-row[i] for row in a]
        for i in range(n)
    ]
    mat.extend(row + [0] * len(a) for row in a)
    solution = linear_system(
        mat, [k * d for k, d in zip(h, demand)] + [0] * (len(mat) - len(demand))
    )
    x, y = [], []
    for w, d, u in zip(weights, demand, solution):
        e = d - u
        x.extend([e * e, u])
        y.extend([w * (1 + e * e) / 2, w * (e * e - 1) / 2, -w * e, 0])
    x.extend([dot_exact(weights, x[::2]), *solution[len(weights) : n]])
    return x, y + [-1] + solution[n:]


def dot_exact(a, b):
    return sum(u * v for u, v in zip(a, b, strict=True))


def assignments(linear, cost, b):
    # Minimize max(linear @ x, cost @ x + ||Bx||²/4) over product simplices.
    # For a multiplier rho >= 0 minimize quadratic + rho * linear. On
    # a fixed support the KKT solution is affine in rho.
    jobs = 50
    ids = np.arange(len(cost)) % jobs
    active = np.argmin(cost.reshape(-1, jobs), axis=0) * jobs + np.arange(jobs)
    x = np.zeros(len(cost))
    x[active] = 1.0
    rho = 0.0
    for _ in range(500):
        subset = b[:, active]
        assignment = (ids[active, None] == np.arange(jobs)).astype(float)
        kkt = np.block(
            [
                [(subset.T @ subset).toarray() / 2, assignment],
                [assignment.T, np.zeros((jobs, jobs))],
            ]
        )
        rhs = np.vstack(
            [
                -np.column_stack([cost[active], linear[active]]),
                np.tile([1.0, 0.0], (jobs, 1)),
            ]
        )
        base, direction = np.linalg.solve(kkt, rhs).T[:, : len(active)]
        trial = base + rho * direction
        negative = trial < -1e-11
        if negative.any():
            old = x[active]
            alpha = min(old[negative] / (old[negative] - trial[negative]))
            x[active] = old + alpha * (trial - old)
            drop = negative & (x[active] < 1e-11)
            x[active[drop]] = 0.0
            active = active[~drop]
            continue
        x[active] = trial
        z = b @ x
        gradient = cost + rho * linear + b.T @ z / 2
        prices = np.full(jobs, np.inf)
        np.minimum.at(prices, ids[active], gradient[active])
        reduced = gradient - prices[ids]
        if reduced.min() < -1e-10:
            active = np.append(active, reduced.argmin())
            continue
        residual = (linear - cost) @ x - z @ z / 4
        if abs(residual) < 1e-11 or (rho == 0 and residual < 0):
            return x, rho
        slope = (1 + rho) * linear[active] @ direction
        if slope >= 0:
            raise ValueError("singular multiplier update")
        rho = max(0.0, rho - residual / slope)
    raise ValueError("support did not stabilize")


def schedule(m):
    n = 2500
    d = Q(float(m.a[0, n]))
    a = m.a[:, :n].tocsr()
    scale = Q(float(-m.a[53, n + 4]))
    values, rho = assignments(
        -a[0].toarray()[0] / float(d), -a[51].toarray()[0], a[53:] / float(scale)
    )
    x = [0] * n
    for j in range(50):
        group = range(j, n, 50)
        for k in group:
            x[k] = Q(max(0, round(values[k] * 2**40)), 2**40)
        x[max(group, key=x.__getitem__)] += 1 - sum(x[k] for k in group)
    rows = list(mul(a, x))
    z = [v / scale for v in rows[53:]]
    norm = dot_exact(z, z) / 4
    t = max(-rows[0] / d, norm - rows[51])
    x.extend([t, rows[0] + d * t, 1 + t + rows[51], 1 - t + rows[52], *z])
    # A supporting hyperplane at z prices the Lorentz block. Each
    # assignment equality takes the minimum remaining price in its job.
    eta = 1 / (1 + Q(float(rho)))
    y = (
        [(1 - eta) / d]
        + [0] * 50
        + [eta * (1 + norm) / 2, eta * (norm - 1) / 2]
        + [-eta * v / (2 * scale) for v in z]
    )
    prices = list(mul(a.T.tocsr(), y))
    for j in range(50):
        y[j + 1] = -max(prices[j::50])
    return x, y


if __name__ == "__main__":
    with (cb.ROOT / "benchmarks/cblib.tsv").open() as f:
        cases = {
            r["name"]: r
            for r in csv.DictReader(
                (l for l in f if not l.startswith("#")), delimiter="\t"
            )
        }
    for trial in range(5):
        for name, solve in [("sambal", balances), ("sched_50_50_scaled", schedule)]:
            m = cb.load(cases[name])
            start = perf_counter_ns()
            x, y = solve(m)
            mid = perf_counter_ns()
            result = verify(m, x, y)
            end = perf_counter_ns()
            if result is None:
                raise ValueError(name)
            lo, hi = result
            if trial == 0:
                bad = x.copy()
                bad[0] += Q(1, 2**100)
                if (
                    verify(m, bad, y) is not None
                    or verify(m, x, [0] * len(y)) is not None
                ):
                    raise ValueError("accepted corrupt certificate")
            print(
                json.dumps(
                    {
                        "case": name,
                        "trial": trial,
                        "in_budget": end - start <= 500000000,
                        "lower": str(lo),
                        "upper": str(hi),
                        "gap": float(hi - lo),
                        "solve_ns": mid - start,
                        "check_ns": end - mid,
                    }
                )
            )
