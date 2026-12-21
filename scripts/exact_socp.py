# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Exact certificates for balance and scheduling reductions. All claims replay on original rows."""

import csv
import json
import math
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
    # Accumulate products as integers, normalizing once per output row.
    # All input coefficients are binary floats, so their denominators
    # divide the largest one. Witnesses may have non-dyadic denominators.
    denominator = math.lcm(*(v.denominator for v in x))
    scaled = [v.numerator * (denominator // v.denominator) for v in x]
    entries = [float(v).as_integer_ratio() for v in a.data]
    scale = max((d for _, d in entries), default=1)
    products = [
        n * (scale // d) * scaled[k]
        for (n, d), k in zip(entries, a.indices, strict=True)
    ]
    for i, j in zip(a.indptr[:-1], a.indptr[1:], strict=True):
        yield Q(sum(products[i:j]), scale * denominator)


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
    # Label the variable and row roles through the incidence matrix.
    # Only the coordinates *within* a Lorentz cone have a fixed order.
    (objective,) = np.flatnonzero(m.c)
    columns = m.a.tocsc()
    (account,) = columns[:, objective].indices
    terms, weights, demand, equations = [], [], [], []
    for kind, block in cb.blocks(m.con_cones):
        if kind == "L=":
            equations.extend(i for i in range(block.start, block.stop) if i != account)
        elif kind == "Q":
            i = block.start
            (t,) = m.a[i].indices
            (u,) = m.a[i + 2].indices
            if (
                block.stop - i != 3
                or tuple(m.b[i : i + 2]) != (1, 1)
                or m.a[i, t] != 1
                or m.a[i + 1, t] != -1
                or m.a[i + 2, u] != -2
            ):
                raise ValueError("unsupported squared term")
            terms.append((i, t, u))
            weights.append(Q(float(m.a[account, t])))
            demand.append(Q(float(m.b[i + 2])) / 2)
    used = {objective, *(j for _, t, u in terms for j in (t, u))}
    if not terms or len(used) != 2 * len(terms) + 1:
        raise ValueError("overlapping or missing terms")
    idx = [u for _, _, u in terms] + sorted(set(range(len(m.c))) - used)
    a = [[Q(float(v)) for v in row] for row in m.a[equations][:, idx].toarray()]
    n = len(idx)
    h = [2 * w for w in weights] + [Q(0)] * (n - len(terms))
    mat = [
        [h[i] if i == j else 0 for j in range(n)] + [-row[i] for row in a]
        for i in range(n)
    ]
    mat.extend(row + [0] * len(a) for row in a)
    rhs = [k * d for k, d in zip(h, demand)] + [0] * (n - len(terms))
    solution = linear_system(mat, rhs + [-Q(float(m.b[i])) for i in equations])
    x, y = [0] * len(m.c), [0] * len(m.b)
    for j, value in zip(idx, solution[:n], strict=True):
        x[j] = value
    for (i, t, u), w, d in zip(terms, weights, demand, strict=True):
        e = d - x[u]
        x[t] = e * e
        y[i : i + 3] = [w * (1 + e * e) / 2, w * (e * e - 1) / 2, -w * e]
        x[objective] += w * x[t]
    y[account] = -1
    for i, value in zip(equations, solution[n:], strict=True):
        y[i] = value
    return x, y


def dot_exact(a, b):
    return sum(u * v for u, v in zip(a, b, strict=True))


def assignments(linear, cost, b, ids, groups):
    # Minimize max(linear @ x, cost @ x + ||Bx||²/4) over product simplices.
    # For a multiplier rho >= 0 minimize quadratic + rho * linear. On
    # a fixed support the KKT solution is affine in rho.
    jobs = len(groups)
    columns = b.tocsc()
    active = np.array([group[cost[group].argmin()] for group in groups])
    x = np.zeros(len(cost))
    x[active] = 1.0
    rho = 0.0
    for step in range(1200):
        subset = columns[:, active]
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
        reduced[active] = 0.0
        if reduced.min() < -1e-10:
            enter = np.array([group[reduced[group].argmin()] for group in groups])
            active = np.concatenate([active, enter[reduced[enter] < -1e-10]])
            continue
        residual = (linear - cost) @ x - z @ z / 4
        if abs(residual) < 1e-9 or (rho == 0 and residual < 0):
            return x, rho
        slope = (1 + rho) * linear[active] @ direction
        if slope >= 0:
            raise ValueError("singular multiplier update")
        rho = max(0.0, rho - residual / slope)
    raise ValueError("support did not stabilize")


def rounded_choices(m, choices, groups, values):
    x = [0] * len(m.c)
    for group in groups:
        columns = choices[group]
        for k in group:
            if values[k] > 0:
                x[choices[k]] = Q(round(values[k] * 2**40), 2**40)
        x[max(columns, key=x.__getitem__)] += 1 - sum(x[k] for k in columns)
    return x


def schedule(m, proposal=None):
    (t_col,) = np.flatnonzero(m.c)
    (cone,) = [block for kind, block in cb.blocks(m.var_cones) if kind == "Q"]
    cone_cols = np.arange(cone.start, cone.stop)
    links = m.a[:, cone_cols].tocsc()
    if not np.all(np.diff(links.indptr) == 1) or len(links.indices) < 3:
        raise ValueError("expected one defining row per cone coordinate")
    head, second, *tails = links.indices.tolist()
    remaining = set(range(len(m.b))) - set(links.indices)
    (price,) = remaining.intersection(m.a[:, t_col].nonzero()[0])
    rows = sorted(remaining - {price})
    groups = [m.a[i].indices for i in rows]
    if any(m.b[i] != -1 or not np.all(m.a[i].data == 1) for i in rows):
        raise ValueError("expected unit assignment rows")
    choices = np.concatenate(groups)
    ids = np.repeat(np.arange(len(groups)), [len(g) for g in groups])
    groups = np.split(np.arange(len(choices)), np.cumsum([len(g) for g in groups])[:-1])
    (slack,) = set(range(len(m.c))) - {t_col, *choices, *cone_cols}
    if (
        len(set(choices)) != len(choices)
        or m.a[price, slack] != -1
        or not np.all(links.data[:2] == -1)
        or not np.all(links.data[2:] == links.data[2])
    ):
        raise ValueError("unsupported assignment or cone scaling")
    d = Q(float(m.a[price, t_col]))
    scale = Q(float(-links.data[2]))
    a = m.a[:, choices].tocsr()
    if proposal is None:
        values, rho = assignments(
            -a[price].toarray()[0] / float(d),
            -a[head].toarray()[0],
            a[tails] / float(scale),
            ids,
            groups,
        )
        eta = 1 / (1 + Q(float(rho)))
    else:
        primal, dual = proposal
        values = primal[choices]
        eta = min(Q(1), max(Q(0), 1 - d * Q(float(dual[price]))))
    x = rounded_choices(m, choices, groups, values)
    activity = list(mul(a, [x[k] for k in choices]))
    z = [activity[i] / scale for i in tails]
    norm = dot_exact(z, z) / 4
    t = max(-activity[price] / d, norm - activity[head])
    x[t_col], x[slack] = t, activity[price] + d * t
    x[cone] = [1 + t + activity[head], 1 - t + activity[second], *z]
    # The dual tail can be chosen independently of the rounded primal.
    # Its squared norm fixes the sum of the first two cone prices,
    # whose difference must equal eta.
    y = [0] * len(m.b)
    y[price] = (1 - eta) / d
    if proposal is None:
        for i, v in zip(tails, z, strict=True):
            y[i] = -eta * v / (2 * scale)
        total = eta * norm
    elif eta:
        prices = [Q(float(dual[i])) for i in tails]
        for i, v in zip(tails, prices, strict=True):
            y[i] = v
        total = scale**2 * dot_exact(prices, prices) / eta
    else:
        total = Q(0)
    y[head], y[second] = (total + eta) / 2, (total - eta) / 2
    prices = list(mul(a.T.tocsr(), y))
    for i, group in zip(rows, groups, strict=True):
        y[i] = -max(prices[k] for k in group)
    return x, y


def reordered(m):
    # Change block order and linear coordinates without moving a cone head.
    def reverse(cones):
        return [
            j
            for kind, block in reversed(list(cb.blocks(cones)))
            for j in (
                range(block.start, block.stop)
                if kind == "Q"
                else range(block.stop - 1, block.start - 1, -1)
            )
        ]

    cols, rows = reverse(m.var_cones), reverse(m.con_cones)
    return m._replace(
        a=m.a[rows][:, cols],
        b=m.b[rows],
        c=m.c[cols],
        con_cones=m.con_cones[::-1],
        var_cones=m.var_cones[::-1],
    )


if __name__ == "__main__":
    with (cb.ROOT / "benchmarks/cblib.tsv").open() as f:
        cases = {
            r["name"]: r
            for r in csv.DictReader(
                (l for l in f if not l.startswith("#")), delimiter="\t"
            )
        }
    for trial in range(5):
        for name, solve in [
            ("sambal", balances),
            *(
                (key, schedule)
                for key in cases
                if key.startswith("sched_") and key.endswith("_scaled")
            ),
        ]:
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
                other = reordered(m)
                if verify(other, *solve(other)) is None:
                    raise ValueError(f"{name} failed after reordering")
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
