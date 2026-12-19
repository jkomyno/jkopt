"""List-valued dual prediction for integral uncapacitated min-cost transshipment."""

import numpy as np
from ortools.graph.python import max_flow, min_cost_flow


def cut(n, u, v, w, b):
    # Source-reachable minimum cut. b is the benefit of including a vertex.
    s, t = n, n + 1
    pos = np.flatnonzero(b > 0)
    neg = np.flatnonzero(b < 0)
    h = max_flow.SimpleMaxFlow()
    h.add_arcs_with_capacity(u, v, w)
    h.add_arcs_with_capacity(np.full(len(pos), s), pos, b[pos])
    h.add_arcs_with_capacity(neg, np.full(len(neg), t), -b[neg])
    h.add_arc_with_capacity(s, t, 0)
    if h.solve(s, t) != h.OPTIMAL:
        raise ArithmeticError("max-flow failure")
    inside = np.zeros(n + 2, dtype=bool)
    inside[h.get_source_side_min_cut()] = True
    return inside[:n], h


def decode(u, v, c, b, lists):
    """Maximize b @ p over p[u]-p[v]<=c and sorted node lists.
    The minimum vector must be feasible. Repeated entries pad shorter lists.
    """
    n, k = lists.shape
    if not np.all(np.diff(lists) >= 0) or not np.all(lists[u, 0] - lists[v, 0] <= c):
        raise ValueError("unsorted or infeasible minimum")
    if k == 1:
        return lists[:, 0].copy()
    # Hard implications. A level above every possible target maps to a
    # forbidden vertex. Binary search each target list without an m*k*k array.
    weight = (np.diff(lists) * b[:, None]).ravel()
    inf = sum(map(abs, map(int, weight))) + 1
    if inf >= 1 << 60:
        raise OverflowError
    last = len(weight)
    src = []
    dst = []
    for i in range(1, k):
        need = lists[u, i] - c
        left = np.zeros(len(u), dtype=np.int64)
        right = np.full(len(u), k)
        while np.any(left < right):
            mid = (left + right) // 2
            less = lists[v, np.minimum(mid, k - 1)] < need
            left = np.where(less, np.minimum(mid + 1, right), left)
            right = np.where(less, right, mid)
        mask = left > 0
        src.append(u[mask] * (k - 1) + i - 1)
        dst.append(np.where(left[mask] == k, last, v[mask] * (k - 1) + left[mask] - 1))
    level = np.arange(last).reshape(n, k - 1)
    src.append(level[:, 1:].ravel())
    dst.append(level[:, :-1].ravel())
    a, d = np.concatenate(src), np.concatenate(dst)
    S, _ = cut(last + 1, a, d, np.full(len(a), inf), np.append(weight, -inf))
    if S[-1]:
        raise ArithmeticError("hard implication violated")
    return lists[np.arange(n), S[:-1].reshape(n, k - 1).sum(axis=1)]


def check(u, v, c, b, p, x):
    if np.any(x < 0) or np.any(p[u] - p[v] > c) or np.any((x > 0) & (p[u] - p[v] != c)):
        raise ArithmeticError("support")
    net = np.zeros_like(b)
    np.add.at(net, u, x)
    np.add.at(net, v, -x)
    if not np.array_equal(net, b):
        raise ArithmeticError("balance")


def repair(u, v, c, b, p, max_steps=1024):
    """A failed tight-arc routing produces a steepest ascent set."""
    if sum(map(int, b)) != 0:
        raise ValueError("unbalanced")
    p = p.copy()
    total = int(b[b > 0].sum())
    history = []
    for _ in range(max_steps):
        slack = c - p[u] + p[v]
        if np.any(slack < 0):
            raise ArithmeticError("dual infeasible")
        tight = slack == 0
        S, h = cut(
            len(b), u[tight], v[tight], np.full(np.count_nonzero(tight), total + 1), b
        )
        deficit = total - h.optimal_flow()
        if not deficit:
            x = np.zeros(len(u), dtype=np.int64)
            x[tight] = h.flows(np.arange(np.count_nonzero(tight)))
            check(u, v, c, b, p, x)
            return p, x, history
        boundary = S[u] & ~S[v]
        if not np.any(boundary):
            raise ValueError("infeasible transshipment")
        step = int(slack[boundary].min())
        if step <= 0 or int(b[S].sum()) != deficit:
            raise ArithmeticError("cut")
        history.append((deficit, step))
        p[S] += step
    raise TimeoutError("iteration limit")


def reference(u, v, c, b):
    f = min_cost_flow.SimpleMinCostFlow()
    f.add_arcs_with_capacity_and_unit_cost(u, v, np.full(len(u), b[b > 0].sum()), c)
    f.set_nodes_supplies(np.arange(len(b)), b)
    if f.solve() != f.OPTIMAL:
        raise ArithmeticError("reference")
    return f.optimal_cost()


def trace(u, v, c, b, p):
    """Entire radius-value curve, twice integrated gap, and a subgradient.
    Reuse the current partial flow. Residual source/sink masses only decrease.
    """
    if sum(map(int, b)) or np.any(c < p[u] - p[v]):
        raise ValueError("invalid input")
    start = p.copy()
    p = p.copy()
    x = np.zeros(len(u), dtype=np.int64)
    r = b.copy()
    grad = np.zeros_like(b)
    last = np.zeros_like(b)
    value = int(b @ p)
    time = 0
    segments = []
    while True:
        slack = c - p[u] + p[v]
        ids = np.flatnonzero(slack == 0)
        back = np.flatnonzero(x)
        total = int(r[r > 0].sum())
        a = np.r_[u[ids], v[back]]
        d = np.r_[v[ids], u[back]]
        cap = np.r_[np.full(len(ids), total + 1), x[back]]
        S, h = cut(len(b), a, d, cap, r)
        f = h.flows(np.arange(len(a)))
        x[ids] += f[: len(ids)]
        x[back] -= f[len(ids) :]
        np.add.at(r, a, -f)
        np.add.at(r, d, f)
        delta = total - h.optimal_flow()
        if np.any(slack < 0) or np.any(x < 0) or np.any(slack[x > 0]):
            raise ArithmeticError("support")
        if not (
            np.all(p[r > 0] - start[r > 0] == time) and np.all(p[r < 0] == start[r < 0])
        ):
            raise ArithmeticError("unmatched endpoints")
        if value != int(c @ x + start @ r) + delta * time:
            raise ArithmeticError("envelope")
        if not delta:
            break
        crossing = S[u] & ~S[v]
        if not np.any(crossing):
            raise ValueError("infeasible")
        step = int(slack[crossing].min())
        if step <= 0 or int(b[S].sum()) != delta:
            raise ArithmeticError("direction")
        segments.append((time, value, delta, step))
        last = -r.copy()
        grad -= step * r
        time += step
        value += delta * step
        p[S] += step
    check(u, v, c, b, p, x)
    if value != int(c @ x):
        raise ArithmeticError("wrong endpoint")
    area2 = sum(d * (2 * (value - w) - d * s) for _, w, s, d in segments)
    return value, time, area2, grad, segments, p, x, last


def at(result, t):
    for start, value, slope, step in result[4]:
        if t < start + step:
            return value + (t - start) * slope
    return result[0]


def radius_ref(u, v, c, b, p, t):
    n = len(p)
    nodes = np.arange(n)
    hub = np.full(n, n)
    return int(b @ p) + reference(
        np.r_[u, nodes, hub],
        np.r_[v, hub, nodes],
        np.r_[c - p[u] + p[v], np.full(n, t), np.zeros(n, dtype=np.int64)],
        np.r_[b, 0],
    )


def lift(u, v, c, b, p, capacity):
    """Eliminate arc upper bounds via one auxiliary demand per arc.

    All node prices are allowed on the original capacitated problem.
    The minimum feasible auxiliary prices commute with shifts and repair.
    """
    if np.any(capacity < 0):
        raise ValueError("negative capacity")
    supply = b.copy()
    np.add.at(supply, v, capacity)
    aux = np.arange(len(c)) + len(b)
    return (
        np.r_[u, v],
        np.r_[aux, aux],
        np.r_[c, np.zeros_like(c)],
        np.r_[supply, -capacity],
        np.r_[p, np.maximum(p[u] - c, p[v])],
    )


def capacitated(u, v, c, b, p, capacity):
    value, T, A, g, path, y, x, last = trace(*lift(u, v, c, b, p, capacity))
    n = len(p)

    # Backpropagate auxiliary residuals through an active branch of max.
    # Their sign in both loss subgradients is nonnegative (pure demand).
    def pull(s):
        if np.any(s[n:] < 0):
            raise ArithmeticError("unexpected sign")
        out = s[:n].copy()
        np.add.at(out, np.where(p[u] - c >= p[v], u, v), s[n:])
        return out

    flow = x[: len(c)]
    if not np.array_equal(flow + x[len(c) :], capacity):
        raise ArithmeticError("invalid capacity")
    return value, T, A, pull(g), path, y[:n], flow, pull(last)
