"""Sparse null directions, basis reduction, and slack-aware mixed grid moves."""

from fractions import Fraction as F
from math import gcd, lcm

from bit_recovery import active, clock, echelon, face, feasible, pack
from grid_certificate import require


def norm(v):
    return sum(t * t for t in v.values())


def reduce_pair(v, w):
    """One exact lattice size reduction, preserving span with w."""
    n = round(F(sum(t * w.get(j, 0) for j, t in v.items()), norm(w)))
    if not n:
        return v
    z = {j: t for j in v.keys() | w.keys() if (t := v.get(j, 0) - n * w.get(j, 0))}
    return z if z and norm(z) < norm(v) else v


def directions(rows, x, d, end):
    fixed = {
        next(iter(a))
        for a, l, u in rows
        if l is not None and l == u and len(a) == 1 and next(iter(a.values()))
    }
    eq = [
        ({j: t for j, t in a.items() if j not in fixed}, 0)
        for a, b in active(rows, [], 0)
        if len(a) > 1
    ]
    basis = echelon(eq, end)
    free = [j for j, t in enumerate(x) if j not in fixed and j not in basis and t % d]
    free.sort(key=lambda j: -(d // gcd(d, x[j])))
    children = {}
    for i, (a, _) in basis.items():
        for j, t in a.items():
            if j != i:
                children.setdefault(j, []).append((i, F(-t, a[i])))
    order = {k: i for i, k in enumerate(basis)}
    for j in free[:48]:
        if clock() > end:
            break
        v = {j: F(1)}
        pending = {j}
        while pending and len(v) <= 128:
            k = max(pending, key=lambda i: order.get(i, len(basis)))
            pending.remove(k)
            for i, t in children.get(k, []):
                v[i] = v.get(i, 0) + v[k] * t
                pending.add(i)
        if pending:
            continue
        m = lcm(*(t.denominator for t in v.values()))
        if m.bit_length() <= 64:
            yield {k: int(t * m) for k, t in v.items() if t}


def image(v, columns):
    result = {}
    for j, t in v.items():
        for i, a in columns[j]:
            result[i] = result.get(i, 0) + t * a
    return {i: t for i, t in result.items() if t}


def round_grid(x, d):
    return F(round(x * d), d)


def candidates(problem, p, end):
    rows = face(problem, p["y"], p["dy"])
    x, d = p["x"], p["dx"]
    require(rows is not None and feasible(rows, x, d), "invalid initial pair")
    # Independent dyadic rounding control.
    for k in (0, 4, 12, 24):
        z = [round(F(t << k, d)) for t in x]
        if feasible(rows, z, 1 << k):
            yield "uniform", dict(p, x=z, dx=1 << k), 0, 0
            break
    try:
        vs = list(directions(rows, x, d, end))
    except TimeoutError:
        return
    if not vs:
        return
    columns = [[] for _ in x]
    values = []
    for i, (a, l, u) in enumerate(rows):
        values.append(F(sum(t * x[j] for j, t in a.items()), d))
        for j, t in a.items():
            columns[j].append((i, t))
    grids = sorted({m << k for m in (1, 3, 5, 7) for k in range(17)})
    for mode in ("adaptive", "reduced", "spectral"):
        if clock() > end:
            break
        work = []
        for v in vs:
            if mode == "reduced":
                for _, w, _ in work[-8:]:
                    v = reduce_pair(v, w)
            a = image(v, columns)
            require(
                all(rows[i][1] != rows[i][2] or rows[i][1] is None for i in a),
                "null residual",
            )
            # Squared column norm of A*N contributes to the Frobenius bound.
            work.append((norm(a), v, a))
        frob2 = sum(t for t, _, _ in work)
        if mode == "reduced":
            work.sort(key=lambda t: t[0])
        if mode == "adaptive":
            mixed = simultaneous(rows, values, work, x, d)
            if mixed:
                z, m, steps = mixed
                require(feasible(rows, z, m), "precision budget failed")
                yield "budget", dict(p, x=z, dx=m), steps, frob2
        if mode == "spectral":
            work = spectral_order(work)
        point = [F(t, d) for t in x]
        val = values.copy()
        changed = 0
        for _, v, a in work:
            j = max(v, key=lambda i: point[i].denominator)
            if point[j].denominator == 1:
                continue
            # Intersect signed row slack intervals for a correlated displacement.
            lo = hi = None
            for i, t in a.items():
                _, l, u = rows[i]
                if t < 0:
                    l, u = u, l
                if l is not None:
                    b = (l - val[i]) / t
                    lo = b if lo is None else max(lo, b)
                if u is not None:
                    b = (u - val[i]) / t
                    hi = b if hi is None else min(hi, b)
            before = sum(cost(point[k]) for k in v)
            for grid in grids:
                if grid >= point[j].denominator:
                    break
                step = (round_grid(point[j], grid) - point[j]) / v[j]
                if (lo is not None and step < lo) or (hi is not None and step > hi):
                    continue
                if sum(cost(point[k] + step * t) for k, t in v.items()) >= before:
                    continue
                for k, t in v.items():
                    point[k] += step * t
                for i, t in a.items():
                    val[i] += step * t
                changed += 1
                break
        if changed:
            z, m = pack(point)
            require(feasible(rows, z, m), "slack update failed")
            yield mode, dict(p, x=z, dx=m), changed, frob2


def cost(t):
    return t.numerator.bit_length() + t.denominator.bit_length()


def precision_budget(images, slack, weights):
    """Greedy sufficient dyadic precisions for independent free-coordinate errors."""
    bits = [0] * len(images)
    for i, s in enumerate(slack):
        if s is None:
            continue
        terms = {j: abs(a[i]) for j, a in enumerate(images) if a.get(i)}
        if not terms:
            continue
        if s <= 0:
            return None
        radii = {j: F(t, 2 << bits[j]) for j, t in terms.items()}
        while sum(radii.values()) > s:
            j = max(radii, key=lambda j: radii[j] / weights[j])
            bits[j] += 1
            radii[j] /= 2
    return bits


def spectral_order(work):
    """Four iterations on (AN)^T(AN). Exact checks are independent of this ranking."""
    z = list(range(1, len(work) + 1))
    for _ in range(4):
        y = {}
        for w, (_, _, a) in zip(z, work, strict=True):
            for i, t in a.items():
                y[i] = y.get(i, 0) + w * t
        z = [sum(t * y[i] for i, t in a.items()) for _, _, a in work]
    return [work[j] for j in sorted(range(len(work)), key=lambda j: abs(z[j]))]


def simultaneous(rows, values, work, x, d):
    slack = []
    for (_, l, u), value in zip(rows, values, strict=True):
        sides = [abs(value - b) for b in (l, u) if b is not None]
        slack.append(min(sides) if sides else None)
    # Zero-slack rows veto only directions actually moving those rows.
    safe = [(v, a) for _, v, a in work if all(slack[i] != 0 for i in a)]
    if not safe:
        return None
    bits = precision_budget([a for _, a in safe], slack, [len(v) for v, _ in safe])
    point = [F(t, d) for t in x]
    changed = 0
    for (v, _), k in zip(safe, bits, strict=True):
        j = next(iter(v))
        delta = (round_grid(point[j], 1 << k) - point[j]) / v[j]
        if (
            delta
            and sum(cost(point[i] + delta * t) - cost(point[i]) for i, t in v.items())
            < 0
        ):
            changed += 1
            for i, t in v.items():
                point[i] += delta * t
    if changed:
        return (*pack(point), changed)
