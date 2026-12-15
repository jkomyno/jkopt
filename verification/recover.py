"""Suggest small rational witnesses. Only certificate.verify establishes a result."""

from fractions import Fraction as F
from itertools import combinations
from math import floor, isqrt

from certificate import Leaf, Split, Witness, Word, index


def exact(value):
    if isinstance(value, Word):
        return value.exact()
    if type(value) not in (int, F):
        raise ValueError("expected an exact scalar or word")
    value = F(value)
    if max(value.numerator.bit_length(), value.denominator.bit_length()) > 2048:
        raise ValueError("oversized input to witness search")
    return value


def dot(a, x):
    return sum((c * t for c, t in zip(a, x, strict=True)), F(0))


def solve(matrix, rhs):
    """Solve a possibly rectangular system. Try zero for free coordinates."""
    rows = [list(a) + [b] for a, b in zip(matrix, rhs, strict=True)]
    result = [F(0)] * len(matrix[0])
    pivots = []
    for j in range(len(result)):
        p = len(pivots)
        i = next((i for i in range(p, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[p], rows[i] = rows[i], rows[p]
        rows[p] = [t / rows[p][j] for t in rows[p]]
        for k, row in enumerate(rows):
            if k != p and row[j]:
                rows[k] = [t - row[j] * u for t, u in zip(row, rows[p], strict=True)]
        pivots.append(j)
    if any(r[-1] for r in rows[len(pivots) :]):
        return None
    for i, j in enumerate(pivots):
        result[j] = rows[i][-1]
    return tuple(result)


def factors(hessian):
    """Decompose H/2 without square roots, including zero pivots of PSD matrices."""
    h = hessian
    for i in range(len(h)):
        d = h[i][i]
        if d < 0 or (d == 0 and any(h[i])):
            raise ValueError("indefinite quadratic")
        if d:
            direction = tuple(t / d for t in h[i])
            yield d / 2, direction
            h = [
                [t - d * direction[k] * direction[j] for j, t in enumerate(row)]
                for k, row in enumerate(h)
            ]


def cone_support(block, x):
    """Return a valid supporting halfspace and the Lorentz vector giving it."""
    if len(block) < 2:
        raise ValueError("invalid Lorentz dimension")
    entries = tuple((tuple(map(exact, a)), exact(b)) for a, b in block)
    t, *v = (dot(a, x) + b for a, b in entries)
    square = dot(v, v)
    if t < 0 or t * t < square:
        raise ValueError("infeasible cone point")

    # For irrational norms round the dual head outward. An inward
    # approximation could invalidate the lower bound. Keep rational
    # roots exact, including fractions with non-dyadic denominators.
    numerator, denominator = square.as_integer_ratio()
    scaled = numerator * denominator
    root = isqrt(scaled)
    if root * root == scaled:
        head = F(root, denominator)
    else:
        head = F(isqrt(scaled << 160) + 1, denominator << 80)
    dual = (head or F(1), *(-z for z in v))
    columns = zip(*(a for a, _ in entries), strict=True)
    row = tuple(-dot(dual, col) for col in columns)
    bound = dot(dual, (b for _, b in entries))
    return (row, bound), dual


def recover(problem, point, epsilon=0, *, budget=4096):
    """Search active sets and integer splits under one shared linear system budget.

    Return a proposal for the original point, preserving every input word.
    A search failure says nothing about the validity of the answer.
    """
    return _search(problem, point, epsilon, budget, reconstruct=False)


def reconstruct(problem, hint, *, budget=4096):
    """Suggest a rational optimum near a continuous answer, which may be infeasible.

    Use emit_nearby to check both the new optimum and its distance from the
    original output. This never establishes feasibility of the hint.
    """
    if problem.integers or problem.cones:
        raise ValueError("reconstruction requires an LP or convex QP")
    return _search(problem, hint, 0, budget, reconstruct=True)


def _search(problem, point, epsilon, budget, *, reconstruct):
    n = len(problem.linear)
    if (
        not 1 <= n <= 8
        or len(point) != n
        or len(problem.rows) + len(problem.cones) > 32
        or sum(map(len, problem.cones)) > 64
        or len(problem.quadratic) > 64
        or len(problem.integers) > n
    ):
        raise ValueError("unsupported search dimensions")
    if problem.integers and (problem.cones or problem.quadratic):
        raise ValueError("integer witness search requires linear rows and costs")
    if type(budget) is not int or not 1 <= budget <= 4096:
        raise ValueError("invalid search budget")
    c = tuple(map(exact, problem.linear))
    x = tuple(map(exact, point))
    offset, eps = exact(problem.offset), exact(epsilon)
    rows = tuple((tuple(map(exact, a)), exact(b)) for a, b in problem.rows)
    if eps < 0 or (not reconstruct and any(dot(a, x) > b for a, b in rows)):
        raise ValueError("negative tolerance or infeasible point")
    for j in problem.integers:
        if x[index(j, n)].denominator != 1:
            raise ValueError("fractional integer candidate")
    h = [[F(0)] * n for _ in c]
    for i, j, weight in problem.quadratic:
        h[index(i, n)][index(j, n)] += exact(weight)
        h[j][i] += exact(weight)
    decomposition = tuple(factors(h))

    def cost(y):
        return offset + dot(c, y) + sum(w * dot(r, y) ** 2 for w, r in decomposition)

    def systems(order, start, stop):
        nonlocal budget
        for size in range(start, min(stop, len(order)) + 1):
            for indices in combinations(order, size):
                if not budget:
                    raise ValueError("witness search budget exhausted")
                budget -= 1
                yield indices

    def relaxation(constraints):
        # Try likely active rows first. Exact signs and feasibility decide acceptance.
        order = sorted(
            range(len(constraints)),
            key=lambda i: abs(constraints[i][1] - dot(constraints[i][0], x)),
        )
        for active in systems(order, 0, n):
            a = [constraints[i][0] for i in active]
            b = [constraints[i][1] for i in active]
            matrix = [row + [v[j] for v in a] for j, row in enumerate(h)]
            matrix.extend(list(v) + [F(0)] * len(a) for v in a)
            solution = solve(matrix, [-t for t in c] + b)
            if solution is None or any(t < 0 for t in solution[n:]):
                continue
            y = solution[:n]
            if all(dot(v, y) <= bound for v, bound in constraints):
                return y, tuple(zip(active, solution[n:], strict=True))
        return None

    def contradiction(constraints):
        # Solve sum(price * a) = 0 and sum(price * b) = -1 independently.
        for ids in systems(range(len(constraints)), 1, n + 1):
            cols = [(*constraints[i][0], constraints[i][1]) for i in ids]
            prices = solve(list(zip(*cols, strict=True)), [F(0)] * n + [F(-1)])
            if prices is not None and all(t >= 0 for t in prices):
                return Leaf(tuple(zip(ids, prices, strict=True)), contradiction=True)
        raise ValueError("no bound or contradiction found")

    lower = cost(x) - eps

    def branch(constraints):
        result = relaxation(constraints)
        if result is None:
            return contradiction(constraints)
        y, prices = result
        margin = cost(y) - lower
        if margin >= 0:
            return Leaf(prices, margin=margin)
        if len(constraints) - len(rows) >= 16:
            raise ValueError("integer proof depth exhausted")
        for j in problem.integers:
            if y[j].denominator != 1:
                k = floor(y[j])
                unit = tuple(F(int(i == j)) for i in range(n))
                left = branch((*constraints, (unit, F(k))))
                right = branch((*constraints, (tuple(-u for u in unit), F(-k - 1))))
                return Split(j, k, left, right)
        raise ValueError("found a cheaper integer point")

    if problem.integers:
        return Witness(point, lower, epsilon, tree=branch(rows))
    supports = [cone_support(block, x) for block in problem.cones]
    result = relaxation(rows + tuple(row for row, _ in supports))
    if result is None:
        raise ValueError("no supporting prices found")
    y, prices = result
    if reconstruct:
        point = y
    elif cost(y) < lower:
        raise ValueError("gap exceeds tolerance")
    squares = tuple((w, r, -dot(r, y)) for w, r in decomposition)
    multipliers = dict(prices)
    duals = tuple(
        tuple(multipliers.get(i, 0) * z for z in vector)
        for i, (_, vector) in enumerate(supports, start=len(rows))
    )
    linear_prices = tuple((i, price) for i, price in prices if i < len(rows))
    return Witness(point, cost(y), epsilon, linear_prices, squares, duals)
