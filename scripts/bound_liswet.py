"""Bound a LISWET objective by exact rational arithmetic on exported points.

For min 1/2 ||x||² + cᵀx + b under D x >= 0 with D the second
difference, any y >= 0 gives b - 1/2 ||c - Dᵀy||² as a lower bound.
Repair negative second differences to obtain a feasible upper bound.
"""

import argparse
from fractions import Fraction
from pathlib import Path


def bounds(qps, point):
    lines = qps.read_text().splitlines()

    def section(start, end):
        return [line.split() for line in lines[lines.index(start) + 1:lines.index(end)]]

    rows = section("ROWS", "COLUMNS")
    objective = rows[0][1]
    names = [name for kind, name in rows[1:] if kind == "G"]
    variables = [name for kind, _, name in section("BOUNDS", "QUADOBJ") if kind == "FR"]
    n = len(variables)
    if (rows[0][0] != "N" or len(names) != len(rows) - 1 or len(names) != n - 2
            or len(set(names + variables)) != len(names) + n
            or n != len(section("BOUNDS", "QUADOBJ")) or section("RANGES", "BOUNDS")):
        raise ValueError("expected free variables and second-difference rows")
    for variable, (i, j, value) in zip(variables, section("QUADOBJ", "ENDATA"), strict=True):
        if i != variable or j != variable or Fraction(value) != 1:
            raise ValueError("expected identity Hessian")
    ((_, row, value),) = section("RHS", "RANGES")
    if row != objective:
        raise ValueError("expected only an objective offset")
    offset = -Fraction(value)
    columns = {name: {} for name in variables}
    for name, *pairs in section("COLUMNS", "RHS"):
        for row, value in zip(pairs[::2], pairs[1::2], strict=True):
            columns[name][row] = columns[name].get(row, 0) + Fraction(value)
    costs = []
    for i, name in enumerate(variables):
        costs.append(columns[name].pop(objective, 0))
        expected = {names[i - k]: v for k, v in enumerate([1, -2, 1]) if 0 <= i - k < n - 2}
        if columns[name] != expected:
            raise ValueError("expected second-difference matrix")

    values = []
    for name, line in zip(variables + names, point.read_text().splitlines()[1:], strict=True):
        key, value = line.split()
        if key != name:
            raise ValueError("point order differs from model")
        values.append(Fraction(value))
    x = values[:n]
    y = [0, 0] + [max(0, value) for value in values[n:]] + [0, 0]
    repaired = x[:2]
    for i in range(2, n):
        delta = max(0, x[i] - 2 * x[i - 1] + x[i - 2])
        repaired.append(2 * repaired[-1] - repaired[-2] + delta)
    lower = offset - sum((c - y[i] + 2 * y[i + 1] - y[i + 2]) ** 2
                         for i, c in enumerate(costs)) / 2
    upper = offset + sum(v * (v / 2 + c) for v, c in zip(repaired, costs, strict=True))
    return lower, upper


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qps", type=Path)
    parser.add_argument("point", type=Path)
    args = parser.parse_args()
    lo, hi = bounds(args.qps, args.point)
    # Round outwards to millionths using integer arithmetic.
    print(f"{lo * 10**6 // 1} / 1000000 <= optimum <= {-(-hi * 10**6 // 1)} / 1000000")
