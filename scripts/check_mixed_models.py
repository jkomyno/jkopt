# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check mixed models against exact optima from integer slices and planar vertices."""

import itertools
import random
from fractions import Fraction
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel


class Model(NamedTuple):
    boxes: list[tuple[int, int]]
    costs: list[int]
    # The last two columns are continuous. RHS values are stored in quarters.
    rows: list[tuple[list[int], int]]


def generate(seed, suite):
    rng = random.Random(seed)
    n = rng.randint(2, 6)
    boxes = []
    for _ in range(n):
        low = rng.randint(-3, 1)
        boxes.append((low, low + rng.randint(1, 2)))
    boxes.extend([(-3, 3), (-3, 3)])
    # A witness guarantees a bounded nonempty polytope, with unknown optimum.
    witness = [4 * rng.randint(lo, hi) for lo, hi in boxes[:n]]
    witness.extend(rng.randint(-12, 12) for _ in range(2))
    density = rng.uniform(0.2, 1)
    # Share a random subset of signed columns. The independent boxes can
    # differ even when the objective and all their row coefficients match.
    sources = []
    share = rng.choice([0, 0, 0.25, 0.75])
    if suite == "independent":
        share = 0
    for j in range(n):
        if j and rng.random() < share:
            sources.append((rng.randrange(j), rng.choice([-1, 1])))
        else:
            sources.append((j, 1))

    def coefficients():
        values = [rng.randint(-5, 5) if rng.random() < density else 0 for _ in boxes]
        for j, (source, sign) in enumerate(sources):
            values[j] = sign * values[source]
        return values

    costs = coefficients()
    costs[-1] = rng.choice([-3, -1, 1, 3])
    rows = []
    for _ in range(rng.randint(2, 11)):
        row = coefficients()
        if not any(row):
            row[rng.randrange(n, n + 2)] = 1
        rhs = sum(a * x for a, x in zip(row, witness))
        rows.append((row, rhs + rng.choice([0, 0, 1, 3, 6, 12, 28])))
        if rng.randrange(8) == 0:
            rows.append(([-a for a in row], -rhs))
    return Model(boxes, costs, rows)


def optimum(model):
    """Enumerate all integer assignments, intersect pairs of supporting lines exactly."""
    boxes, costs, rows = model
    (lx, ux), (ly, uy) = boxes[-2:]
    sides = [(1, 0, 4 * ux), (-1, 0, -4 * lx), (0, 1, 4 * uy), (0, -1, -4 * ly)]
    best = None
    for assignment in itertools.product(*(range(lo, hi + 1) for lo, hi in boxes[:-2])):
        def fixed(coefficients):
            return sum(c * x for c, x in zip(coefficients[:-2], assignment, strict=True))

        lines = sides.copy()
        for row, rhs in rows:
            residual = rhs - 4 * fixed(row)
            a, b = row[-2:]
            if a or b:
                lines.append((a, b, residual))
            elif residual < 0:
                break
        else:
            cost = fixed(costs)
            for (a, b, r), (c, d, s) in itertools.combinations(lines, 2):
                det = a * d - b * c
                if det == 0:
                    continue
                # Cramer numerators for four times the continuous point.
                x, y = r * d - b * s, a * s - r * c
                if det < 0:
                    det, x, y = -det, -x, -y
                numerator = 4 * det * cost + x * costs[-2] + y * costs[-1]
                denominator = 4 * det
                if (
                    best is not None
                    and numerator * best.denominator >= best.numerator * denominator
                ):
                    continue
                if all(u * x + v * y <= t * det for u, v, t in lines):
                    best = Fraction(numerator, denominator)
    if best is None:
        raise ValueError("lost planted point")
    return best


def mps(model, order="original"):
    boxes, costs, rows = model
    columns = list(range(len(boxes)))
    indices = list(range(len(rows)))
    scales = [1] * len(rows)
    if order == "reverse":
        columns.reverse()
        indices.reverse()
    elif order != "original":
        rng = random.Random(order)
        rng.shuffle(columns)
        rng.shuffle(indices)
        scales = [rng.choice([-1, 1]) * 2.0 ** rng.randint(-7, 7) for _ in rows]
    lines = ["NAME mixed", "ROWS", " N obj"]
    for i in indices:
        kind = "L" if scales[i] > 0 else "G"
        lines.append(f" {kind} r{i}")
    lines.append("COLUMNS")
    for j in columns:
        lines.append(f" x{j} obj {costs[j]}")
        for i in indices:
            if value := rows[i][0][j]:
                lines.append(f" x{j} r{i} {value * scales[i]}")
    lines.append("RHS")
    for i in indices:
        lines.append(f" b r{i} {rows[i][1] * scales[i] / 4}")
    lines.append("BOUNDS")
    for j in columns:
        low, high = boxes[j]
        lo, hi = ("LI", "UI") if j < len(boxes) - 2 else ("LO", "UP")
        lines.extend([f" {lo} b x{j} {low}", f" {hi} b x{j} {high}"])
    return "\n".join([*lines, "ENDATA", ""])


if __name__ == "__main__":
    run_panel(
        panel_options(__doc__, ["independent", "mixed"], 72091),
        seeded_panel(generate, optimum),
        mps,
        lambda p: {"rows": len(p.rows), "integers": len(p.boxes) - 2},
        counters=True,
    )
