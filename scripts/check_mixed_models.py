# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check mixed models against exact planar optima or numerical HiGHS references."""

import itertools
import random
from fractions import Fraction
from typing import NamedTuple

from compare_known_milp import highs_objective, panel_options, run_panel


class Model(NamedTuple):
    boxes: list[tuple[int, int] | None]
    costs: list[int]
    # Integer columns come first. RHS values are stored in quarters.
    rows: list[tuple[list[int], int]]
    integers: int


def diverse(seed):
    """Mix domains and row widths, varying connectivity independently of size."""
    rng = random.Random(seed)
    integers = rng.randint(8, 24)
    continuous = rng.choice([0, rng.randint(1, 6), rng.randint(7, 24)])
    n = integers + continuous
    binary = rng.random()
    signed = rng.random()
    boxes = []
    for j in range(n):
        if j < integers and rng.random() < binary:
            boxes.append((0, 1))
            continue
        width = rng.randint(2, 5 if j < integers else 12)
        low = -rng.randint(0, width + 1) if rng.random() < signed else 0
        boxes.append((low, low + width))
    planted = [
        4 * rng.randint(lo, hi) if j < integers else rng.randint(4 * lo, 4 * hi)
        for j, (lo, hi) in enumerate(boxes)
    ]
    blocks = rng.choice([1, 1, 1, 2, 3, 4])
    labels = [i % blocks for i in range(n)]
    rng.shuffle(labels)
    crossing = rng.choice([0, 0.05, 0.15, 0.4])
    density = rng.uniform(0.1, 0.95)
    equal = rng.uniform(0, 0.16)
    limit = rng.choice([1, 3, 10, 40])
    costs = [rng.randint(-7, 7) for _ in boxes]
    costs[rng.randrange(n)] = rng.choice([-1, 1])
    rows = []
    for i in range(rng.randint(n // 2, 2 * n)):
        origin = i % n
        candidates = [
            j for j in range(n)
            if j != origin and (labels[j] == labels[origin] or rng.random() < crossing)
        ]
        width = round(rng.random() * density * len(candidates))
        cols = rng.sample(candidates, min(len(candidates), max(1, width)))
        row = [0] * n
        for j in [origin, *cols]:
            row[j] = rng.choice([-1, 1]) * rng.randint(1, limit)
        rhs = sum(a * x for a, x in zip(row, planted, strict=True))
        if rng.random() < equal:
            rows.append((row, rhs))
            rows.append(([-a for a in row], -rhs))
        else:
            slack = rng.choice([0, 0, 1, 2, 4, 8, 4 * limit, 8 * limit])
            rows.append((row, rhs + slack))
    return Model(boxes, costs, rows, integers)


def generate(seed, suite):
    if suite == "diverse":
        return diverse(seed)
    rng = random.Random(seed)
    n = rng.randint(2, 6)
    boxes = []
    for _ in range(n):
        low = rng.randint(-3, 1)
        boxes.append((low, low + rng.randint(1, 2)))
    boxes.extend([(-3, 3), (-3, 3)])
    # Every relaxation is nonempty and bounded. Its optimum is unknown.
    witness = [4 * rng.randint(lo, hi) for lo, hi in boxes[:n]]
    witness.extend(rng.randint(-12, 12) for _ in range(2))
    if suite == "fractional":
        # Plant a feasible LP point without guaranteeing any feasible
        # integer slice. The oracle below decides which slices survive.
        for j, (lo, hi) in enumerate(boxes[:n]):
            witness[j] = rng.randrange(lo * 4 + 1, hi * 4)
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
    return Model(boxes, costs, rows, n)


def optimum(model, *, allow_empty=False):
    """Enumerate all integer assignments, intersect pairs of supporting lines exactly."""
    boxes, costs, rows, integers = model
    if len(boxes) - integers != 2 or None in boxes:
        raise ValueError("the planar reference needs a bounded box and two continuous columns")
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
    if best is None and not allow_empty:
        raise ValueError("lost planted point")
    return best


def mps(model, order="original"):
    boxes, costs, rows, integers = model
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
        if boxes[j] is None:
            lines.append(f" FR b x{j}")
            continue
        low, high = boxes[j]
        lo, hi = ("LI", "UI") if j < integers else ("LO", "UP")
        lines.extend([f" {lo} b x{j} {low}", f" {hi} b x{j} {high}"])
    return "\n".join([*lines, "ENDATA", ""])


def rebase(model, seed):
    """Apply invertible integer shears, moving the original bounds into rows."""
    rng = random.Random(seed ^ 0x7C22A)
    boxes, costs, rows, integers = model
    n = len(boxes)
    costs = costs.copy()
    rows = [(a.copy(), rhs) for a, rhs in rows]
    for i, (low, high) in enumerate(boxes):
        row = [0] * n
        row[i] = 1
        rows.append((row, 4 * high))
        rows.append(([-v for v in row], -4 * low))

    # Substitute x_j = z_j + a z_k. The inverse z_j = x_j - a x_k
    # maps every original integer assignment back to integers. A real
    # coordinate can also pick up an integer or another real coordinate.
    domain = boxes.copy()
    for j in [*range(n), *(rng.randrange(n) for _ in range(n // 2))]:
        size = integers if j < integers else n
        k = rng.randrange(size - 1)
        k += k >= j
        a = rng.choice([-2, -1, 1, 2])
        costs[k] += a * costs[j]
        for row, _ in rows:
            row[k] += a * row[j]
        low, high = domain[j]
        left, right = sorted(a * x for x in domain[k])
        domain[j] = (low - right, high - left)

    # Real bounds are already enforced by the transformed rows.
    domain[integers:] = [None] * (n - integers)
    for _ in range(rng.randrange(4)):
        (a, r), (b, s) = rng.sample(rows, 2)
        c = [u + v for u, v in zip(a, b, strict=True)]
        if any(c):
            rows.append((c, r + s))
    return Model(domain, costs, rows, integers)


def cases(suite, seed, count):
    original = "fractional" if suite == "rebased" else suite
    for key in range(seed, seed + count):
        model = generate(key, original)
        reference = (
            highs_objective(mps(model))
            if suite == "diverse"
            else optimum(model, allow_empty=original == "fractional")
        )
        if suite == "rebased":
            model = rebase(model, key)
        yield key, model, reference


if __name__ == "__main__":
    suites = ["independent", "mixed", "fractional", "diverse", "rebased"]
    opts = panel_options(__doc__, suites, 72091)
    numerical = opts.suite == "diverse"

    run_panel(
        opts,
        cases,
        mps,
        lambda p: {
            "rows": len(p.rows),
            "integers": p.integers,
            "continuous": len(p.boxes) - p.integers,
        },
        reference_field="highs" if numerical else "exact",
        counters=True,
    )
