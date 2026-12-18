"""Seeded continuous LPs with known optima from complementary primal and dual points."""

import csv
from hashlib import sha256
from random import Random


def assignment(n, rng, expanded):
    # Every worker and job gets one match. Optionally route each worker's
    # flow through an extra balance variable. Its lower bound is implied.
    perm = list(range(n))
    rng.shuffle(perm)
    columns = []
    for i in range(n):
        jobs = [perm[i], *rng.sample([j for j in range(n) if j != perm[i]], 6)]
        for job in jobs:
            source = 2 * n + i if expanded else i
            columns.append((int(job == perm[i]), [(source, 1), (n + job, 1)]))
        if expanded:
            columns.append((1, [(i, 1), (2 * n + i, -1)]))
    return "E", n * (3 if expanded else 2), columns


def packing(n, rng):
    # Each activity consumes four different resources. Plant one positive
    # activity per row and choose capacities so every row binds.
    columns = []
    for j in range(3 * n):
        i = j % n
        others = rng.sample([k for k in range(n) if k != i], 3)
        terms = [(i, 16), *((k, rng.randint(1, 4)) for k in others)]
        columns.append((rng.randint(1, 8) if j < n else 0, terms))
    return "L", n, columns


def narrow(n, rng):
    """Signed unit coefficients with overlapping local rows and a planted optimum."""
    columns = []
    for j in range(5 * n // 4):
        anchor = j % n
        terms = [(anchor, 1)]
        for offset in rng.sample(range(1, 24), 7):
            terms.append(((anchor + offset) % n, rng.choice((-1, 1))))
        columns.append((rng.randint(1, 8) if j % 3 == 0 else 0, terms))
    return "L", n, columns


def mixed(n, rng, signed):
    """Doubleton equalities coupled by sparse one-sided rows."""
    pairs = 5 * n // 8
    columns = []
    for i in range(pairs):
        # The unit pair proves both upper bounds. In the signed variant
        # only nonnegativity and the linking constraints restrict the pair.
        for side in range(2):
            a = -1 if signed and side else 1
            terms = [(i, a)]
            for row in rng.sample(range(pairs, n), 3):
                terms.append((row, rng.choice((-2, -1, 1, 2))))
            columns.append((1 - side, terms))
    return "E" * pairs + "L" * (n - pairs), n, columns


def chains(n, rng, cycles):
    """Dominant columns in 16-row chains, optionally closing alternate blocks."""
    columns = []
    for i in range(n):
        terms = [(i, 16)]
        if i % 16 != 15:
            terms.append((i + 1, rng.randint(1, 4)))
        elif cycles and i // 16 % 2:
            terms.append((i - 15, rng.randint(1, 4)))
        columns.append((rng.randint(1, 8), terms))
    return "L", n, columns


def cascade(n, rng):
    """Signed balances linked to a chain of zero-capacity activities."""
    sense, rows, columns = mixed(n - 8, rng, signed=True)
    # z_i <= z_(i+1) and z_8 fixed at zero. The order exposes one
    # more forced zero per forward pass. Couple each to a balance.
    for i in range(9):
        terms = [(rng.randrange(5 * rows // 8), 1)]
        if i:
            terms.append((rows + i - 1, -1))
        if i < 8:
            terms.append((rows + i, 1))
        columns.append((0, terms))
    return sense + "L" * 8, n, columns


def write_lp(path, model, rng, scaled, *, fix_last=False):
    sense, rows, columns = model
    prices = [-rng.randint(1, 16) for _ in range(rows)]
    # Draw the same exponents even in the unscaled variant so the costs
    # and column order agree exactly within a pair.
    exponents = [rng.randint(-8, 8) for _ in range(rows)]
    scales = [2 ** exponent if scaled else 1 for exponent in exponents]
    rhs = [0] * rows
    objective = 0
    lines = [f"NAME          {path.stem}", "ROWS", " N  COST"]
    senses = sense * rows if len(sense) == 1 else sense
    assert len(senses) == rows
    lines.extend(f" {kind}  R{i}" for i, kind in enumerate(senses))
    lines.append("COLUMNS")
    fixed = columns[-1] if fix_last else None
    rng.shuffle(columns)
    for j, (x, terms) in enumerate(columns):
        # c = A^T y + r with r nonnegative and x_j r_j = 0. Scaling
        # constraints changes the certificate to y_i / scale_i.
        cost = sum(a * prices[i] for i, a in terms)
        if x == 0:
            cost += rng.randint(0, 8)
        objective += cost * x
        lines.append(f"    X{j}  COST  {cost}")
        for i, a in terms:
            lines.append(f"    X{j}  R{i}  {a * scales[i]}")
            rhs[i] += a * x
    assert objective == sum(b * y for b, y in zip(rhs, prices, strict=True))
    lines.append("RHS")
    lines.extend(f"    B  R{i}  {b * scales[i]}" for i, b in enumerate(rhs) if b)
    if fixed is not None:
        j = next(j for j, column in enumerate(columns) if column is fixed)
        lines.extend(["BOUNDS", f" FX BND  X{j}  0"])
    lines.append("ENDATA")
    data = ("\n".join(lines) + "\n").encode("ascii")
    path.write_bytes(data)
    return rows, len(columns), sum(len(t) for _, t in columns), objective, sha256(data).hexdigest()


def generate(directory, seed, tier, *, narrow_only=False, narrow_sizes=None,
             mixed_only=False, small_mixed_only=False, cascade_only=False, chains_only=False):
    """Write a temporary suite with the same manifest columns as Netlib."""
    manifest = directory / "cases.tsv"
    with manifest.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["name", "tier", "rows", "cols", "nnz", "objective", "sha256"])
        sizes = (256, 512) if narrow_only else (32, 192, 512)
        families = ("narrow",) if narrow_only else ("assignment", "expanded", "packing")
        if narrow_sizes:
            sizes = narrow_sizes
            families = ("narrow",)
        if mixed_only or small_mixed_only:
            sizes = (128, 192) if small_mixed_only else (512,)
            families = ("unit-pairs", "signed-pairs")
        if chains_only:
            sizes = (128, 256, 512)
            families = ("chain", "blocks")
        if cascade_only:
            sizes = (128, 256, 512)
            families = ("cascade",)
        for level, n in enumerate(sizes[:tier + 1]):
            for family in families:
                for scaled in (False, True):
                    name = f"{family}-{n}" + ("-scaled" if scaled else "")
                    rng = Random(f"{seed}-{family}-{n}")
                    if chains_only:
                        model = chains(n, rng, cycles=family == "blocks")
                    elif cascade_only:
                        model = cascade(n, rng)
                    elif mixed_only or small_mixed_only:
                        model = mixed(n, rng, signed=family == "signed-pairs")
                    elif family == "narrow":
                        model = narrow(n, rng)
                    elif family == "packing":
                        model = packing(n, rng)
                    else:
                        model = assignment(n, rng, family == "expanded")
                    info = write_lp(directory / f"{name}.mps", model, rng, scaled,
                                    fix_last=cascade_only)
                    writer.writerow([name, level, *info])
    return manifest
