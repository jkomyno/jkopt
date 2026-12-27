# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Enclose plate optima using rational residuals and a checked right inverse.

Run with a release cblib harness built with the direct feature. The floating
solver and sparse LU only suggest witnesses. See benchmarks/plates.md.
"""

import argparse
import csv
import gzip
import math
import sys
import tempfile
from fractions import Fraction
from heapq import heappop, heappush
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import splu

import cbf
import compare_cblib as cb


def require(condition, message):
    if not condition:
        raise ValueError(message)


def zero_load(raw, x, y):
    """Prove attainment and a matching bound using the original CBF rows."""
    require(raw.var_cones == [("F", raw.n)] and len(raw.c) == 1 and not raw.c0,
            "expected one load and free variables")
    target, cost = raw.c[0]
    require(cost and x[target] == 0, "missing zero-load witness")
    require(raw.con_cones[0][0] == "L=", "missing balance equations")
    m = raw.con_cones[0][1]
    require(all(i >= m for i, _ in raw.b), "inhomogeneous balance")
    # Use the solver prices only to guess ratios. Derive their exact
    # adjustment from two column sums, independently of solver scaling.
    peak = max(abs(v) for v in y[:m])
    step = min(abs(v) for v in y[:m] if abs(v) > peak / 4096)
    weights = [round(v / step) for v in y[:m]]
    largest = max(map(abs, weights))
    first = [Fraction()] * raw.n
    second = first.copy()
    point = list(map(Fraction, x))
    activity = [Fraction()] * raw.m
    for i, b in raw.b:
        activity[i] += Fraction(b)
    for i, j, a in raw.a:
        value = Fraction(a)
        activity[i] += value * point[j]
        if i < m:
            w = weights[i]
            first[j] += value * w
            if abs(w) == largest:
                second[j] += value * w
    for kind, block in cb.blocks(raw.con_cones):
        values = activity[block]
        if kind == "L=":
            require(not any(values), "infeasible equality")
        else:
            head, *tail = values
            require(kind == "Q" and head >= 0 and head**2 >= sum(t*t for t in tail),
                    "infeasible cone")
    pivot = next(j for j, v in enumerate(second) if j != target and v)
    ratio = first[pivot] / second[pivot]
    product = [a - ratio*b for a, b in zip(first, second)]
    load = product.pop(target)
    require(load and not any(product), "combination does not isolate the load")
    return Fraction(), Fraction()


def balance(raw):
    """Check the reduction to Bx + at = 0 with independent 3D unit balls."""
    k = len(raw.con_cones) - 2
    m = raw.con_cones[0][1]
    n = 3 * k
    require(raw.sense == "MIN" and raw.c == [(n, 1)] and raw.c0 == 0, "unexpected objective")
    require(raw.n == n + k + 1 and raw.var_cones == [("F", raw.n)], "unexpected variables")
    require(raw.con_cones == [("L=", m)] + [("Q", 4)] * k + [("L=", k)], "unexpected rows")
    require(sorted(raw.b) == [(m + 4*k + i, -1) for i in range(k)], "unexpected offsets")
    identity = set()
    for i in range(k):
        head = n + 1 + i
        identity.add((m + 4*k + i, head, 1))
        for j, column in enumerate((head, 3*i, 3*i+1, 3*i+2)):
            identity.add((m + 4*i + j, column, 1))
    entries = {}
    for i, j, value in raw.a:
        if i >= m:
            identity.remove((i, j, value))
        else:
            require(0 <= i and 0 <= j <= n and (i, j) not in entries, "unexpected balance entry")
            entries[i, j] = Fraction(value)
    require(not identity, "incomplete cone or head")
    return entries


def inverse_bound(b, entries):
    """Prove ||P (BP)^(-1)||_infinity <= p / (1 - e), with e >= ||I - BP||."""
    m, n = b.shape
    # Round both factors to a common grid. P is ours to choose. Bound
    # the rounding error in B against every exact coefficient supplied.
    grid = 1 << 26
    a = b.copy()
    a.data = np.rint(b.data * grid).astype(np.int64)
    for i in range(m):
        for j in range(a.indptr[i], a.indptr[i+1]):
            for matrix in entries:
                error = matrix[i, int(a.indices[j])] * grid - int(a.data[j])
                require(abs(error) <= 1, "coefficient outside grid enclosure")
    require(all(sum(j < n for _, j in matrix) == a.nnz for matrix in entries),
            "missing coefficient")
    width = int(max(np.diff(a.indptr)))
    largest = max(abs(int(v)) for v in a.data)
    factor = splu((b @ b.T).tocsc())
    peak = defect = 0
    # Stream columns of P = B^T (B B^T)^(-1) so the full dense
    # right inverse never has to fit in memory.
    for start in range(0, m, 64):
        size = min(64, m - start)
        rhs = np.zeros((m, size))
        diagonal = (np.arange(start, start + size), np.arange(size))
        rhs[diagonal] = 1.
        trial = np.rint((b.T @ factor.solve(rhs)) * grid)
        require(np.max(np.abs(trial)) < 2**40, "invalid inverse entry")
        p = trial.astype(np.int64)
        peak = max(peak, int(np.max(np.abs(p))))
        require(width * largest * peak + grid**2 < 2**63, "integer product may overflow")
        residual = a @ p
        require(residual.dtype == np.int64, "integer multiplication required")
        residual[diagonal] -= grid**2
        defect = max(defect, int(np.max(np.abs(residual))))
    norm = Fraction(m * peak, grid)
    error = Fraction(m * defect, grid**2) + width * norm / grid
    require(error < 1, "no contraction")
    return norm / (1 - error)


def mixed_inverse(entries, width):
    """Check that the third coordinates contain an invertible difference stencil."""
    height = 2 * width
    count = 0
    for i in range(height * width):
        r, c = divmod(i, width)
        j = 3 * ((width + 1) * r + c) + 2
        q = entries[i, j]
        require(abs(q) >= Fraction(1, 8), "small diagonal in mixed difference")
        for dr in (0, 2):
            for dc in (0, 2):
                if r + dr < height and c + dc < width:
                    col = j + 3 * (dr * (width + 1) + dc)
                    require(entries[i, col] == (q if dr == dc else -q),
                            "unexpected mixed difference")
                    count += 1
    require(sum(j % 3 == 2 for _, j in entries) == count, "extra mixed difference entry")
    # Divide each equation by q and sum over the suffix in each dimension,
    # stepping by two. All interior differences cancel, including at the edges.
    return Fraction(8 * ((width + 1) // 2) * ((height + 1) // 2))


def project(matrix, load, trial):
    """Solve 2 Mx + load = 0 over the rationals, fixing nonpivots near trial."""
    # Improve the free coordinates before rounding. Neither this step nor
    # elimination is trusted by the integer replay below.
    gram = matrix @ matrix.T + 1e-10 * eye(len(load))
    factor = splu(gram.tocsc())
    trial = trial.copy()
    for _ in range(2):
        trial -= matrix.T @ factor.solve(matrix @ trial + np.array(load) * 0.5)

    del gram, factor
    # Eliminate a shortest row and prefer columns touching few other rows.
    # GCD reduction limits coefficient growth without introducing fractions.
    matrix = matrix.tocsr()
    rows = []
    cols = [set() for _ in trial]
    queue = []
    steps = []
    for i, rhs in enumerate(load):
        lo, hi = matrix.indptr[i:i+2]
        row = {int(j): int(2 * v) for j, v in zip(matrix.indices[lo:hi], matrix.data[lo:hi]) if v}
        rows.append(row)
        for j in row:
            cols[j].add(i)
        if row:
            heappush(queue, (len(row), i))
        else:
            require(not rhs, "inconsistent empty row")
    while queue:
        size, i = heappop(queue)
        row = rows[i]
        if len(row) != size:
            continue
        j = min(row, key=lambda j: (len(cols[j]), abs(row[j]), j))
        steps.append((j, row, load[i]))
        for k in row:
            cols[k].remove(i)
        for t in list(cols[j]):
            other = rows[t]
            c, a = other[j], row[j]
            load[t] = a * load[t] - c * load[i]
            for k in other:
                other[k] *= a
            for k, v in row.items():
                if k not in other:
                    cols[k].add(t)
                    other[k] = 0
                other[k] -= v * c
                if not other[k]:
                    del other[k]
                    cols[k].remove(t)
            if other:
                g = math.gcd(load[t], *other.values())
                if g > 1:
                    load[t] //= g
                    for k in other:
                        other[k] //= g
                heappush(queue, (len(other), t))
            else:
                require(not load[t], "inconsistent dependent row")
        rows[i] = {}
    point = list(map(Fraction, trial))
    for j, row, rhs in reversed(steps):
        pivot = row.pop(j)
        point[j] = -(Fraction(rhs) + sum(v * point[k] for k, v in row.items())) / pivot
    return point


def linked_disks(raw, model, x, y):
    """Certify min -t with Bp + at = 0 and disks ((X-Y)/2, Z) per triple."""
    k = len(raw.con_cones) - 2
    m = raw.con_cones[0][1] - k
    n = 3 * k
    require(raw.sense == "MIN" and raw.c == [(n, -1)] and not raw.c0, "unexpected objective")
    require(raw.n == n + 2*k + 1 and raw.var_cones == [("F", raw.n)], "unexpected variables")
    require(raw.con_cones == [("L=", m+k)] + [("Q", 3)] * k + [("L=", k)], "unexpected cones")
    require(sorted(raw.b) == [(m + 4*k + i, -1) for i in range(k)], "unexpected offsets")
    identity = set()
    for i in range(k):
        tail = n + 1 + i
        head = tail + k
        identity.update(((m+i, 3*i, 0.5), (m+i, 3*i+1, -0.5), (m+i, tail, -1),
                         (m+4*k+i, head, 1)))
        for j, column in enumerate((head, tail, 3*i+2)):
            identity.add((m+k+3*i+j, column, 1))
    for i, j, v in raw.a:
        if i >= m:
            identity.remove((i, j, v))
        else:
            require(0 <= i and 0 <= j <= n and v in (-1, -0.5, 0.5, 1), "unexpected balance")
    require(not identity, "incomplete disk or link")
    require(x[n] > 0, "need positive trial load")

    b = model.a[:m, :n]
    load = model.a[:m, n].toarray().ravel()
    primal, sx = integers(project(b, [int(2*v) for v in load], x[:n] / x[n]))
    dual, _ = integers(project((b[:, ::3] + b[:, 1::3]).T, [0] * k, y[:m]))
    # Replay every original balance with integer arithmetic at twice scale.
    residual = [0] * m
    prices = [0] * (n + 1)
    primal.append(sx)
    for i, j, v in raw.a:
        if i < m:
            a = int(2 * v)
            residual[i] += a * primal[j]
            prices[j] += a * dual[i]
    require(not any(residual), "unbalanced primal")
    require(prices[n] < 0, "invalid multiplier orientation")
    radius = support = 0
    for j in range(0, n, 3):
        a, b, c = primal[j:j+3]
        radius = max(radius, norm_ceiling((a-b, 2*c)))
        u, v, w = prices[j:j+3]
        require(u + v == 0, "unbounded common mode")
        support += norm_ceiling((u-v, w))
    # Scale the primal to the largest disk. On the dual side, u = -v
    # eliminates the free X+Y component so only the disk support remains.
    require(radius > 0, "zero disk radius")
    lower = Fraction(support, prices[n])
    upper = Fraction(-2*sx, radius)
    require(lower <= upper, "inconsistent disk bounds")
    return lower, upper


def norm_ceiling(triple):
    square = sum(v*v for v in triple)
    return math.isqrt(square - 1) + 1 if square else 0


def integers(values):
    scale = math.lcm(*(v.denominator for v in values))
    return [v.numerator * (scale // v.denominator) for v in values], scale


def enclose(matrix, inverse, x, y):
    """Return rigorous lower and upper bounds from arbitrary candidate vectors."""
    n = len(x) - 1
    primal, sx = integers(list(map(Fraction, x)))
    dual, _ = integers(list(map(Fraction, y)))
    coefficients, sa = integers(matrix.values())
    residual = [0] * len(y)
    prices = [0] * (n + 1)
    for (i, j), a in zip(matrix, coefficients):
        residual[i] += a * primal[j]
        prices[j] += a * dual[i]

    # Normalize the balance multiplier so that a^T y = 1. Each ball
    # contributes at most the Euclidean norm of its three prices.
    require(prices[n] > 0, "load multiplier has the wrong sign")
    support = sum(norm_ceiling(prices[j:j+3]) for j in range(0, n, 3))
    lower = Fraction(-support, prices[n])

    # An exact correction confined to the tails exists. Its 2-norm on
    # each triple is at most twice its infinity norm. Scale the corrected
    # tails and load together until all ball constraints hold.
    radius = max(norm_ceiling(primal[j:j+3]) for j in range(0, n, 3))
    correction = inverse * max(map(abs, residual)) / sa
    require(primal[n] <= 0, "positive trial objective")
    upper = Fraction(primal[n], max(sx, radius + 2 * correction))
    require(lower <= upper, "inconsistent bounds")
    return lower, upper


def outward(bound, upper):
    scale = 10**12
    value = math.ceil(bound * scale) if upper else math.floor(bound * scale)
    return f"{'-' if value < 0 else ''}{abs(value) // scale}.{abs(value) % scale:012d}"


CONTROL_PANELS = {
    "small": (("nql30", "nql60", "nql90", "qssp30", "qssp60"), 2.),
    "large": (("qssp90", "qssp180"), 10.),
    "linked": (("nql180",), 35.),
    "partial": (("nql180", "qssp180"), 0.5),
}


def controls(binaries, writer, *, panel="small"):
    """Distinguish changes of units from perturbations of the plate coefficients."""
    names, seconds = CONTROL_PANELS[panel]
    options = SimpleNamespace(method="auto", precision="f64", device="cpu",
                              tolerance=1e-8, time_limit=seconds)
    writer.writerow(["solver", "model", "change", *cb.Score._fields])
    with (cb.ROOT / "benchmarks/cblib.tsv").open() as source:
        cases = csv.DictReader((s for s in source if not s.startswith("#")), delimiter="\t")
        for case in cases:
            name = case["name"]
            if name not in names:
                continue
            original = cb.load(case)
            for change in ("scale_8", "scale_20", "round_to_half", "radius_0.25", "radius_3"):
                if change.startswith("radius_"):
                    if name in ("nql60", "nql90"):
                        continue
                    radius = float(change.split("_")[1])
                    variant = original._replace(b=original.b * radius)
                elif change == "round_to_half":
                    if name not in ("nql30", "nql60", "nql90"):
                        continue
                    a = original.a.copy()
                    a.data = np.rint(2 * a.data) / 2
                    require(np.max(abs(a.data - original.a.data)) < 1e-11, "not a small perturbation")
                    variant = original._replace(a=a)
                else:
                    if name == "nql90":
                        continue
                    exponent = int(change.split("_")[1])
                    rng = np.random.default_rng(42)
                    scale = np.exp2(rng.integers(-exponent, exponent + 1, original.b.size))
                    for kind, block in cb.blocks(original.con_cones):
                        if kind == "Q":
                            scale[block] = scale[block.start]
                    variant = original._replace(a=original.a.multiply(scale[:, None]).tocsr(),
                                                b=original.b * scale)
                for label, binary in zip(("before", "after"), binaries):
                    with tempfile.TemporaryDirectory() as folder:
                        result = cb.run_jkopt(binary.resolve(), variant, options, Path(folder))
                    if change.startswith("radius_"):
                        # Test the changed model first. Scaling the offsets by r
                        # multiplies every primal coordinate by r, leaving the
                        # dual unchanged. Apply the archive only after undoing it.
                        status, ok, seconds, x, y = result
                        passed = cb.score(variant, {"objective": ""}, result, options).kkt_pass
                        if x is not None:
                            x = x / radius
                        row = cb.score(original, case, (status, ok, seconds, x, y), options)
                        row = row._replace(kkt_pass=row.kkt_pass and passed, verified=row.verified and passed)
                    elif change == "round_to_half":
                        # The coefficient change invalidates both references.
                        row = cb.score(variant, {"objective": ""}, result, options)
                    else:
                        status, ok, seconds, x, y = result
                        if y is not None:
                            y = y * scale
                        row = cb.score(original, case, (status, ok, seconds, x, y), options)
                    writer.writerow([label, name, change, *row])
                    sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    group = parser.add_mutually_exclusive_group()
    for panel, (names, seconds) in CONTROL_PANELS.items():
        flag = "--controls" if panel == "small" else f"--{panel}-controls"
        group.add_argument(flag, dest=panel, type=Path, metavar="BEFORE",
                           help=f"compare transformed inputs for {', '.join(names)} at {seconds:g} s")
    args = parser.parse_args()
    options = SimpleNamespace(method="auto", precision="f64", device="cpu",
                              tolerance=1e-9, time_limit=35.)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    for panel in CONTROL_PANELS:
        if before := getattr(args, panel):
            controls((before, args.binary), writer, panel=panel)
            return
    writer.writerow(["model", "sha256", "coefficients", "lower", "upper", "archive", "archive_excluded"])
    with (cb.ROOT / "benchmarks/cblib.tsv").open() as source:
        cases = csv.DictReader((s for s in source if not s.startswith("#")), delimiter="\t")
        for case in cases:
            name = case["name"]
            if name not in ("qssp30", "qssp60", "qssp90", "qssp180", "nql30", "nql60", "nql90", "nql180"):
                continue
            model = cb.load(case)
            with gzip.open(cb.CACHE / f"{name}.cbf.gz", "rt") as source_file:
                text = source_file.read()
            inputs = [cbf.read(text, number=kind) for kind in (float, Fraction)]
            with tempfile.TemporaryDirectory() as folder:
                _, ok, _, x, y = cb.run_jkopt(args.binary.resolve(), model, options, Path(folder))
            require(ok, "missing candidate")
            if name == "nql180":
                require(inputs[0] == inputs[1], "decimal and binary coefficients differ")
                bounds = [linked_disks(inputs[0], model, x, y)] * 2
            elif name.startswith("nql"):
                bounds = [zero_load(raw, x, y) for raw in inputs]
            else:
                m, n = model.con_cones[0][1], 3 * (len(model.con_cones) - 2)
                if name == "qssp180":
                    require(m == 2 * 180**2 and n == 3 * 181 * 361, "unexpected grid")
                    bounds = []
                    for raw in inputs:
                        matrix = balance(raw)
                        bounds.append(enclose(matrix, mixed_inverse(matrix, 180), x[:n+1], y[:m]))
                        del matrix
                else:
                    matrices = [balance(raw) for raw in inputs]
                    inverse = inverse_bound(model.a[:m, :n], matrices)
                    bounds = [enclose(matrix, inverse, x[:n+1], y[:m]) for matrix in matrices]
            del inputs
            for label, (lower, upper) in zip(("binary64", "decimal"), bounds):
                archive = Fraction(case["objective"])
                writer.writerow([name, case["sha256"], label, outward(lower, False), outward(upper, True),
                                 case["objective"], not lower <= archive <= upper])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
