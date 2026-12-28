# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Compare two cblib harnesses on affine SOCPs with known supporting prices."""

import argparse
import math
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from compare_cblib import Model, check, run_jkopt
from scipy import sparse

EXPONENTS = (0, 6, 12, 24, 48, 60)
LINKS = ("fixed", "chain", "reverse-chain")
DEFINITIONS = ("definitions", "permuted-definitions")
COPY_ORDERS = ("forward", "reversed")
BOUNDED = ("upper", "lower", "mixed-bounds", "shifted", "reversed-bounds", "duplicate")
ASSEMBLY = ("mixed-assembly", "reversed-assembly")
CHAINS = ("anchored", "free", "anchored-mixed", "free-mixed",
          "anchored-local-mixed", "free-local-mixed")
SQUARES = ("linked-squares", "swapped-squares")


def copies(model, x, y, seed, reverse, minimum=300_000):
    """Keep the cost on x₀, move the cones to xₖ and link consecutive copies."""
    n = len(x)
    depth = minimum // n + 1
    count = n * depth
    rows = np.arange(count)
    links = sparse.csr_matrix((np.r_[np.ones(count), -np.ones(count)],
                               (np.r_[rows, rows], np.r_[rows, rows + n])),
                              shape=(count, count + n))
    bias = np.random.default_rng(seed + 713).integers(-2, 3, size=count) / 16.
    shift = bias.reshape(depth, n).cumsum(axis=0)
    tail = sparse.hstack([sparse.csr_matrix((len(y), count)), model.a])
    step = -1 if reverse else 1
    lifted = model._replace(
        a=sparse.vstack([links[::step], tail], format="csr"),
        b=np.r_[bias[::step], model.b - model.a @ shift[-1]],
        c=np.r_[model.c, np.zeros(count)],
        var_cones=[("F", count + n)],
        con_cones=[("L=", count), *model.con_cones],
    )
    # Each link passes the same objective gradient to the next copy.
    return lifted, np.r_[x, (x + shift).ravel()], np.r_[np.tile(model.c, depth)[::step], y]


def fixed_links(model, x, y, seed, kind):
    """Lift banded programs with columns fixed to zero and scaled equalities."""
    rng = np.random.default_rng(seed + 73149)
    n = len(x)
    scales = np.exp2(rng.integers(-2, 3, n))
    noise = sparse.diags(rng.standard_normal(n))
    fixed_cost = rng.normal(size=n)
    cones = [("F", n), ("L=", n)]
    if kind == "fixed":
        lifted = model._replace(
            a=sparse.hstack([model.a, model.a @ noise], format="csr"),
            c=np.r_[model.c, fixed_cost], var_cones=cones,
        )
        return lifted, np.r_[x, np.zeros(n)], y

    eye = sparse.eye(n, format="csr")
    d = sparse.diags(scales, format="csr")
    links = sparse.bmat([[eye, noise, -d, None],
                         [None, noise, sparse.diags(1 / scales), -eye]], format="csr")
    tail = sparse.hstack([sparse.csr_matrix((len(y), 3 * n)), model.a @ d @ d])
    step = -1 if kind == "reverse-chain" else 1
    lifted = model._replace(
        a=sparse.vstack([links[::step], tail], format="csr"),
        c=np.r_[model.c, fixed_cost, np.zeros(2 * n)], b=np.r_[np.zeros(2 * n), model.b],
        var_cones=cones + [("F", 2 * n)], con_cones=[("L=", 2 * n), *model.con_cones],
    )
    prices = np.r_[model.c, model.c * scales**2]
    return lifted, np.r_[x, np.zeros(n), x / scales, x / scales**2], np.r_[prices[::step], y]


def definitions(model, x, y, seed, permuted):
    """Lift the cones through eight steps whose signed increments cancel in pairs."""
    rng = np.random.default_rng(seed + 73149)
    n = len(x)
    depth = 8
    identity = sparse.eye(n, format="csr")
    delta = .5 * identity[rng.permutation(n)] - .25 * identity[rng.permutation(n)]
    blocks = []
    values = [x, np.zeros(n)]
    for level in range(depth):
        sign = 1 if level % 2 == 0 else -1
        previous = level + 1 if level else 0
        row = [None] * (depth + 2)
        row[0] = sign * delta
        row[1] = sparse.diags(rng.normal(size=n))
        row[previous] = identity if previous else identity + row[0]
        row[level + 2] = -identity
        blocks.append(row)
        values.append(values[previous] + sign * (delta @ x))

    links = sparse.bmat(blocks, format="csr")
    tail = sparse.hstack([sparse.csr_matrix((len(y), (depth + 1) * n)), model.a])
    cost = rng.normal(size=n)
    order = np.arange(depth * n)
    if permuted:
        order = rng.permutation(order)
        cost = rng.normal(size=n)
    lifted = model._replace(
        a=sparse.vstack([links[order], tail], format="csr"),
        b=np.r_[np.zeros(depth * n), model.b],
        c=np.r_[model.c, cost, np.zeros(depth * n)],
        var_cones=[("F", n), ("L=", n), ("F", depth * n)],
        con_cones=[("L=", depth * n), *model.con_cones],
    )
    # Each link transmits the terminal price. The alternating terms cancel
    # at x and the additional cost is attached to variables fixed at zero.
    return lifted, np.hstack(values), np.r_[np.tile(model.c, depth)[order], y]


def bounded(n, seed, kind, levels=36):
    """Minimize shifted radii over 0 <= u <= limit, with z[k] = x - u."""
    rng = np.random.default_rng(seed + 197519)
    limit = rng.uniform(1, 5, n)
    sign = (1 if kind == "upper" else -1 if kind == "lower" else rng.choice([1, -1], n))
    delta = rng.uniform(.25, 6, n) * sign
    u = np.where(delta > 0, limit, 0)
    x = u + delta
    height = rng.uniform(1, 4, n)
    shift = np.where(rng.random(n) < .5, 0, 10) if kind == "shifted" else np.zeros(n)
    radius = np.hypot(height, delta)
    t = np.maximum(0, radius - shift)
    dim = (levels + 4) * n
    eye = sparse.eye(n, format="csr")
    zero = sparse.csr_matrix((n, n))
    rows = [[zero, eye] + [None] * (levels + 2)]
    for i in range(levels):
        # z[1] = x - u up to a fixed zero. Later z[i] average z[i-1] and x - u.
        row = [zero, -eye] + [None] * levels + [eye, None]
        if i == 0:
            row[2] = eye
            row[-1] = sparse.diags(rng.normal(size=n))
        else:
            row[i + 1], row[i + 2] = -eye, 2 * eye
        rows.append(row)
    equations = sparse.bmat(rows, format="csr")
    order = np.arange(equations.shape[0])
    if kind in ("mixed-bounds", "mixed-assembly"):
        order = rng.permutation(order)
    elif kind in ("reversed-bounds", "reversed-assembly"):
        order = order[::-1]
    cols = np.arange(n)
    bounds = sparse.csr_matrix((np.ones(n), (cols, cols + (levels + 2) * n)), shape=(n, dim))
    if kind == "duplicate":
        bounds = sparse.vstack([bounds, bounds], format="csr")
        limit = np.r_[limit + 3, limit]
    if kind in ASSEMBLY:
        # Five terms collapse to two after substitution. Each total is at most 9
        # at the minimizer, so the eight extra inequalities have zero prices.
        extra = []
        for h in range(8):
            ids = np.concatenate([(2 + (5*h + q) % levels) * n
                                  + (cols if q < 3 else (cols + 1) % n) for q in range(5)])
            data = np.repeat([1., .25, -.25, .25, .25], n)
            extra.append(sparse.csr_matrix((data, (np.tile(cols, 5), ids)), shape=(n, dim)))
        bounds = sparse.vstack([bounds, *extra], format="csr")
        limit = np.r_[limit, np.repeat(np.arange(12, 20), n)]
    cone = sparse.csr_matrix((np.ones(2 * n), (np.r_[3 * cols, 3 * cols + 1],
                              np.r_[cols, cols + (levels + 1) * n])), shape=(3 * n, dim))
    c = rng.uniform(.03, .25, n)
    model = Model(1., np.r_[c, np.zeros((levels + 2) * n), rng.normal(size=n)], 0.,
                  sparse.vstack([equations[order], bounds, cone], format="csr"),
                  np.r_[np.r_[-x, np.zeros(levels * n)][order], -limit,
                        np.column_stack([shift, np.zeros(n), height]).ravel()],
                  [("L+", n), ("F", (levels + 1) * n), ("L+", n), ("L=", n)],
                  [("L=", len(order)), ("L-", len(limit))] + [("Q", 3)] * n)
    point = np.r_[t, x, np.tile(delta, levels), u, np.zeros(n)]
    weight = np.where(t > 0, c, 0.)
    slope = weight * delta / radius
    # Each average halves the downstream price. The first link transmits it in full.
    links = [slope / 2.**i for i in range(levels - 1, 0, -1)]
    equalities = np.concatenate([slope, slope / 2.**(levels - 1), *links])
    upper = np.minimum(-slope, 0.)
    if kind == "duplicate":
        upper = np.r_[np.zeros(n), upper]
    if kind in ASSEMBLY:
        upper = np.r_[upper, np.zeros(8 * n)]
    prices = np.r_[equalities[order], upper,
                   np.column_stack([weight, -slope, -weight * height / radius]).ravel()]
    return model, point, prices


def fixed_scale(n, exponent):
    """Minimize the sum of radii for n copies of (r, 3 + 10^e z, 4), z = 0."""
    eye = sparse.eye(n, format="csr")
    zero = sparse.csr_matrix((n, n))
    conic = sparse.bmat([[eye, zero, zero], [zero, eye, eye * 10.**exponent],
                         [zero, zero, zero]], format="csr")
    order = np.arange(3 * n).reshape(3, n).T.ravel()
    matrix = sparse.vstack([sparse.hstack([zero, eye, zero]), conic[order]], format="csr")
    model = Model(1., np.r_[np.ones(n), np.zeros(n), np.full(n, 7.)], 0., matrix,
                  np.r_[np.full(n, -3.), np.tile([0., 0., 4.], n)],
                  [("F", 2 * n), ("L=", n)], [("L=", n)] + [("Q", 3)] * n)
    x = np.r_[np.full(n, 5.), np.full(n, 3.), np.zeros(n)]
    y = np.r_[np.full(n, .6), np.tile([1., -.6, -.8], n)]
    *errors, value = check(model, x, y)
    if max(errors) > 1e-14 or value != 5 * n:
        raise ValueError(f"invalid fixed-column witness for {n=} {exponent=}")
    return model, value


def fill_control(n, width):
    """Couple each norm constraint to a sparse system with denser factors."""
    rng = np.random.default_rng(13231 + 13 * width + 5)
    matrix = np.eye(width)
    for _ in range(4):
        matrix[np.arange(width), rng.permutation(width)] += rng.choice([1, -1], width) / 16.
    # The four perturbations together have row norm at most 1/4.
    # Each equality block therefore fixes its coordinates uniquely.
    basis = sparse.csr_matrix(np.c_[np.zeros(width), matrix])
    cone = sparse.csr_matrix((np.ones(3), (np.arange(3), [0, 1, width])),
                             shape=(3, width + 1))
    eye = sparse.eye(n, format="csr")
    rows = sparse.vstack([sparse.kron(eye, a, format="csr") for a in (basis, cone)],
                         format="csr")
    x = rng.uniform(-2, 3, (n, width))
    x[:, 0] = rng.uniform(.5, 2, n)
    t = np.hypot(x[:, 0], x[:, -1])
    cost = rng.uniform(.25, 1.5, n)
    c = np.zeros(n * (width + 1))
    c[::width + 1] = cost
    model = Model(1., c, 0., rows, np.r_[-(x @ matrix.T).ravel(), np.zeros(3 * n)],
                  [("F", len(c))], [("L=", n * width)] + [("Q", 3)] * n)
    # Only the endpoints enter each norm. Propagate its supporting
    # price to the equalities by solving the transposed block.
    w = np.zeros_like(x)
    w[:, 0] = cost * x[:, 0] / t
    w[:, -1] = cost * x[:, -1] / t
    y = np.r_[np.linalg.solve(matrix.T, w.T).T.ravel(),
              np.c_[cost, -w[:, 0], -w[:, -1]].ravel()]
    return model, np.c_[t, x].ravel(), y, cost @ t


def equality_chains(n, seed, kind, length=40):
    """Equal copies with a price at one end and a norm bound at the other."""
    anchored = kind.startswith("anchored")
    mixed = "mixed" in kind
    dimension = n * length
    m = length if anchored else length - 1
    basis = (np.eye(length) - np.eye(length, k=1))[:m]
    if mixed:
        # Subtracting a quarter of the preceding equation gives an
        # invertible change of basis and scales a uniform price by 3/4.
        basis = basis - .25 * np.roll(basis, 1, axis=0)
    rng = np.random.default_rng(625583 + seed)
    cost = 3. * rng.choice([1., -1.], n) * np.exp2(rng.integers(-4, 1, n))
    heights = rng.uniform(.25, 2., n)
    if "local" in kind:
        cost[1:] = 0.
    c = np.zeros(dimension)
    c[::length] = cost
    # Anchoring fixes the entire chain at zero. Otherwise the last
    # coordinate can move to the cheaper endpoint of [-height, height].
    values = np.zeros(n) if anchored else -np.sign(cost) * heights
    x = np.repeat(values, length)
    links = sparse.kron(sparse.eye(n), sparse.csr_matrix(basis), format="csr")
    last = length * np.arange(1, n + 1) - 1
    cones = sparse.csr_matrix((np.ones(n), (2 * np.arange(n) + 1, last)),
                              shape=(2 * n, dimension))
    prices = np.repeat(cost / (.75 if mixed else 1.), m)
    dual = np.zeros(2 * n) if anchored else np.c_[np.abs(cost), cost].ravel()
    if mixed:
        order = rng.permutation(n * m)
        perm = rng.permutation(dimension)
        links, prices = links[order][:, perm], prices[order]
        c, x, cones = c[perm], x[perm], cones[:, perm]
    model = Model(1., c, 0., sparse.vstack([links, cones], format="csr"),
                  np.r_[np.zeros(n * m), np.c_[heights, np.zeros(n)].ravel()],
                  [("F", dimension)], [("L=", n * m)] + [("Q", 2)] * n)
    return model, x, np.r_[prices, dual], cost @ values


def linked_squares(n, seed, kind):
    """Project independent targets onto half-lines with a rotated cone per loss."""
    rng = np.random.default_rng(seed)
    i = np.arange(n)
    side = rng.choice([-1., 1.], n)
    limit = rng.uniform(-1., 1., n)
    target = side * (limit + (-1.) ** i * rng.uniform(.25, 1., n))
    weight, scale, slope = rng.uniform(.5, 2., (3, n))
    # Minimize w*t with 2*s*t >= (a*(x - target))^2 and side*x >= limit.
    # Every other target lies outside its half-line, with a nonzero price.
    x = side * np.maximum(limit, side * target)
    residual = slope * (x - target)
    t = residual ** 2 / (2 * scale)
    price = -weight * residual / scale
    bounds = -side * slope * price

    # Variables are x, t and triples of linked cone coordinates. Swap the
    # roles of the first two coordinates without changing the optimum.
    fixed, output = (1, 0) if kind == "swapped-squares" else (0, 1)
    slots = np.array([fixed, output, 2])
    triples = 2 * n + 3 * i[:, None] + slots
    rows = np.r_[np.arange(3 * n), n + i, 2 * n + i, 3 * n + i, 4 * n + np.arange(3 * n)]
    cols = np.r_[triples.T.ravel(), n + i, i, i, 2 * n + np.arange(3 * n)]
    data = np.r_[-np.ones(3 * n), np.ones(n), slope, side, np.ones(3 * n)]
    matrix = sparse.csr_matrix((data, (rows, cols)), shape=(7 * n, 5 * n))
    shift = np.r_[scale, np.zeros(n), -slope * target, -limit, np.zeros(3 * n)]
    costs = np.r_[np.zeros(n), weight, np.zeros(3 * n)]
    model = Model(1., costs, 0., matrix, shift, [("F", 5 * n)],
                  [("L=", 3 * n), ("L+", n)] + [("QR", 3)] * n)
    cone = np.c_[scale, t, residual][:, slots]
    prices = np.c_[weight * t / scale, weight, price]
    y = np.r_[prices.T.ravel(), bounds, prices[:, slots].ravel()]
    return model, np.r_[x, t, cone.ravel()], y, weight @ t


def generate(n, seed, kind):
    if kind == "sparse-fill" or kind in CHAINS + SQUARES:
        if kind == "sparse-fill":
            model, x, y, optimum = fill_control(n, seed)
        else:
            family = linked_squares if kind in SQUARES else equality_chains
            model, x, y, optimum = family(n, seed, kind)
        *errors, value = check(model, x, y)
        if not (all(r <= 1e-11 for r in errors)
                and abs(value - optimum) <= 1e-10 * (1. + abs(optimum))):
            raise ValueError(f"invalid affine witness for {kind=} {n=} {seed=}")
        return model, optimum
    if kind == "fixed-scale":
        return fixed_scale(n, seed)
    if kind in BOUNDED + ASSEMBLY:
        model, x, y = bounded(n, seed, kind, levels=12 if kind in ASSEMBLY else 36)
        *errors, optimum = check(model, x, y)
        if not all(r <= 1e-12 for r in errors):
            raise ValueError(f"invalid bounded witness for {kind=} {n=} {seed=}")
        return model, optimum
    variant = kind
    if variant in LINKS or variant in DEFINITIONS or variant in COPY_ORDERS:
        kind = "banded"
    rng = np.random.default_rng(seed + 51643 if variant in LINKS + DEFINITIONS else seed)
    x = rng.normal(size=n)
    matrices, offsets, prices, cones = [], [], [], []
    for i in range(n // 2 + 1):
        dim = int(rng.integers(3, 9))
        if kind == "banded":
            # Overlapping windows on a ring keep the degree bounded as n grows.
            columns = (2 * i + np.arange(8)) % n
            g = sparse.csr_matrix((rng.normal(size=dim * 8) / np.sqrt(8),
                                   np.tile(columns, dim), np.arange(dim + 1) * 8),
                                  shape=(dim, n))
        else:
            g = rng.normal(size=(dim, n)) / np.sqrt(n)
        if kind == "sparse":
            g[rng.random(g.shape) > max(.2, 4 / n)] = 0.
        u = rng.normal(size=dim - 1)
        u /= np.linalg.norm(u)
        scale = 10. ** rng.uniform(-3., 3.) if kind == "scaled" else 1.
        # (1,u) and (1,-u) are complementary Lorentz cone vectors.
        # A strictly feasible block instead has zero price.
        slack = kind in ("sparse", "banded") and i % 3 == 2
        weight = 0. if slack else rng.uniform(.25, 2.)
        matrices.append(g * scale)
        offsets.append((np.r_[1. + slack, u] - g @ x) * scale)
        prices.append(np.r_[1., -u] * weight / scale)
        cones.append(("Q", dim))
        if kind == "mixed" and i % 2 == 0:
            row = rng.normal(size=(1, n))
            matrices.append(row)
            offsets.append(-row @ x)
            prices.append(rng.normal(size=1))
            cones.append(("L=", 1))
    a = (sparse.vstack(matrices, format="csr") if kind == "banded"
         else sparse.csr_matrix(np.vstack(matrices)))
    y = np.concatenate(prices)
    c = a.T @ y
    model = Model(1., c, 0., a, np.concatenate(offsets), [("F", n)], cones)
    if variant in COPY_ORDERS:
        model, x, y = copies(model, x, y, seed, variant == "reversed")
    if variant in LINKS:
        model, x, y = fixed_links(model, x, y, seed, variant)
    if variant in DEFINITIONS:
        model, x, y = definitions(model, x, y, seed, variant == "permuted-definitions")
    *errors, optimum = check(model, x, y)
    if not all(r <= 1e-12 for r in errors):
        raise ValueError(f"invalid reference point for {kind=} {n=} {seed=}")
    return model, optimum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--time-limit", type=float, default=.05)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--precision", choices=("f32", "f64"), default="f64")
    parser.add_argument("--counters", action="store_true", help="measure process work on macOS")
    suite = parser.add_mutually_exclusive_group()
    suite.add_argument("--banded", action="store_true",
                       help="run larger sparse programs with overlapping cone supports")
    suite.add_argument("--copies", action="store_true",
                       help="link shifted copies of banded models in both equality orders")
    suite.add_argument("--definitions", action="store_true",
                       help="alternate sparse definitions in ordered and permuted rows")
    suite.add_argument("--bounded", action="store_true",
                       help="chain definitions with active upper and lower bounds")
    suite.add_argument("--assembly", action="store_true",
                       help="combine several substituted columns per inequality")
    suite.add_argument("--chains", action="store_true",
                       help="compare anchored and free chains under a change of row basis")
    suite.add_argument("--squares", action="store_true",
                       help="alternate free and active targets in linked squared losses")
    suite.add_argument("--fill", type=int, nargs="+", choices=(32, 48, 64, 80),
                       help="vary sparse factor fill by equality block width")
    suite.add_argument("--fixed-terms", choices=("scale", "links"),
                       help="vary coefficients of zero columns or test scaled equality chains")
    parser.set_defaults(device="cpu", method="auto")
    args = parser.parse_args()
    if args.counters and sys.platform != "darwin":
        parser.error("--counters requires macOS time")
    if args.rounds < 1 or not (0 < args.time_limit < math.inf and 0 < args.tolerance < math.inf):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    pair = [("before", args.before.resolve()), ("after", args.after.resolve())]
    kinds = ("banded",) if args.banded else ("dense", "mixed", "scaled", "sparse")
    sizes = (256, 512, 1024) if args.banded else (4, 16, 48, 96)
    if args.fill:
        panel = [("sparse-fill", 540_000 // (2 * width + 4), width) for width in args.fill]
    elif args.copies:
        panel = [(order, n, seed) for n, seed in ((256, 25713), (1024, 21584))
                 for order in COPY_ORDERS]
    elif args.fixed_terms == "scale":
        panel = list(product(("fixed-scale",), (112, 256), EXPONENTS))
    elif args.definitions:
        panel = [(kind, n, seed) for n in (128, 512, 1024) for seed in range(4)
                 for kind in DEFINITIONS]
    elif args.bounded:
        panel = [(kind, 8192, seed) for seed, kind in enumerate(BOUNDED)]
    elif args.assembly:
        panel = [(kind, 20_000, seed) for seed, kind in enumerate(ASSEMBLY)]
    elif args.chains:
        panel = [(kind, 8192, seed) for seed, kind in enumerate(CHAINS)]
    elif args.squares:
        panel = list(product(SQUARES, (4, 32, 256), range(6)))
    elif args.fixed_terms == "links":
        panel = [(kind, n, seed) for n in (128, 512, 1024) for seed in range(4)
                 for kind in LINKS]
    else:
        panel = list(product(kinds, sizes, range(4)))
    with tempfile.TemporaryDirectory() as work:
        key = "exponent" if args.fixed_terms == "scale" else "seed"
        if args.fill:
            key = "width"
        fields = ("instructions", "cycles", "rss") if args.counters else ()
        if args.chains or args.squares:
            fields += ("primal", "cone", "dual", "gap", "objective", "optimum")
        print("round", "kind", "n", key, "solver", "status", "seconds", "residual",
              "objective_error", "verified", *fields, sep="\t")
        for round_id, (kind, n, seed) in product(range(1, args.rounds + 1), panel):
            model, optimum = generate(n, seed, kind)
            parity = kind == "reversed" if args.copies else seed
            if kind == "fixed-scale":
                parity = EXPONENTS.index(seed)
            if args.fill:
                parity = args.fill.index(seed)
            order = pair if (parity + round_id) % 2 else reversed(pair)
            for name, binary in order:
                counts = {}
                status, ok, seconds, x, y = run_jkopt(
                    binary, model, args, Path(work), counters=counts if args.counters else None)
                *errors, value = check(model, x, y)
                relative = abs(value - optimum) / (1. + abs(value) + abs(optimum))
                if args.chains or args.squares:
                    counts.update(zip(("primal", "cone", "dual", "gap"), errors, strict=True))
                    counts.update(objective=value, optimum=optimum)
                verified = (ok and 0 <= seconds <= args.time_limit
                            and all(math.isfinite(r) and r <= args.tolerance
                                    for r in (*errors, relative)))
                print(round_id, kind, n, seed, name, status, seconds, max(errors), relative,
                      int(verified), *(counts.get(k, "-") for k in fields), sep="\t", flush=True)


if __name__ == "__main__":
    main()
