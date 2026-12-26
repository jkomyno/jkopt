# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Compare two cblib harnesses on affine SOCPs with known supporting prices."""

import argparse
import math
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from scipy import sparse

from compare_cblib import Model, check, run_jkopt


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


def generate(n, seed, kind):
    order = kind if kind in ("forward", "reversed") else None
    if order:
        kind = "banded"
    rng = np.random.default_rng(seed)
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
    if order:
        model, x, y = copies(model, x, y, seed, order == "reversed")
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
    suite = parser.add_mutually_exclusive_group()
    suite.add_argument("--banded", action="store_true",
                       help="run larger sparse programs with overlapping cone supports")
    suite.add_argument("--copies", action="store_true",
                       help="link shifted copies of banded models in both equality orders")
    parser.set_defaults(precision="f64", device="cpu", method="auto")
    args = parser.parse_args()
    if args.rounds < 1 or not (0 < args.time_limit < math.inf and 0 < args.tolerance < math.inf):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    pair = [("before", args.before.resolve()), ("after", args.after.resolve())]
    kinds = ("banded",) if args.banded else ("dense", "mixed", "scaled", "sparse")
    sizes = (256, 512, 1024) if args.banded else (4, 16, 48, 96)
    if args.copies:
        panel = [(order, n, seed) for n, seed in ((256, 25713), (1024, 21584))
                 for order in ("forward", "reversed")]
    else:
        panel = list(product(kinds, sizes, range(4)))
    with tempfile.TemporaryDirectory() as work:
        print("round", "kind", "n", "seed", "solver", "status", "seconds", "residual",
              "objective_error", "verified", sep="\t")
        for round_id, (kind, n, seed) in product(range(1, args.rounds + 1), panel):
            model, optimum = generate(n, seed, kind)
            parity = kind == "reversed" if args.copies else seed
            order = pair if (parity + round_id) % 2 else reversed(pair)
            for name, binary in order:
                status, ok, seconds, x, y = run_jkopt(binary, model, args, Path(work))
                *errors, value = check(model, x, y)
                relative = abs(value - optimum) / (1. + abs(value) + abs(optimum))
                verified = (ok and 0 <= seconds <= args.time_limit
                            and all(math.isfinite(r) and r <= args.tolerance
                                    for r in (*errors, relative)))
                print(round_id, kind, n, seed, name, status, seconds, max(errors), relative,
                      int(verified), sep="\t", flush=True)


if __name__ == "__main__":
    main()
