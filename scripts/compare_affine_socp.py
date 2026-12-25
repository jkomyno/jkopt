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


def generate(n, seed, kind):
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
    parser.add_argument("--banded", action="store_true",
                        help="run larger sparse programs with overlapping cone supports")
    parser.set_defaults(precision="f64", device="cpu", method="auto")
    args = parser.parse_args()
    if args.rounds < 1 or not (0 < args.time_limit < math.inf and 0 < args.tolerance < math.inf):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    pair = [("before", args.before.resolve()), ("after", args.after.resolve())]
    kinds = ("banded",) if args.banded else ("dense", "mixed", "scaled", "sparse")
    sizes = (256, 512, 1024) if args.banded else (4, 16, 48, 96)
    cases = product(range(1, args.rounds + 1), kinds, sizes, range(4))
    with tempfile.TemporaryDirectory() as work:
        print("round", "kind", "n", "seed", "solver", "status", "seconds", "residual",
              "objective_error", "verified", sep="\t")
        for round_id, kind, n, seed in cases:
            model, optimum = generate(n, seed, kind)
            order = pair if (seed + round_id) % 2 else reversed(pair)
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
