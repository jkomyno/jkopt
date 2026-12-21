# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Audit native assignment SOCP trials on the original CBLIB coefficients."""

import argparse
import csv
import json
import math
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import bench_binary
import compare_cblib as cb
import exact_socp as exact
import numpy as np


def nested(m, proposal):
    """Lift rounded assignment weights into two linked Lorentz cones."""
    primal, dual = proposal
    (t,) = np.flatnonzero(m.c)
    cones = [block for kind, block in cb.blocks(m.var_cones) if kind == "Q"]
    inner, outer = sorted(
        cones, key=lambda block: block.stop - block.start, reverse=True
    )
    u = outer.start
    (join,) = m.a[:, inner.start].nonzero()[0]
    tails = m.a[:, inner.start + 1 : inner.stop].tocsc().indices
    prices = set(m.a[:, t].nonzero()[0])
    links = set(m.a[:, u].nonzero()[0])
    (difference,) = prices & links
    (total,) = links - prices
    (price,) = prices - links
    rows = sorted(set(range(len(m.b))) - {price, total, difference, join, *tails})
    groups = [m.a[i].indices for i in rows]
    choices = np.concatenate(groups)
    (slack,) = set(range(len(m.c))) - {
        t,
        *choices,
        *range(inner.start, inner.stop),
        *range(outer.start, outer.stop),
    }
    groups = np.split(np.arange(len(choices)), np.cumsum([len(g) for g in groups])[:-1])
    x = exact.rounded_choices(m, choices, groups, primal[choices])
    a = m.a[:, choices].tocsr()
    activity = list(exact.mul(a, [x[k] for k in choices]))
    z = [-activity[i] for i in tails]

    # Round ||z|| up on a binary grid. With h >= ||z|| the outer
    # constraint becomes (u+v)(u-v) >= h², with u+v fixed at one.
    def norm_upper(values):
        norm_sq = exact.dot_exact(values, values)
        scale = 2**48
        return Q(math.isqrt(int(norm_sq * scale**2)) + 1, scale)

    h = norm_upper(z)
    x[t] = max(activity[price], (activity[difference] + h * h) / 2)
    x[slack] = x[t] - activity[price]
    w = x[t] - activity[difference] / 2
    x[inner] = [h, *z]
    x[outer] = [Q(1, 2) + w, Q(1, 2) - w, h]

    eta = min(Q(1), max(Q(0), 1 + Q(float(dual[price]))))
    y = [0] * len(m.b)
    y[price], y[difference] = eta - 1, -eta / 2
    # Price the dual cone independently of the rounded primal weights.
    for i in tails:
        y[i] = Q(float(dual[i])) if eta else 0
    y[join] = norm_upper([y[i] for i in tails]) if eta else 0
    y[total] = -(y[join] ** 2) / (2 * eta) if eta else 0
    reduced = list(exact.mul(a.T.tocsr(), y))
    for i, group in zip(rows, groups, strict=True):
        y[i] = -max(reduced[k] for k in group)
    return x, y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--tolerance", type=float, default=1e-11)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--both-orders", action="store_true")
    parser.add_argument(
        "--exact",
        action="store_true",
        help="recover rational witnesses and check the absolute gap up to 1e-5",
    )
    parser.set_defaults(method="auto", precision="f64", device="cpu", time_limit=0.5)
    options = parser.parse_args()
    if options.rounds < 1 or not 0 < options.tolerance < math.inf:
        parser.error("expected a positive round count and finite positive tolerance")
    with (cb.ROOT / "benchmarks/cblib.tsv").open() as source:
        rows = csv.DictReader(
            (line for line in source if not line.startswith("#")), delimiter="\t"
        )
        cases = [row for row in rows if row["name"].startswith("sched_")]
    if not cases:
        raise ValueError("no scheduling models in the CBLIB manifest")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        binary = options.binary or bench_binary.build(directory, "cblib")
        for case in cases:
            original = cb.load(case)
            models = {"original": original}
            if options.both_orders:
                models["reordered"] = exact.reordered(original)
            for trial in range(options.rounds):
                for order in reversed(models) if trial % 2 else models:
                    m = models[order]
                    result = cb.run_jkopt(binary, m, options, directory)
                    score = cb.score(m, case, result, options)
                    record = dict(
                        name=case["name"],
                        order=order,
                        trial=trial + 1,
                        tolerance=options.tolerance,
                        **score._asdict(),
                    )
                    if not score.verified:
                        raise ValueError(record)
                    if options.exact:
                        start = perf_counter()
                        recover = (
                            nested
                            if sum(k == "Q" for k, _ in m.var_cones) == 2
                            else exact.schedule
                        )
                        x, y = recover(m, result[-2:])
                        bounds = exact.verify(m, x, y)
                        if bounds is None:
                            raise ValueError(
                                f"unverified rational witness for {case['name']}"
                            )
                        lo, hi = bounds
                        record.update(
                            lower=str(lo),
                            upper=str(hi),
                            absolute_gap=float(hi - lo),
                            relative_gap=float((hi - lo) / (1 + abs(lo) + abs(hi))),
                            reference=float(case["objective"]),
                            reference_in_interval=lo <= Q(case["objective"]) <= hi,
                            replay_seconds=perf_counter() - start,
                        )
                        if trial == 0:
                            bad = x.copy()
                            bad[0] += Q(1, 2**100)
                            if (
                                exact.verify(m, bad, y) is not None
                                or exact.verify(m, x, [0] * len(y)) is not None
                            ):
                                raise ValueError("accepted corrupt certificate")
                    print(json.dumps(record, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
