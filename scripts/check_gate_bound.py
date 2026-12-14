# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check lower bounds for pg and pg5_34 with exact rational box minima."""

import csv
import sys
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy as hp
from check_block_prices import check, strengthened
from compare_miplib import MANIFEST, unpack


def rows(p):
    a = p.a_matrix_
    for start, end in pairwise(a.start_):
        yield dict(zip(a.index_[start:end], a.value_[start:end], strict=True))


def check_links(p, gated, off):
    """Every linked variable must vanish at the specified off value."""
    if p.sense_ != hp.ObjSense.kMinimize or p.offset_ or any(p.col_lower_):
        raise ValueError("expected zero-based minimization")
    gates = set(gated.values())
    if any(p.col_upper_[j] != 1 for j in gates):
        raise ValueError("nonbinary gate")
    forced = set()
    for row, rhs in zip(rows(p), p.row_upper_, strict=True):
        for j in gates.intersection(row):
            if rhs == off * row[j] and all(v > 0 for k, v in row.items() if k != j):
                forced.update(k for k in row if gated.get(k) == j)
    if forced != gated.keys():
        raise ValueError("unverified activation inequality")


def cut(p, gated, off, dual):
    """For any feasible x, c'x >= y'b + (c - A'y)'x. Minimize the
    remaining linear cost over the linked boxes at each gate value.
    """
    constant = Fraction(0)
    reduced = list(map(Fraction, p.col_cost_))
    for i, row in enumerate(rows(p)):
        y = Fraction(dual[i])
        if not y:
            continue
        # Fraction rejects an infinite endpoint if the sign is wrong.
        rhs = p.row_lower_[i] if y > 0 else p.row_upper_[i]
        constant += y * Fraction(rhs)
        for j, v in row.items():
            reduced[j] -= y * Fraction(v)
    costs = {j: [Fraction(0), reduced[j]] for j in set(gated.values())}
    upper = p.col_upper_
    for j, gate in gated.items():
        costs[gate][1 - off] += min(0, reduced[j] * Fraction(upper[j]))
    return constant, costs


def verify(path, off, target):
    solver, p, gated = strengthened(path, bool(off))
    check_links(p, gated, off)
    dual = solver.getSolution().row_dual[: p.num_row_]

    # A disabled block can have many valid LP multipliers. Price its
    # minimum at the marginal item to tighten the bound for enabling it.
    matrix = list(rows(p))
    resource = {j: i for i, row in enumerate(matrix[:25]) for j in row}
    costs = p.col_cost_
    bounds = p.col_upper_
    for i, row in enumerate(matrix[25:125], 25):
        (gate,) = set(row) - gated.keys()
        if off:
            (slack,) = set(row) - resource.keys() - {gate}
            minimum = row[gate] - bounds[slack]
        else:
            minimum = -row[gate]
        items = sorted(
            (costs[j] / w - dual[resource[j]], w)
            for j, w in row.items()
            if j in resource
        )
        for marginal, weight in items:
            minimum -= weight
            if minimum <= 0:
                dual[i] = max(0.0, marginal)
                break
    dual[125:] = [0.0] * (len(dual) - 125)

    # The pinned inputs put the 25 capacity rows first and the 100
    # minimum loads next. Uniform changes suggest additional valid prices.
    def shifted(delta):
        return [
            min(0.0, v - delta) if i < 25 else max(0.0, v + delta) if i < 125 else v
            for i, v in enumerate(dual)
        ]

    cuts = [cut(p, gated, off, y) for y in (dual, shifted(-0.15), shifted(10000.0))]
    first = cuts[0][1]
    gates = sorted(first, key=lambda j: abs(first[j][0] - first[j][1]))
    preferred = [int(first[j][1] < first[j][0]) for j in gates]
    # All inputs to the cuts are binary floats. Convert every difference
    # to a common power-of-two denominator for exact integer enumeration.
    bases = []
    changes = []
    for constant, costs in cuts:
        bases.append(
            constant + sum(costs[j][v] for j, v in zip(gates, preferred, strict=True))
        )
        changes.append(
            [
                costs[j][1 - v] - costs[j][v]
                for j, v in zip(gates, preferred, strict=True)
            ]
        )
    scale = max(x.denominator for terms in [bases, *changes] for x in terms)
    limit = -((-target * scale) // 1)
    flips = [
        tuple(int(x * scale) for x in terms) for terms in zip(*changes, strict=True)
    ]
    visited = solved = 0

    def visit(start, mask, a, b, c):
        nonlocal visited, solved
        visited += 1
        if visited > 2_000_000:
            raise ValueError("enumeration budget exceeded")
        if max(a, b, c) < limit:
            # Use HiGHS only to suggest prices, then verify them against
            # the original matrix with every switch held at its value.
            values = [v ^ ((mask >> i) & 1) for i, v in enumerate(preferred)]
            check(solver.changeColsBounds(len(gates), gates, values, values))
            check(solver.run())
            y = solver.getSolution().row_dual
            base, costs = cut(p, gated, off, y)
            if (
                base + sum(costs[j][v] for j, v in zip(gates, values, strict=True))
                < target
            ):
                raise ValueError(f"uncertified assignment {mask}")
            solved += 1
        for i in range(start, len(flips)):
            da, db, dc = flips[i]
            if a + da >= limit:
                break
            visit(i + 1, mask | (1 << i), a + da, b + db, c + dc)

    visit(0, 0, *(int(x * scale) for x in bases))
    return visited, solved


def main():
    with MANIFEST.open() as source:
        inputs = {r["name"]: r for r in csv.DictReader(source, delimiter="\t")}
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["name", "reference", "lower", "visited", "fixed_lps"])
    with TemporaryDirectory() as tmp:
        for name in ("pg", "pg5_34"):
            row = inputs[name]
            path = Path(tmp) / f"{name}.mps"
            if not unpack(row, path, 32 << 20):
                raise ValueError("model too large")
            target = Fraction(row["objective"]) - Fraction(1, 100000)
            stats = verify(path, int(name == "pg"), target)
            out.writerow([name, row["objective"], f"{float(target):.8f}", *stats])


if __name__ == "__main__":
    main()
