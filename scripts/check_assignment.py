# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Independently prove both binary assignment benchmarks using their pinned MPS."""

import argparse
import itertools
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy
import numpy as np
from check_milp import verify
from run_stress import cases


def require(condition):
    if not condition:
        raise ValueError("input does not satisfy proof assumptions")


def read(path):
    model = highspy.Highs()
    model.silent()
    require(model.readModel(str(path)) == highspy.HighsStatus.kOk)
    model.ensureRowwise()
    p = model.getLp()
    require(p.sense_ == highspy.ObjSense.kMinimize and p.offset_ == 0)
    require(list(p.integrality_) == [highspy.HighsVarType.kInteger] * p.num_col_)
    require(all(v == 0 for v in p.col_lower_) and all(v == 1 for v in p.col_upper_))
    a = p.a_matrix_
    starts, indices, values = a.start_, a.index_, a.value_
    require(all(float(v).is_integer() for v in values))
    require(all(0 <= c <= 1_000_000 and float(c).is_integer() for c in p.col_cost_))
    rows = [
        {indices[k]: int(values[k]) for k in range(i, j)}
        for i, j in itertools.pairwise(starts)
    ]
    require(sum(map(len, rows)) == len(values))
    return list(zip(p.row_lower_, p.row_upper_, strict=True)), rows, list(map(int, p.col_cost_))


def packing(bounds, rows, cost):
    # A weighted sum of the first 120 equalities minus the sum of
    # capacity rows is dominated column by column by 150 times cost.
    require(bounds == [(1, 1)] * 120 + [(-math.inf, 0)] * 120)
    load = [0] * len(cost)
    for row in rows[120:]:
        for j, value in row.items():
            load[j] += value
    total = 0
    for row in rows[:120]:
        require(set(row.values()) == {1})
        weight = min(load[j] for j in row)
        total += weight
        for j in row:
            load[j] -= weight
    require(all(v + 150 * c >= 0 for v, c in zip(load, cost, strict=True)))
    print(f"supportcase18: {total} <= 150 * objective")
    return (total + 149) // 150


def permutation(bounds, rows, cost):
    # The first 20 equalities force a permutation. Each remaining
    # column is a product of two compatible placements. Identify the
    # factors by their negative terms in the linking rows.
    n = 10
    require(bounds == [(1, 1)] * 20 + [(0, 0)] * 1800)
    for i in range(n):
        require(rows[i] == dict.fromkeys(range(i * n, (i + 1) * n), 1))
        require(rows[i + n] == dict.fromkeys(range(i, n * n, n), 1))
    ends = [[] for _ in cost]
    for row in rows[20:]:
        [owner] = [j for j, v in row.items() if v == -1]
        require(owner < 100)
        for j, v in row.items():
            if j != owner:
                require(j >= 100 and v == 1)
                ends[j].append(owner)
    pair = {}
    for j in range(100, len(cost)):
        u, v = sorted(set(ends[j]))
        require(u // n != v // n and u % n != v % n and (u, v) not in pair)
        pair[u, v] = j
    # Every compatible pair must have a link where its product is
    # the only option whose other endpoint can be selected. Unselected
    # endpoints force all incident products to zero by nonnegativity.
    forced = set()
    for row in rows[20:]:
        owner = next(j for j in row if j < 100)
        others = {j: next(v for v in ends[j] if v != owner) for j in row if j != owner}
        if len({v // n for v in others.values()}) == 1 or len({v % n for v in others.values()}) == 1:
            forced.update(others)
    require(forced == set(range(100, len(cost))))
    matrix = np.zeros((100, 100), dtype=np.int64)
    for (u, v), j in pair.items():
        matrix[u, v] = cost[j]
    require(len(pair) == 4050)
    best = math.inf
    count = 0
    for batch in itertools.batched(itertools.permutations(range(n)), 16384):
        chosen = np.array(batch, dtype=np.int64).T + n * np.arange(n)[:, None]
        scores = np.array(cost[:100], dtype=np.int64)[chosen].sum(axis=0)
        for u, v in itertools.combinations(chosen, 2):
            scores += matrix[u, v]
        best = min(best, int(scores.min()))
        count += len(batch)
    require(count == math.factorial(n))
    print(f"qap10: minimum over all {count:,} permutations is {best}")
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    proofs = {"qap10": permutation, "supportcase18": packing}
    for row, path in cases("stress", 3, proofs, "milp"):
        bound = proofs[row["name"]](*read(path))
        with TemporaryDirectory() as tmp:
            point = Path(tmp) / "solution.tsv"
            run = subprocess.run(
                [args.binary, "solve", path, "--method", "milp", "--time-limit", "5",
                 "--tolerance", "1e-8", "--solution", point],
                text=True, capture_output=True, timeout=10, check=True,
            )
            report = dict(line.split(maxsplit=1) for line in run.stdout.splitlines())
            require(report["status"] == "Optimal" and float(report["objective"]) == bound)
            verify(path, point, bound)


if __name__ == "__main__":
    main()
