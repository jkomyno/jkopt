# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Cross-check a saved roster price vector using independent HiGHS MILPs."""

import argparse
import math
import re

import highspy as hp
import numpy as np
from run_stress import cases

# Numerators of day prices from the CPU benchmark. They need not be optimal.
SCALE = 1024
CERTIFICATES = {
    "nursesched-medium-hint03": (
        115941,
        114,
        [
            8191,
            -1802,
            -1802,
            1279,
            668,
            1278,
            668,
            -1,
            972,
            972,
            987,
            1162,
            495,
            651,
            -974,
            676,
            676,
            676,
            1567,
            1353,
            530,
            682,
            2287,
            2287,
            693,
            458,
            272,
            272,
        ],
    ),
    "nursesched-sprint02": (
        59108,
        58,
        [
            1968,
            1063,
            1063,
            2048,
            1026,
            1025,
            2048,
            1025,
            1536,
            1536,
            1025,
            1025,
            1026,
            1387,
            1686,
            1717,
            1717,
            2049,
            1774,
            2048,
            1775,
            1299,
            1417,
            1417,
            1895,
            1059,
            1143,
            1776,
        ],
    ),
    "nursesched-medium04": (
        241811,
        237,
        [
            2048,
            921,
            921,
            1843,
            1843,
            1844,
            1844,
            2154,
            1230,
            1230,
            1636,
            1460,
            1224,
            1224,
            1425,
            1125,
            1125,
            1328,
            1327,
            1327,
            1366,
            2126,
            1422,
            1422,
            1822,
            1781,
            1025,
            1668,
        ],
    ),
    "nursesched-sprint-hidden09": (
        345331,
        338,
        [
            9949,
            4981,
            5121,
            9311,
            8928,
            8928,
            5123,
            10016,
            10336,
            6198,
            6099,
            5775,
            5775,
            7362,
            10038,
            7543,
            7364,
            6225,
            8038,
            8038,
            5461,
            10581,
            10581,
            7756,
            5121,
            5997,
            5997,
            6491,
        ],
    ),
}


def check(status):
    if status != hp.HighsStatus.kOk:
        raise RuntimeError(str(status))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--name", choices=CERTIFICATES, default="nursesched-medium-hint03"
    )
    name = parser.parse_args().name
    expected, rounded, prices = CERTIFICATES[name]
    _, path = next(cases("stress", 3, [name], "milp"))
    reader = hp.Highs()
    reader.silent()
    check(reader.readModel(str(path)))
    check(reader.ensureRowwise())
    lp = reader.getLp()
    if lp.sense_ != hp.ObjSense.kMinimize or lp.offset_ != 0:
        raise ValueError("expected minimization without offset")
    # Use names from the independent MPS reader to split the matrix.
    owner = np.array([int(re.search(r"\(N(\d+)", name)[1]) for name in lp.col_names_])
    rows = {w: [] for w in sorted(set(owner))}
    costs = np.array(lp.col_cost_) * SCALE
    if not np.all(costs % SCALE == 0):
        raise ValueError("expected integral original costs")
    lo, hi = np.array(lp.col_lower_), np.array(lp.col_upper_)
    rlo, rhi = np.array(lp.row_lower_), np.array(lp.row_upper_)
    a = lp.a_matrix_
    indices, data = np.array(a.index_), np.array(a.value_)
    starts = a.start_
    constant = 0
    for i, name in enumerate(lp.row_names_):
        sl = slice(starts[i], starts[i + 1])
        js = indices[sl]
        if match := re.fullmatch(r"shiftCover\((\d+),.\)", name):
            if rlo[i] != rhi[i]:
                raise ValueError(name)
            price = prices[int(match[1]) - 1]
            costs[js] -= price * data[sl]
            constant += price * rlo[i]
        else:
            (w,) = set(owner[js])
            rows[w].append(i)
    if not np.all(costs == np.rint(costs)) or any(
        kind != hp.HighsVarType.kInteger for kind in lp.integrality_
    ):
        raise ValueError("expected an integer-valued objective")
    lower = constant
    print("worker\tdual_scaled")
    for worker, ids in rows.items():
        solver = hp.Highs()
        solver.silent()
        for key, value in (("threads", 1), ("mip_rel_gap", 0.0), ("time_limit", 15.0)):
            check(solver.setOptionValue(key, value))
        cols = np.flatnonzero(owner == worker)
        n = len(cols)
        check(solver.addCols(n, costs[cols], lo[cols], hi[cols], 0, [], [], []))
        check(
            solver.changeColsIntegrality(
                n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.uint8)
            )
        )
        offsets = [0]
        nz = []
        for i in ids:
            nz.extend(range(starts[i], starts[i + 1]))
            offsets.append(len(nz))
        check(
            solver.addRows(
                len(ids),
                rlo[ids],
                rhi[ids],
                len(nz),
                offsets,
                np.searchsorted(cols, indices[nz]),
                data[nz],
            )
        )
        check(solver.run())
        if solver.getModelStatus() != hp.HighsModelStatus.kOptimal:
            raise ValueError(f"unresolved worker {worker}")
        bound = solver.getInfo().mip_dual_bound
        if (
            abs(bound - round(bound)) > 1e-5
            or abs(solver.getObjectiveValue() - bound) > 1e-5
        ):
            raise ValueError(f"uncertain scaled cost for worker {worker}")
        lower += round(bound)
        print(f"{worker}\t{round(bound)}", flush=True)
    print(f"cover\t{constant:.0f}")
    print(f"total\t{lower:.0f}")
    if lower != expected or math.ceil(lower / SCALE) != rounded:
        raise ValueError(f"unexpected dual value {lower / SCALE}")


if __name__ == "__main__":
    main()
