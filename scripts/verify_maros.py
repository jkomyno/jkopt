# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Read QPS independently with HiGHS and check exported jkopt solutions."""

import argparse
import csv
import hashlib
import tempfile
from pathlib import Path

import highspy
import numpy as np
from compare_netlib import ROOT, measure, read_point


def product(q, x):
    """Expand only the off-diagonal entries of the stored triangle."""
    if not q.dim_:
        return None
    if q.dim_ != len(x) or q.format_ != highspy.HessianFormat.kTriangular:
        raise ValueError("expected a triangular Hessian")
    j = np.repeat(np.arange(q.dim_), np.diff(q.start_))
    i, v = np.asarray(q.index_, dtype=int), np.asarray(q.value_)
    return (np.bincount(i, v * x[j], minlength=len(x))
            + np.bincount(j, v * x[i] * (i != j), minlength=len(x)))


def disambiguate_rhs(data):
    """Rename numeric RHS vector names that HiGHS mistakes for row names."""
    lines = data.splitlines(keepends=True)
    rhs = False
    for i, line in enumerate(lines):
        if line and not line[:1].isspace() and not line.startswith(b"*"):
            rhs = line.strip() == b"RHS"
        elif rhs:
            fields = line.split()
            # An odd field count means a vector name precedes row/value pairs.
            if len(fields) in (3, 5) and fields[0].isdigit():
                lines[i] = line.replace(fields[0], b"rhs_" + fields[0], 1)
    return b"".join(lines)


def restore_small_entries(data, lp, threshold):
    """Put back constraint entries that HiGHS drops below `small_matrix_value`."""
    rows = {name: i for i, name in enumerate(lp.row_names_)}
    cols = {name: j for j, name in enumerate(lp.col_names_)}
    n_rows, section, entries = set(), None, {}
    for line in data.decode().splitlines():
        if not line.strip() or line.startswith("*"):
            continue
        fields = line.split()
        if not line[:1].isspace():
            section = fields[0]
        elif section == "ROWS" and fields[0] == "N":
            n_rows.add(fields[1])
        elif section == "COLUMNS" and "'MARKER'" not in fields:
            for row, value in zip(fields[1::2], fields[2::2], strict=True):
                if row in n_rows:
                    continue
                key = rows[row], cols[fields[0]]
                if key in entries:
                    raise ValueError(f"duplicate entry {row} {fields[0]}")
                entries[key] = float(value)
    a = lp.a_matrix_
    starts, index, values = a.start_, a.index_, a.value_
    row = np.repeat(np.arange(lp.num_row_), np.diff(starts))
    if any(entries.get(key) != v for key, v in zip(zip(row.tolist(), index), values)):
        raise ValueError("HiGHS entry differs from COLUMNS")
    if len(entries) - len(values) != sum(abs(v) <= threshold for v in entries.values()):
        raise ValueError("HiGHS dropped entries above its threshold")
    keys = sorted(entries)
    a.start_ = np.searchsorted([i for i, _ in keys], np.arange(lp.num_row_ + 1)).tolist()
    a.index_ = [j for _, j in keys]
    a.value_ = [entries[key] for key in keys]


def load(data, path, shape):
    """Read QPS bytes with HiGHS and check the (rows, cols, nnz_a) shape."""
    path.write_bytes(disambiguate_rhs(data))  # HiGHS chooses the parser by extension.
    solver = highspy.Highs()
    solver.silent()
    if solver.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError("HiGHS could not read QPS")
    solver.ensureRowwise()
    lp = solver.getLp()
    if lp.sense_ != highspy.ObjSense.kMinimize or lp.integrality_:
        raise ValueError("expected a continuous minimization")
    if len(lp.a_matrix_.value_) != shape[2]:
        _, threshold = solver.getOptionValue("small_matrix_value")
        restore_small_entries(data, lp, threshold)
    if (lp.num_row_, lp.num_col_, len(lp.a_matrix_.value_)) != shape:
        raise ValueError("wrong QPS dimensions")
    return solver, lp


def read(case, path):
    """Load a manifest case after checking its digest."""
    data = (ROOT / ".cache/benchmarks/maros" / f"{case['name']}.qps").read_bytes()
    if hashlib.sha256(data).hexdigest() != case["sha256"]:
        raise ValueError("unexpected QPS digest")
    return load(data, path, tuple(int(case[key]) for key in ("rows", "cols", "nnz_a")))


def check(case, points, path):
    name = case["name"]
    solver, lp = read(case, path)
    _, x, y = read_point(points / f"{name}.tsv", lp)
    qx = product(solver.getModel().hessian_, np.asarray(x))
    primal, dual, gap, objective = measure(lp, x, y, qx)
    reference = float(case["objective"])
    return primal, dual, gap, objective, abs(objective - reference) / max(1, abs(reference))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("points", type=Path)
    parser.add_argument("--max-nnz", type=int, default=50_000)
    parser.add_argument("--tolerance", type=float, default=1e-4)
    args = parser.parse_args()
    count = passed = matched = 0
    print("name\tprimal\tdual\tgap\tobjective\treference_error")
    with tempfile.TemporaryDirectory() as directory, (ROOT / "benchmarks/maros.tsv").open() as f:
        for case in csv.DictReader(f, delimiter="\t"):
            if int(case["nnz_a"]) + int(case["nnz_q"]) >= args.max_nnz:
                continue
            count += 1
            try:
                result = check(case, args.points, Path(directory) / "case.mps")
            except (OSError, ValueError) as e:
                print(case["name"], e, sep="\t")
                continue
            print(case["name"], *result, sep="\t")
            if np.isfinite(result).all() and max(result[:3]) <= args.tolerance:
                passed += 1
                matched += int(result[-1] <= 0.01)
    print(f"KKT {passed}/{count}, KKT and reference within 1% {matched}/{count}")
    return int(not count or passed != count)


if __name__ == "__main__":
    raise SystemExit(main())
