# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5"]
# ///
"""Fetch selected continuous convex QPs and verify the generated QPS files."""

import argparse
import csv
import io
from dataclasses import dataclass
from math import inf, isfinite

import numpy as np
from fetch_benchmarks import ROOT, download, fetch_maros, sha256

CACHE = ROOT / ".cache/benchmarks/convex"
MPC = "https://raw.githubusercontent.com/qpsolvers/mpc_qpbenchmark/954906ac1f48b77e84a5bc314b7c2f00fb0d4ebc/data"
QPLIB = "https://qplib.zib.de/qplib"
# The same commit is a submodule, read when checked out.
MPC_SUBMODULE = ROOT / "benchmarks/corpora/mpc_qpbenchmark/data"


@dataclass
class QP:
    cost: np.ndarray
    hessian: list[tuple[int, int, float]]
    matrix: list[tuple[int, int, float]]
    lhs: np.ndarray
    rhs: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


def read_mpc(name, data):
    with np.load(io.BytesIO(data), allow_pickle=False) as z:
        p, cost, g, rhs = z["P"], z["q"], z["G"], z["h"]
        if not np.array_equal(p, p.T):
            raise ValueError("asymmetric MPC Hessian")
        hessian = [(i, j, p[i, j]) for i, j in zip(*np.nonzero(np.tril(p)))]
        lhs = np.full_like(rhs, -inf)
        if name.startswith("quadcmpc"):
            g = np.vstack((g, z["A"]))
            lhs = np.r_[lhs, z["b"]]
            rhs = np.r_[rhs, z["b"]]
            lower, upper = z["lb"], z["ub"]
        else:
            # Pinned walking and balancing files store absent A, b, lb, ub as pickled None.
            lower, upper = np.full_like(cost, -inf), np.full_like(cost, inf)
        matrix = [(i, j, g[i, j]) for i, j in zip(*np.nonzero(g))]
        return QP(cost, hessian, matrix, lhs, rhs, lower, upper)


def read_qplib(name, data):
    fields = (line.split("#", 1)[0].strip() for line in io.StringIO(data.decode()))
    if (
        next(fields) != name.upper()
        or next(fields) not in ("CCL", "DCL")
        or next(fields) != "minimize"
    ):
        raise ValueError(
            "expected a continuous convex minimization with linear constraints"
        )
    n, m = int(next(fields)), int(next(fields))

    def triplets():
        for _ in range(int(next(fields))):
            i, j, v = next(fields).split()
            yield int(i) - 1, int(j) - 1, float(v)

    def vector(size, infinity=inf):
        values = np.full(size, float(next(fields)))
        for _ in range(int(next(fields))):
            i, v = next(fields).split()
            values[int(i) - 1] = float(v)
        values[values >= infinity] = inf
        values[values <= -infinity] = -inf
        return values

    # QPLIB applies 1/2 x'Qx to a triangle. QUADOBJ mirrors that triangle.
    hessian = [(i, j, v if i == j else v / 2) for i, j, v in triplets()]
    cost = vector(n)
    if float(next(fields)) != 0:
        raise ValueError("unexpected offset")
    matrix = list(triplets())
    infinity = float(next(fields))
    lhs, rhs = vector(m, infinity), vector(m, infinity)
    return QP(cost, hessian, matrix, lhs, rhs, vector(n, infinity), vector(n, infinity))


def qps(name, qp):
    lines = [f"NAME {name}", "ROWS", " N cost"]
    rhs = []
    for i, (lo, hi) in enumerate(zip(qp.lhs, qp.rhs, strict=True)):
        if lo == hi:
            kind, value = "E", hi
        elif lo == -inf:
            kind, value = "L", hi
        elif hi == inf:
            kind, value = "G", lo
        else:
            raise ValueError("unexpected ranged constraint")
        lines.append(f" {kind} r{i}")
        rhs.append(f" rhs r{i} {value}")
    columns = [[f" x{j} cost {v}"] for j, v in enumerate(qp.cost)]
    for i, j, value in qp.matrix:
        columns[j].append(f" x{j} r{i} {value}")
    lines.append("COLUMNS")
    for column in columns:
        lines.extend(column)
    lines.extend(["RHS", *rhs, "BOUNDS"])
    for j, (lo, hi) in enumerate(zip(qp.lower, qp.upper, strict=True)):
        lines.append(f" LO b x{j} {lo}" if isfinite(lo) else f" MI b x{j}")
        if isfinite(hi):
            lines.append(f" UP b x{j} {hi}")
    lines.append("QUADOBJ")
    for i, j, value in sorted(qp.hessian, key=lambda item: item[1]):
        lines.append(f" x{j} x{i} {value}")
    lines.append("ENDATA")
    return ("\n".join(lines) + "\n").encode()


def fetch(row):
    name, digest = row["name"], row["source_sha256"]
    path = CACHE / f"{name}.qps"
    if path.exists() and sha256(path.read_bytes()) == row["sha256"]:
        return
    if row["suite"] == "maros":
        source = CACHE.parent / "maros" / path.name
        if (
            not source.exists() or sha256(source.read_bytes()) != digest
        ) and fetch_maros():
            raise ValueError("Maros download failed")
        data = source.read_bytes()
    else:
        if row["suite"] == "mpc":
            url, convert = f"{MPC}/{name.upper()}.npz", read_mpc
        else:
            url, convert = f"{QPLIB}/{name.upper()}.qplib", read_qplib
        local = MPC_SUBMODULE / f"{name.upper()}.npz"
        if row["suite"] == "mpc" and local.exists():
            raw = local.read_bytes()
            if sha256(raw) != digest:
                raise ValueError(f"{local}: checksum mismatch")
        else:
            raw = download(url, digest)
        data = qps(name, convert(name, raw))
    if sha256(data) != row["sha256"]:
        raise ValueError(f"{name}: QPS checksum mismatch")
    path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tier", type=int, choices=(1, 2, 3), default=1, help="highest tier"
    )
    parser.add_argument("--suite", choices=("mpc", "qplib", "maros"))
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    with (ROOT / "benchmarks/convex.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row["tier"]) <= args.tier and args.suite in (None, row["suite"]):
                fetch(row)
                print(CACHE / (row["name"] + ".qps"))


if __name__ == "__main__":
    main()
