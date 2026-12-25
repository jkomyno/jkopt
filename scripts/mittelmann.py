# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["certifi==2026.11.20", "highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Run checked subsets of Mittelmann's nonconic suites. See benchmarks/mittelmann.md."""

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import bench_binary
import fetch_benchmarks
import fetch_stress

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import certifi
import highspy
import numpy as np
from scipy.sparse import csr_matrix

ROOT = fetch_benchmarks.ROOT
sys.path.insert(0, str(ROOT / "bench"))
import solve

CACHE = solve.ts.CACHE / "mittelmann"
SMOKE = {
    "lpfeas": ("qap15",),
    "lpopt": ("qap15",),
    "milp": ("enlight_hard", "markshare_4_0"),
    "qp": ("cvxqp1_s", "cvxqp2_l"),
    "nlp": ("bearing_400", "elec_400"),
}
AMPL = {
    "bearing_400": "c8cd29cb7ea59e82fb039f1590ddabac6a2dd3ec8b8da6b400856185fcc5d2fe",
    "elec_400": "bde03b3076c0eb1fe267f07af58a9284141d9cd04582765be3bfb6171c3d1eb1",
}
FIELDS = [
    "suite",
    "instance",
    "solver",
    "version",
    "device",
    "precision",
    "trial",
    "limit_s",
    "tolerance",
    "status",
    "solve_ms",
    "objective",
    "primal",
    "dual",
    "gap",
    "basis",
    "error",
    "checked",
    "accepted",
]


def cases(suite):
    if suite == "nlp":
        for name, digest in AMPL.items():
            yield {"name": name, "sha256": digest}, CACHE / f"{name}.mod.gz"
    elif suite in ("qp", "milp"):
        yield from solve.cases("maros" if suite == "qp" else "miplib", None)
    else:
        for case, path in solve.cases("stress", None):
            if case["suite"] == "lpfeas+lpopt":
                yield case, path
        with (ROOT / "benchmarks/mittelmann-lp.tsv").open() as source:
            for case in csv.DictReader(source, delimiter="\t"):
                yield dict(case, kind="lp", objective=""), CACHE / (case["name"] + ".mps")


def fetch(suite, case, path):
    if solve.digest_ok(case, path):
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    name = case["name"]
    if suite == "nlp":
        url = f"https://plato.asu.edu/ftp/ampl-nlp-source/{name}.mod.gz"
        path.write_bytes(fetch_benchmarks.download(url, case["sha256"]))
    elif suite == "qp":
        solve.fetch("maros", [name])
    elif suite == "milp":
        url = f"https://miplib.zib.de/WebData/instances/{name}.mps.gz"
        path.write_bytes(fetch_benchmarks.download(url, case["sha256"]))
    else:
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            fetch_stress.fetch(case, path.parent, Path(tmp))
    if not solve.digest_ok(case, path):
        raise ValueError(f"{path}: checksum mismatch")


def bearing(x):
    """Replay the two triangle sums in the AMPL source, including the fixed border."""
    n = 400
    v = np.pad(x.reshape(n, n), 1)
    hx, hy = 2 * np.pi / (n + 1), 20 / (n + 1)
    angle = hx * np.arange(n + 2)[:, None]
    w = (1 + 0.1 * np.cos(angle)) ** 3
    g = np.broadcast_to(-hx * hy * 0.1 * np.sin(angle), v.shape).copy()
    cost = np.sum(v * g)
    lo, hi = slice(None, -1), slice(1, None)
    for a, b, weight in [(lo, hi, w[lo] + 2 * w[hi]), (hi, lo, 2 * w[hi] + 2 * w[lo])]:
        for other, step in [((b, a), hx), ((a, b), hy)]:
            delta = v[a, a] - v[other]
            term = hx * hy / (6 * step**2) * weight * delta
            cost += 0.5 * np.sum(term * delta)
            g[a, a] += term
            g[other] -= term
    return cost, g[1:-1, 1:-1].ravel()


def electrons(x):
    p = x.reshape(400, 3)
    delta = p[:, None, :] - p[None, :, :]
    distance = np.linalg.norm(delta, axis=2)
    np.fill_diagonal(distance, np.inf)
    return 0.5 * np.sum(1 / distance), -(delta / distance[:, :, None] ** 3).sum(axis=1).ravel()


def check_nlp(name, point, reported, tolerance):
    x, gradient = np.fromfile(point, dtype="<f8").reshape(2, -1)
    if name == "bearing_400":
        cost, g = bearing(x)
        primal = max(0.0, -x.min())
        dual = np.abs(np.minimum(x, g)).max()
    else:
        cost, g = electrons(x)
        p, grad = x.reshape(-1, 3), g.reshape(-1, 3)
        norms = np.sum(p * p, axis=1)
        primal = np.abs(norms - 1).max()
        dual = np.abs(grad - p * (np.sum(grad * p, axis=1) / norms)[:, None]).max()
    if not (
        np.isfinite(cost)
        and math.isclose(cost, reported, rel_tol=1e-9, abs_tol=1e-9)
        and np.isfinite(g).all()
        and np.allclose(g, gradient, rtol=1e-9, atol=1e-9)
    ):
        raise ValueError("NLP objective or gradient mismatch")
    checked = all(math.isfinite(v) and v <= tolerance for v in (primal, dual))
    return {"primal": primal, "dual": dual, "checked": checked}


def basis_ok(h, lp, x, basis, tol):
    """Check nonbasic positions and ask HiGHS to factor the exact basic set."""
    b = highspy.HighsBasisStatus
    statuses = basis.col_status + basis.row_status
    if len(statuses) != len(x) + lp.num_row_ or statuses.count(b.kBasic) != lp.num_row_:
        return False
    a = lp.a_matrix_
    ax = csr_matrix((a.value_, a.index_, a.start_), shape=(lp.num_row_, lp.num_col_)) @ x
    values = np.r_[x, ax]
    ends = {
        b.kLower: np.r_[lp.col_lower_, lp.row_lower_],
        b.kUpper: np.r_[lp.col_upper_, lp.row_upper_],
        b.kZero: np.zeros(len(values)),
    }
    basic = set()
    for i, status in enumerate(statuses):
        if status == b.kBasic:
            basic.add(i if i < len(x) else len(x) - i - 1)
            continue
        if status == b.kZero and (
            math.isfinite(ends[b.kLower][i]) or math.isfinite(ends[b.kUpper][i])
        ):
            return False
        if status not in ends or not math.isclose(
            values[i], ends[status][i], abs_tol=tol, rel_tol=tol
        ):
            return False
    if h.setBasis(basis) != highspy.HighsStatus.kOk:
        return False
    status, indices = h.getBasicVariables()
    return status == highspy.HighsStatus.kOk and set(indices) == basic


def native(worker, task, path, limit, tolerance, point):
    if task == "elec_400":
        theta, phi = np.random.default_rng(861276191).random((2, 400)) * np.pi
        path = point.with_suffix(".initial")
        np.column_stack(
            (np.cos(2 * theta) * np.sin(phi), np.sin(2 * theta) * np.sin(phi), np.cos(phi))
        ).astype("<f8").tofile(path)
    run = subprocess.run(
        [worker, task, path, str(limit), str(tolerance), point],
        capture_output=True,
        timeout=30 + 3 * limit,
        text=True,
        check=False,
    )
    if run.returncode:
        raise ValueError(run.stderr.strip()[:300] or f"exit {run.returncode}")
    status, seconds, _, objective = run.stdout.strip().split("\t")
    return {"status": status, "solve_ms": 1000 * float(seconds), "objective": float(objective)}


def lpopt(worker, args, case, path, tmp):
    point = tmp / "lp.point"
    h, lp = solve.read_lp(SimpleNamespace(case=case, path=path))
    if args.solver == "jkopt":
        row = native(worker, "lpopt", path, args.limit, args.tolerance, point)
        if row["status"] != "Optimal":
            return row
        _, x, y = solve.netlib.read_point(point, lp)
        b = highspy.HighsBasisStatus
        decode = {"B": b.kBasic, "L": b.kLower, "U": b.kUpper, "F": b.kZero}
        statuses = [decode[s] for s in point.with_suffix(".basis").read_text()]
        basis = highspy.HighsBasis()
        basis.col_status, basis.row_status = statuses[: len(x)], statuses[len(x) :]
    else:
        opts = SimpleNamespace(time_limit=args.limit, tolerance=args.tolerance)
        status, seconds, x, y = solve.netlib.solve_highs(h, opts, "highs-simplex")
        row = {"status": status, "solve_ms": 1000 * seconds, "objective": h.getObjectiveValue()}
        if status != "Optimal":
            return row
        basis = h.getBasis()
    p, d, g, cost = solve.netlib.measure(lp, x, y)
    valid = basis_ok(h, lp, x, basis, args.tolerance)
    return dict(
        row,
        primal=p,
        dual=d,
        gap=g,
        basis=valid,
        checked=valid
        and all(math.isfinite(v) and v <= args.tolerance for v in (p, d, g))
        and math.isclose(cost, row["objective"], rel_tol=args.tolerance, abs_tol=args.tolerance),
    )


def measure(worker, args, case, path, tmp):
    if args.suite == "nlp":
        point = tmp / "nlp.point"
        row = native(worker, case["name"], path, args.limit, args.tolerance, point)
        return row | check_nlp(case["name"], point, row["objective"], args.tolerance)
    if args.suite == "lpopt":
        return lpopt(worker, args, case, path, tmp)
    row = solve.measure(args, case, path, tmp)
    row["status"] = row["raw_status"] or row["status"]
    if args.suite == "milp":
        row["checked"] = row["checked"] and bool((row.get("milp") or {}).get("reference_agrees"))
    return row


def accepted(row):
    return bool(
        row.get("checked")
        and not row.get("error")
        and (row["status"] in ("Optimal", "Converged")
             or (row.get("suite") == "milp" and row["status"] == "Infeasible"))
        and row.get("solve_ms") is not None
        and 0 <= row["solve_ms"] <= 1000 * row["limit_s"]
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=SMOKE, nargs="+", default=list(SMOKE))
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--only", nargs="+")
    select.add_argument("--full", action="store_true", help="all pinned members of selected suites")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--limit", type=float, default=1.0)
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--device", choices=("cpu", "wgpu", "cuda"), default="cpu")
    args = parser.parse_args()
    if args.rounds < 1 or not all(math.isfinite(v) and v > 0 for v in (args.limit, args.tolerance)):
        parser.error("rounds, limit and tolerance must be positive and finite")
    if args.device != "cpu" and set(args.suite) - {"lpfeas", "qp"}:
        parser.error("select --suite lpfeas qp for accelerator runs")
    jobs = [
        (s, c, path)
        for s in args.suite
        for c, path in cases(s)
        if args.full or c["name"] in (args.only or SMOKE[s])
    ]
    if missing := set(args.only or ()) - {c["name"] for _, c, _ in jobs}:
        parser.error(f"unknown instances {sorted(missing)}")
    if args.list:
        for suite, case, path in jobs:
            print(suite, case["name"], path.name, sep="\t")
        return
    os.environ["SSL_CERT_FILE"] = certifi.where()
    CACHE.mkdir(parents=True, exist_ok=True)
    precision = "f32" if args.device == "wgpu" else "f64"
    options = {"device": args.device, "precision": precision, "threads": 1}
    worker = None
    if any(s in ("lpopt", "nlp") for s, _, _ in jobs):
        worker = bench_binary.build(CACHE, "mittelmann", ["direct"])
    if any(s not in ("lpopt", "nlp") for s, _, _ in jobs) and (
        device := solve.prepare("jkopt", options)
    ):
        print(device, file=sys.stderr)
    writer = csv.DictWriter(
        sys.stdout, FIELDS, delimiter="\t", extrasaction="ignore", lineterminator="\n"
    )
    writer.writeheader()
    failed = False
    for trial in range(1, args.rounds + 1):
        for i, (suite, case, path) in enumerate(jobs):
            solvers = ["jkopt"] if suite == "nlp" else ["jkopt", "highs"]
            if (trial + i) % 2 == 0:
                solvers.reverse()
            for solver in solvers:
                config = (
                    options
                    if solver == "jkopt"
                    else {"device": "cpu", "precision": "f64", "threads": 1}
                )
                variant = f"{args.device}-{precision}" if solver == "jkopt" else "default"
                job = SimpleNamespace(
                    instance=case["name"],
                    suite=suite,
                    solver=solver,
                    variant=variant,
                    limit=args.limit,
                    tolerance=args.tolerance,
                    options=config,
                )
                row = dict(
                    suite=suite,
                    instance=case["name"],
                    solver=solver,
                    version=solve.version(solver),
                    **config,
                    limit_s=args.limit,
                    tolerance=args.tolerance,
                    trial=trial,
                    checked=False,
                )
                try:
                    fetch(suite, case, path)
                    with tempfile.TemporaryDirectory() as temp:
                        row.update(measure(worker, job, case, path, Path(temp)))
                except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
                    row.update(status="error", error=str(error))
                row["accepted"] = accepted(row)
                failed |= bool(row.get("error") or row["status"] in ("error", "unavailable"))
                writer.writerow(row)
                sys.stdout.flush()
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
