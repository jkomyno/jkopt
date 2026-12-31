# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "clarabel==0.11.1", "highspy==1.16.1", "numpy==2.5.5", "osqp==1.1.3",
#     "piqp==0.8.2", "proxsuite==0.8.4", "scipy==1.18.1",
# ]
# ///
"""Compare fresh one-thread Maros–Mészáros QP solves with one independent KKT check."""

import argparse
import csv
import math
import multiprocessing
import os
import subprocess
import sys
import tempfile
from contextlib import ExitStack
from importlib.metadata import version
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import NamedTuple

import bench_binary
import numpy as np
from compare_netlib import ROOT, Score, measure, read_point
from scipy import sparse
from verify_maros import product, read

SOLVERS = ("jkopt", "clarabel", "piqp", "proxqp", "osqp")
PACKAGES = {"gurobi": "gurobipy", "clarabel": "clarabel", "piqp": "piqp",
            "proxqp": "proxsuite", "osqp": "osqp"}
GRACE = 1.0  # seconds past the limit before a solver without a time limit is killed


class Qp(NamedTuple):
    """min c'x + x'Px/2 subject to row_lo <= Ax <= row_hi and col_lo <= x <= col_hi."""

    p: sparse.csc_matrix
    c: np.ndarray
    a: sparse.csr_matrix
    row_lo: np.ndarray
    row_hi: np.ndarray
    col_lo: np.ndarray
    col_hi: np.ndarray


def problem(lp, hessian):
    n, m = lp.num_col_, lp.num_row_
    a = lp.a_matrix_
    if hessian.dim_:
        lower = sparse.csc_matrix((hessian.value_, hessian.index_, hessian.start_), shape=(n, n))
        p = (lower + lower.T - sparse.diags(lower.diagonal())).tocsc()
    else:
        p = sparse.csc_matrix((n, n))
    return Qp(p, np.asarray(lp.col_cost_), sparse.csr_matrix((a.value_, a.index_, a.start_), (m, n)),
              *(np.asarray(v, dtype=float) for v in (lp.row_lower_, lp.row_upper_,
                                                    lp.col_lower_, lp.col_upper_)))


def rows(qp):
    """Split rows into equalities and the rest with at least one finite side."""
    equal = np.isfinite(qp.row_lo) & (qp.row_lo == qp.row_hi)
    return equal, ~equal & (np.isfinite(qp.row_lo) | np.isfinite(qp.row_hi))


def clarabel_solver(qp, tol, rel, limit):
    import clarabel

    n, m = qp.a.shape[1], qp.a.shape[0]
    equal, _ = rows(qp)
    upper = ~equal & np.isfinite(qp.row_hi)
    lower = ~equal & np.isfinite(qp.row_lo)
    fixed = np.isfinite(qp.col_lo) & (qp.col_lo == qp.col_hi)
    col_hi = ~fixed & np.isfinite(qp.col_hi)
    col_lo = ~fixed & np.isfinite(qp.col_lo)
    eye = sparse.eye(n, format="csr")
    blocks = [qp.a[equal], eye[fixed], qp.a[upper], -qp.a[lower], eye[col_hi], -eye[col_lo]]
    a = sparse.vstack(blocks, format="csc")
    b = np.r_[qp.row_lo[equal], qp.col_lo[fixed], qp.row_hi[upper], -qp.row_lo[lower],
              qp.col_hi[col_hi], -qp.col_lo[col_lo]]
    zero = equal.sum() + fixed.sum()
    cones = [cone(int(size)) for cone, size in ((clarabel.ZeroConeT, zero),
                                               (clarabel.NonnegativeConeT, a.shape[0] - zero))
             if size]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.time_limit = limit
    settings.tol_feas = settings.tol_gap_abs = tol
    settings.tol_gap_rel = rel
    p = sparse.triu(qp.p, format="csc")

    def run():
        return clarabel.DefaultSolver(p, qp.c, a, b, cones, settings).solve()

    def point(solution):
        z = np.split(np.asarray(solution.z), np.cumsum([block.shape[0] for block in blocks]))
        y = np.zeros(m)
        y[equal] = -z[0]
        y[upper] -= z[2]
        y[lower] += z[3]
        return str(solution.status), solution.status == clarabel.SolverStatus.Solved, solution.x, y

    return run, point


def piqp_solver(qp, tol, rel, limit):
    import piqp

    equal, inequal = rows(qp)
    solver = piqp.SparseSolver()
    settings = solver.settings
    settings.verbose = False
    settings.num_threads = 1
    settings.eps_abs = settings.eps_duality_gap_abs = tol
    settings.eps_rel = settings.eps_duality_gap_rel = rel
    settings.check_duality_gap = True
    p = sparse.triu(qp.p, format="csc")
    a, g = qp.a[equal].tocsc(), qp.a[inequal].tocsc()

    def run():
        solver.setup(p, qp.c, a, qp.row_lo[equal], g, qp.row_lo[inequal], qp.row_hi[inequal],
                     qp.col_lo, qp.col_hi)
        return solver.solve()

    def point(status):
        result = solver.result
        y = np.zeros(qp.a.shape[0])
        y[equal] = -np.asarray(result.y)
        y[inequal] = np.asarray(result.z_l) - np.asarray(result.z_u)
        return status.name, status == piqp.PIQP_SOLVED, result.x, y

    return run, point


def proxqp_solver(qp, tol, rel, limit):
    from proxsuite import proxqp

    n = qp.a.shape[1]
    equal, inequal = rows(qp)
    bounded = np.isfinite(qp.col_lo) | np.isfinite(qp.col_hi)
    a = qp.a[equal].tocsc()
    c = sparse.vstack((qp.a[inequal], sparse.eye(n, format="csr")[bounded]), format="csc")
    lower, upper = np.r_[qp.row_lo[inequal], qp.col_lo[bounded]], np.r_[qp.row_hi[inequal],
                                                                       qp.col_hi[bounded]]
    solver = proxqp.sparse.QP(n, a.shape[0], c.shape[0])
    settings = solver.settings
    settings.verbose = False
    settings.eps_abs = settings.eps_duality_gap_abs = tol
    settings.eps_rel = settings.eps_duality_gap_rel = rel
    settings.check_duality_gap = True

    def run():
        solver.init(qp.p, qp.c, a, qp.row_lo[equal], c, lower, upper)
        solver.solve()
        return solver.results

    def point(results):
        status = results.info.status
        y = np.zeros(qp.a.shape[0])
        y[equal] = -np.asarray(results.y)
        y[inequal] = -np.asarray(results.z)[:inequal.sum()]
        return status.name, status == proxqp.QPSolverOutput.PROXQP_SOLVED, results.x, y

    return run, point


def osqp_solver(qp, tol, rel, limit):
    import osqp

    n, m = qp.a.shape[1], qp.a.shape[0]
    bounded = np.isfinite(qp.col_lo) | np.isfinite(qp.col_hi)
    a = sparse.vstack((qp.a, sparse.eye(n, format="csr")[bounded]), format="csc")
    lower, upper = np.r_[qp.row_lo, qp.col_lo[bounded]], np.r_[qp.row_hi, qp.col_hi[bounded]]
    p = sparse.triu(qp.p, format="csc")

    def run():
        solver = osqp.OSQP()
        solver.setup(p, qp.c, a, lower, upper, eps_abs=tol, eps_rel=rel, time_limit=limit,
                     verbose=False)
        return solver.solve(raise_error=False)

    def point(result):
        status = result.info.status_val
        return (result.info.status, status == osqp.SolverStatus.OSQP_SOLVED, result.x,
                -np.asarray(result.y)[:m])

    return run, point


def gurobi_solver(qp, tol, rel, limit, stack):
    """Optional gurobipy adapter. Preserve ranged rows by adding both finite sides."""
    import gurobipy as gp

    equal, other = rows(qp)
    blocks = [(equal, "=", qp.row_lo), (other & np.isfinite(qp.row_lo), ">", qp.row_lo),
              (other & np.isfinite(qp.row_hi), "<", qp.row_hi)]
    # Gurobi uses an absolute feasibility tolerance and a relative barrier gap.
    # The independent KKT check remains identical for all solvers.
    env = stack.enter_context(gp.Env(empty=True))
    env.setParam("OutputFlag", 0)
    env.start()

    def run():
        model = stack.enter_context(gp.Model(env=env))
        model.Params.Threads = 1
        model.Params.TimeLimit = limit
        model.Params.FeasibilityTol = model.Params.OptimalityTol = max(1e-9, min(tol, 1e-2))
        model.Params.BarConvTol = min(tol, 1.0)
        model.Params.NonConvex = 0
        x = model.addMVar(len(qp.c), lb=qp.col_lo, ub=qp.col_hi)
        model.setObjective(0.5 * (x @ qp.p @ x) + qp.c @ x)
        constraints = [(mask, model.addMConstr(qp.a[mask], x, sense, rhs[mask]))
                       for mask, sense, rhs in blocks if mask.any()]
        try:
            model.optimize()
        except gp.GurobiError as exc:
            if exc.errno == gp.GRB.Error.SIZE_LIMIT_EXCEEDED:
                return None
            raise
        return model, x, constraints

    def point(result):
        if result is None:
            return "LicenseLimit", False, None, None
        model, x, constraints = result
        if model.Status != gp.GRB.OPTIMAL:
            return f"GurobiStatus{model.Status}", False, None, None
        y = np.zeros(len(qp.row_lo))
        for mask, block in constraints:
            y[mask] += block.Pi
        return "Optimal", True, x.X, y

    return run, point


ADAPTERS = {"clarabel": clarabel_solver, "piqp": piqp_solver,
            "proxqp": proxqp_solver, "osqp": osqp_solver}


def solve(name, qp, tol, rel, limit, ready=lambda: None):
    """Time solver setup and solve, then map duals to jkopt's row convention."""
    with ExitStack() as stack:
        if name == "gurobi":
            run, point = gurobi_solver(qp, tol, rel, limit, stack)
        else:
            run, point = ADAPTERS[name](qp, tol, rel, limit)
        ready()
        start = perf_counter()
        raw = run()
        seconds = perf_counter() - start
        status, ok, x, y = point(raw)
    if x is None:
        return status, False, seconds, None, None
    return status, ok, seconds, np.asarray(x, dtype=float), np.asarray(y, dtype=float)


def serve(connection, name):
    """Solve cases sent by the parent; reading and conversion stay outside the timer."""
    with tempfile.TemporaryDirectory() as tmp:
        while (job := connection.recv()) is not None:
            case, tol, rel, limit = job
            try:
                solver, lp = read(case, Path(tmp) / "case.mps")
                qp = problem(lp, solver.getModel().hessian_)
                connection.send(solve(name, qp, tol, rel, limit, lambda: connection.send("ready")))
            except Exception as error:  # noqa: BLE001 - report any solver failure as a status
                connection.send((f"Error: {error}", False, math.inf, None, None))


class Worker:
    """A persistent child process per solver, killed when a solve overruns."""

    def __init__(self, name):
        self.name, self.process = name, None

    def start(self):
        self.connection, child = multiprocessing.Pipe()
        self.process = multiprocessing.get_context("spawn").Process(
            target=serve, args=(child, self.name), daemon=True)
        self.process.start()

    def stop(self):
        self.process.kill()
        self.process.join()
        self.process = None

    def solve(self, case, options):
        if self.process is None:
            self.start()
        rel = options.tolerance if options.relative else 0.0
        try:
            self.connection.send((case, options.tolerance, rel, options.time_limit))
            # Imports, model conversion and adapter setup precede the timer.
            # A failed worker must not block the remaining cases indefinitely.
            if not self.connection.poll(3 * options.time_limit + 30):
                self.stop()
                return "SetupTimeout", False, math.inf, None, None
            message = self.connection.recv()
            if message != "ready":
                return message
            if not self.connection.poll(options.time_limit + GRACE):
                self.stop()
                return "Killed", False, math.inf, None, None
            return self.connection.recv()
        except (EOFError, OSError):
            self.stop()
            return "Crashed", False, math.inf, None, None


def run_jkopt(binary, case, lp, options):
    with tempfile.TemporaryDirectory() as tmp:
        command = [binary, "--method", "auto", "--only", case["name"], "--max-nnz", str(10**12),
                   "--time-limit", str(options.time_limit), "--tolerance", str(options.tolerance),
                   "--points", tmp]
        try:  # The harness enforces the limit; this only guards against a hang.
            result = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE,
                                    stderr=subprocess.DEVNULL, text=True, check=False,
                                    timeout=3 * options.time_limit + 30)
        except subprocess.TimeoutExpired:
            return "Killed", False, math.inf, None, None
        row = next(csv.DictReader(result.stdout.splitlines(), delimiter="\t"), None)
        status = row["status"] if row else f"Exit {result.returncode}"
        path = Path(tmp) / f"{case['name']}.tsv"
        if not path.exists():
            return status, False, math.inf, None, None
        seconds, x, y = read_point(path, lp)
        return status, status == "Optimal", seconds, x, y


def score(lp, hessian, case, result, options):
    status, ok, seconds, x, y = result
    if x is None:
        primal = dual = gap = objective = math.inf
    else:
        x = np.asarray(x, dtype=float)
        primal, dual, gap, objective = measure(lp, x, y, product(hessian, x))
    reference = float(case["objective"])
    error = abs(objective - reference) / max(1, abs(reference))
    verified = (ok and 0 <= seconds <= options.time_limit
                and all(math.isfinite(v) and v <= options.tolerance for v in (primal, dual, gap)))
    return Score(status, seconds, primal, dual, gap, objective, error, verified)


def sgm10(rows, limit):
    """Shifted geometric mean with a 10 s shift; a failure costs the time limit."""
    total = sum(math.log1p((row.seconds if row.verified else limit) / 10) for row in rows)
    return 10 * math.expm1(total / len(rows))


def summarize(samples, options):
    rounds = range(options.rounds)
    for name, cases in samples.items():
        per_round = [[rows[r] for rows in cases.values()] for r in rounds]
        counts = [sum(row.verified for row in rows) for rows in per_round]
        times = [sgm10(rows, options.time_limit) for rows in per_round]
        always = sum(all(row.verified for row in rows) for rows in cases.values())
        print(f"{name}: verified {counts} of {len(cases)} per round, {always} in every round, "
              f"SGM10 {[round(t, 4) for t in times]} s, median {median(times):.4f} s",
              file=sys.stderr)
    common = [key for key in next(iter(samples.values()))
              if all(all(row.verified for row in solver[key]) for solver in samples.values())]
    if common:
        for name, cases in samples.items():
            times = [sgm10([cases[key][r] for key in common], options.time_limit) for r in rounds]
            print(f"{name}: median SGM10 {median(times):.4f} s on {len(common)} models every "
                  "solver verified in every round", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", help="model names")
    parser.add_argument("--max-nnz", type=int, default=2_300_000)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--time-limit", type=float, default=10.0)
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--relative", action="store_true",
                        help="also set relative tolerances to --tolerance (default 0)")
    parser.add_argument("--solvers", nargs="+", choices=(*SOLVERS, "gurobi"), default=list(SOLVERS),
                        help="include Gurobi via uv run --with gurobipy")
    parser.add_argument("--baseline", type=Path, help="also run a saved Maros bench executable")
    parser.add_argument("--candidate", type=Path, help="use a saved executable for jkopt")
    options = parser.parse_args()
    binaries = {}
    if options.candidate:
        if "jkopt" not in options.solvers:
            parser.error("--candidate requires jkopt in --solvers")
        binaries["jkopt"] = options.candidate.resolve()
    if options.baseline:
        binaries["baseline"] = options.baseline.resolve()
        options.solvers.insert(0, "baseline")
    if options.rounds < 1 or not all(math.isfinite(v) and v > 0
                                     for v in (options.time_limit, options.tolerance)):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    if len(set(options.solvers)) != len(options.solvers):
        parser.error("duplicate solver")
    with (ROOT / "benchmarks/maros.tsv").open() as f:
        cases = [case for case in csv.DictReader(f, delimiter="\t")
                 if int(case["nnz_a"]) + int(case["nnz_q"]) < options.max_nnz
                 and (options.only is None or case["name"] in options.only)]
    if not cases:
        parser.error("no matching model")
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "RAYON_NUM_THREADS"):
        os.environ[variable] = "1"  # Inherited by every solver process.
    versions = {name: version(PACKAGES[name]) for name in options.solvers if name in PACKAGES}
    print(f"python {sys.version.split()[0]}, {versions}", file=sys.stderr)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "solver", "name", "tolerance", "relative", "limit", *Score._fields])
    samples = {name: {case["name"]: [] for case in cases} for name in options.solvers}
    workers = {name: Worker(name) for name in versions}
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if "jkopt" in options.solvers and "jkopt" not in binaries:
            binaries["jkopt"] = bench_binary.build(directory, "maros", ["direct"])
        for trial in range(options.rounds):
            for index, case in enumerate(cases):
                solver, lp = read(case, directory / "case.mps")
                hessian = solver.getModel().hessian_
                shift = (trial + index) % len(options.solvers)
                for name in options.solvers[shift:] + options.solvers[:shift]:
                    result = (run_jkopt(binaries[name], case, lp, options) if name in binaries
                              else workers[name].solve(case, options))
                    row = score(lp, hessian, case, result, options)
                    samples[name][case["name"]].append(row)
                    writer.writerow([trial + 1, name, case["name"], options.tolerance,
                                     options.relative, options.time_limit, *row])
                    sys.stdout.flush()
    for worker in workers.values():
        if worker.process is not None:
            worker.connection.send(None)
            worker.process.join()
    summarize(samples, options)


if __name__ == "__main__":
    main()
