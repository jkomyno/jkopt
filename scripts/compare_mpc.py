#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = ["clarabel==0.11.1", "numpy==2.5.5", "osqp==1.1.1", "scipy==1.18.1"]
# ///
"""Compare cached ADMM and sparse interior point on `conic export-mpc` TSV."""

import argparse
import csv
from pathlib import Path
from time import perf_counter_ns

import clarabel
import numpy as np
import osqp
from scipy import sparse


def load(path):
    with path.open(newline="") as file:
        records = csv.reader(file, delimiter="\t")
        _, vars_text, rows_text = next(records)
        variables, rows = int(vars_text), int(rows_text)
        triplets = {"a": [], "p": []}
        bounds, trace = [], []
        for tag, *fields in records:
            if tag in triplets:
                row, col, value = fields
                triplets[tag].append((int(row), int(col), float(value)))
            elif tag == "bounds":
                bounds.append([float(field) for field in fields])
            elif tag == "rhs":
                trace.append([float(field) for field in fields])
            else:
                raise ValueError(f"unknown export record {tag!r}")
    matrices = []
    for tag, shape in [("a", (rows, variables)), ("p", (variables, variables))]:
        row, col, value = zip(*triplets[tag])
        matrices.append(sparse.csc_matrix((value, (row, col)), shape=shape))
    return (*matrices, *np.asarray(bounds).T, np.asarray(trace))


def references(a, p, lo, hi, initial, rho):
    n = p.shape[0]
    bounded = np.isfinite(lo) & np.isfinite(hi)
    if np.any(np.isfinite(lo) != np.isfinite(hi)):
        raise ValueError("expected boxed inputs and free states")
    finite_lo, finite_hi = lo[bounded], hi[bounded]
    identity = sparse.eye(n, format="csr")[bounded].tocsc()
    upper_triangle = sparse.triu(p, format="csc")
    zero = np.zeros(n)
    eps = 1e-6

    admm = osqp.OSQP()
    admm.setup(
        P=upper_triangle,
        q=zero,
        A=sparse.vstack((a, identity), format="csc"),
        l=np.r_[initial, finite_lo],
        u=np.r_[initial, finite_hi],
        eps_abs=eps,
        eps_rel=eps,
        adaptive_rho=False,
        rho=rho,
        verbose=False,
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.presolve_enable = False
    settings.max_threads = 1
    settings.tol_gap_abs = eps
    settings.tol_gap_rel = eps
    settings.tol_feas = eps
    ipm = clarabel.DefaultSolver(
        upper_triangle,
        zero,
        sparse.vstack((a, identity, -identity), format="csc"),
        np.r_[initial, finite_hi, -finite_lo],
        [clarabel.ZeroConeT(len(initial)), clarabel.NonnegativeConeT(2 * identity.shape[0])],
        settings,
    )

    def solve_admm(rhs):
        admm.update(l=np.r_[rhs, finite_lo], u=np.r_[rhs, finite_hi])
        solution = admm.solve(raise_error=False)
        if solution.info.status_val != 1:
            raise ValueError(f"OSQP {solution.info.status}")
        return solution.x, solution.y[: len(rhs)], solution.y[len(rhs) :]

    def solve_ipm(rhs):
        ipm.update(b=np.r_[rhs, finite_hi, -finite_lo])
        solution = ipm.solve()
        if solution.status != clarabel.SolverStatus.Solved:
            raise ValueError(f"Clarabel {solution.status}")
        dual = np.asarray(solution.z)
        upper, lower = np.split(dual[len(rhs) :], 2)
        return np.asarray(solution.x), dual[: len(rhs)], upper - lower

    return bounded, (solve_admm, solve_ipm)


def verify(a, p, lo, hi, bounded, rhs, solution):
    x, y, box_y = solution
    if any(not np.isfinite(values).all() for values in solution):
        raise ValueError("reference result is not finite")
    activity = a @ x
    px = p @ x
    objective = x @ px / 2
    box_x = x[bounded]
    stationarity = px + a.T @ y
    stationarity[bounded] += box_y
    dual = -objective - rhs @ y - np.where(box_y >= 0, hi[bounded], lo[bounded]) @ box_y
    primal_error = np.linalg.norm(np.r_[activity - rhs, box_x - np.clip(box_x, lo[bounded], hi[bounded])])
    residual = max(
        primal_error / (1.0 + np.linalg.norm(rhs)),
        np.linalg.norm(stationarity),
        abs(objective - dual) / (1.0 + abs(objective) + abs(dual)),
    )
    if not np.isfinite(residual) or residual > 1e-4:
        raise ValueError(f"reference result fails common residual check: {residual:.4e}")
    return objective, residual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--rho", type=float, default=3.0)
    parser.add_argument("--skip", type=int, default=0, help="replay frames reserved for calibration")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("round count must be positive")
    if not np.isfinite(args.rho) or args.rho <= 0.0:
        parser.error("rho must be positive and finite")
    a, p, lo, hi, trace = load(args.export)
    if not 0 <= args.skip < len(trace) - 1:
        parser.error("export needs a cold frame and at least one retained replay frame")
    replay = trace[1 + args.skip :]
    names = [f"osqp-{osqp.__version__}-rho{args.rho:g}", f"clarabel-{clarabel.__version__}"]
    print("round\tsolver\tvars\twarm_solves\tp50_ms\tp95_ms\tp99_ms\tworst_residual\tworst_objective_delta")
    for round_index in range(args.rounds):
        bounded, solvers = references(a, p, lo, hi, trace[0], args.rho)
        times = ([], [])
        worst = [0.0, 0.0]
        max_delta = 0.0
        for solver in solvers:
            verify(a, p, lo, hi, bounded, trace[0], solver(trace[0]))
        for sample, rhs in enumerate(replay):
            costs = [0.0, 0.0]
            first = (round_index + sample) % 2
            for index in (first, 1 - first):
                start = perf_counter_ns()
                result = solvers[index](rhs)
                times[index].append((perf_counter_ns() - start) / 1e6)
                costs[index], residual = verify(a, p, lo, hi, bounded, rhs, result)
                worst[index] = max(worst[index], residual)
            max_delta = max(max_delta, abs(costs[0] - costs[1]) / max(1.0, abs(costs[1])))
        if max_delta > 1e-4:
            raise ValueError(f"objectives differ by {max_delta:.4e}")
        for index, (p50, p95, p99) in enumerate(np.quantile(times, [0.5, 0.95, 0.99], axis=1).T):
            print(
                f"{round_index + 1}\t{names[index]}\t{p.shape[0]}\t{len(replay)}\t"
                f"{p50:.6f}\t{p95:.6f}\t{p99:.6f}\t{worst[index]:.4e}\t{max_delta:.4e}"
            )


if __name__ == "__main__":
    main()
