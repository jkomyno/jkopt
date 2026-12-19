"""CVXPY conic solver backend for jkopt."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy import sparse

import cvxpy.settings as s
from cvxpy.constraints import SOC
from cvxpy.reductions.solution import Solution as CvxSolution, failure_solution
from cvxpy.reductions.solvers import utilities
from cvxpy.reductions.solvers.conic_solvers.conic_solver import ConicSolver

from .solver import Problem, SecondOrderCone, Solver
from .types import Settings, Status


STATUS_MAP = {
    Status.OPTIMAL: s.OPTIMAL,
    Status.INFEASIBLE: s.INFEASIBLE,
    Status.UNBOUNDED: s.UNBOUNDED,
    Status.ITERATION_LIMIT: s.USER_LIMIT,
    Status.TIME_LIMIT: s.USER_LIMIT,
    Status.INTERRUPTED: s.USER_LIMIT,
    Status.NUMERICAL_ERROR: s.SOLVER_ERROR,
    Status.DEVICE_ERROR: s.SOLVER_ERROR,
}


class JKOPT(ConicSolver):
    """CVXPY interface to jkopt for LP and SOCP conic programs.

    Pass an instance of this class to ``prob.solve(solver=JKOPT())`` or call
    ``register_cvxpy_solver()`` to use ``prob.solve(solver="JKOPT")``.
    """

    MIP_CAPABLE = False
    SUPPORTED_CONSTRAINTS = ConicSolver.SUPPORTED_CONSTRAINTS + [SOC]
    REQUIRES_CONSTR = False

    def name(self) -> str:
        return "JKOPT"

    def import_solver(self) -> None:
        return None

    def supports_quad_obj(self) -> bool:
        """jkopt natively supports convex quadratic objectives."""
        return True

    def cite(self, data: dict[str, Any]) -> str:
        """Return citation text for jkopt."""
        return "jkopt: https://github.com/jkomyno/jkopt"

    def apply(self, problem: Any) -> tuple[dict[str, Any], dict[str, Any]]:
        data, inv_data = super().apply(problem)
        return data, inv_data

    def invert(self, solution: dict[str, Any], inverse_data: Any) -> CvxSolution:
        status = solution["status"]
        attr = solution.get("attr", {})
        dims = inverse_data[ConicSolver.DIMS]
        y = solution.get("y")
        if y is not None:
            zero_idx = int(dims.zero)
            eq_dual = utilities.get_dual_values(
                y[:zero_idx],
                utilities.extract_dual_value,
                inverse_data[self.EQ_CONSTR],
            )
            ineq_dual = utilities.get_dual_values(
                y[zero_idx:],
                utilities.extract_dual_value,
                inverse_data[self.NEQ_CONSTR],
            )
            dual_vars = eq_dual | ineq_dual
        else:
            dual_vars = {}

        if status in s.SOLUTION_PRESENT:
            opt_val = solution["value"] + inverse_data[s.OFFSET]
            primal_vars = {inverse_data[self.VAR_ID]: solution["x"]}
            return CvxSolution(status, opt_val, primal_vars, dual_vars, attr)
        return failure_solution(status, attr, dual_vars)

    def solve_via_data(
        self,
        data: dict[str, Any],
        warm_start: bool,
        verbose: bool,
        solver_opts: dict[str, Any],
        feval_dict: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        c = np.ascontiguousarray(data[s.C], dtype=np.float64)
        b = np.ascontiguousarray(data[s.B], dtype=np.float64)
        a_csr = sparse.csr_matrix(data[s.A], dtype=np.float64).copy()
        dims = data[s.DIMS]

        n = int(c.size)
        m = int(b.size)
        row_lo = np.full(m, -math.inf, dtype=np.float64)
        row_hi = np.full(m, math.inf, dtype=np.float64)

        n_zero = int(dims.zero)
        n_nonneg = int(dims.nonneg)
        if n_zero:
            row_lo[:n_zero] = b[:n_zero]
            row_hi[:n_zero] = b[:n_zero]
        if n_nonneg:
            row_hi[n_zero : n_zero + n_nonneg] = b[n_zero : n_zero + n_nonneg]

        soc_row = n_zero + n_nonneg
        cones: list[SecondOrderCone] = []
        soc_dims = [int(d) for d in dims.soc]
        if soc_dims:
            # CVXPY encodes A x + s = b, s in SOC. jkopt encodes (-A) x + b in SOC.
            scale = np.ones(m, dtype=np.float64)
            scale[soc_row:] = -1.0
            a_csr = sparse.diags(scale, format="csr") @ a_csr
            for d in soc_dims:
                offset = np.ascontiguousarray(b[soc_row : soc_row + d], dtype=np.float64)
                cones.append(SecondOrderCone(soc_row, offset))
                soc_row += d

        p_csr = None
        if s.P in data and data[s.P] is not None:
            p_csr = sparse.csr_matrix(data[s.P], dtype=np.float64).copy()
            p_csr.sum_duplicates()
            p_csr.sort_indices()

        problem = Problem(
            objective=c,
            constraints=a_csr,
            row_lower=row_lo,
            row_upper=row_hi,
            var_lower=np.full(n, -math.inf, dtype=np.float64),
            var_upper=np.full(n, math.inf, dtype=np.float64),
            quadratic=p_csr,
            cones=cones or None,
        )

        opts = dict(solver_opts)
        method = str(opts.pop("jkopt_method", opts.pop("method", "auto")))
        settings = Settings(
            device=str(opts.pop("device", "cpu")),
            precision=opts.pop("precision", "f64"),
            tolerance=float(opts.pop("tolerance", opts.pop("eps", 1e-6))),
            iteration_limit=int(opts.pop("iteration_limit", 2**64 - 1)),
            time_limit=opts.pop("time_limit", None),
            check_every=int(opts.pop("check_every", 64)),
            threads=int(opts.pop("threads", 1)),
            control=opts.pop("control", None),
        )
        if opts:
            unknown = ", ".join(sorted(opts))
            raise ValueError(f"unsupported JKOPT solver option(s): {unknown}")

        sol = Solver(problem, settings=settings, method=method).solve()
        status = STATUS_MAP.get(sol.status, s.SOLVER_ERROR)

        # Convert dual signs back to CVXPY conventions:
        # ZERO/NONNEG: y_cvx = -y_jkopt; SOC: y_cvx = +y_jkopt (rows were negated).
        y_cvx = np.array(sol.y, dtype=np.float64, copy=True)
        linear_rows = n_zero + n_nonneg
        if linear_rows:
            y_cvx[:linear_rows] *= -1.0

        return {
            "status": status,
            "value": sol.objective,
            "x": np.array(sol.x, dtype=np.float64, copy=True),
            "y": y_cvx,
            "attr": {
                s.SOLVE_TIME: sol.solve_time,
                s.NUM_ITERS: sol.iterations,
            },
        }


def register_cvxpy_solver() -> type[JKOPT]:
    """Return the CVXPY solver class ready for ``prob.solve(solver=JKOPT())``."""
    return JKOPT
