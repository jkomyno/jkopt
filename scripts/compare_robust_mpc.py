# /// script
# requires-python = ">=3.12"
# dependencies = ["clarabel==0.11.1", "numpy==2.5.5", "osqp==1.1.1", "scipy==1.18.1"]
# ///
"""Audit first-axis QPs from mpc --export with OSQP and Clarabel."""

import json
import sys
from collections import Counter
from itertools import groupby

import clarabel
import numpy as np
import osqp
from scipy import sparse

# Derive the fixed data from the double integrator and round once as in the emitter.
P = np.tril(0.04 * (np.subtract.outer(np.arange(3), np.arange(3)) + 0.5))
V = np.tril(np.full((3, 3), 0.2))
H = (np.eye(3) + 40 * P.T @ P + 2 * V.T @ V).astype(np.float32).astype(float)
A = np.vstack((P, V, np.eye(3))).astype(np.float32).astype(float)
QUAD = sparse.csc_matrix(np.triu(H))
BOX = sparse.csc_matrix(A)
SIGNED = sparse.vstack([BOX, -BOX], format="csc")
EPS = 1e-3


def audit(x, y, q, lo, hi):
    """Check all box rows, including variable bounds, with upper-positive prices."""
    z = A @ x
    gradient = H @ x + q + A.T @ y
    slack = np.where(y > 0, hi - z, lo - z)
    residual = np.max(np.r_[lo - z, z - hi, abs(gradient), abs(slack * y)])
    return float(residual), float((H @ x / 2 + q) @ x)


def compare(controller, rows):
    counts = {name: Counter() for name in ("jkopt", "osqp", "clarabel")}
    residuals = Counter()
    costs = Counter()
    delta = Counter()
    shared = 0
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 256
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1e-4
    qp = osqp.OSQP()
    seen = []

    for row in rows:
        q, lower, upper = [
            np.asarray(row[key], np.float32).astype(float) for key in ("q", "l", "u")
        ]
        lo, hi = np.r_[lower, [-2.0] * 3], np.r_[upper, [2.0] * 3]
        rhs = np.r_[hi, -lo]
        if not seen:
            qp.setup(
                P=QUAD,
                q=q,
                A=BOX,
                l=lo,
                u=hi,
                verbose=False,
                eps_abs=1e-4,
                eps_rel=1e-4,
                max_iter=256,
            )
            ipm = clarabel.DefaultSolver(
                QUAD, q, SIGNED, rhs, [clarabel.NonnegativeConeT(18)], settings
            )
        else:
            qp.update(q=q, l=lo, u=hi)
            ipm.update(q=q, b=rhs)
        seen.append(row["frame"])
        points = {}
        counts["jkopt"][row["stop"]] += 1
        if row["stop"] == "Converged":
            x = np.asarray(row["x"], np.float32).astype(float)
            y = -np.asarray(row["y"], np.float32).astype(float)
            # Recover variable prices at clipped endpoints from stationarity.
            grad = H @ x + q + A[:6].T @ y
            prices = np.where(
                x == 2, np.maximum(-grad, 0), np.where(x == -2, np.minimum(-grad, 0), 0)
            )
            points["jkopt"] = x, np.r_[y, prices]
        result = qp.solve(raise_error=False)
        counts["osqp"][result.info.status] += 1
        if result.info.status == "solved":
            points["osqp"] = result.x, result.y
        result = ipm.solve()
        counts["clarabel"][str(result.status)] += 1
        if str(result.status) == "Solved":
            y = np.asarray(result.z)
            points["clarabel"] = np.asarray(result.x), y[:9] - y[9:]
        valid = {}
        for name, (x, y) in points.items():
            error, obj = audit(x, y, q, lo, hi)
            if not np.isfinite([error, obj]).all():
                raise ValueError(
                    f"nonfinite solution at {controller} frame {row['frame']}"
                )
            residuals[name] = max(residuals[name], error)
            if error <= EPS:
                valid[name] = obj
                counts[name]["checked"] += 1
        if len(valid) == 3:
            shared += 1
            for peer in ("osqp", "clarabel"):
                costs[peer] = max(costs[peer], abs(valid["jkopt"] - valid[peer]))
                delta[peer] = max(
                    delta[peer], abs(float(points["jkopt"][0][0] - points[peer][0][0]))
                )
    if seen != [i for i in range(2400) if not 970 <= i < 990] or shared == 0:
        raise ValueError("incomplete replay")
    return {
        "controller": controller,
        "attempted": len(seen),
        "statuses": counts,
        "worst_residual": residuals,
        "shared": shared,
        "max_cost_difference": costs,
        "max_first_action_difference": delta,
    }


if __name__ == "__main__":
    groups = groupby(map(json.loads, sys.stdin), key=lambda row: row["controller"])
    summaries = [compare(name, items) for name, items in groups]
    if [s["controller"] for s in summaries] != ["Nominal", "Robust"]:
        raise ValueError("expected both controllers")
    for summary in summaries:
        print(json.dumps(summary, allow_nan=False))
