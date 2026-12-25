# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5","scipy==1.18.1"]
# ///
"""Mirror the small Rust NLP suite, with the same analytic gradients and starts."""

import csv
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import bench_binary  # noqa: E402


def model(case, n):
    if case in ("box", "valley", "varied"):

        def f(x):
            a, b = x[::2], x[1::2]
            return np.sum((1 - a) ** 2 + 100 * (b - a * a) ** 2)

        def jac(x):
            g = np.empty_like(x)
            g[1::2] = 200 * (x[1::2] - x[::2] ** 2)
            g[::2] = 2 * (x[::2] - 1) - 2 * x[::2] * g[1::2]
            return g

        x = np.tile([-1.2, 1.0], n // 2)
        if case == "varied":
            x[::2] += np.arange(n // 2) / 8
        target = np.ones(n)
        bounds = None
        if case == "box":
            target = np.array([0.8, 0.64])
            bounds = [(-2, 0.8), (-2, 2)]
        return x, target, f, jac, bounds, ()
    if case == "chain":

        def jac(x):
            return np.eye(n - 1, n, k=1) - np.eye(n - 1, n) * np.cos(x)

        return (
            np.full(n, 0.75),
            np.zeros(n),
            lambda x: x @ x,
            lambda x: 2 * x,
            None,
            [dict(type="eq", fun=lambda x: x[1:] - np.sin(x[:-1]), jac=jac)],
        )
    if case not in {"circle", "disk", "curved", "large-row", "small-row"} or n != 2:
        raise ValueError(f"Unknown comparison model {case}-{n}")
    scale = {"large-row": 1e5, "small-row": 1e-5}.get(case, 1)
    weight = 100.0 if case == "curved" else 0.0
    sense = -1.0 if case == "disk" else 1.0
    x = np.array({"curved": [0.8, 0.6], "disk": [0.0, 0.5]}.get(case, [0.0, 1.0]))
    return (
        x,
        np.array([1.0, 0.0]),
        lambda x: -x[0] + weight * (scale * (x @ x) - scale),
        lambda x: np.array([-1.0, 0.0]) + 2 * weight * scale * x,
        None,
        [
            dict(
                type="ineq" if case == "disk" else "eq",
                fun=lambda x: sense * (scale * (x @ x) - scale),
                jac=lambda x: 2 * scale * sense * x,
            )
        ],
    )


def export():
    with tempfile.TemporaryDirectory() as tmp:
        binary = bench_binary.build(Path(tmp), "nlp", ["direct"])
        result = subprocess.check_output([binary], text=True)
    records = list(csv.DictReader(result.splitlines(), delimiter="\t"))
    if len({(r["problem"], r["n"]) for r in records}) != 12 or len(records) != 12:
        raise ValueError("Expected the twelve distinct small NLP models")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "name",
            "solver",
            "status",
            "seconds",
            "steps",
            "objective",
            "violation",
            "point_error",
            "verified",
        ]
    )
    for r in records:
        case, n = r["problem"], int(r["n"])
        x, target, f, jac, bounds, cons = model(case, n)

        def save(s, status, t, it, c, v, e, success):
            ok = bool(
                success
                and t <= 2
                and v <= 1e-8
                and e <= 1e-5
                and abs(c - f(target)) <= 1e-6
            )
            writer.writerow([case + "-" + str(n), s, status, t, it, c, v, e, ok])

        save(
            "jkopt",
            r["status"],
            float(r["seconds"]),
            r["steps"],
            float(r["objective"]) if r["objective"] != "-" else None,
            float(r["violation"]) if r["violation"] != "-" else None,
            float(r["point_error"]) if r["point_error"] != "-" else None,
            r["status"] == "Converged",
        )
        method, options = (
            ("SLSQP", dict(ftol=1e-8))
            if cons
            else ("L-BFGS-B", dict(gtol=1e-8, ftol=0.0))
        )
        start = time.perf_counter()
        sol = minimize(
            f,
            x,
            jac=jac,
            bounds=bounds,
            constraints=cons,
            method=method,
            options=dict(maxiter=100, **options),
        )
        elapsed = time.perf_counter() - start
        err = 0.0
        for c in cons:
            v = np.atleast_1d(c["fun"](sol.x))
            err = max(err, np.abs(v).max() if c["type"] == "eq" else -v.min())
        for y, (a, b) in zip(sol.x, bounds or []):
            err = max(err, a - y, y - b)
        save(
            method,
            sol.message,
            elapsed,
            sol.nit,
            f(sol.x),
            err,
            np.abs(sol.x - target).max(),
            sol.success,
        )


if __name__ == "__main__":
    export()
