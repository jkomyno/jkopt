"""Audit two jkopt CLI builds on strictly convex QPs with planted solutions.

Run python3 scripts/check_qp_chains.py BEFORE AFTER to print a TSV.
The gap is the CLI value. Feasibility and objective errors are recomputed
from the exported primal vector, independently of jkopt's dual estimates.
"""

import argparse
import csv
import itertools
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def case(n, scale, link):
    # Q = diag(d) + link * path Laplacian. At the minimizer the gradient
    # is +1 on lower bounds, -1 on upper bounds and zero in the interior.
    x = [(i + 1) % 3 for i in range(n)]
    d = [scale if i % 4 == 0 else 1 for i in range(n)]
    g = [1 - v for v in x]
    h = [d[i] + link * ((i > 0) + (i < n - 1)) for i in range(n)]
    c = [a - b * v for a, b, v in zip(g, h, x)]
    for i in range(n - 1):
        c[i] += link * x[i + 1]
        c[i + 1] += link * x[i]
    text = ["NAME CHAIN", "ROWS", " N COST", " E MASS", "COLUMNS"]
    text.extend(f" X{i} COST {v} MASS 1" for i, v in enumerate(c))
    text.extend(["RHS", f" R MASS {sum(x)}", "BOUNDS"])
    text.extend(f" UP B X{i} 2" for i in range(n))
    text.append("QUADOBJ")
    for i, v in enumerate(h):
        text.append(f" X{i} X{i} {v}")
        if link and i + 1 < n:
            text.append(f" X{i} X{i + 1} {-link}")
    fstar = sum(v * (a + b) / 2 for v, a, b in zip(x, c, g))

    def measure(z):
        if not all(map(math.isfinite, z)):
            raise ValueError("nonfinite solution")
        # Use the quadratic expansion at x to avoid cancellation.
        e = [v - w for v, w in zip(z, x)]
        cost = math.fsum(t * (a + 0.5 * b * t) for t, a, b in zip(e, g, d))
        cost += link * 0.5 * math.fsum((u - v) ** 2 for u, v in itertools.pairwise(e))
        error = cost / max(1, abs(fstar))
        violation = max(abs(math.fsum(e)), -min(z), max(z) - 2)
        return abs(error), violation, error

    return "\n".join(text + ["ENDATA", ""]), measure


def solve(binary, path, n, tolerance):
    out = path.with_suffix(".sol")
    out.unlink(missing_ok=True)
    command = [
        binary,
        "solve",
        path,
        "--method",
        "auto",
        "--threads",
        "1",
        "--time-limit",
        "0.5",
        "--tolerance",
        str(tolerance),
        "--solution",
        out,
    ]
    run = subprocess.run(
        command, check=False, capture_output=True, text=True, timeout=10
    )
    if run.returncode not in (0, 1) or not out.exists():
        raise RuntimeError(run.stderr + run.stdout)
    rows = {s.split()[0]: s.split() for s in run.stdout.splitlines() if s.strip()}
    point = dict(line.split() for line in out.read_text().splitlines())
    z = [float(point[f"X{i}"]) for i in range(n)]
    return rows["status"][1], rows["iterations"][1], rows["residuals"][-1], z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before")
    parser.add_argument("after")
    parser.add_argument("--small", action="store_true", help="use 2, 4, 6 and 8 variables")
    args = parser.parse_args()
    before, after = args.before, args.after
    sizes = (2, 4, 6, 8) if args.small else (16, 64, 256, 512)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "n",
            "scale",
            "link",
            "tolerance",
            "solver",
            "status",
            "iterations",
            "gap",
            "objective_error",
            "feasibility",
            "signed_objective_error",
        ]
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "chain.qps"
        for n in sizes:
            for scale in (1, 100, 10000):
                for link in (0, 1):
                    text, measure = case(n, scale, link)
                    path.write_text(text)
                    for tol in (1e-6, 1e-8):
                        for name, binary in [("before", before), ("after", after)]:
                            status, steps, gap, z = solve(binary, path, n, tol)
                            writer.writerow(
                                [
                                    n,
                                    scale,
                                    link,
                                    tol,
                                    name,
                                    status,
                                    steps,
                                    gap,
                                    *measure(z),
                                ]
                            )


if __name__ == "__main__":
    main()
