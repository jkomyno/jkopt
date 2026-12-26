# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Audit automatic LP/QP and explicit HSD/split solves on generated flow networks."""

import argparse
import csv
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

from trace_solvers import verify


def network(nodes, seed, quadratic, scaled):
    """Plant complementary prices and box multipliers using dyadic data."""
    rng = random.Random(seed)
    arcs = [(i, (i + 1) % nodes) for i in range(nodes)]
    arcs.extend(rng.sample(range(nodes), 2) for _ in range(2 * nodes))
    n = len(arcs)
    x = [rng.randrange(17) / 16 for _ in arcs]
    scales = [2.0 ** rng.randrange(-6, 7) for _ in range(nodes)]
    if not scaled:
        scales = [1.0] * nodes
    sense = ["EGL"[i % 3] for i in range(nodes)]
    # For A x >= b the dual price is positive. Tight rows can carry zero.
    prices = [(-1 if side == "L" else 1) * rng.randrange(17) / 8 for side in sense]
    balance = [0.0] * nodes
    costs = []
    for (u, v), flow in zip(arcs, x, strict=True):
        balance[u] += flow
        balance[v] -= flow
        reduced = 1 if flow == 0 else -1 if flow == 1 else 0
        costs.append(prices[u] - prices[v] + reduced)

    # Q = I + Dᵀ W D for the first difference D and positive diagonal W.
    # c = Aᵀy + reduced - Qx makes x optimal. The optimum is computed
    # directly from the difference penalties, independently of QPS parsing.
    weights = [rng.randrange(1, 9) / 4 for _ in range(n - 1)]
    penalty = 0.0
    if quadratic:
        for i, flow in enumerate(x):
            costs[i] -= flow
            penalty += flow * flow / 2
        for i, weight in enumerate(weights):
            delta = x[i] - x[i + 1]
            costs[i] -= weight * delta
            costs[i + 1] += weight * delta
            penalty += weight * delta**2 / 2
    optimum = sum(a * b for a, b in zip(costs, x, strict=True)) + penalty

    lines = ["NAME flows", "ROWS", " N cost"]
    lines.extend(f" {side} r{i}" for i, side in enumerate(sense))
    lines.append("COLUMNS")
    for j, (u, v) in enumerate(arcs):
        lines.extend(
            [f" x{j} cost {costs[j]}", f" x{j} r{u} {scales[u]} r{v} {-scales[v]}"]
        )
    lines.append("RHS")
    lines.extend(f" b r{i} {balance[i] * scales[i]}" for i in range(nodes))
    lines.append("BOUNDS")
    lines.extend(f" UP bounds x{j} 1" for j in range(n))
    if quadratic:
        lines.append("QUADOBJ")
        for i in range(n):
            diagonal = 1 + sum(weights[max(i - 1, 0) : i + 1])
            lines.append(f" x{i} x{i} {diagonal}")
            if i + 1 < n:
                lines.append(f" x{i} x{i + 1} {-weights[i]}")
    return "\n".join([*lines, "ENDATA", ""]), optimum


def solve(binary, path, case, method, tolerance, budget, *, instructions=False):
    point = path.with_suffix(".point")
    point.unlink(missing_ok=True)
    env = dict(
        os.environ,
        JKOPT_DEVICE="cpu",
        JKOPT_PRECISION="f64",
        JKOPT_METHOD=method,
        JKOPT_THREADS="1",
    )
    row = {"status": "Error", "verified": False}
    try:
        command = [
            binary.resolve(),
            case["kind"],
            path,
            str(budget),
            str(tolerance),
            "0",
            point,
        ]
        if instructions:
            command = ["/usr/bin/time", "-l", *command]
        run = subprocess.run(
            command,
            env=env,
            capture_output=True,
            check=True,
            timeout=budget * 3 + 10,
            text=True,
        )
        _, ns, status, steps, _, value, _, actual = run.stdout.strip().split("\t")
        row.update(
            status=status,
            iterations=int(steps),
            seconds=int(ns) / 1e9,
            objective=float(value),
        )
        if actual != method:
            raise ValueError(f"expected method {method}, got {actual}")
        if instructions:
            counter = re.search(r"(\d+)\s+instructions retired", run.stderr)
            if counter is None:
                raise ValueError("macOS time did not report retired instructions")
            row["instructions"] = int(counter[1])
        correct = verify(case, row, path, point, None, tolerance)
        row["verified"] = bool(correct and row["seconds"] <= budget)
    except (OSError, KeyError, ValueError, subprocess.SubprocessError) as error:
        print(error, file=sys.stderr)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path, nargs="+", help="saved trace workers")
    parser.add_argument("--kind", choices=["lp", "qp"], required=True)
    parser.add_argument("--nodes", type=int, nargs="+", default=[32, 128, 512])
    parser.add_argument("--seed", type=int, default=262601)
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=1)
    args = parser.parse_args()
    if (
        min(args.nodes) < 3
        or min(args.rounds, args.count) < 1
        or not 0 < args.seconds < math.inf
    ):
        parser.error("use at least three nodes and positive counts and budgets")
    fields = [
        "trial",
        "build",
        "kind",
        "method",
        "seed",
        "nodes",
        "scaled",
        "tolerance",
        "budget",
        "oracle",
        "status",
        "iterations",
        "seconds",
        "objective",
        "primal",
        "dual",
        "gap",
        "ref_error",
        "verified",
    ]
    writer = csv.DictWriter(
        sys.stdout, fieldnames=fields, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    qp = args.kind == "qp"
    builds = list(enumerate(args.binaries))
    methods = ["auto", "pdhg" if qp else "hsd"]
    tolerances = [1e-6, 1e-8] if qp else [1e-4, 1e-6]
    seeds = range(args.seed, args.seed + args.count)
    cases = list(product(seeds, args.nodes, (False, True)))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "network.mps"
        for trial, case in product(range(1, args.rounds + 1), cases):
            seed, nodes, scaled = case
            text, oracle = network(nodes, seed, qp, scaled)
            model = {"kind": args.kind, "planted": True, "objective": str(oracle)}
            path.write_text(text)
            order = 1 if (seed + trial + scaled) % 2 else -1
            for tol, method in product(tolerances, methods[::order]):
                for index, binary in builds[::order]:
                    row = solve(binary, path, model, method, tol, args.seconds)
                    writer.writerow(
                        {
                            "trial": trial,
                            "build": index,
                            "kind": args.kind,
                            "method": method,
                            "seed": seed,
                            "nodes": nodes,
                            "scaled": scaled,
                            "tolerance": tol,
                            "budget": args.seconds,
                            "oracle": oracle,
                            **row,
                        }
                    )
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
