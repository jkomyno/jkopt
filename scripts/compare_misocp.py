# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "numpy==2.5.5",
#     "scipy==1.18.1", "pyscipopt==6.3.0",
# ]
# ///
"""Run the 47 Mittelmann MISOCP cases in CBF units. Write one TSV row per trial."""

import argparse
import csv
import gzip
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter
from typing import NamedTuple

import bench_binary
import cbf
import compare_cblib as continuous
import fetch_cblib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache/benchmarks/misocp"


def cases():
    with (ROOT / "benchmarks/misocp.tsv").open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def load(case):
    path = CACHE / (case["cblib"] + ".cbf.gz")
    data = path.read_bytes() if path.exists() else fetch_cblib.get(fetch_cblib.SOURCE + path.name)
    if fetch_cblib.sha256(data) != case["sha256"]:
        raise ValueError(f"{path.name} differs from the pinned archive")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    raw, integers = cbf.read_mixed(gzip.decompress(data).decode())
    cones = sum(kind in ("Q", "QR") for kind, _ in raw.var_cones + raw.con_cones)
    expected = tuple(int(case[key]) for key in ("vars", "cons", "integers", "cones"))
    if not integers or not cones or (raw.n, raw.m, len(integers), cones) != expected:
        raise ValueError(f"{path.name} does not match the manifest")
    return continuous.model(raw), integers


def permute_columns(model, integers, order):
    """Reorder scalar variables and whole cone blocks, keeping cone axes intact."""
    groups = []
    for kind, block in continuous.blocks(model.var_cones):
        if kind in cbf.LINEAR:
            groups.extend((kind, range(i, i + 1)) for i in range(block.start, block.stop))
        else:
            groups.append((kind, range(block.start, block.stop)))
    if order == "reverse":
        groups.reverse()
    else:
        np.random.default_rng(int(order)).shuffle(groups)
    cones = []
    columns = []
    for kind, indices in groups:
        columns.extend(indices)
        if kind in cbf.LINEAR and cones and cones[-1][0] == kind:
            cones[-1] = (kind, cones[-1][1] + len(indices))
        else:
            cones.append((kind, len(indices)))
    inverse = np.argsort(columns)
    matrix = model.a[:, columns]
    matrix.sort_indices()
    reordered = model._replace(c=model.c[columns], a=matrix, var_cones=cones)
    return reordered, sorted(inverse[integers].tolist()), inverse


class Result(NamedTuple):
    """Solver output in minimization form, excluding the constant objective offset."""

    status: str
    nodes: int
    seconds: float
    objective: float | None
    bound: float | None
    cuts: int | None
    x: np.ndarray | None
    instructions: int | None = None


class Score(NamedTuple):
    objective: float | None = None
    bound: float | None = None
    linear: float | None = None
    cone: float | None = None
    integrality: float | None = None
    objective_error: float | None = None
    gap: float | None = None
    reference_error: float | None = None
    feasible: bool = False
    accepted: bool = False


def score(m, integers, result, reference, options):
    """Check original CBF rows, cones, integrality, objective and reported gap."""
    x = result.x
    bound = None if result.bound is None else m.sign * (result.bound + m.c0)
    if x is None or x.shape != m.c.shape or not np.isfinite(x).all():
        return Score(bound=bound)
    linear, cone = [], []
    for values, cones in ((m.a @ x + m.b, m.con_cones), (x, m.var_cones)):
        if not np.isfinite(values).all():
            return Score(bound=bound)
        for kind, block in continuous.blocks(cones):
            (linear if kind in cbf.LINEAR else cone).append(continuous.distance(kind, values[block]))
    scale = 1 + np.linalg.norm(m.b)
    primal, conic = np.linalg.norm(linear) / scale, np.linalg.norm(cone) / scale
    integral = np.max(np.abs(x[integers] - np.rint(x[integers])))
    value = float(m.c @ x)
    objective = m.sign * (value + m.c0)
    error = None if result.objective is None else abs(value - result.objective) / max(1, abs(value))
    gap = None if bound is None else abs(objective - bound) / max(1, abs(objective))
    relative = abs(objective - reference) / max(1, abs(reference))
    feasible = all(v <= options.tolerance for v in (primal, conic, integral))
    accepted = (feasible and result.status == "Optimal" and 0 <= result.seconds <= options.time_limit
                and all(v is not None and v <= options.tolerance for v in (error, gap, relative)))
    return Score(objective, bound, primal, conic, integral, error, gap, relative, feasible, accepted)


def scip(m, integers, options):
    """Represent SOCs as quadratic constraints with explicit nonnegative heads."""
    from pyscipopt import Model, quicksum

    solver = Model()
    solver.hideOutput()
    solver.setParam("parallel/maxnthreads", 1)
    solver.setParam("lp/threads", 1)
    solver.setParam("limits/time", options.time_limit)
    solver.setParam("limits/nodes", options.node_limit)
    solver.setParam("limits/gap", 0.0)
    solver.setParam("numerics/feastol", options.tolerance)
    columns = set(integers)
    x = [solver.addVar(vtype="I" if j in columns else "C", lb=None, obj=float(c))
         for j, c in enumerate(m.c)]

    def affine(i):
        start, end = m.a.indptr[i:i + 2]
        return quicksum(float(m.a.data[k]) * x[m.a.indices[k]] for k in range(start, end)) + float(m.b[i])

    for expressions, cones in ((x, m.var_cones), ([affine(i) for i in range(len(m.b))], m.con_cones)):
        for kind, block in continuous.blocks(cones):
            v = expressions[block]
            if kind in ("Q", "QR"):
                solver.addCons(v[0] >= 0)
                if kind == "QR":
                    solver.addCons(v[1] >= 0)
                    solver.addCons(quicksum(a * a for a in v[2:]) <= 2 * v[0] * v[1])
                else:
                    solver.addCons(quicksum(a * a for a in v[1:]) <= v[0] * v[0])
            elif kind != "F":
                for a in v:
                    solver.addCons(a == 0 if kind == "L=" else a <= 0 if kind == "L-" else a >= 0)

    start = perf_counter()
    solver.optimize()
    elapsed = perf_counter() - start
    status = {"optimal": "Optimal", "timelimit": "TimeLimit", "nodelimit": "NodeLimit",
              "infeasible": "Infeasible"}.get(solver.getStatus(), solver.getStatus())
    solution = solver.getBestSol()
    bound = solver.getDualbound()
    return Result(status, solver.getNNodes(), elapsed, solver.getObjVal() if solution is not None else None,
                  bound if abs(bound) < solver.infinity() else None, None,
                  np.array([solver.getSolVal(solution, v) for v in x]) if solution is not None else None)


def jkopt(binary, m, integers, method, options, directory, *, instructions=False, diagnostics=None):
    model, columns, point = (directory / name for name in ("model", "integers", "point"))
    model.write_text(continuous.jkopt_input(m)[0])
    columns.write_text(" ".join(map(str, integers)))
    point.unlink(missing_ok=True)
    command = [binary, model, "--integers", columns, "--point", point, "--method", method,
               "--time-limit", str(options.time_limit), "--node-limit", str(options.node_limit),
               "--tolerance", str(options.tolerance), "--device", options.device,
               "--precision", options.precision]
    if instructions:
        command = ["/usr/bin/time", "-l", *command]
    try:
        run = subprocess.run(command, capture_output=True, text=True, timeout=3 * options.time_limit + 5)
    except subprocess.TimeoutExpired:
        return Result("Killed", 0, math.inf, None, None, None, None)
    if diagnostics is not None:
        diagnostics.write(run.stderr)
    if run.returncode:
        print(run.stderr[-500:], file=sys.stderr)
        return Result(f"Exit{run.returncode}", 0, math.inf, None, None, None, None)
    row = next(csv.DictReader(run.stdout.splitlines(), delimiter="\t"))
    count = None
    if instructions:
        match = re.search(r"(\d+)\s+instructions retired", run.stderr)
        if not match:
            raise ValueError("macOS time did not report retired instructions")
        count = int(match[1])
    values = np.array([float(v) for v in point.read_text().split()]) if point.exists() else None
    seconds = float(row["seconds"])
    x = None
    if values is not None:
        seconds = max(seconds, values[0])
        x = values[1:] if values.size > 1 else None
    return Result(row["status"], int(row["nodes"]), seconds,
                  float(row["objective"]) if row["objective"] else None,
                  float(row["bound"]) if row["bound"] else None, int(row["cuts"]), x, count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="append", choices=[row["name"] for row in cases()])
    parser.add_argument("--fetch-only", action="store_true", help="validate archives and Berkeley aliases")
    binary = parser.add_mutually_exclusive_group()
    binary.add_argument("--binary", type=Path)
    binary.add_argument("--jkopt-pair", nargs=2, type=Path, metavar=("BEFORE", "AFTER"),
                        help="alternate two builds for each case and method")
    parser.add_argument("--instructions", action="store_true",
                        help="include retired instructions for the full jkopt process on macOS")
    parser.add_argument("--time-limit", type=float, default=1.0)
    parser.add_argument("--node-limit", type=int, default=100000)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--column-order", help="reverse or a nonnegative seed for shuffling columns")
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--device", choices=("cpu", "wgpu", "cuda"), default="cpu")
    parser.add_argument("--precision", choices=("f32", "f64"), default="f64")
    parser.add_argument("--method", choices=("auto", "oa", "separated"), action="append")
    parser.add_argument("--solver", choices=("jkopt", "scip"), nargs="+")
    args = parser.parse_args()
    if args.jkopt_pair or args.instructions:
        if args.solver and args.solver != ["jkopt"]:
            parser.error("--jkopt-pair and --instructions require jkopt alone")
        args.solver = ["jkopt"]
    if args.instructions and sys.platform != "darwin":
        parser.error("--instructions requires macOS time")
    args.solver = args.solver or ["jkopt", "scip"]
    if args.column_order not in (None, "reverse") and not args.column_order.isdecimal():
        parser.error("--column-order must be reverse or a nonnegative integer")
    if not (0 < args.time_limit < math.inf and 0 < args.tolerance < 1 and
            args.node_limit > 0 and args.rounds > 0):
        parser.error("limits and rounds must be positive, with tolerance in (0, 1)")
    selected = [row for row in cases() if not args.case or row["name"] in args.case]
    if args.fetch_only:
        for case in selected:
            model, _ = load(case)
            if case["mosek_root"]:
                status, ok, _, x, _ = continuous.solve("clarabel", model, 1e-8, 10.0)
                if not ok or not math.isclose(model.c @ x, float(case["mosek_root"]), rel_tol=1e-6):
                    raise ValueError(f"{case['name']} relaxation disagrees with ASU ({status})")
        print(f"Checked {len(selected)} archives and model dimensions", file=sys.stderr)
        return
    solvers = (args.method or ["auto"]) if "jkopt" in args.solver else []
    if "scip" in args.solver:
        solvers.append("scip")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        binary = args.binary
        if binary is None and not args.jkopt_pair and "jkopt" in args.solver:
            features = [] if args.device == "cpu" else [args.device]
            binary = bench_binary.build(directory, "misocp", features)
        builds = list(zip(("before", "after"), args.jkopt_pair)) if args.jkopt_pair else [("", binary)]
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        extra = ["column_order"] if args.column_order else []
        if args.jkopt_pair:
            extra.append("build")
        if args.instructions:
            extra.append("instructions")
        writer.writerow(["round", "name", "solver", "method", "device", "precision", "limit",
                         "node_limit", "tolerance", "status", "nodes", "seconds", "cuts", *Score._fields,
                         *extra])
        for trial in range(args.rounds):
            for i, case in enumerate(selected):
                original, ids = load(case)
                model, integers, inverse = original, ids, None
                if args.column_order:
                    model, integers, inverse = permute_columns(original, ids, args.column_order)
                offset = (trial + i) % len(solvers)
                order = builds[::-1] if (trial + i) % 2 else builds
                pairs = ((method, build, exe) for method in solvers[offset:] + solvers[:offset]
                         for build, exe in order)
                for method, build, exe in pairs:
                    if method == "scip":
                        config = ["scip", "default", "cpu", "f64"]
                        result = scip(model, integers, args)
                    else:
                        config = ["jkopt", method, args.device, args.precision]
                        result = jkopt(exe, model, integers, method, args, directory, instructions=args.instructions)
                    if inverse is not None and result.x is not None and result.x.shape == model.c.shape:
                        result = result._replace(x=result.x[inverse])
                    checked = score(original, ids, result, float(case["copt_objective"]), args)
                    details = dict(column_order=args.column_order, build=build, instructions=result.instructions)
                    writer.writerow([trial + 1, case["name"], *config, args.time_limit, args.node_limit,
                                     args.tolerance, result.status, result.nodes, result.seconds,
                                     result.cuts, *checked, *(details[key] for key in extra)])
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
