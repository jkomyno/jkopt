# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "ortools==10.0.0rc1"]
# ///
"""Compare fresh one-thread Netlib LP solves with one independent KKT check."""

import argparse
import csv
import gzip
import hashlib
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import NamedTuple

import highspy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(case, directory):
    name = case["name"]
    solver = highspy.Highs()
    solver.silent()
    path = directory / f"{name}.mps"
    if solver.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError(f"could not read {path}")
    solver.ensureRowwise()
    lp = solver.getLp()
    shape = (lp.num_row_, lp.num_col_, len(lp.a_matrix_.value_))
    if shape != tuple(int(case[key]) for key in ("rows", "cols", "nnz")):
        raise ValueError(f"{name}: dimensions differ from manifest")
    if lp.integrality_ or lp.sense_ != highspy.ObjSense.kMinimize:
        raise ValueError(f"{name}: expected a continuous minimization LP")
    solver.ensureColwise()
    return solver, lp


def rational_primal(lp, x):
    """Unscaled feasibility norm with exact binary64 products and differences.

    As in measure(), use the larger miss before and after box projection
    on each row. Round only the final distances for the Euclidean norm.
    """
    def miss(value, lo, hi):
        if value < lo:
            return Fraction(float(lo)) - value
        if value > hi:
            return value - Fraction(float(hi))
        return 0

    point = list(map(Fraction, x))
    inside = [
        Fraction(float(min(hi, max(lo, v))))
        for v, lo, hi in zip(x, lp.col_lower_, lp.col_upper_, strict=True)
    ]
    distances = [abs(v - w) for v, w in zip(point, inside, strict=True)]
    points = [point, inside] if any(distances) else [point]
    a = lp.a_matrix_
    indices = a.index_
    values = list(map(Fraction, a.value_))
    starts = a.start_
    for i, (lo, hi) in enumerate(zip(lp.row_lower_, lp.row_upper_, strict=True)):
        entries = range(starts[i], starts[i + 1])
        distances.append(max(
            miss(sum(values[k] * z[indices[k]] for k in entries), lo, hi)
            for z in points
        ))
    return math.hypot(*distances)


def measure(lp, x, y, qx=None):
    """Rebuild primal feasibility, dual feasibility and gap in original units."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != (lp.num_col_,) or y.shape != (lp.num_row_,):
        raise ValueError("wrong point dimensions")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        return (math.inf,) * 4
    a = lp.a_matrix_
    row = np.repeat(np.arange(lp.num_row_), np.diff(a.start_))
    col = np.asarray(a.index_, dtype=int)
    values = np.asarray(a.value_)
    ax = np.bincount(row, values * x[col], minlength=len(y))
    aty = np.bincount(col, values * y[row], minlength=len(x))
    cost = np.asarray(lp.col_cost_)
    lower = np.r_[lp.row_lower_, lp.col_lower_]
    upper = np.r_[lp.row_upper_, lp.col_upper_]
    activities = np.r_[ax, x]
    ends = np.clip(activities, lower, upper)
    violation = np.abs(activities - ends)
    row_lo, row_hi = lower[:len(y)], upper[:len(y)]
    inside = np.clip(x, lower[len(y):], upper[len(y):])

    def rowwise(point, miss, bounds):
        size = np.bincount(row, np.abs(values * point[col]), minlength=len(y))
        return np.max(miss / (1 + np.abs(bounds) + size), initial=0.0)

    local = 0.0
    if qx is None:
        local = max(rowwise(x, violation[:len(y)], ends[:len(y)]),
                    np.max(violation[len(y):] / (1 + np.abs(inside) + np.abs(x)), initial=0.0))
    if not np.array_equal(inside, x):
        projected = np.bincount(row, values * inside[col], minlength=len(y))
        clipped = np.clip(projected, row_lo, row_hi)
        miss = np.abs(projected - clipped)
        if qx is None:
            local = max(local, rowwise(inside, miss, clipped))
        violation[:len(y)] = np.maximum(violation[:len(y)], miss)
    rhs = np.r_[row_lo[row_lo != row_hi], row_hi]
    norm = np.linalg.norm
    scale = norm(rhs[np.isfinite(rhs)])
    primal = max(norm(violation) / (1 + scale), local) if math.isfinite(scale) else math.inf

    curvature = 0.0 if qx is None else 0.5 * (x @ qx)
    gradient = cost if qx is None else cost + qx
    dual_scale = norm(cost) if qx is None else max(norm(cost), norm(qx), norm(aty))
    prices = np.r_[y, gradient - aty]
    ends = np.where(prices > 0, lower, upper)
    finite = np.isfinite(ends)
    dual = norm(prices[~finite]) / (1 + dual_scale)
    objective = cost @ x + lp.offset_ + curvature
    bound = ends[finite] @ prices[finite] + lp.offset_ - curvature
    numerator = abs(objective - bound)
    if qx is not None:
        # Price terms at absent bounds count against zero. They can cancel
        # finite complementarity errors in the signed objective difference.
        numerator = np.sum(np.abs(prices * (activities - np.where(finite, ends, 0.0))))
    gap = numerator / (1 + abs(objective) + abs(bound))
    return primal, dual, gap, objective


def solve_highs(solver, options, name):
    settings = {"threads": 1, "time_limit": options.time_limit}
    if name in ("highs-ipm", "highs-simplex"):
        settings["solver"] = name.removeprefix("highs-")
    if name != "highs-default":
        for key in ("primal_feasibility_tolerance", "dual_feasibility_tolerance",
                    "optimality_tolerance", "ipm_optimality_tolerance"):
            settings[key] = options.tolerance
    for key, value in settings.items():
        if solver.setOptionValue(key, value) != highspy.HighsStatus.kOk:
            raise ValueError(f"HiGHS rejected {key}={value}")
    start = perf_counter()
    solver.run()
    elapsed = perf_counter() - start
    sol = solver.getSolution()
    status = solver.modelStatusToString(solver.getModelStatus())
    return status, elapsed, sol.col_value, sol.row_dual


def solve_gurobi(lp, options, *, certificate=False):
    """Time optimization only, using the exact row-wise LP scored by measure()."""
    import gurobipy as gp

    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("Threads", 1)
        env.start()
        # Reading the MPS twice can change the model. In particular, fixed
        # field names with embedded spaces in FORPLAN split into extra columns.
        with gp.Model(env=env) as model:
            variables = [
                model.addVar(lb=lo, ub=hi, obj=c)
                for lo, hi, c in zip(lp.col_lower_, lp.col_upper_, lp.col_cost_, strict=True)
            ]
            model.ObjCon = lp.offset_
            matrix = lp.a_matrix_
            starts, indices, values = matrix.start_, matrix.index_, matrix.value_
            rows = []
            for i, (lo, hi) in enumerate(zip(lp.row_lower_, lp.row_upper_, strict=True)):
                section = slice(starts[i], starts[i + 1])
                expr = gp.LinExpr(values[section], [variables[j] for j in indices[section]])
                if lo == hi:
                    row = model.addConstr(expr == hi)
                elif math.isfinite(lo) and math.isfinite(hi):
                    row = model.addRange(expr, lo, hi)
                elif math.isfinite(lo):
                    row = model.addConstr(expr >= lo)
                elif math.isfinite(hi):
                    row = model.addConstr(expr <= hi)
                else:
                    row = None
                rows.append(row)
            model.update()
            if certificate:
                model.Params.InfUnbdInfo = 1
                model.Params.DualReductions = 0
            model.Params.TimeLimit = options.time_limit
            model.Params.FeasibilityTol = options.tolerance
            model.Params.OptimalityTol = options.tolerance
            start = perf_counter()
            try:
                model.optimize()
            except gp.GurobiError as exc:
                if exc.errno != gp.GRB.Error.SIZE_LIMIT_EXCEEDED:
                    raise
                elapsed = perf_counter() - start
                return ("LicenseLimit", elapsed, np.full(lp.num_col_, np.nan),
                        np.full(lp.num_row_, np.nan))
            elapsed = perf_counter() - start
            if certificate and model.Status == gp.GRB.INFEASIBLE:
                ray = [row.FarkasDual if row is not None else 0. for row in rows]
                return "Infeasible", elapsed, None, ray
            if model.Status != gp.GRB.OPTIMAL:
                status = "TimeLimit" if model.Status == gp.GRB.TIME_LIMIT else str(model.Status)
                return status, elapsed, np.full(lp.num_col_, np.nan), np.full(lp.num_row_, np.nan)
            x = [var.X for var in variables]
            y = [row.Pi if row is not None else 0. for row in rows]
            return "Optimal", elapsed, x, y


def run_pdlp(lp, options):
    """Return PDLP's full result and the seconds spent in the solve call."""
    from ortools.linear_solver import linear_solver_pb2
    from ortools.pdlp import solvers_pb2
    from ortools.pdlp.python import pdlp

    model = linear_solver_pb2.MPModelProto(objective_offset=lp.offset_)
    for lo, hi, cost in zip(lp.col_lower_, lp.col_upper_, lp.col_cost_, strict=True):
        model.variable.add(lower_bound=lo, upper_bound=hi, objective_coefficient=cost)
    a = lp.a_matrix_
    indices, values, starts = a.index_, a.value_, a.start_
    for i, (lo, hi) in enumerate(zip(lp.row_lower_, lp.row_upper_, strict=True)):
        entries = slice(starts[i], starts[i + 1])
        model.constraint.add(lower_bound=lo, upper_bound=hi, var_index=indices[entries],
                             coefficient=values[entries])
    qp = pdlp.qp_from_mpmodel_proto(model, False)
    params = solvers_pb2.PrimalDualHybridGradientParams(num_threads=1)
    stop = params.termination_criteria
    stop.time_sec_limit = options.time_limit
    stop.simple_optimality_criteria.eps_optimal_absolute = options.tolerance
    stop.simple_optimality_criteria.eps_optimal_relative = options.tolerance
    start = perf_counter()
    result = pdlp.primal_dual_hybrid_gradient(qp, params)
    return result, perf_counter() - start


def solve_pdlp(lp, options):
    from ortools.pdlp import solve_log_pb2

    result, elapsed = run_pdlp(lp, options)
    reason = solve_log_pb2.TerminationReason.Name(result.solve_log.termination_reason)
    status = reason.removeprefix("TERMINATION_REASON_").title()
    return status, elapsed, result.primal_solution, result.dual_solution


def run_jkopt(directory, options, name):
    simplex = name == "simplex"
    device = options.device if name == "jkopt" else "cpu"
    features = "direct,wgpu" if device == "wgpu" else "direct"
    binary = options.frozen.get(name)
    prefix = [str(binary)] if binary else [
        "mise", "exec", "--", "cargo", "bench", "--locked", "--bench", "netlib",
        *([] if simplex else ["--features", features]), "--",
    ]
    method = {"before": "auto", "jkopt": "pdhg"}.get(name, name)
    command = [
        *prefix, "--tier", str(options.tier), "--method", method,
        "--points", str(directory), "--time-limit", str(options.time_limit),
        "--tolerance", str(options.tolerance), "--device", device,
        "--precision", "f32" if device == "wgpu" else "f64",
    ]
    if options.generated_seed is not None:
        command.extend(["--generated-dir", str(options.directory)])
    if options.only:
        command.extend(["--only", options.only])
    result = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE, text=True, check=True)
    return {r["name"]: r["status"] for r in csv.DictReader(result.stdout.splitlines(), delimiter="\t")}


def read_point(path, lp):
    with path.open() as f:
        seconds = float(next(f))
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        point = []
        for expected, (name, value) in zip(lp.col_names_ + lp.row_names_, rows, strict=True):
            if name != expected:
                raise ValueError(f"{path}: expected {expected!r}, got {name!r}")
            point.append(float(value))
    return seconds, point[:lp.num_col_], point[lp.num_col_:]


class Score(NamedTuple):
    status: str
    seconds: float
    primal: float
    dual: float
    gap: float
    objective: float
    objective_error: float
    verified: bool


def score(lp, case, result, options):
    status, seconds, x, y = result
    primal, dual, gap, objective = measure(lp, x, y)
    ref = float(case["objective"])
    error = abs(objective - ref) / max(1, abs(ref))
    passed = (status == "Optimal" and 0 <= seconds <= options.time_limit
              and all(math.isfinite(v) and v <= options.tolerance for v in (primal, dual, gap)))
    return Score(status, seconds, primal, dual, gap, objective, error, passed)


def run_round(name, options, cases):
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        local = name in ("jkopt", "auto", "before", "simplex")
        if local:
            statuses = run_jkopt(directory, options, name)
        for case in cases:
            solver, lp = load(case, options.directory)
            key = case["name"]
            if local:
                result = statuses[key], *read_point(directory / f"{key}.tsv", lp)
            elif name == "gurobi":
                result = solve_gurobi(lp, options)
            elif name.startswith("highs"):
                result = solve_highs(solver, options, name)
            else:
                result = solve_pdlp(lp, options)
            yield key, score(lp, case, result, options)


def residual_medians(samples):
    """Only rank LPs that passed the common checks in every round."""
    return {key: median(max(row.primal, row.dual, row.gap) for row in rows)
            for key, rows in samples.items() if rows and all(row.verified for row in rows)}


def jointly_accurate(samples, tolerance):
    """Require the KKT checks and reference objective in every solver and round."""
    return [key for key in next(iter(samples.values()))
            if all(solver[key] and all(row.verified and row.objective_error <= tolerance
                                       for row in solver[key]) for solver in samples.values())]


def highs_speedups(samples, tolerance):
    """Compare auto with the fastest accurate HiGHS median for each LP."""
    def valid_time(rows):
        if rows and all(r.verified and r.objective_error <= tolerance and r.seconds > 0
                        for r in rows):
            return median(r.seconds for r in rows)
        return None

    ratios = {}
    for key, rows in samples.get("auto", {}).items():
        elapsed = valid_time(rows)
        competitors = [time for name, cases in samples.items()
                       if name.startswith("highs") and len(cases[key]) == len(rows)
                       and (time := valid_time(cases[key])) is not None]
        if elapsed and competitors:
            ratios[key] = min(competitors) / elapsed
    return ratios


def compare(options, cases, writer):
    times = {name: [] for name in options.solvers}
    samples = {name: {case["name"]: [] for case in cases} for name in options.solvers}
    for trial in range(options.rounds):
        order = options.solvers if trial % 2 == 0 else reversed(options.solvers)
        for name in order:
            solved, accurate, total = 0, 0, 0.0
            device = options.device if name == "jkopt" else "cpu"
            for key, row in run_round(name, options, cases):
                solved += row.verified
                accurate += row.verified and row.objective_error <= options.tolerance
                charged = row.seconds if row.verified else options.time_limit
                samples[name][key].append(row)
                total += math.log1p(charged / 10)
                writer.writerow([trial + 1, name, device, key, options.tolerance,
                                 options.time_limit, *row])
                sys.stdout.flush()
            sgm = 10 * math.expm1(total / len(cases))
            times[name].append(sgm)
            print(f"round {trial + 1} {name}: {solved}/{len(cases)} verified, "
                  f"{accurate} also within objective tolerance, SGM10 {sgm:.6f} s",
                  file=sys.stderr)
    residuals = {name: residual_medians(rows) for name, rows in samples.items()}

    def charged_time(rows):
        return median(row.seconds if row.verified else options.time_limit for row in rows)

    for name, values in times.items():
        print(f"{name} median SGM10 {median(values):.6f} s", file=sys.stderr)
        if residuals[name]:
            print(f"{name} median worst residual {median(residuals[name].values()):.3g} "
                  f"on {len(residuals[name])} always verified LPs", file=sys.stderr)
    # Charge failures above, then isolate speed on a fixed, jointly accurate set.
    common_accurate = jointly_accurate(samples, options.tolerance)
    if common_accurate:
        for name, solver in samples.items():
            paired = [10 * math.expm1(sum(math.log1p(solver[k][r].seconds / 10)
                                         for k in common_accurate) / len(common_accurate))
                      for r in range(options.rounds)]
            print(f"{name} median SGM10 {median(paired):.6f} s on "
                  f"{len(common_accurate)} jointly accurate LPs", file=sys.stderr)

    speedups = highs_speedups(samples, options.tolerance)
    if speedups:
        print(f"auto vs fastest verified HiGHS median per LP: {len(speedups)}/{len(cases)} "
              f"comparable, {sum(v > 1 for v in speedups.values())} faster, "
              f"{sum(v >= 20 for v in speedups.values())} at least 20x faster, "
              f"median speedup {median(speedups.values()):.2f}x", file=sys.stderr)

    first = options.solvers[0]
    for other in options.solvers[1:]:
        ratio = median(a / b for a, b in zip(times[first], times[other], strict=True))
        differences = [charged_time(samples[first][k]) - charged_time(samples[other][k])
                       for k in samples[first]]
        wins = sum(d < 0 for d in differences)
        losses = sum(d > 0 for d in differences)
        print(f"median paired SGM10 ratio {first}/{other} = {ratio:.3f}, "
              f"{first} faster on {wins}, slower on {losses}, "
              f"tied on {len(cases) - wins - losses}", file=sys.stderr)

        a, b = residuals[first], residuals[other]
        common = a.keys() & b.keys()
        lower = sum(a[k] < b[k] for k in common)
        higher = sum(a[k] > b[k] for k in common)
        print(f"{first} vs {other} worst residual on {len(common)} common LPs: "
              f"{lower} lower, {higher} higher, {len(common) - lower - higher} tied",
              file=sys.stderr)


def permuted_manifest(directory, model, seed, count):
    """Create one batch of paired row and column permutations from a pinned LP."""
    from mps_order import netlib_permutations

    with (ROOT / "benchmarks/netlib.tsv").open() as source:
        rows = csv.DictReader(source, delimiter="\t")
        original = next((r for r in rows if r["name"] == model), None)
    if original is None:
        raise ValueError(f"unknown Netlib model {model}")
    packed = (ROOT / ".cache/benchmarks/netlib" / f"{model}.mps.gz").read_bytes()
    if hashlib.sha256(packed).hexdigest() != original["sha256"]:
        raise ValueError(f"archive digest mismatch for {model}")
    manifest = directory / "cases.tsv"
    with manifest.open("w") as out:
        writer = csv.DictWriter(out, original, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for i, data in netlib_permutations(gzip.decompress(packed).decode(), seed, count):
            name = f"{model}-{i}"
            (directory / f"{name}.mps").write_bytes(data)
            writer.writerow(dict(original, name=name, sha256=hashlib.sha256(data).hexdigest()))
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier", type=int, choices=(0, 1, 2), default=0)
    parser.add_argument("--only")
    parser.add_argument("--max-dimension", type=int,
                        help="compare only LPs with at most this many rows and columns")
    parser.add_argument("--generated-seed", type=int,
                        help="use seeded LPs with known optima instead of Netlib")
    family = parser.add_mutually_exclusive_group()
    family.add_argument(
        "--permutations", type=int, metavar="COUNT",
        help="shuffle the Netlib LP in --only, starting at --generated-seed",
    )
    family.add_argument("--narrow-only", action="store_true",
                        help="use only the generated signed narrow LP scale pairs")
    family.add_argument("--narrow-sizes", type=int, nargs="+", metavar="ROWS",
                        help="generate signed narrow scale pairs for up to three row counts")
    family.add_argument("--mixed-only", action="store_true",
                        help="use only the generated mixed equality and inequality LPs")
    family.add_argument("--chains-only", action="store_true",
                        help="generate packing chains and disconnected cycles")
    family.add_argument("--cascade-only", action="store_true",
                        help="generate signed balances with a chain of forced zeros")
    family.add_argument("--small-mixed-only", action="store_true",
                        help="generate mixed LP scale pairs with 128 and 192 rows")
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--time-limit", type=float, default=10.0)
    parser.add_argument("--tolerance", type=float, default=1e-4)
    parser.add_argument("--device", choices=("cpu", "wgpu"), default="cpu")
    parser.add_argument("--auto-binary", type=Path,
                        help="frozen direct-feature netlib executable for auto")
    parser.add_argument("--before-binary", type=Path,
                        help="frozen direct-feature netlib executable for the before solver")
    parser.add_argument("--solvers", nargs="+",
                        choices=("jkopt", "auto", "before", "simplex", "highs", "highs-default",
                                 "highs-ipm", "highs-simplex", "pdlp", "gurobi"),
                        default=["jkopt", "highs", "pdlp"])
    options = parser.parse_args()
    options.frozen = {}
    if "before" in options.solvers and not options.before_binary:
        parser.error("before requires --before-binary")
    for name in ("auto", "before"):
        binary = getattr(options, name + "_binary")
        if binary:
            if name not in options.solvers or not binary.is_file():
                parser.error(f"--{name}-binary requires an existing file and {name} in --solvers")
            options.frozen[name] = binary.resolve()
    if options.generated_seed is None and (
            options.narrow_only or options.narrow_sizes
            or options.mixed_only or options.small_mixed_only or options.cascade_only
            or options.chains_only):
        parser.error("generated families require --generated-seed")
    if options.permutations is not None and (
        options.permutations < 1 or not options.only or options.generated_seed is None
    ):
        parser.error("--permutations needs a positive count, --only and --generated-seed")
    if options.narrow_sizes and (
            len(options.narrow_sizes) > 3 or min(options.narrow_sizes) < 24
            or len(set(options.narrow_sizes)) != len(options.narrow_sizes)):
        parser.error("use up to three distinct narrow sizes of at least 24 rows")
    if options.rounds < 1 or not all(math.isfinite(v) and v > 0
                                     for v in (options.time_limit, options.tolerance)):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    if len(set(options.solvers)) != len(options.solvers):
        parser.error("duplicate solver")
    with tempfile.TemporaryDirectory() as tmp:
        if options.generated_seed is None:
            options.directory = ROOT / ".cache" / "benchmarks" / "netlib"
            manifest = ROOT / "benchmarks/netlib.tsv"
        elif options.permutations:
            options.directory = Path(tmp)
            manifest = permuted_manifest(
                options.directory, options.only, options.generated_seed, options.permutations,
            )
            options.only = None
        else:
            from generated_lps import generate
            options.directory = Path(tmp)
            manifest = generate(options.directory, options.generated_seed, options.tier,
                                narrow_sizes=options.narrow_sizes,
                                narrow_only=options.narrow_only, mixed_only=options.mixed_only,
                                small_mixed_only=options.small_mixed_only,
                                cascade_only=options.cascade_only, chains_only=options.chains_only)
        run_manifest(manifest, options, parser)


def run_manifest(manifest, options, parser):
    with manifest.open() as f:
        cases = [r for r in csv.DictReader(f, delimiter="\t") if int(r["tier"]) <= options.tier
                 and (options.only is None or r["name"] == options.only)
                 and (options.max_dimension is None
                      or max(int(r["rows"]), int(r["cols"])) <= options.max_dimension)]
    if not cases:
        parser.error("no matching case in the selected tier")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "solver", "device", "name", "tolerance", "limit", *Score._fields])
    compare(options, cases, writer)


if __name__ == "__main__":
    main()
