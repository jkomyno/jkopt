# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#     "certifi==2026.11.20", "clarabel==0.11.1", "highspy==1.16.1", "numpy==2.5.5", "ortools==10.0.0rc1",
#     "osqp==1.1.3", "scipy==1.18.1",
# ]
# ///
"""Benchmark adapter: list suites, report solver versions, prepare and solve one cell.

`solve` prints one Measurement (bench/src/schema.ts) as a JSON line on stdout.
Optional solvers (gurobipy, pyscipopt, piqp, proxsuite, scs, ecos) come from `uv run --with`.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import resource
import subprocess
import sys
import tempfile
import tomllib
from contextlib import ExitStack, redirect_stdout
from importlib import import_module, metadata
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from typing import Callable, NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import bench_binary  # noqa: E402
import compare_cblib as cones  # noqa: E402
import compare_maros as maros  # noqa: E402
import compare_miplib as mip  # noqa: E402
import compare_netlib as netlib  # noqa: E402
import certifi  # noqa: E402
import highspy  # noqa: E402
import numpy as np  # noqa: E402
import trace_solvers as ts  # noqa: E402
import verify_decimal_hsd  # noqa: E402
import verify_maros  # noqa: E402
import verify_rays  # noqa: E402

ROOT = netlib.ROOT
WORKERS = ROOT / ".cache/bench/bin"
CAP = 1 << 30
FAMILIES = ("lp", "qp", "socp", "milp")
CONTINUOUS = ("lp", "qp", "socp")
REF_STATUS = {"opt": "optimal", "inf": "infeasible", "best": "best_known"}
# trace_solvers.verify and compare_miplib.audit read jkopt's status names.
CLAIM = {"optimal": "Optimal", "infeasible": "Infeasible", "unbounded": "Unbounded"}
HARNESS = {"WallLimit": "time_limit", "MemoryLimit": "memory_limit", "InputError": "error",
           "ProcessError": "error", "HarnessError": "error", "Unsupported": "unavailable",
           "LicenseError": "unavailable", "LicenseLimit": "unavailable"}


class Unavailable(Exception):
    """The solver cannot run this cell: missing package, license or support."""


class Job(NamedTuple):
    suite: str
    case: dict
    family: str
    path: Path
    cone: tuple | None
    tmp: Path
    point: Path
    limit: float
    tol: float
    variant: str
    options: dict


class Solver(NamedTuple):
    package: str | None
    statuses: dict[str, str]
    adapters: dict[str, Callable[[Job], dict]]
    variants: dict[str, tuple[str, ...]]
    options: tuple[str, ...] = ()


def timed(run):
    start = perf_counter()
    raw = run()
    return raw, perf_counter() - start


def read_lp(job):
    """Read the prepared file as trace_solvers.verify does, so point names line up."""
    h = highspy.Highs()
    h.silent()
    if h.readModel(str(job.path)) == highspy.HighsStatus.kError:
        raise ValueError("HiGHS could not read the input")
    h.ensureRowwise()
    lp = h.getLp()
    nnz = job.case.get("nnz_a", job.case.get("nnz"))
    if nnz and len(lp.a_matrix_.value_) != int(nnz):
        verify_maros.restore_small_entries(
            job.path.read_bytes(), lp, h.getOptionValue("small_matrix_value")[1])
    return h, lp


def evaluate(h, lp, x):
    x = np.asarray(x, dtype=float)
    qx = verify_maros.product(h.getModel().hessian_, x)
    return float(np.dot(lp.col_cost_, x) + lp.offset_ + (0 if qx is None else 0.5 * x @ qx))


def worker_dir(options):
    features = ["direct", *([options["device"]] if options["device"] != "cpu" else []),
                *(["threads"] if options["threads"] > 1 else [])]
    return WORKERS / "-".join(features), features


def jkopt(job):
    directory, _ = worker_dir(job.options)
    if not (directory / "trace").is_file():
        raise ValueError(f"missing {directory / 'trace'}, run prepare first")
    ts.BIN = directory
    method = {"cpu-f64-hsd": "hsd", "cpu-f64-pdhg": "pdhg"}.get(job.variant, "auto")
    os.environ.update(JKOPT_METHOD=method, JKOPT_DEVICE=job.options["device"], JKOPT_PRECISION=job.options["precision"],
                      JKOPT_THREADS=str(job.options["threads"]))
    case = dict(job.case, kind="relaxation") if job.suite == "miplib-infeas" else job.case
    row = ts.native("trace", case, job.path, job.tmp, SimpleNamespace(limit=job.limit, wall=None),
                    job.tol, 0)
    scale = 1 if sys.platform == "darwin" else 1024
    row["peak_mib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * scale / 2**20
    if job.family != "milp":
        row.pop("nodes", None)
    return row


def highs(job):
    h, lp = read_lp(job)
    if job.variant != "default":
        if h.setOptionValue("solver", job.variant) != highspy.HighsStatus.kOk:
            raise ValueError(f"HiGHS rejected solver={job.variant}")
        if job.variant == "pdlp":
            h.setOptionValue("pdlp_optimality_tolerance", job.tol)
    _, seconds, x, y = netlib.solve_highs(h, SimpleNamespace(time_limit=job.limit, tolerance=job.tol),
                                          "highs")
    info = h.getInfo()
    counts = (info.simplex_iteration_count, info.ipm_iteration_count, info.pdlp_iteration_count,
              info.qp_iteration_count, info.crossover_iteration_count)
    row = {"status": h.getModelStatus().name.removeprefix("k"), "seconds": seconds,
           "iterations": sum(max(0, c) for c in counts), "objective": info.objective_function_value,
           "x": x, "y": y, "lp": lp, "h": h}
    has_ray, ray = h.getDualRay()[1:]
    if has_ray:
        row["ray"] = ray
    return row


def lp_adapter(solve):
    """compare_netlib's PDLP and Gurobi functions take the row-wise LP."""
    def run(job):
        h, lp = read_lp(job)
        raw = solve(lp, SimpleNamespace(time_limit=job.limit, tolerance=job.tol,
                                        certificate=job.suite == "infeasible"))
        return {**raw, "lp": lp, "h": h}
    return run


def pdlp(lp, options):
    from ortools.pdlp import solve_log_pb2

    result, seconds = netlib.run_pdlp(lp, options)
    log = result.solve_log
    reason = solve_log_pb2.TerminationReason.Name(log.termination_reason)
    stats = log.solution_stats.convergence_information
    return {"status": reason.removeprefix("TERMINATION_REASON_"), "seconds": seconds,
            "iterations": log.iteration_count, "bound": stats[0].dual_objective if stats else None,
            "x": result.primal_solution, "y": result.dual_solution}


def gurobi_lp(lp, options):
    status, seconds, x, y = netlib.solve_gurobi(lp, options, certificate=options.certificate)
    return {"status": status, "seconds": seconds, "x": x, "y": y}


QP_STATS = {
    "clarabel": lambda r: (r.iterations, r.obj_val_dual),
    "osqp": lambda r: (r.info.iter, r.info.dual_obj_val),
    "proxqp": lambda r: (r.info.iter, None),
    "piqp": lambda r: (None, None),
    "gurobi": lambda r: (r[0].BarIterCount, None) if r else (None, None),
}


def qp_adapter(name):
    """compare_maros adapters: time setup and solve, then map duals to jkopt's rows."""
    def run(job):
        h, lp = read_lp(job)
        qp = maros.problem(lp, h.getModel().hessian_)
        with ExitStack() as stack:
            extra = (stack,) if name == "gurobi" else ()
            make = maros.gurobi_solver if name == "gurobi" else maros.ADAPTERS[name]
            solve, point = make(qp, job.tol, 0.0, job.limit, *extra)
            raw, seconds = timed(solve)
            status, _, x, y = point(raw)
            iterations, bound = QP_STATS[name](raw)
        row = {"status": status, "seconds": seconds, "iterations": iterations, "lp": lp, "h": h,
               "x": x, "y": y}
        if bound is not None:
            row["bound"] = bound + lp.offset_
        return row
    return run


CONE_ITERATIONS = {
    "clarabel": lambda r: r.iterations,
    "scs": lambda r: r["info"]["iter"],
    "ecos": lambda r: r["info"]["iter"],
}


def cone_adapter(name):
    def run(job):
        m, _ = job.cone
        solve, point = cones.ADAPTERS[name](m, job.tol, job.limit)
        raw, seconds = timed(solve)
        status, _, x, y = point(raw)
        return {"status": status, "seconds": seconds, "iterations": CONE_ITERATIONS[name](raw),
                "x": x, "y": y}
    return run


def mip_worker(task):
    """compare_miplib workers run in a child process and export their incumbent."""
    def run(job):
        command = mip.worker(task, job.path, str(job.limit), job.point, "--gap", str(job.tol))
        result = mip.solve(command, job.path, job.limit + 30)
        row = {"status": result["status"], "error": result.get("detail") or None}
        for key, field, kind in (("seconds", "solve_s", float), ("nodes", "nodes", int),
                                 ("objective", "objective", float), ("bound", "bound", float)):
            if field in result:
                row[key] = kind(result[field])
        return row
    return run


def ray_checked(job, row):
    """Exact strict separation by either sign of the Farkas ray, or of the returned duals."""
    if "ray" in row or "y" in row:
        ray = row.get("ray", row.get("y"))
    elif job.point.is_file():
        ray = netlib.read_point(job.point, read_lp(job)[1])[2]
    else:
        return False
    names = read_lp(job)[1].row_names_
    rays = job.tmp / "rays"
    rays.mkdir(exist_ok=True)
    for sign in (1, -1):
        (rays / f"{job.case['name']}.tsv").write_text(
            "".join(f"{name}\t{sign * float(v)!r}\n" for name, v in zip(names, ray, strict=True)))
        try:
            verify_rays.check(job.case, rays)
            return True
        except (ValueError, OverflowError):
            continue
    return False


def milp_checked(job, claim):
    """Distinguish a checked point, an uncontradicted bound and reference agreement."""
    sign = -1 if mip.maximizes(job.path) else 1
    evidence = claim["milp"] = dict(sense="max" if sign < 0 else "min", point_checked=False,
                                    bound_consistent=False, reference_agrees=False, proof_verified=False)
    status, known = claim["status"], job.case["status"]
    first = claim.pop("first_incumbent_ms", None)
    if status == "Infeasible" and job.point.exists():
        raise ValueError("infeasible status with a solution")
    if "objective" in claim:
        with redirect_stdout(io.StringIO()) as out:
            mip.verify(job.path, job.point, claim["objective"])
        claim["primal"] = float(out.getvalue().split()[-1])
        evidence["point_checked"] = True
    if first is not None:
        seconds = finite(claim.get("seconds"))
        if not evidence["point_checked"] or seconds is None or not 0 <= first <= seconds * 1e3:
            raise ValueError("invalid first incumbent time")
        claim["first_incumbent_ms"] = first
    if error := mip.audit(job.case, claim, sign, gap=job.tol):
        raise ValueError(error)
    if status == "Infeasible":
        if known != "inf":
            raise ValueError("unsupported infeasibility claim")
        evidence["reference_agrees"] = True
        return True
    if "bound" in claim and math.isfinite(claim["bound"]):
        evidence["bound_consistent"] = True
        if evidence["point_checked"]:
            cost = claim["objective"]
            claim["gap"] = max(0.0, sign * (cost - claim["bound"])) / max(1, abs(cost))
    if status == "Optimal" and known == "opt" and job.case["objective"]:
        ref = job.case["objective"]
        evidence["reference_agrees"] = abs(claim["objective"] - float(ref)) <= mip.slack(ref)
    return status == "Optimal"


def cone_checked(job, claim):
    m, transform = job.cone
    if "x" in claim:
        x, y = np.asarray(claim["x"], dtype=float), np.asarray(claim["y"], dtype=float)
    else:
        values = np.loadtxt(job.point)
        x, y = values[: m.c.size], transform(values[m.c.size:])
    claim["bound"] = m.sign * (m.c0 - m.b @ y)
    return ts.check_cone(claim, m, x, y, job.tol, job.case)


def checked(job, row, status):
    """Run the existing independent check; it fills residuals and objective into the claim."""
    claim = {key: v for key, v in row.items() if v is not None}
    claim["status"] = CLAIM.get(status, row["status"])
    if job.suite == "miplib-infeas":
        # The relaxation worker creates the marker only after Certificate::verify.
        verified = (status in ("infeasible", "unbounded") and not row.get("error")
                    and job.point.is_file() and job.point.read_text() == status)
        ok = verified and status == job.case["status"]
        if verified:
            claim["lp_proof"] = "binary64"
            # Only attribute disagreement to input rounding after replaying
            # the decimal half-line against this exact decompressed file.
            name = job.case["name"]
            if (not ok and status == "infeasible" and job.case["status"] == "unbounded"
                    and name in verify_decimal_hsd.INPUTS.values()):
                witness = ROOT / "benchmarks/results/hsd-exact" / f"{name}.decimal.tsv"
                model, _ = verify_decimal_hsd.check(job.path, witness)
                if model == name:
                    claim["lp_proof"] = "input_rounding"
    elif job.family == "milp":
        try:
            ok = milp_checked(job, claim)
        except (ValueError, OSError, KeyError, ArithmeticError) as error:
            claim["error"] = f"check: {error}"
            ok = False
    elif status == "infeasible" and job.suite == "infeasible":
        ok = ray_checked(job, row)
    elif status != "optimal":
        ok = False
    elif job.family == "socp":
        ok = cone_checked(job, claim)
    else:
        if "x" in row:
            lp = row["lp"]
            claim.setdefault("objective", evaluate(row["h"], lp, row["x"]))
            with job.point.open("w") as f:
                f.write(f"{row['seconds']}\n")
                for name, v in zip(lp.col_names_ + lp.row_names_, [*row["x"], *row["y"]],
                                   strict=True):
                    f.write(f"{name}\t{float(v)!r}\n")
        ok = ts.verify(job.case, claim, job.path, job.point, job.cone, job.tol)
    return ok, claim


def table(**groups):
    """Raw status to schema status, plus harness failures every worker can report."""
    return {raw: status for status, raws in groups.items() for raw in raws} | HARNESS


GUROBI_CODES = {"2": "optimal", "3": "infeasible", "5": "unbounded", "7": "iteration_limit",
                "8": "node_limit", "9": "time_limit", "12": "numerical", "17": "memory_limit"}
GUROBI = (table(optimal=["Optimal"], infeasible=["Infeasible"], unbounded=["Unbounded"],
                time_limit=["TimeLimit"], numerical=["NumericalError"])
          | GUROBI_CODES | {f"GurobiStatus{k}": v for k, v in GUROBI_CODES.items()})

SOLVERS = {
    "jkopt": Solver(
        None,
        table(optimal=["Optimal"], infeasible=["Infeasible"],
              unbounded=["Unbounded", "UnboundedRelaxation"], iteration_limit=["IterationLimit"],
              time_limit=["TimeLimit"], node_limit=["NodeLimit"], numerical=["NumericalError"],
              error=["DeviceError"], other=["Interrupted"]),
        dict.fromkeys(FAMILIES, jkopt),
        # The variant names the configuration; --option sets the device and precision.
        {"cpu-f64-hsd": ("lp",), "cpu-f64-pdhg": ("lp", "qp"),
         "cpu-f64": FAMILIES, "cpu-f32": CONTINUOUS, "wgpu-f32": CONTINUOUS, "cuda-f64": CONTINUOUS},
        ("device", "precision", "threads")),
    "highs": Solver(
        "highspy",
        table(optimal=["Optimal"], infeasible=["Infeasible"], unbounded=["Unbounded"],
              time_limit=["TimeLimit"], iteration_limit=["IterationLimit"],
              memory_limit=["MemoryLimit"],
              error=["Notset", "LoadError", "ModelError", "PresolveError", "SolveError",
                     "PostsolveError"]),
        {"lp": highs, "qp": highs, "milp": mip_worker("highs")},
        {"default": ("lp", "qp", "milp"), "ipm": ("lp",), "simplex": ("lp",), "pdlp": ("lp",)}),
    "gurobi": Solver(
        "gurobipy", GUROBI,
        {"lp": lp_adapter(gurobi_lp), "qp": qp_adapter("gurobi"), "milp": mip_worker("gurobi")},
        {"default": ("lp", "qp", "milp")}),
    "scip": Solver(
        "pyscipopt",
        table(optimal=["Optimal", "gaplimit"], infeasible=["Infeasible"], unbounded=["Unbounded"],
              time_limit=["TimeLimit"], node_limit=["nodelimit", "totalnodelimit", "stallnodelimit"],
              memory_limit=["memlimit"]),
        {"milp": mip_worker("scip")}, {"default": ("milp",)}),
    "clarabel": Solver(
        "clarabel",
        table(optimal=["Solved"], infeasible=["PrimalInfeasible"], unbounded=["DualInfeasible"],
              iteration_limit=["MaxIterations"], time_limit=["MaxTime"],
              numerical=["NumericalError", "InsufficientProgress"]),
        {"lp": qp_adapter("clarabel"), "qp": qp_adapter("clarabel"),
         "socp": cone_adapter("clarabel")},
        {"default": ("lp", "qp", "socp")}),
    "osqp": Solver(
        "osqp",
        table(optimal=["solved"], infeasible=["primal infeasible"], unbounded=["dual infeasible"],
              iteration_limit=["maximum iterations reached"], time_limit=["run time limit reached"],
              error=["problem non convex"]),
        {"qp": qp_adapter("osqp")}, {"default": ("qp",)}),
    "pdlp": Solver(
        "ortools",
        table(optimal=["OPTIMAL"], infeasible=["PRIMAL_INFEASIBLE"], unbounded=["DUAL_INFEASIBLE"],
              time_limit=["TIME_LIMIT"], iteration_limit=["ITERATION_LIMIT", "KKT_MATRIX_PASS_LIMIT"],
              numerical=["NUMERICAL_ERROR"],
              error=["INVALID_PROBLEM", "INVALID_PARAMETER", "INVALID_INITIAL_SOLUTION"]),
        {"lp": lp_adapter(pdlp)}, {"default": ("lp",)}),
    "piqp": Solver(
        "piqp",
        table(optimal=["PIQP_SOLVED"], infeasible=["PIQP_PRIMAL_INFEASIBLE"],
              unbounded=["PIQP_DUAL_INFEASIBLE"], iteration_limit=["PIQP_MAX_ITER_REACHED"],
              numerical=["PIQP_NUMERICS"], error=["PIQP_INVALID_SETTINGS"]),
        {"qp": qp_adapter("piqp")}, {"default": ("qp",)}),
    "proxqp": Solver(
        "proxsuite",
        table(optimal=["PROXQP_SOLVED"], infeasible=["PROXQP_PRIMAL_INFEASIBLE"],
              unbounded=["PROXQP_DUAL_INFEASIBLE"], iteration_limit=["PROXQP_MAX_ITER_REACHED"]),
        {"qp": qp_adapter("proxqp")}, {"default": ("qp",)}),
    "scs": Solver(
        "scs",
        table(optimal=["solved"], infeasible=["infeasible"], unbounded=["unbounded"],
              error=["failure"]),
        {"socp": cone_adapter("scs")}, {"default": ("socp",)}),
    "ecos": Solver(
        "ecos",
        table(optimal=["Optimal solution found"], infeasible=["Primal infeasible"],
              unbounded=["Dual infeasible"],
              iteration_limit=["Maximum number of iterations reached"]),
        {"socp": cone_adapter("ecos")}, {"default": ("socp",)}),
}
MODULES = {"pyscipopt": "pyscipopt", "proxsuite": "proxsuite", "ortools": "ortools.pdlp.python.pdlp"}


def require(name):
    """Import the solver's package and, for Gurobi, start a licensed environment."""
    package = SOLVERS[name].package
    if package is None:
        return
    try:
        import_module(MODULES.get(package, package))
        if name == "gurobi":
            import gurobipy as gp

            with gp.Env(empty=True) as env:
                env.setParam("OutputFlag", 0)
                env.start()
    except Exception as error:  # noqa: BLE001 - any import or license failure
        raise Unavailable(f"{package}: {error}") from error


def version(name):
    """Run after a solve: git is a child process too and would count in the worker's peak RSS."""
    package = SOLVERS[name].package
    if package is not None:
        return metadata.version(package)
    cargo = tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"]
    rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True,
                         capture_output=True, check=False).stdout.strip()
    return f"{cargo}+{rev}" if rev else cargo


def normalize(solver, row):
    raw = str(row["status"]).rsplit(".", 1)[-1]
    status = SOLVERS[solver].statuses.get(raw)
    if status is None:
        status = "error" if row.get("error") or raw.startswith(("Exit", "Error")) else "other"
    return raw, status


def reference_status(case, suite):
    if suite == "infeasible":
        return "infeasible"
    raw = case.get("status") or ""
    return REF_STATUS.get(raw, raw or ("optimal" if case.get("objective") not in (None, "") else None))


def finite(value, kind=float):
    if value is None:
        return None
    value = float(value)
    return kind(value) if math.isfinite(value) else None


def assignment(size, path):
    """Match the Rust assignment benchmark's seed and variable order."""
    from scipy.optimize import linear_sum_assignment

    state = 1
    costs = np.empty((size, size))
    with path.open("w") as out:
        out.write("NAME assignment\nROWS\n N cost\n")
        for i in range(2 * size):
            out.write(f" E r{i}\n")
        out.write("COLUMNS\n")
        for k in range(size * size):
            state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
            i, j = divmod(k, size)
            cost = costs[i, j] = (state >> 11) / (1 << 53)
            out.write(f" x{k} cost {cost} r{i} 1\n x{k} r{size+j} 1\n")
        out.write("RHS\n")
        for i in range(2 * size):
            out.write(f" b r{i} 1\n")
        out.write("ENDATA\n")
    return costs[linear_sum_assignment(costs)].sum()


def cases(suite, tmp):
    if suite == "assignment":
        with (ROOT / "benchmarks/assignment.tsv").open() as manifest:
            for case in csv.DictReader(manifest, delimiter="\t"):
                yield dict(case, kind="lp"), ts.CACHE / suite / (case["name"] + ".mps")
        return
    if suite in ("allocations", "timing") and not (ROOT / ".cache" / f"{suite}.tsv").exists():
        fetch(suite, [])
    if suite != "miplib-infeas":
        yield from ts.cases(suite, tmp)
        return
    with (ROOT / "benchmarks/miplib-infeas.tsv").open() as manifest:
        for case in csv.DictReader(manifest, delimiter="\t"):
            status = {"primal": "infeasible", "dual": "unbounded"}[case["subset"]]
            yield (dict(case, kind="lp", status=status, rows=case["n_cons"], cols=case["n_vars"]),
                   ts.CACHE / "miplib2017-infeas" / (case["name"] + ".mps.gz"))


def find(suite, instance, tmp):
    for case, source in cases(suite, tmp):
        if case["name"] == instance:
            return case, source
    return None


def measure(args, case, source, tmp):
    family = case["kind"]
    solver = SOLVERS[args.solver]
    ref = finite(case.get("objective") or None)
    out = {"family": family, "suite": args.suite, "instance": args.instance, "solver": args.solver,
           "variant": args.variant, "version": None, "device": args.options["device"],
           "precision": args.options["precision"], "threads": args.options["threads"],
           "limit_s": args.limit, "tolerance": args.tolerance, "status": "error",
           "raw_status": "", "checked": False, "ref_objective": ref,
           "ref_status": reference_status(case, args.suite), "error": None}
    try:
        require(args.solver)
        if family not in solver.adapters or family not in solver.variants[args.variant]:
            raise Unavailable(f"{args.solver} {args.variant} does not solve {family}")
        path, cone = ts.prepare(case, source, tmp, CAP)
        job = Job(args.suite, case, family, path, cone, tmp, tmp / "trace.point", args.limit,
                  args.tolerance, args.variant, args.options)
        row = solver.adapters[family](job)
        out["version"] = version(args.solver)
        out["raw_status"], out["status"] = normalize(args.solver, row)
        out["error"] = row.get("error")
        try:
            ok, claim = checked(job, row, out["status"])
        except (ValueError, OSError, KeyError, ArithmeticError) as error:
            ok, claim = False, row
            out["error"] = f"check: {error}"
        if args.suite == "miplib-infeas":
            out["lp_proof"] = claim.get("lp_proof")
        if family == "milp":
            out["milp"] = claim.get("milp")
            out["error"] = claim.get("error") or out["error"]
            out["first_incumbent_ms"] = finite(claim.get("first_incumbent_ms"))
            ok = ok and not out["error"]
        meaningful = family == "milp" or out["status"] not in ("infeasible", "unbounded")
        out.update(checked=bool(ok), objective=finite(claim.get("objective")) if meaningful else None,
                   bound=finite(claim.get("bound")) if meaningful else None, gap=finite(claim.get("gap")),
                   primal=finite(claim.get("primal")), dual=finite(claim.get("dual")),
                   iterations=finite(row.get("iterations"), int), nodes=finite(row.get("nodes"), int),
                   peak_mib=finite(row.get("peak_mib")))
        seconds = finite(row.get("seconds"))
        out["solve_ms"] = None if seconds is None else seconds * 1e3
    except Unavailable as error:
        out.update(status="unavailable", error=str(error))
    except Exception as error:  # noqa: BLE001 - every failure is a measured outcome
        out["error"] = f"{type(error).__name__}: {error}"[:500]
    if out.get("objective") is not None and ref is not None and (family != "milp" or out["ref_status"] == "optimal"):
        out["ref_error"] = abs(out["objective"] - ref) / max(1, abs(ref))
    keys = ("solve_ms", "iterations", "nodes", "objective", "bound", "ref_error", "gap", "primal",
            "dual", "first_incumbent_ms", "peak_mib")
    return {**dict.fromkeys(keys), **out}


def digest_ok(case, source):
    if not isinstance(source, Path):
        return True
    expected = case.get("mps_sha256") or case.get("sha256")
    if not source.is_file():
        return False
    with source.open("rb") as f:
        return not expected or hashlib.file_digest(f, "sha256").hexdigest() == expected


def listing(suite):
    def number(case, *keys):
        return next((int(case[k]) for k in keys if case.get(k) not in (None, "")), None)

    if suite in ("reordered", "reordered-extra"):
        # Plan from the manifest. Shuffling happens only after both inputs are verified.
        models = {case["instance"]: case for case in listing("netlib")}
        start = 100 if suite == "reordered-extra" else 0
        return [dict(models[name], instance=f"{name}-{seed}")
                for name in ("woodw", "greenbeb") for seed in range(start, start + 3)]
    with tempfile.TemporaryDirectory() as tmp:
        return [{"instance": case["name"], "family": case["kind"],
                 "ref_objective": finite(case.get("objective") or None),
                 "ref_status": reference_status(case, suite),
                 "rows": number(case, "rows", "cons"), "cols": number(case, "cols", "vars"),
                 "nnz": number(case, "nnz", "nnz_a"), "available": digest_ok(case, source)}
                for case, source in cases(suite, Path(tmp))]


def fetch(suite, names):
    if suite == "assignment":
        for case, path in cases(suite, None):
            if case["name"] in names:
                path.parent.mkdir(parents=True, exist_ok=True)
                cost = assignment(int(case["rows"]) // 2, path)
                if not digest_ok(case, path) or not math.isclose(cost, float(case["objective"]), rel_tol=1e-14):
                    raise ValueError(f"{path}: assignment data or optimum mismatch")
        return
    if suite in ("reordered", "reordered-extra"):
        return fetch("netlib", ["woodw", "greenbeb"])
    scripts = {
        "allocations": ["generated_allocations.py"],
        "timing": ["generated_paths.py"],
        **{name: ["select_holdout.py", "--restore", f"benchmarks/{name}.tsv"]
           for name in ("holdout", "transfer", "unseen", "difficult")},
        "netlib": ["fetch_benchmarks.py", "--suite", "netlib", "--only", *names],
        "infeasible": ["fetch_benchmarks.py", "--suite", "infeasible", "--only", *names],
        "maros": ["fetch_benchmarks.py", "--suite", "maros", "--only", *names],
        "convex": ["fetch_convex.py", "--tier", "3"],
        "cblib": ["fetch_cblib.py", "--only", *names],
        "lots": ["generate_lots.py"],
        "miplib-infeas": ["fetch_infeas.py", "--only", *names],
        "miplib": ["fetch_miplib.py"],
        "stress": ["fetch_stress.py", "--names", *names],
    }
    script, *args = scripts[suite]
    subprocess.run([sys.executable, ROOT / "scripts" / script, *args], check=True,
                   env={**os.environ, "SSL_CERT_FILE": certifi.where()})


def prepare(solver, options):
    if solver == "jkopt":
        directory, features = worker_dir(options)
        directory.mkdir(parents=True, exist_ok=True)
        binary = bench_binary.build(directory, "trace", features)
        if options["device"] != "cpu":
            return subprocess.check_output([binary, "--probe", options["device"]],
                                           text=True, timeout=30).strip()
        return None
    require(solver)


def parse_options(parser, solver, pairs):
    options = {"device": "cpu", "precision": "f64", "threads": 1}
    choices = {"device": ("cpu", "wgpu", "cuda"), "precision": ("f64", "f32")}
    for pair in pairs:
        key, sep, value = pair.partition("=")
        if not sep or key not in SOLVERS[solver].options:
            parser.error(f"{solver} takes no option {pair!r}")
        if key == "threads":
            if not value.isdigit() or int(value) < 1:
                parser.error("threads must be a positive integer")
            value = int(value)
        elif value not in choices[key]:
            parser.error(f"{key} must be one of {choices[key]}")
        options[key] = value
    return options


def emit(value):
    print(json.dumps(value, allow_nan=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("versions").add_argument("--solver", choices=SOLVERS)
    suites = ["assignment", "miplib-infeas", *ts.SUITES, *ts.GENERATED_SUITES]
    commands.add_parser("list").add_argument("--suite", required=True, choices=suites)
    download = commands.add_parser("fetch")
    download.add_argument("--suite", required=True, choices=suites)
    download.add_argument("names", nargs="+")
    cell = commands.add_parser("prepare")
    solve = commands.add_parser("solve")
    for command in (cell, solve):
        command.add_argument("--solver", required=True, choices=SOLVERS)
        command.add_argument("--variant", default="default")
        command.add_argument("--option", action="append", default=[], metavar="KEY=VALUE")
    solve.add_argument("--suite", required=True, choices=suites)
    solve.add_argument("--instance", required=True)
    solve.add_argument("--limit", type=float, required=True)
    solve.add_argument("--tolerance", type=float, required=True)
    args = parser.parse_args()
    if args.command in ("prepare", "solve"):
        if args.variant not in SOLVERS[args.solver].variants:
            parser.error(f"{args.solver} has variants {list(SOLVERS[args.solver].variants)}")
        args.options = parse_options(parser, args.solver, args.option)
    if args.command == "solve" and not all(
            math.isfinite(v) and v > 0 for v in (args.limit, args.tolerance)):
        parser.error("limit and tolerance must be positive and finite")
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[variable] = "1"
    # Solver libraries may print from native code, so stdout carries only our JSON.
    sys.stdout.flush()
    stdout = os.dup(1)
    os.dup2(2, 1)
    try:
        result = run(parser, args)
    finally:
        sys.stdout.flush()
        os.dup2(stdout, 1)
    if result is not None:
        emit(result)


def run(parser, args):
    if args.command == "versions":
        versions = {}
        for name in ([args.solver] if args.solver else SOLVERS):
            try:
                require(name)
                versions[name] = version(name)
            except Unavailable:
                versions[name] = None
        return versions
    if args.command == "fetch":
        return fetch(args.suite, args.names)
    if args.command == "list":
        return listing(args.suite)
    if args.command == "prepare":
        try:
            return prepare(args.solver, args.options)
        except Unavailable as error:
            print(error, file=sys.stderr)
            sys.exit(3)
        return None
    with tempfile.TemporaryDirectory() as tmp:
        suite, work = Path(tmp) / "suite", Path(tmp) / "cell"
        suite.mkdir()
        work.mkdir()
        found = find(args.suite, args.instance, suite)
        if found is None:
            parser.error(f"{args.suite} has no instance {args.instance!r}")
        return measure(args, *found, work)


if __name__ == "__main__":
    main()
