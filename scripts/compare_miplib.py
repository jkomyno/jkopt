# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0"]
# ///
"""Compare the jkopt CLI with HiGHS, SCIP, Gurobi or another build on cached MIPLIB inputs, one thread each."""

import argparse
import csv
import gzip
import hashlib
import io
import math
import subprocess
import sys
import zlib
from contextlib import redirect_stderr, redirect_stdout
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import highspy
from check_milp import verify
from mps_order import reorder_columns, reorder_rows
from report_miplib import reference_option, reference_rows
from run_stress import GAP_TIMES, ROOT, measure

TOL = 1e-8
MANIFEST = ROOT / "benchmarks" / "miplib.tsv"
HIGHS = f"HiGHS-{highspy.Highs().version()}"
CACHE = ROOT / ".cache/benchmarks/miplib"
FIELDS = [
    "name",
    "development",
    "reference_status",
    "reference",
    "solver",
    "position",
    "limit_s",
    "wall_limit_s",
    "status",
    "accepted",
    "check",
    "objective",
    "bound",
    "gap",
    "nodes",
    "solve_s",
    "wall_s",
    "peak_mib",
    "sense",
    "first_incumbent_s",
    "detail",
]
SEARCH_FIELDS = [
    "root_bound", "strengthened_bound", "tree_lps", "tree_lp_s", "mir_rounds", "mir_s",
    *GAP_TIMES,
]


def export(point, columns):
    """Write (name, value, integer) columns, snapping integers within TOL for the audit."""
    with open(point, "x") as output:
        for name, value, integer in columns:
            if integer and abs(value - round(value)) <= TOL:
                value = round(value)
            print(name, value, sep="\t", file=output)


def highs_worker(path, seconds, point=None, gap=TOL):
    """Solve in this process and print the fields that `measure` reads."""
    model = highspy.Highs()
    model.silent()
    for key, value in (
        ("threads", 1),
        ("mip_rel_gap", gap),
        ("mip_abs_gap", gap),
        ("mip_feasibility_tolerance", TOL),
        ("primal_feasibility_tolerance", TOL),
        ("dual_feasibility_tolerance", TOL),
    ):
        if model.setOptionValue(key, value) != highspy.HighsStatus.kOk:
            raise ValueError(f"HiGHS rejected option {key}")
    if any(model.getOptionValue(key) != (highspy.HighsStatus.kOk, gap)
           for key in ("mip_rel_gap", "mip_abs_gap")):
        raise ValueError("HiGHS did not apply the requested MIP gap")
    if model.readModel(path) == highspy.HighsStatus.kError:
        print(f"HiGHS could not read {path}", file=sys.stderr)
        return 2
    # HiGHS also applies time_limit to its MPS reader. Both parsers are
    # budgeted by the process deadline, separately from optimization.
    if model.setOptionValue("time_limit", float(seconds)) != highspy.HighsStatus.kOk:
        raise ValueError("HiGHS rejected the solve time limit")
    start = perf_counter()
    model.run()
    elapsed = perf_counter() - start
    info = model.getInfo()
    status = model.getModelStatus().name.removeprefix("k")
    print(f"status {status}")
    feasible = int(highspy.SolutionStatus.kSolutionStatusFeasible)
    if int(info.primal_solution_status) == feasible and math.isfinite(
        info.objective_function_value
    ):
        print(f"objective {info.objective_function_value!r}")
        if point:
            lp = model.getLp()
            integer = [kind == highspy.HighsVarType.kInteger for kind in lp.integrality_]
            export(point, zip(lp.col_names_, model.getSolution().col_value,
                              integer or [False] * lp.num_col_, strict=True))
    # Other statuses can leave the bound at a default value.
    if status in ("Optimal", "TimeLimit"):
        print(f"best bound {info.mip_dual_bound!r}")
    print(f"nodes {info.mip_node_count}")
    print(f"time {elapsed:.9f}")
    return 0 if status == "Optimal" else 1


def gurobi_worker(path, seconds, point, gap=TOL):
    """Run the optional local optimizer and export the incumbent for independent audit."""
    import gurobipy as gp

    try:
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", 0)
            env.start()
            with gp.read(path, env=env) as model:
                model.Params.Threads = 1
                model.Params.MIPGap = gap
                model.Params.MIPGapAbs = gap
                if model.Params.MIPGap != gap or model.Params.MIPGapAbs != gap:
                    raise ValueError("Gurobi did not apply the requested MIP gap")
                model.Params.IntFeasTol = TOL
                model.Params.FeasibilityTol = TOL
                model.Params.OptimalityTol = TOL
                model.Params.TimeLimit = float(seconds)
                start = perf_counter()
                model.optimize()
                elapsed = perf_counter() - start
                status = {
                    gp.GRB.OPTIMAL: "Optimal",
                    gp.GRB.INFEASIBLE: "Infeasible",
                    gp.GRB.UNBOUNDED: "Unbounded",
                    gp.GRB.INF_OR_UNBD: "InfeasibleOrUnbounded",
                    gp.GRB.TIME_LIMIT: "TimeLimit",
                    gp.GRB.NUMERIC: "NumericalError",
                }.get(model.Status, f"GurobiStatus{model.Status}")
                print(f"status {status}")
                if model.SolCount:
                    print(f"objective {model.ObjVal!r}")
                    export(point, ((v.VarName, v.X, v.VType in ("I", "B"))
                                   for v in model.getVars()))
                if status in ("Optimal", "TimeLimit") and abs(model.ObjBound) < gp.GRB.INFINITY:
                    print(f"best bound {model.ObjBound!r}")
                print(f"nodes {int(model.NodeCount)}")
                print(f"time {elapsed:.9f}")
                return 0 if status == "Optimal" else 1
    except gp.GurobiError as error:
        if error.errno in (gp.GRB.Error.SIZE_LIMIT_EXCEEDED, gp.GRB.Error.NO_LICENSE):
            print("status LicenseError")
            print("time 0")
            print(f"Gurobi error {error.errno}", file=sys.stderr)
            return 1
        print(f"Gurobi error {error.errno}: {error}", file=sys.stderr)
        return 2


def scip_worker(path, seconds, point=None, gap=TOL):
    """Solve with SCIP in this process and print the fields that `measure` reads."""
    import pyscipopt

    model = pyscipopt.Model()
    model.hideOutput()
    model.readProblem(path)
    # SCIP's default feasibility tolerance is 1e-6. Match the other solvers.
    for key, value in (
        ("limits/gap", gap),
        ("limits/absgap", gap),
        ("numerics/feastol", TOL),
        ("parallel/maxnthreads", 1),
        ("lp/threads", 1),
        ("limits/time", float(seconds)),
    ):
        model.setParam(key, value)
    if any(model.getParam(key) != gap for key in ("limits/gap", "limits/absgap")):
        raise ValueError("SCIP did not apply the requested MIP gap")
    start = perf_counter()
    model.optimize()
    elapsed = perf_counter() - start
    status = {
        "optimal": "Optimal",
        "infeasible": "Infeasible",
        "timelimit": "TimeLimit",
        "unbounded": "Unbounded",
        "inforunbd": "InfeasibleOrUnbounded",
    }.get(model.getStatus(), model.getStatus())
    print(f"status {status}")
    if model.getNSols() > 0:
        print(f"objective {model.getObjVal()!r}")
        if point:
            export(point, ((v.name, model.getVal(v), v.vtype() in ("BINARY", "INTEGER"))
                           for v in model.getVars()))
    # SCIP reports an infinite bound as ±1e20. Omit it like HiGHS does.
    bound = model.getDualbound()
    if status in ("Optimal", "TimeLimit", "gaplimit") and abs(bound) < model.infinity():
        print(f"best bound {bound!r}")
    print(f"nodes {model.getNNodes()}")
    print(f"time {elapsed:.9f}")
    return 0 if status == "Optimal" else 1


def worker(task, *args):
    return [sys.executable, Path(__file__).resolve(), f"--worker-{task}", *args]


def unpack(row, target, cap, cache=None):
    """Check and expand one archive. Return False if it exceeds `cap` bytes."""
    if cache is None:
        cache = CACHE
    with (cache / f"{row['name']}.mps.gz").open("rb") as packed:
        if hashlib.file_digest(packed, "sha256").hexdigest() != row["sha256"]:
            raise ValueError("archive does not match manifest")
        packed.seek(0)
        size = 0
        with gzip.open(packed) as source, target.open("xb") as sink:
            while chunk := source.read(1 << 20):
                size += len(chunk)
                if size > cap:
                    return False
                sink.write(chunk)
    return True


def maximizes(path):
    in_sense = False
    with path.open(encoding="utf-8", errors="replace") as source:
        for line in source:
            words = line.upper().split()
            if not words or line.startswith("*"):
                continue
            if not line[0].isspace():
                if words[0] in ("COLUMNS", "OBJSENSEMAX"):
                    return words[0] == "OBJSENSEMAX"
                in_sense = words.pop(0) == "OBJSENSE"
            if in_sense and words:
                return words[0] in ("MAX", "MAXIMIZE")
    return False


def slack(reference):
    """Allow the solver tolerance or half a unit in the last printed digit."""
    value = Decimal(reference)
    exponent = value.as_tuple().exponent
    exact = exponent <= 0 and value == value.to_integral_value()
    rounding = 0.0 if exact else float(Decimal(1).scaleb(exponent) / 2)
    return max(TOL * max(1.0, abs(float(value))), rounding)


def audit(row, run, sign=1, *, gap=None):
    """Describe the first false claim in a run, or return an empty string.

    Use sign -1 for maximization, so that bounds are always lower bounds here.
    """
    status, known = run["status"], row["status"]
    cost = sign * float(run["objective"]) if "objective" in run else math.inf
    bound = sign * float(run["bound"]) if "bound" in run else -math.inf
    if math.isnan(cost) or math.isnan(bound) or cost == -math.inf:
        return "objective or bound is not a number"
    scale = TOL * max(1.0, abs(cost)) if math.isfinite(cost) else 0.0
    if bound > cost + scale:
        return "bound crosses the objective"
    # Legacy studies allow rounding at their 1e-8 gap. The comparison target
    # affects only gap closure, never the bound or reference checks.
    allowed = scale * (1 + 1e-6) if gap is None else gap * max(1.0, abs(cost))
    if status == "Optimal" and not (
        math.isfinite(cost) and math.isfinite(bound) and cost - bound <= allowed
    ):
        return "optimal status without a closed gap"
    if status == "Infeasible" and math.isfinite(cost):
        return "infeasible status with a solution"
    if known == "inf" and (math.isfinite(cost) or status in ("Optimal", "Unbounded")):
        return "reference is infeasible"
    if known in ("opt", "best") and status == "Infeasible":
        return "reference is feasible"
    if known == "opt" and status == "Unbounded":
        return "reference is bounded"
    if known not in ("opt", "best") or not row["objective"]:
        return ""
    reference, margin = sign * float(row["objective"]), slack(row["objective"])
    if bound > reference + margin:
        return "bound excludes the reference"
    if known == "opt" and cost < reference - margin:
        return "objective beats the known optimum"
    if gap is None and status == "Optimal" and cost > reference + margin:
        return "optimal status above the reference"
    return ""


def check_point(path, point, objective, wall, *, exact=False):
    """Return a diagnostic or the independently measured maximum violation."""
    if not point.is_file():
        return "solution file is missing", ""
    try:
        result = subprocess.run(
            worker("verify-exact" if exact else "verify", path, point, objective),
            capture_output=True,
            text=True,
            timeout=wall,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return "solution check timed out", ""
    if result.returncode == 0:
        fields = result.stdout.strip().split("\t")
        try:
            if len(fields) == 3 and 0 <= float(fields[2]) <= TOL:
                return "", fields[2]
        except ValueError:
            pass
        return "invalid solution check output", ""
    lines = result.stderr.strip().splitlines() or [f"exit {result.returncode}"]
    return f"solution check failed: {lines[-1]}", ""


def solve(command, path, wall, *, counters=False):
    """Run one solver, turning every failure into a status and a detail."""
    log = io.StringIO()
    try:
        with redirect_stderr(log):
            run = measure(command, wall, counters=counters)
    except (OSError, ValueError, IndexError) as error:
        run = {"status": "HarnessError"}
        log.write(str(error))
    lines = log.getvalue().replace(str(path), path.name).strip().splitlines()
    run["detail"] = lines[0].strip() if lines else ""
    if run["status"] == "InputError" and any(
        text in run["detail"].lower() for text in ("unsupported", "needs finite bounds")
    ):
        run["status"] = "Unsupported"
    return run


def run_local(binary, path, nodes, point, *, counters=False):
    """Run one single-threaded jkopt solve under the one-second MILP budget."""
    return solve(
        [
            binary,
            "solve",
            path,
            "--method",
            "milp",
            "--threads",
            "1",
            "--tolerance",
            str(TOL),
            "--time-limit",
            "1",
            "--node-limit",
            str(nodes),
            "--search-stats",
            "--solution",
            point,
        ],
        path,
        31,
        counters=counters,
    )


def solve_checked(binary, path, reference, nodes, point, *, counters=False):
    """Run a one-second minimization and check the exported point in original units.

    Use a fresh solution path in a temporary directory for each call. If the
    solver saw permuted rows or columns, pass the original MPS in the reference.
    """
    result = run_local(binary, path, nodes, point, counters=counters)
    error = audit(reference, result)
    if "objective" in result:
        try:
            original = path
            if "original" in reference:
                original = point.with_suffix(".mps")
                original.write_text(reference["original"])
            with redirect_stdout(io.StringIO()) as checked:
                verify(original, point, float(result["objective"]), exact=True)
            result["residual"] = checked.getvalue().strip().split("\t")[-1]
        except (OSError, ValueError) as exc:
            error = f"{error} {exc}".strip()
    if result["status"] not in ("Optimal", "NodeLimit", "TimeLimit"):
        error = error or result.get("detail") or result["status"]
    result["verified"] = int(not error and "residual" in result)
    result.pop("gap", None)
    if result["verified"] and "bound" in result:
        cost, bound = float(result["objective"]), float(result["bound"])
        if math.isfinite(bound):
            result["gap"] = (cost - bound) / max(1.0, abs(cost))
    result["accepted"] = int(
        result["verified"]
        and result["status"] == "Optimal"
        and float(result["solve_s"]) <= 1
    )
    result["check"] = error
    return result


def compare(
    row, index, binary, seconds, wall, cap, cache=None, *,
    others=None, baseline=None, gap=None, search_stats=False, exact_points=False,
    row_order=None, column_order=None, baseline_stats=False, node_limit=None,
):
    """Yield one result per solver. The manifest index rotates the order."""
    if others is None:
        others = ["baseline"] if baseline else [HIGHS]
    if node_limit is not None and (node_limit < 1 or not baseline or others != ["baseline"]):
        raise ValueError("a matched positive node limit requires two local builds")
    order = ["jkopt", *others]
    shift = index % len(order)
    order = order[shift:] + order[:shift]
    with TemporaryDirectory() as tmp:
        original = path = Path(tmp) / f"{row['name']}.mps"
        failure, sign = None, 1
        try:
            if unpack(row, path, cap, cache):
                sign = -1 if maximizes(path) else 1
                if row_order is not None:
                    path = original.with_suffix(".rows.mps")
                    reorder_rows(original, path, row_order)
                if column_order is not None:
                    source, path = path, original.with_suffix(".cols.mps")
                    reorder_columns(source, path, column_order)
            else:
                failure = {"status": "TooLarge", "detail": f"expands past {cap} bytes"}
        except (OSError, EOFError, ValueError, zlib.error) as error:
            detail = str(error).replace(f"{ROOT}/", "")
            failure = {"status": "InputError", "detail": detail}
        for position, label in enumerate(order, 1):
            point = Path(tmp) / f"{label}.tsv"
            if label == HIGHS:
                command = worker("highs", path, str(seconds), point)
            elif label.startswith("Gurobi-"):
                command = worker("gurobi", path, str(seconds), point)
            elif label.startswith("SCIP-"):
                command = worker("scip", path, str(seconds), point)
            else:
                command = [
                    binary if label == "jkopt" else baseline,
                    "solve",
                    path,
                    "--method",
                    "milp",
                    "--threads",
                    "1",
                    "--tolerance",
                    str(TOL if gap is None else gap),
                    "--time-limit",
                    str(seconds),
                    "--node-limit",
                    str(node_limit if node_limit is not None else 1_000_000_000),
                    "--solution",
                    point,
                ]
                if search_stats and (label == "jkopt" or baseline_stats):
                    command.append("--search-stats")
            if gap is not None and label not in ("jkopt", "baseline"):
                command.extend(["--gap", str(gap)])
            run = dict(failure) if failure else solve(command, path, wall)
            if not failure:
                run["check"] = audit(row, run, sign, gap=gap)
                if "objective" in run:
                    error, run["point_violation"] = check_point(
                        original, point, run["objective"], wall, exact=exact_points,
                    )
                    run["check"] = " | ".join(filter(None, (run["check"], error)))
            if "objective" in run and "bound" in run:
                cost, bound = float(run["objective"]), float(run["bound"])
                run["gap"] = sign * (cost - bound) / max(1.0, abs(cost))
            else:
                run.pop("gap", None)
            run["accepted"] = int(
                run["status"] in ("Optimal", "Infeasible")
                and not run["check"]
                and float(run["solve_s"]) <= seconds
            )
            run.update(
                name=row["name"],
                sense="" if failure else ("max" if sign < 0 else "min"),
                development=row["development"],
                reference_status=row["status"],
                reference=row["objective"],
                solver=label,
                position=position,
                limit_s=seconds,
                wall_limit_s=wall,
            )
            run["detail"] = run.get("detail") or "-"
            result = {key: run.get(key, "") for key in FIELDS}
            if gap is not None:
                result["target_gap"] = gap
            if search_stats:
                result.update({k: run.get(k, "") for k in SEARCH_FIELDS})
            if exact_points:
                result["point_violation"] = run.get("point_violation", "")
            if row_order is not None:
                result["row_order"] = row_order
            if column_order is not None:
                result["column_order"] = column_order
            yield result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument(
        "--baseline", type=Path, help="compare against this jkopt build instead of HiGHS"
    )
    parser.add_argument(
        "--jkopt-only", action="store_true",
        help="audit jkopt against the manifest and check exported points without a second solve",
    )
    parser.add_argument("--names", nargs="+")
    parser.add_argument(
        "--rounds", type=int, default=1,
        help="rotate the solver order on each full repetition of the panel",
    )
    parser.add_argument("--row-order", help="reverse or an integer constraint shuffle seed")
    parser.add_argument(
        "--column-order", help="reverse or an integer shuffle seed within integer marker blocks",
    )
    parser.add_argument("--gap", type=float, help="shared MIP gap target (default legacy 1e-8)")
    parser.add_argument("--search-stats", action="store_true", help="profile the candidate tree search")
    parser.add_argument(
        "--baseline-stats", action="store_true",
        help="profile both jkopt builds when the baseline supports --search-stats",
    )
    parser.add_argument(
        "--exact-points", action="store_true",
        help="check exported points with exact binary64 products and report the maximum violation",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=MANIFEST,
        help="model list; archives live in .cache/benchmarks/<stem> (default miplib.tsv)",
    )
    parser.add_argument(
        "--solvers",
        nargs="+",
        choices=["highs", "scip", "gurobi"],
        help="reference solvers to run beside jkopt (default highs unless --baseline is set)",
    )
    parser.add_argument("--seconds", type=float, default=5.0, help="solver time limit")
    parser.add_argument(
        "--wall",
        type=float,
        help="process time limit per solver, including parsing (default seconds + 30)",
    )
    parser.add_argument("--offset", type=int, default=0, help="selected rows to skip")
    parser.add_argument("--count", type=int, help="selected rows to run after offset")
    parser.add_argument(
        "--max-mib",
        type=int,
        default=256,
        help="report larger expanded inputs as TooLarge without solving (default 256)",
    )
    reference_option(parser)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("expected at least one round")
    if args.baseline_stats:
        if args.baseline is None:
            parser.error("--baseline-stats requires --baseline")
        args.search_stats = True
    for order in (args.row_order, args.column_order):
        if order not in (None, "reverse"):
            try:
                int(order)
            except ValueError:
                parser.error("order must be reverse or an integer seed")
    if args.gap is not None and not 0 < args.gap < 1:
        parser.error("expected a gap between 0 and 1")
    wall = args.seconds + 30 if args.wall is None else args.wall
    if not 0 < args.seconds <= wall < math.inf:
        parser.error("expected positive finite limits and wall >= seconds")
    if args.offset < 0 or (args.count is not None and args.count < 1):
        parser.error("expected offset >= 0 and count >= 1")
    if args.max_mib < 1:
        parser.error("expected max-mib >= 1")
    if not args.binary.is_file():
        parser.error(f"build the release binary first ({args.binary})")
    if args.baseline is not None and not args.baseline.is_file():
        parser.error(f"missing baseline binary ({args.baseline})")
    stem = args.manifest.stem
    cache = ROOT / ".cache" / "benchmarks" / stem
    if args.jkopt_only:
        if args.baseline is not None or args.solvers:
            parser.error("--jkopt-only cannot be combined with --baseline or --solvers")
        others = []
    elif args.baseline is not None and not args.solvers:
        others = ["baseline"]
    else:
        solvers = args.solvers or ["highs"]
        labels = {"highs": HIGHS}
        if "scip" in solvers:
            import pyscipopt

            labels["scip"] = f"SCIP-{pyscipopt.Model().version()}"
        if "gurobi" in solvers:
            try:
                import gurobipy
            except ImportError:
                parser.error("use uv run --with gurobipy scripts/compare_miplib.py for Gurobi")
            labels["gurobi"] = "Gurobi-" + ".".join(map(str, gurobipy.gurobi.version()))
        others = [labels[s] for s in dict.fromkeys(solvers)]
        if args.baseline is not None:
            others.insert(0, "baseline")
    rows = list(enumerate(reference_rows(args.manifest, args.exact_references)))
    if args.names:
        missing = set(args.names) - {row["name"] for _, row in rows}
        if missing:
            parser.error(f"unknown inputs {sorted(missing)}")
        rows = [(i, row) for i, row in rows if row["name"] in args.names]
    end = None if args.count is None else args.offset + args.count
    fields = FIELDS + (["target_gap"] if args.gap is not None else [])
    if args.rounds > 1:
        fields.insert(0, "round")
    if args.search_stats:
        fields += SEARCH_FIELDS
    if args.exact_points:
        fields.append("point_violation")
    if args.row_order is not None:
        fields.append("row_order")
    if args.column_order is not None:
        fields.append("column_order")
    writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    sys.stdout.flush()
    panel = rows[args.offset : end]
    for repeat in range(args.rounds):
        for index, row in panel:
            for result in compare(
                row, index + repeat, args.binary.resolve(), args.seconds, wall, args.max_mib << 20,
                cache, others=others, gap=args.gap, search_stats=args.search_stats,
                exact_points=args.exact_points, baseline_stats=args.baseline_stats,
                row_order=args.row_order, column_order=args.column_order,
                baseline=args.baseline.resolve() if args.baseline else None,
            ):
                if args.rounds > 1:
                    result["round"] = repeat + 1
                writer.writerow(result)
                sys.stdout.flush()


if __name__ == "__main__":
    args = sys.argv[1:]
    target = TOL
    if len(args) >= 3 and args[0].startswith("--worker-") and args[-2] == "--gap":
        target = float(args[-1])
        if not 0 < target < 1:
            raise ValueError("invalid MIP gap")
        args = args[:-2]
    match args:
        case ["--worker-highs", model_path, limit, *point]:
            sys.exit(highs_worker(model_path, limit, *point, gap=target))
        case ["--worker-gurobi", model_path, limit, point_path]:
            sys.exit(gurobi_worker(model_path, limit, point_path, gap=target))
        case ["--worker-scip", model_path, limit, *point]:
            sys.exit(scip_worker(model_path, limit, *point, gap=target))
        case ["--worker-verify", model_path, point_path, value]:
            verify(Path(model_path), Path(point_path), float(value))
        case ["--worker-verify-exact", model_path, point_path, value]:
            verify(Path(model_path), Path(point_path), float(value), exact=True)
        case _:
            main()
