# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare verified MILP solutions and time to proof on pinned MIPLIB inputs."""

import argparse
import csv
import math
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import highspy
from check_milp import verify
from run_stress import cases, measure

TOL = 1e-8


def highs(path, limit):
    wall = perf_counter()
    model = highspy.Highs()
    model.silent()
    for key, value in (
        ("threads", 1),
        ("mip_rel_gap", TOL),
        ("mip_abs_gap", TOL),
        ("mip_feasibility_tolerance", TOL),
        ("time_limit", float(limit)),
    ):
        if model.setOptionValue(key, value) != highspy.HighsStatus.kOk:
            raise ValueError(key)
    if model.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError(path)
    start = model.getRunTime()
    if model.run() == highspy.HighsStatus.kError:
        raise RuntimeError(model.getModelStatus())
    elapsed = model.getRunTime() - start
    info = model.getInfo()
    status = model.getModelStatus().name.removeprefix("k")
    return (
        status,
        info.objective_function_value,
        info.mip_dual_bound,
        info.mip_gap,
        elapsed,
        perf_counter() - wall,
    )


def jkopt(path, binary, limit, *, nodes=100000):
    with TemporaryDirectory() as tmp:
        point = Path(tmp) / "point.tsv"
        fields = measure(
            [
                binary,
                "solve",
                path,
                "--method",
                "milp",
                "--time-limit",
                str(limit),
                "--tolerance",
                str(TOL),
                "--node-limit",
                str(nodes),
                "--solution",
                point,
            ],
            timeout=limit + 10,
        )
        if "objective" in fields:
            objective = float(fields["objective"])
            with redirect_stdout(sys.stderr):
                verify(path, point, objective)
        elif fields["status"] in ("TimeLimit", "NodeLimit", "IterationLimit"):
            objective = math.inf
        else:
            raise ValueError(fields)
        return (
            fields["status"],
            objective,
            float(fields.get("bound", -math.inf)),
            float(fields.get("gap", math.inf)),
            float(fields["solve_s"]),
            fields["wall_s"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--limit", type=int, default=30)
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--names", nargs="+", default=["nursesched-medium-hint03"])
    parser.add_argument(
        "--before",
        type=Path,
        help="compare with a previous jkopt build instead of HiGHS",
    )
    args = parser.parse_args()
    if min(args.limit, args.trials) < 1:
        parser.error("expected a positive time limit and trial count")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "name",
            "trial",
            "solver",
            "limit_s",
            "status",
            "objective",
            "bound",
            "gap",
            "solve_s",
            "wall_s",
        ]
    )
    order = [
        ("jkopt", args.binary),
        (
            "before" if args.before else f"HiGHS-{highspy.Highs().version()}",
            args.before,
        ),
    ]
    for row, path in cases("stress", 3, args.names, "milp"):
        if row["mip_status"] != "opt":
            parser.error(f"expected a known optimum for {row['name']}")
        optimum = float(row["mip_optimum"])
        # Some fractional MIPLIB references carry more digits than the
        # costs in the distributed MPS. Keep integer checks absolute.
        slack = TOL if optimum.is_integer() else max(TOL, 1e-10 * abs(optimum))
        for trial in range(1, args.trials + 1):
            for label, binary in order:
                result = (
                    jkopt(path, binary, args.limit)
                    if binary is not None
                    else highs(path, args.limit)
                )
                status, cost, bound, gap, *_ = result
                if not (bound <= optimum + slack and cost >= optimum - slack):
                    raise ValueError((path, label, result))
                if status == "Optimal" and not (
                    math.isclose(cost, optimum, abs_tol=TOL, rel_tol=TOL)
                    and 0 <= gap <= TOL
                ):
                    raise ValueError((path, label, result))
                out.writerow([row["name"], trial, label, args.limit, *result])
                sys.stdout.flush()
            order.reverse()


if __name__ == "__main__":
    main()
