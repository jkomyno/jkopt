# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Measure time to a proved roster optimum, excluding MPS parsing."""

import argparse
import csv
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


def jkopt(path, binary, limit):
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
                "100000",
                "--solution",
                point,
            ],
            timeout=limit + 10,
        )
        if not point.exists():
            raise ValueError(fields)
        objective = float(fields["objective"])
        with redirect_stdout(sys.stderr):
            verify(path, point, objective)
        return (
            fields["status"],
            objective,
            float(fields["bound"]),
            float(fields["gap"]),
            float(fields["solve_s"]),
            fields["wall_s"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--limit", type=int, default=30)
    parser.add_argument("--trials", type=int, default=3)
    args = parser.parse_args()
    if min(args.limit, args.trials) < 1:
        parser.error("expected a positive time limit and trial count")
    row, path = next(cases("stress", 3, ["nursesched-medium-hint03"], "milp"))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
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
    order = ["jkopt", f"HiGHS-{highspy.Highs().version()}"]
    for trial in range(1, args.trials + 1):
        for label in order:
            result = (
                jkopt(path, args.binary, args.limit)
                if label == "jkopt"
                else highs(path, args.limit)
            )
            if (
                result[0] == "Optimal"
                and abs(result[1] - float(row["mip_optimum"])) > TOL
            ):
                raise ValueError(result)
            out.writerow([trial, label, args.limit, *result])
            sys.stdout.flush()
        order.reverse()


if __name__ == "__main__":
    main()
