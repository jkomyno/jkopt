# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Replay the solver changes with two trace workers and the same independent checks."""

import argparse
import csv
import hashlib
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import compare_assignment
import trace_solvers as trace

FIELDS = [
    "suite",
    "name",
    "trial",
    "solver",
    "first",
    "limit",
    "tolerance",
    "status",
    "checked",
    "seconds",
    "iterations",
    "nodes",
    "objective",
    "bound",
    "primal",
    "dual",
    "gap",
    "ref_error",
    "feasible",
    "error",
]
FOCUS = {
    "netlib": {"woodw", "greenbeb", "stocfor2", "80bau3b", "sc105", "stair", "nesm"},
    "holdout": {"neos-3048764-nadi"},
    "controls": {f"assignment-{i}" for i in range(4)},
    "cblib": {"chainsing-1000-1", "chainsing-1000-2", "chainsing-1000-3", "sambal"},
    "maros": {"dual3", "qbeaconf"},
    "warm": {"lipmwalk1", "lipmwalk6"},
}


def assignments(root):
    path = root / "assignment.mps"
    for start in (0, 100):
        for slack in range(3, 7):
            for seed in range(start, start + 24):
                data = compare_assignment.generate(seed, slack)
                path.write_bytes(data)
                yield (
                    {
                        "name": f"assignment-{slack}-{seed}",
                        "kind": "milp",
                        "status": "opt",
                        "objective": "0",
                        "sha256": hashlib.sha256(data).hexdigest(),
                    },
                    path,
                )


def compare(case, source, limit, runs, index, peer):
    tol = 1e-6 if case["kind"] in ("qp", "socp") else 1e-8
    limits = SimpleNamespace(limit=limit, wall=None)
    order = ["before", "after"]
    if peer:
        order.append("clarabel" if case["kind"] == "socp" else "highs-run")
    for trial in range(runs):
        with tempfile.TemporaryDirectory() as work:
            tmp = Path(work)
            path, cone = trace.prepare(case, source, tmp, 128 << 20)
            solvers = order[::-1] if (trial + index) % 2 else order
            for solver in solvers:
                if solver == "clarabel":
                    row = trace.clarabel(cone[0], limit, tol)
                else:
                    row = trace.native(solver, case, path, tmp, limits, tol, 0)
                    row["checked"] = False
                    if "seconds" in row:
                        try:
                            row["checked"] = bool(
                                trace.verify(
                                    case, row, path, tmp / f"{solver}.point", cone, tol
                                )
                            )
                        except (ValueError, KeyError, OSError) as exc:
                            row["error"] = str(exc)[:160]
                yield dict(
                    row,
                    name=case["name"],
                    trial=trial,
                    solver=solver,
                    first=solvers[0],
                    limit=limit,
                    tolerance=tol,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("group", choices=("focus", "assignments", "screen"))
    args = parser.parse_args()
    writer = csv.DictWriter(
        sys.stdout,
        FIELDS,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
        restval="-",
    )
    writer.writeheader()
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        for label, path in (
            ("before", args.before),
            ("after", args.after),
            ("highs-run", trace.BIN / "highs-run"),
        ):
            (root / label).symlink_to(path.resolve(strict=True))
        trace.BIN = root
        focus = args.group == "focus"
        suites = (
            FOCUS if focus else ("netlib", "holdout", "unseen", "transfer", "controls")
        )
        if args.group == "assignments":
            suites = ("assignments",)
        for suite in suites:
            cases = (
                assignments(root)
                if suite == "assignments"
                else trace.cases(suite, root)
            )
            for i, (case, source) in enumerate(cases):
                if focus and case["name"] not in FOCUS[suite]:
                    continue
                for row in compare(
                    case,
                    source,
                    1.0 if focus else 0.25,
                    5 if focus else 1,
                    i,
                    args.group != "screen",
                ):
                    writer.writerow(dict(row, suite=suite))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
