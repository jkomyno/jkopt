# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Replay the solver changes with two trace workers and the same independent checks."""

import argparse
import csv
import hashlib
import itertools
import random
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import compare_assignment
import trace_cases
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


CONTINUOUS = {
    "netlib": {"stocfor1", "stocfor2", "woodw", "greenbeb"},
    "maros": {
        "dual1",
        "dual2",
        "dual3",
        "dual4",
        "primal1",
        "primal2",
        "primal3",
        "primal4",
        "cont-200",
        "qbeaconf",
        "cvxqp3_s",
    },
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


def permutations(root):
    """Shuffle the same forest LP ten times, keeping each column intact."""
    case, source = next(
        pair for pair in trace.cases("netlib", root) if pair[0]["name"] == "stocfor2"
    )
    original, _ = trace.prepare(case, source, root, 128 << 20)
    lines = original.read_text().splitlines()
    start, end = lines.index("COLUMNS"), lines.index("RHS")
    rows = lines[3:start]  # Keep NAME, ROWS and the objective in place.
    columns = [
        list(group)
        for _, group in itertools.groupby(
            lines[start + 1 : end], key=lambda v: v.split()[0]
        )
    ]
    path = root / "forest.mps"
    for seed in range(10):
        rng = random.Random(seed)
        rng.shuffle(rows)
        rng.shuffle(columns)
        entries = itertools.chain.from_iterable(columns)
        data = "\n".join(
            [*lines[:3], *rows, "COLUMNS", *entries, *lines[end:], ""]
        ).encode()
        path.write_bytes(data)
        yield (
            dict(case, name=f"forest-{seed}", sha256=hashlib.sha256(data).hexdigest()),
            path,
        )


def compare(case, source, limit, runs, index, peer, *, tolerance=None):
    tol = tolerance or (1e-6 if case["kind"] in ("qp", "socp") else 1e-8)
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
    parser.add_argument(
        "group",
        choices=(
            "focus",
            "assignments",
            "screen",
            "continuous",
            "continuous-screen",
            "recheck",
            "portfolios",
            "permuted",
            "tight",
        ),
    )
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
        selection = {
            "focus": FOCUS,
            "continuous": CONTINUOUS,
            "recheck": {
                "netlib": {"greenbeb", "woodw", "stocfor2"},
                "maros": {"cont-200"},
            },
        }.get(args.group)
        generated = {
            "assignments": assignments,
            "portfolios": trace_cases.portfolios,
            "permuted": permutations,
            "tight": permutations,
        }
        suites = selection or ("netlib", "holdout", "unseen", "transfer", "controls")
        if args.group == "continuous-screen":
            suites = ("netlib", "maros")
        if args.group in generated:
            suites = (args.group,)
        screen = args.group in ("screen", "continuous-screen")
        peer = not screen and args.group not in ("tight", "recheck")
        runs = 1 if screen or args.group == "assignments" else 5
        if args.group == "recheck":
            runs = 10
        tolerance = {"portfolios": 1e-8, "tight": 1e-11}.get(args.group)
        for suite in suites:
            cases = (
                generated[suite](root)
                if suite in generated
                else trace.cases(suite, root)
            )
            for i, (case, source) in enumerate(cases):
                if selection and case["name"] not in selection[suite]:
                    continue
                short = runs == 1 or (args.group == "recheck" and suite == "maros")
                for row in compare(
                    case,
                    source,
                    0.25 if short else 1.0,
                    runs,
                    i,
                    peer,
                    tolerance=tolerance,
                ):
                    # The generated optimizer gives a full-precision objective.
                    if suite == "portfolios" and row["checked"]:
                        row["checked"] = row["ref_error"] <= row["tolerance"]
                    writer.writerow(dict(row, suite=suite))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
