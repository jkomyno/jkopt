# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare pricing bounds to independently strengthened LPs on pinned MIPLIB inputs."""

import argparse
import csv
import random
import sys
from contextlib import redirect_stdout
from itertools import groupby, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy as hp
from check_milp import verify
from compare_miplib import MANIFEST, TOL, audit, solve, unpack


def check(status):
    if status != hp.HighsStatus.kOk:
        raise ValueError(status)


def strengthened(path, complement):
    """Scale every private upper bound by the block's activation fraction."""
    solver = hp.Highs()
    solver.silent()
    check(solver.setOptionValue("threads", 1))
    check(solver.setOptionValue("solve_relaxation", True))
    check(solver.readModel(str(path)))
    solver.ensureRowwise()
    p = solver.getLp()
    a = p.a_matrix_
    starts, cols = a.start_, a.index_
    switches = {
        j for j, t in enumerate(p.integrality_) if t == hp.HighsVarType.kInteger
    }
    gated = {}
    for start, end in pairwise(starts):
        row = set(cols[start:end])
        gates = row & switches
        if not gates:
            continue
        (gate,) = gates
        for j in row - gates:
            if gated.setdefault(j, gate) != gate:
                raise ValueError("multiple switches on one column")
    if (
        len(switches) != 100
        or set(gated.values()) != switches
        or len(gated) != p.num_col_ - 100
    ):
        raise ValueError("unexpected block structure")
    for j, gate in gated.items():
        u = p.col_upper_[j]
        check(
            solver.addRow(
                -hp.kHighsInf,
                u if complement else 0.0,
                2,
                [j, gate],
                [1.0, u if complement else -u],
            )
        )
    check(solver.run())
    if solver.getModelStatus() != hp.HighsModelStatus.kOptimal:
        raise ValueError("could not solve the strengthened relaxation")
    return solver, p, gated


def shuffled(lines, seed):
    """Keep the objective and markers fixed and shuffle each column section."""
    rng = random.Random(seed)
    start = lines.index("COLUMNS\n")
    rhs = lines.index("RHS\n")
    rows = lines[3:start]
    rng.shuffle(rows)
    out = lines[:3] + rows + [lines[start]]
    columns = []
    for _, records in groupby(lines[start + 1 : rhs], key=lambda s: s.split()[0]):
        group = "".join(records)
        if "'MARKER'" in group:
            rng.shuffle(columns)
            out.extend(columns)
            out.append(group)
            columns = []
        else:
            columns.append(group)
    rng.shuffle(columns)
    return "".join(out + columns + lines[rhs:])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument(
        "--proof",
        action="store_true",
        help="require a complete MILP proof on every permutation",
    )
    args = parser.parse_args()
    with MANIFEST.open() as f:
        rows = {r["name"]: r for r in csv.DictReader(f, delimiter="\t")}
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    columns = ["nodes", "iterations"] if args.proof else ["strengthened_lp"]
    out.writerow(["name", "seed", "objective", "bound", *columns, "gap", "solve_s"])
    with TemporaryDirectory() as tmp:
        for name in ["pg", "pg5_34"]:
            path = Path(tmp) / f"{name}.mps"
            if not unpack(rows[name], path, 32 << 20):
                raise ValueError("model too large")
            lp = (
                None
                if args.proof
                else strengthened(path, name == "pg")[0].getObjectiveValue()
            )
            lines = path.read_text().splitlines(keepends=True)
            for seed in range(33):
                if seed:
                    path.write_text(shuffled(lines, seed))
                point = path.with_suffix(f".{seed}.tsv")
                run = solve(
                    [
                        args.binary.resolve(),
                        "solve",
                        path,
                        "--method",
                        "milp",
                        "--threads",
                        "1",
                        "--tolerance",
                        str(TOL),
                        "--iteration-limit",
                        "100000000" if args.proof else "160",
                        "--time-limit",
                        "2",
                        "--solution",
                        point,
                    ],
                    path,
                    7,
                )
                if lp is None:
                    valid = run["status"] == "Optimal" and float(run["solve_s"]) <= 2
                else:
                    valid = (
                        run["status"] == "IterationLimit"
                        and int(run["iterations"]) == 160
                        and int(run["nodes"]) == 0
                        and float(run["bound"]) <= lp + TOL * abs(lp)
                    )
                if not valid or audit(rows[name], run):
                    raise ValueError((name, seed, lp, run))
                with redirect_stdout(sys.stderr):
                    verify(path, point, float(run["objective"]))
                out.writerow(
                    [
                        name,
                        seed,
                        run["objective"],
                        run["bound"],
                        *([run["nodes"], run["iterations"]] if args.proof else [lp]),
                        run["gap"],
                        run["solve_s"],
                    ]
                )


if __name__ == "__main__":
    main()
