"""Check the trial grid and recount the two MILP scores from one saved TSV.

The table contains the result of the point check. Run check_milp_forms.py
to repeat that check against the MPS inputs and exported coordinates.
"""

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

from check_milp_forms import GENERAL_ONLY, TOL, fields_for, score, selection, trials

COUNTS = ("complemented", "translated", "general_shifts", "copies", "repriced")


def recount(row, case, exact):
    if not row["status"] or row["sense"] not in ("min", "max"):
        raise ValueError("missing status or unknown sense")
    sign = 1 if row["sense"] == "min" else -1
    run = {k: v for k, v in row.items() if v}
    # A recorded point rejection applies to both reference catalogues.
    error = ""
    if ("objective" in run and "residual" not in run) or (
        run["status"] == "Infeasible"
        and row["check"] == "infeasible status with a solution"
    ):
        error = row["check"]
        if not error or error != row["audited_check"]:
            raise ValueError(f"missing point check for {case['name']}")
    if "residual" in run and (
        "objective" not in run or not 0 <= float(run["residual"]) <= TOL
    ):
        raise ValueError(f"invalid point check for {case['name']}")
    if "objective" in run and "bound" in run:
        cost, bound = float(run["objective"]), float(run["bound"])
        if float(run["gap"]) != sign * (cost - bound) / max(1.0, abs(cost)):
            raise ValueError(f"invalid gap for {case['name']}")
    for key in ("solve_s", "wall_s", "first_incumbent_s", "peak_mib"):
        if key in run and not 0 <= float(run[key]) < math.inf:
            raise ValueError(f"invalid {key}")
    for key in (*COUNTS, "nodes", "iterations", "instructions", "cycles"):
        if key in run and int(run[key]) < 0:
            raise ValueError(f"negative {key}")
    for reference, flag, reason in (
        (case, "accepted", "check"),
        (exact, "audited", "audited_check"),
    ):
        accepted, issue = score(reference, run, sign, error)
        if str(accepted) != row[flag] or issue != row[reason]:
            raise ValueError(f"inconsistent {flag} score for {case['name']}")


def validate(rows, schedule):
    groups = defaultdict(list)
    data = iter(rows)
    for case, exact, fields, pair in schedule:
        for pos, build in enumerate(pair, 1):
            row = next(data, None)
            if row is None or None in row or None in row.values():
                raise ValueError("truncated or malformed input")
            expected = dict(fields, build=build, position=pos)
            for key, value in expected.items():
                if row[key] != str(value):
                    raise ValueError(
                        f"{case['name']} expected {key} {value}, got {row[key]}"
                    )
            if int(row["nodes"] or 0) > fields["node_limit"]:
                raise ValueError("invalid node count")
            if not row.get("complemented") or any(
                key in row and not row[key] for key in COUNTS
            ):
                raise ValueError("missing coordinate count")
            if "general_shifts" in row:
                count = int(row["general_shifts"])
                total = int(row["translated"])
                if count > total or (
                    row["form"] in GENERAL_ONLY
                    and (count != total or int(row["complemented"]))
                ):
                    raise ValueError("invalid translation count")
            if pos > 1 and any(
                groups[pair[0]][-1].get(key) != row.get(key)
                for key in (*COUNTS, "sense")
            ):
                raise ValueError("mismatched formulations")
            recount(row, case, exact)
            groups[build].append(row)
    if not groups or next(data, None) is not None:
        raise ValueError("empty or extra trials")
    return groups


def summary(groups):
    for build, rows in groups.items():
        print(build, len(rows), "trials", dict(Counter(r["status"] for r in rows)))
        for key in (
            "accepted",
            "audited",
            "nodes",
            "iterations",
            "instructions",
            "solve_s",
        ):
            if all(r[key] for r in rows):
                parse = float if key == "solve_s" else int
                print(key, sum(parse(r[key]) for r in rows))
            else:
                print(key, "unavailable")
    loss = False
    if "baseline" in groups:
        for field in ("accepted", "audited"):
            deltas = Counter(
                int(after[field]) - int(before[field])
                for before, after in zip(
                    groups["baseline"], groups["jkopt"], strict=True
                )
            )
            loss |= bool(deltas[-1])
            print(field, deltas[1], "gains", deltas[-1], "losses", deltas[0], "ties")
    return loss


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--fail-on-loss",
        action="store_true",
        help="exit with status 1 on any lost pass under either catalogue",
    )
    mode.add_argument("--single", action="store_true", help="expect only the candidate")
    args, cases, orders = selection(parser, argv, replay=True)
    schedule = trials(args, cases, orders, paired=not args.single)
    with args.table.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != fields_for(args.form):
            raise ValueError("unexpected header")
        groups = validate(reader, schedule)
    lost = summary(groups)
    return int(lost and args.fail_on_loss)


if __name__ == "__main__":
    raise SystemExit(main())
