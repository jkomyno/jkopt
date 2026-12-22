"""Summarize compare_cblib.py result files as Markdown tables."""

import argparse
import csv
import math
from collections import defaultdict
from statistics import median


def tol(value):
    return f"`{value:.0e}`".replace("e-0", "e-")


def sgm10(seconds):
    return 10 * math.expm1(sum(math.log1p(s / 10) for s in seconds) / len(seconds))


def load(paths):
    rows = []
    for path in paths:
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                for key in ("seconds", "primal", "cone", "dual", "gap", "objective",
                            "objective_error", "limit", "tolerance"):
                    row[key] = float(row[key])
                row["round"] = int(row["round"])
                row["claimed"] = row["claimed"] == "True"
                row["verified"] = row["verified"] == "True"
                row["kkt_pass"] = row.get("kkt_pass", str(row["verified"])) == "True"
                bound = row.get("bound_error")
                row["bound_error"] = float(bound) if bound else None
                row["worst"] = max(row["primal"], row["cone"], row["dual"], row["gap"],
                                   row["bound_error"] or 0.)
                rows.append(row)
    return rows


def cost(row, slack=1.0):
    ok = row["claimed"] and row["seconds"] <= row["limit"] and row["worst"] <= slack * row["tolerance"]
    return row["seconds"] if ok else row["limit"]


def table(header, lines):
    print("| " + " | ".join(header) + " |")
    print("|" + " --- |" * len(header))
    for line in lines:
        print("| " + " | ".join(map(str, line)) + " |")
    print()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="+")
    options = parser.parse_args()
    rows = load(options.results)
    groups = defaultdict(lambda: defaultdict(dict))  # (tolerance, solver) -> name -> round -> row
    for row in rows:
        groups[row["tolerance"], row["solver"]][row["name"]][row["round"]] = row
    names = sorted({row["name"] for row in rows})

    lines = []
    for (tolerance, solver), cases in sorted(groups.items(), key=lambda item: item[0]):
        rounds = sorted({r for case in cases.values() for r in case})
        per_round = [[case[r] for case in cases.values()] for r in rounds]
        lines.append([
            tol(tolerance), solver, len(cases),
            ", ".join(str(sum(row["claimed"] for row in rs)) for rs in per_round),
            ", ".join(str(sum(row["kkt_pass"] for row in rs)) for rs in per_round),
            ", ".join(str(sum(row["verified"] for row in rs)) for rs in per_round),
            ", ".join(str(sum(cost(row, 10) < row["limit"] for row in rs)) for rs in per_round),
            f"{median(sgm10([cost(row) for row in rs]) for rs in per_round):.3f} s",
        ])
    table(["Tolerance", "Solver", "Instances", "Claimed success", "KKT pass", "Verified",
           "Within 10x tolerance", "SGM10, median of rounds"], lines)

    lines = []
    for tolerance in sorted({key[0] for key in groups}):
        solvers = [solver for tol, solver in groups if tol == tolerance]
        if "jkopt" not in solvers:
            continue
        for other in solvers:
            if other == "jkopt":
                continue
            mine, theirs = groups[tolerance, "jkopt"], groups[tolerance, other]
            common = [name for name in names if name in mine and name in theirs
                      and all(row["verified"] for row in mine[name].values())
                      and all(row["verified"] for row in theirs[name].values())]
            if not common:
                lines.append([tol(tolerance), f"jkopt, {other}", 0, "", "", ""])
                continue
            a = [median(row["seconds"] for row in mine[name].values()) for name in common]
            b = [median(row["seconds"] for row in theirs[name].values()) for name in common]
            lines.append([tol(tolerance), f"jkopt, {other}", len(common),
                          f"{sgm10(a):.3f} s", f"{sgm10(b):.3f} s",
                          sum(x < y for x, y in zip(a, b))])
    table(["Tolerance", "Pair", "Both verified every round", "SGM10 jkopt", "SGM10 other",
           "jkopt faster on"], lines)

    for tolerance in sorted({key[0] for key in groups}):
        solvers = [solver for tol, solver in groups if tol == tolerance]
        lines = []
        for name in names:
            cells = []
            for solver in solvers:
                case = groups[tolerance, solver].get(name, {})
                if case and all(row["verified"] for row in case.values()):
                    cells.append(f"{median(row['seconds'] for row in case.values()):.3f}")
                elif case:
                    worst = max(row["worst"] for row in case.values())
                    first = next(iter(case.values()))
                    status = "inaccurate" if "inaccurate" in first["status"] else first["status"]
                    mark = "*" if any(row["claimed"] for row in case.values()) else ""
                    cells.append(f"{status.split()[0]}{mark} ({worst:.0e})")
                else:
                    cells.append("")
            lines.append([name, *cells])
        print(f"Per instance at {tol(tolerance)}: median seconds when verified in every round, "
              "else the first round's status and the worst residual over rounds. A star marks "
              "a claimed success that failed the check.")
        print()
        table(["Instance", *solvers], lines)

    for (tolerance, solver), cases in sorted(groups.items(), key=lambda item: item[0]):
        if not solver.startswith("jkopt"):
            continue
        failed = [(name, case) for name, case in sorted(cases.items())
                  if not all(row["verified"] for row in case.values())]
        print(f"{solver} at {tol(tolerance)}: {len(failed)} instances not verified in every "
              "round. Each row is the round with the largest residual.")
        print()
        lines = []
        for name, case in failed:
            row = max(case.values(), key=lambda row: row["worst"])
            lines.append([name, len(case), sum(row["verified"] for row in case.values()),
                          row["status"], f"{row['seconds']:.2f}",
                          *(f"{row[key]:.1e}" for key in ("primal", "cone", "dual", "gap",
                                                          "objective_error")),
                          "-" if row["bound_error"] is None else f"{row['bound_error']:.1e}"])
        if lines:
            table(["Instance", "Rounds", "Verified", "Status", "Seconds", "Primal", "Cone",
                   "Dual", "Gap", "Archive error", "Bound error"], lines)


if __name__ == "__main__":
    main()
