# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Replay HSD on 77 Netlib LPs or generated systems with dyadic optima."""

import argparse
import csv
import math
import random
import sys
import tempfile
from itertools import islice, product
from pathlib import Path

import hsd_alternatives
import trace_solvers
from check_network_optima import network, solve


def triangular(index):
    """Construct a bidiagonal system with one large pivot and a unique feasible point."""
    rng = random.Random(731001 + index)
    n = (63, 127, 255, 383)[index % 4]
    point = [rng.randrange(1, 17) / 16 for _ in range(n)]
    cost = [rng.randrange(1, 17) / 8 for _ in range(n)]
    scale = [1.0] * n
    scale[rng.randrange(n)] = (64.0, 512.0, 2048.0)[index // 4 % 3]
    coupling = [0.0] + [rng.randint(-2, 2) / 4 for _ in range(1, n)]
    lines = [
        "NAME coupled",
        "ROWS",
        " N COST",
        *(f" E R{i}" for i in range(n)),
        "COLUMNS",
    ]
    for i, c in enumerate(cost):
        lines.append(f" X{i} COST {c} R{i} {scale[i]}")
        if i + 1 < n and coupling[i + 1]:
            lines.append(f" X{i} R{i + 1} {coupling[i + 1]}")
    lines.append("RHS")
    for i, x in enumerate(point):
        rhs = x * scale[i] + point[i - 1] * coupling[i]
        lines.append(f" RHS1 R{i} {rhs}")
    lines.extend(["ENDATA", ""])
    return "\n".join(lines), sum(x * c for x, c in zip(point, cost, strict=True))


def generated(panel):
    if panel in hsd_alternatives.FEASIBLE:
        cases = hsd_alternatives.cases(panel, feasible=True)
        for i, (name, _, text, optimum) in enumerate(cases):
            yield name, i, (text, optimum)
    elif panel == "triangular":
        for i in range(24):
            yield f"tri{i}", i, triangular(i)
    else:
        for n, seed, scaled in product((32, 128, 512), range(874331, 874335), (0, 1)):
            yield (
                f"flow{n}-{seed}-{scaled}",
                seed + scaled,
                network(n, seed, False, scaled),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=Path, nargs="+", help="release trace binaries")
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=60)
    parser.add_argument("--tolerance", type=float, nargs="+", default=[1e-8, 1e-4])
    panels = ("netlib", "triangular", "flow", *hsd_alternatives.FEASIBLE)
    parser.add_argument("--panel", choices=panels, default="netlib")
    parser.add_argument(
        "--only", nargs="+", help="restrict to named cases in the panel"
    )
    parser.add_argument(
        "--instructions", action="store_true", help="count full process work on macOS"
    )
    args = parser.parse_args()
    if args.rounds < 1 or not 0 < args.seconds < math.inf:
        parser.error("use positive rounds and a finite positive limit")
    if not all(0 < t < math.inf for t in args.tolerance):
        parser.error("use finite positive tolerances")
    if args.instructions and sys.platform != "darwin":
        parser.error("--instructions requires macOS time")

    fields = [
        "round",
        "build",
        "position",
        "name",
        "tolerance",
        "limit",
        "status",
        "iterations",
        "seconds",
        "objective",
        "primal",
        "dual",
        "gap",
        "ref_error",
        "verified",
    ]
    if args.instructions:
        fields.append("instructions")
    output = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    workers = list(enumerate(args.workers))
    count = passed = 0
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.panel == "netlib":
            cases = {
                case["name"]: (case, source, None)
                for case, source in islice(trace_solvers.cases("netlib", root), 77)
            }
            if len(cases) != 77:
                parser.error("incomplete Netlib panel")
        else:
            cases = {}
            for name, parity, (text, optimum) in generated(args.panel):
                path = root / f"{name}.mps"
                path.write_text(text)
                case = {"kind": "lp", "planted": True, "objective": str(optimum)}
                cases[name] = (case, path, parity)
        if args.only and set(args.only) - cases.keys():
            parser.error("unknown model in the selected panel")
        names = list(dict.fromkeys(args.only or cases))
        if args.panel == "netlib":
            names.sort()
        output.writeheader()
        for trial in range(1, args.rounds + 1):
            for i, name in enumerate(names):
                case, path, parity = cases[name]
                if parity is None:
                    path, _ = trace_solvers.prepare(case, path, root, 128 << 20)
                    parity = i + 1
                order = 1 if (trial + parity) % 2 == 0 else -1
                for tol in args.tolerance:
                    for position, (build, worker) in enumerate(workers[::order], 1):
                        row = solve(
                            worker,
                            path,
                            case,
                            "hsd",
                            tol,
                            args.seconds,
                            instructions=args.instructions,
                        )
                        output.writerow(
                            dict(
                                row,
                                round=trial,
                                build=build,
                                position=position,
                                name=name,
                                tolerance=tol,
                                limit=args.seconds,
                            )
                        )
                        sys.stdout.flush()
                        count += 1
                        passed += row["verified"]
    print(f"{passed}/{count} verified, {count - passed} failed", file=sys.stderr)
    return int(passed != count)


if __name__ == "__main__":
    sys.exit(main())
