# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Replay HSD on 77 Netlib LPs or generated systems with dyadic optima."""

import argparse
import csv
import hashlib
import math
import random
import sys
import tempfile
from itertools import islice, product
from pathlib import Path

import hsd_alternatives
import trace_solvers
from check_network_optima import network, solve


def point_digest(path):
    """Compare the original named primal and dual coordinates, excluding elapsed time."""
    if not path.is_file():
        return None, None
    _, _, data = path.read_bytes().partition(b"\n")
    if not data:
        return None, None
    return len(data.splitlines()), hashlib.sha256(data).hexdigest()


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


def differences(magnitude, signs, scales, cost, bounds):
    """Write signed differences. The diagonal is nonzero, fixing every variable."""
    n = len(cost)
    lines = [
        "NAME difference",
        "ROWS",
        " N COST",
        *(f" E R{i}" for i in range(n)),
        "COLUMNS",
    ]
    for j in range(n):
        lines.append(f" X{j} R{j} {scales[j] * signs[j]}")
        if j + 1 < n:
            lines.append(f" X{j} R{j + 1} {-scales[j + 1] * signs[j]}")
        if cost[j]:
            lines.append(f" X{j} COST {cost[j]}")
    lines.append("RHS")
    for j, x in enumerate(magnitude):
        value = scales[j] * (x - (magnitude[j - 1] if j else 0.0))
        if value:
            lines.append(f" B R{j} {value}")
    if bounds:
        lines.extend(["BOUNDS", *bounds])
    lines.extend(["ENDATA", ""])
    return "\n".join(lines), sum(
        c * x * sign for c, x, sign in zip(cost, magnitude, signs, strict=True)
    )


def sparse(n, stride, block, *, transfer=False):
    """Control the density of nonzero prices and finite nonzero bounds."""
    seed, step, offset = (107003, 3, 5) if transfer else (0, 5, 3)
    rng = random.Random(seed + (n * 100 + stride) * 100 + block)
    charge = set(rng.sample(range(n), n // stride))
    signs = [rng.choice((-1, 1)) for _ in range(n)]
    scales = [rng.choice((-1, 1)) * 2.0 ** rng.randint(-3, 3) for _ in range(n)]
    magnitude = [((j // block) * step + offset) % 8 / 8.0 for j in range(n)]
    cost = [0.0] * n
    bounds = []
    for j in range(n):
        if j in charge:
            if rng.randrange(2):
                cost[j] = rng.choice((-1, 1)) * rng.randint(1, 63) / 32
            elif signs[j] > 0:
                bounds.append(f" UP BOX X{j} 1")
                continue
            else:
                bounds.extend([f" LO BOX X{j} -1", f" UP BOX X{j} 0"])
                continue
        if magnitude[j] == 0:
            bounds.append(f" FX BOX X{j} 0")
        elif rng.randrange(3) == 0:
            bounds.append(f" FR BOX X{j}")
        elif signs[j] < 0:
            bounds.extend([f" MI BOX X{j}", f" UP BOX X{j} 0"])
    return differences(magnitude, signs, scales, cost, bounds)


def mixed(panel, seed, n, density, profile):
    """Plant an optimum on a signed difference chain or forest with extra columns."""
    rng = random.Random((seed * n + 12 * density) * 31 + profile)
    stride = rng.choice((3, 6, 12))
    if panel == "forest":
        block = rng.choice((2, 3, 4))
        parent = [
            rng.randrange(max(j // 32 * 32, j - 8), j) if j % 32 else None
            for j in range(n)
        ]
        extra = density
        ratio, extreme = 16.0, 64.0
    else:
        block = rng.choice((3, 6, 12))
        parent = [None, *range(n - 1)]
        extra = n * density // 8
        ratio, extreme = 8.0, 32.0
    point_scale, cost_scale = (
        (1.0, 1.0),
        (1 / ratio, ratio),
        (ratio, 1 / ratio),
        (1.0, extreme),
        (1 / extreme, 1.0),
    )[profile]
    charge = set(rng.sample(range(n), n // stride))
    signs = [rng.choice((-1, 1)) for _ in range(n)]
    row_scale = [rng.choice((-1, 1)) * 2.0 ** rng.randint(-3, 3) for _ in range(n)]
    values = [point_scale * ((j // block * 3 + 5) % 8) / 8 for j in range(n)]
    cost = [0.0] * n
    bounds = []
    for j in range(n):
        if j in charge:
            cost[j] = cost_scale * rng.choice((-1, 1)) * rng.randint(1, 63) / 32
        if values[j] == 0:
            bounds.append(f" FX BOX X{j} 0")
        elif rng.randrange(3) == 0:
            bounds.append(f" FR BOX X{j}")
        elif signs[j] < 0:
            bounds.extend([f" MI BOX X{j}", f" UP BOX X{j} 0"])
        elif rng.randrange(3) == 0:
            bounds.append(f" UP BOX X{j} {point_scale}")

    # Solve Aᵀ y = c on the triangular columns by summing subtree costs.
    subtree = [signs[j] * cost[j] for j in range(n)]
    columns = [{j: row_scale[j] * signs[j]} for j in range(n)]
    y = [0.0] * n
    for j in reversed(range(n)):
        y[j] = subtree[j] / row_scale[j]
        p = parent[j]
        if p is not None:
            subtree[p] += subtree[j]
            columns[p][j] = -row_scale[j] * signs[p]

    # Pick each reduced cost to support its active bound at zero.
    for j in range(n, n + extra):
        rows = rng.sample(range(n), rng.choice((2, 5, 9)))
        column = {
            i: row_scale[i] * rng.choice((-1, 1)) * 2.0 ** rng.randint(-2, 1)
            for i in rows
        }
        columns.append(column)
        direction = rng.choice((-1, 1))
        if direction == -1:
            bounds.append(
                f" MI BOX X{j}" if rng.randrange(2) else f" LO BOX X{j} {-point_scale}"
            )
            bounds.append(f" UP BOX X{j} 0")
        elif rng.randrange(2):
            bounds.append(f" UP BOX X{j} {point_scale}")
        reduced = direction * cost_scale * rng.randint(1, 7) / 8
        cost.append(sum(y[i] * a for i, a in column.items()) + reduced)

    lines = [
        f"NAME {panel}",
        "ROWS",
        " N COST",
        *(f" E R{i}" for i in range(n)),
        "COLUMNS",
    ]
    for j, column in enumerate(columns):
        lines.extend(f" X{j} R{i} {a}" for i, a in column.items())
        if cost[j]:
            lines.append(f" X{j} COST {cost[j]}")
    lines.append("RHS")
    for j, p in enumerate(parent):
        rhs = row_scale[j] * (values[j] - (values[p] if p is not None else 0))
        if rhs:
            lines.append(f" B R{j} {rhs}")
    lines.extend(["BOUNDS", *bounds, "ENDATA", ""])
    return "\n".join(lines), sum(cost[j] * signs[j] * values[j] for j in range(n))


def balanced_prices(n, stride, block, style):
    """Opposing prices can magnify the effect of many small row errors."""
    scales = (
        [1.0] if style == 0 else [1.0, 0.03125 if style == 3 else 0.25, 2.0, 0.5, 4.0]
    )
    signs = [1.0] if style < 2 else [1.0, -1.0, 1.0]
    prices = [-1.0, 1.0, 0.5, -0.5] if style != 3 else [1.0, -0.25, -0.5, -0.25]
    point = [(0.375, 0.125, 0.875, 0.625)[(i // block) % 4] for i in range(n)]
    cost = [prices[i // stride % 4] if i % stride == 0 else 0.0 for i in range(n)]
    rows = [scales[i % len(scales)] * signs[i % len(signs)] for i in range(n)]
    return differences(point, [1] * n, rows, cost, [])


def generated(panel):
    if panel in hsd_alternatives.FEASIBLE:
        cases = hsd_alternatives.cases(panel, feasible=True)
        for i, (name, _, text, optimum) in enumerate(cases):
            # Keep each graph's twins in the same worker order as its proof.
            parity = i // 2 + 1 if panel in hsd_alternatives.GRAPH_PANELS else i
            yield name, parity, (text, optimum)
    elif panel == "triangular":
        for i in range(24):
            yield f"tri{i}", i, triangular(i)
    elif panel == "sparse":
        shapes = product((64, 128, 256, 512), (1, 2, 8, 64), (1, 2, 16))
        for i, (n, stride, block) in enumerate(shapes):
            yield f"sparse-{n}-{stride}-{block}", i + 1, sparse(n, stride, block)
    elif panel == "transfer":
        shapes = product((96, 192, 384, 768), (3, 6, 12, 24), (3, 6, 12))
        for i, (n, stride, block) in enumerate(shapes):
            yield (
                f"held-{n}-{stride}-{block}",
                i + 1,
                sparse(n, stride, block, transfer=True),
            )
    elif panel in ("assorted", "forest"):
        if panel == "forest":
            seed, sizes, counts = 897421, (320, 640, 960, 1280), (1, 8, 64)
        else:
            seed, sizes, counts = 319737, (96, 288, 576, 864), (0, 1, 4)
        shapes = product(sizes, counts, range(5))
        for i, (n, density, profile) in enumerate(shapes):
            yield (
                f"{panel}-{seed}-{n}-{density}-{profile}",
                i + 1,
                mixed(panel, seed, n, density, profile),
            )
    elif panel == "prices":
        sizes = (16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512)
        shapes = product(sizes, (1, 2, 4, 8), (2, 8, 64), range(4))
        for i, (n, stride, block, style) in enumerate(shapes):
            yield (
                f"search-{n}-{stride}-{block}-{style}",
                i,
                balanced_prices(n, stride, block, style),
            )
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
    panels = (
        "netlib",
        "triangular",
        "flow",
        "sparse",
        "transfer",
        "assorted",
        "forest",
        "prices",
        *hsd_alternatives.FEASIBLE,
    )
    parser.add_argument("--panel", choices=panels, default="netlib")
    parser.add_argument(
        "--only", nargs="+", help="restrict to named cases in the panel"
    )
    parser.add_argument(
        "--instructions", action="store_true", help="count full process work on macOS"
    )
    parser.add_argument(
        "--point-digest",
        action="store_true",
        help="count and hash exported coordinates in original order",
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
    if args.point_digest:
        fields.extend(("coordinates", "point_sha256"))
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
                        if args.point_digest:
                            row["coordinates"], row["point_sha256"] = point_digest(
                                path.with_suffix(".point")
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
