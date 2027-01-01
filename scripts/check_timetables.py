# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check generated periodic timetables at one second and one solver thread.

Run with mise exec -- uv run --no-project scripts/check_timetables.py.
Use --suite development or --suite transfer for five repetitions of
six larger schedules. Pass --baseline PATH to compare two release builds.
Use --suite public for cached timetables and reordered copies. Add
--exact-references to apply independently checked objectives. Supply
--timtab2 PATH to include the MIPLIB 2003 timtab2.mps.gz archive.
Use --suite prices to perturb the fares on a cached timetable or
--suite generated for 30 new networks. Use --seed to change the draw.
Use --suite grid for 48 larger exhaustive schedules and their shifted,
reflected counterparts. Its seed selects the first schedule.
Only the small and public suites have independent optimum references.
The default suite checks 96 small timetables against exhaustive enumeration.
"""

import argparse
import csv
import gzip
import hashlib
import math
import sys
from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from report_miplib import reference_option, reference_rows
from run_stress import ROOT

DEFAULT_SEED = 59971
SIZES = [
    (22, 64, 30),
    (31, 96, 60),
    (38, 120, 45),
    (48, 150, 60),
    (55, 171, 45),
    (57, 171, 40),
]


def schedule(seed, events, links, period, *, tiny=False, flip=False):
    """Plant a feasible schedule and export e_a - e_b + s - period*k = rhs."""
    rng = Random(seed)
    phases = [rng.randrange(period) for _ in range(events)]
    fares = [rng.randint(0, 20 if tiny else 500) for _ in phases]
    upper = {f"e{j}": period - 1 for j in range(events)}
    columns = defaultdict(dict)
    for j, fare in enumerate(fares):
        if fare:
            columns[f"e{j}"]["obj"] = fare
    arcs, rhs = [], {}
    for i in range(links):
        a, b = rng.sample(range(events), 2)
        width = rng.choice([period - 1] * 3 + [period * 9 // 10, max(1, period // 10)])
        fare = rng.randint(0, 20 if tiny else 1000)
        start = (rng.randrange(width + 1) + phases[a] - phases[b]) % period
        arcs.append((a, b, width, fare, start))
        row = f"c{i}"
        rhs[row] = start - period
        columns[f"e{a}"][row] = 1
        columns[f"e{b}"][row] = -1
        columns[f"s{i}"] = {row: 1, "obj": fare}
        columns[f"k{i}"] = {row: -period}
        upper[f"s{i}"], upper[f"k{i}"] = width, 3

    def cost(x):
        total = sum(v * fare for v, fare in zip(x, fares, strict=True))
        for a, b, width, fare, start in arcs:
            wait = (start - x[a] + x[b]) % period
            if wait > width:
                return math.inf
            total += wait * fare
        return total

    # Fixed counts leave a transposed node-arc incidence matrix with
    # slack columns. Its vertices are integral, so a phase grid suffices.
    reference = (
        min(map(cost, product(range(period), repeat=events))) if tiny else cost(phases)
    )
    name = ("flipped" if flip else "mini" if tiny else "fresh") + str(seed)
    order = list(rhs)
    if flip:
        rng = Random(13979 + seed)
        rng.shuffle(order)
        signs = {r: rng.choice([-1, 1]) for r in rhs}
        # Substitute old = offset + sign * new and move the objective
        # constant into the reference. Reflect rows and reorder columns.
        shifted = {}
        bounds = []
        for j, high in upper.items():
            sign, offset = rng.choice([-1, 1]), rng.randint(-5, 5)
            fare = columns[j].get("obj", 0)
            reference -= fare * offset
            low, high = sorted((-sign * offset, sign * (high - offset)))
            bounds.extend([f" LO bnd {j} {low}", f" UP bnd {j} {high}"])
            shifted[j] = {"obj": sign * fare} if fare else {}
            for r, value in columns[j].items():
                if r != "obj":
                    shifted[j][r] = sign * signs[r] * value
                    rhs[r] -= value * offset
        columns = shifted
        rhs = {r: signs[r] * value for r, value in rhs.items()}
    else:
        bounds = [f" UP bnd {j} {v}" for j, v in upper.items()]

    # An isolated, free-of-charge event still has explicit bounds.
    # Give its column a record even when it touches no row.
    for j in upper:
        if not columns.get(j):
            columns[j] = {"obj": 0}

    lines = [f"NAME {name}", "ROWS", " N obj", *(f" E {r}" for r in order), "COLUMNS"]
    for integer in (False, True):
        group = [j for j in columns if j.startswith("k") == integer]
        if flip:
            rng.shuffle(group)
        if integer:
            lines.append("    M1 'MARKER' 'INTORG'")
        for j in group:
            lines.extend(f"    {j} {r} {v}" for r, v in columns[j].items())
    lines.extend(
        [
            "    M2 'MARKER' 'INTEND'",
            "RHS",
            *(f"    rhs {r} {v}" for r, v in rhs.items()),
            "BOUNDS",
            *bounds,
            "ENDATA",
        ]
    )
    row = {
        "name": name,
        "status": "opt" if tiny else "best",
        "objective": str(reference),
    }
    return row, "\n".join(lines) + "\n"


def permute(text, seed):
    """Shuffle constraints and whole columns within each MPS marker block."""
    rng = Random(seed)
    lines = text.splitlines()
    start, end = lines.index("ROWS") + 2, lines.index("COLUMNS")
    rows = lines[start:end]
    rng.shuffle(rows)
    lines[start:end] = rows
    markers = [end, *(i for i, line in enumerate(lines) if "'MARKER'" in line)]
    for left, right in pairwise(markers):
        columns = defaultdict(list)
        for line in lines[left + 1 : right]:
            columns[line.split()[0]].append(line)
        groups = list(columns.values())
        rng.shuffle(groups)
        lines[left + 1 : right] = [line for group in groups for line in group]
    return "\n".join(lines) + "\n"


def read(row, path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != row["sha256"]:
        raise ValueError(f"archive hash mismatch for {path}")
    return gzip.decompress(raw).decode()


def cached(suite, name, *, exact=False):
    rows = reference_rows(ROOT / "benchmarks" / f"{suite}.tsv", exact)
    row = next(r for r in rows if r["name"] == name)
    text = read(row, ROOT / ".cache/benchmarks" / suite / f"{name}.mps.gz")
    return row, text


def public(timtab2, *, exact=False):
    copies = []
    for suite, name in [
        ("miplib", "timtab1"),
        ("unseen", "timtab1CUTS"),
        ("miplib", "ic97_potential"),
    ]:
        row, text = cached(suite, name, exact=exact)
        yield row, text
        if name.startswith("timtab"):
            copies.append(
                (
                    dict(row, name=name + "R", original=text),
                    permute(text, 77501 + len(copies)),
                )
            )
    yield from copies
    if timtab2:
        # MIPLIB 2003 distribution, also archived by the MIPLIB 2010 site.
        row = {
            "name": "timtab2",
            "status": "opt",
            "objective": "1096560",
            "sha256": "4223549e74daa6e4dc57ca2212042dc656ea1a7178f900922bc560720e516e37",
        }
        yield row, read(row, timtab2)


def fares(text, seed, width):
    """Reprice positive objective entries, preserving all other MPS fields."""
    rng = Random(seed)
    columns = False
    result = []
    for line in text.splitlines():
        if line and not line.startswith((" ", "*")):
            columns = line.strip() == "COLUMNS"
        if columns and line.startswith(" ") and "'MARKER'" not in line:
            words = line.split()
            for i in range(1, len(words), 2):
                if words[i] == "obj" and (cost := float(words[i + 1])) > 0:
                    value = cost * rng.uniform(1 - width, 1 + width)
                    words[i + 1] = str(max(1, round(value)))
                    line = "    " + " ".join(words)
        result.append(line)
    return "\n".join(result) + "\n"


def models(suite, seed=DEFAULT_SEED):
    if suite == "tiny":
        for start, links, flip in [
            (7630, 10, False),
            (9001, 22, False),
            (9001, 22, True),
        ]:
            for draw in range(start, start + 32):
                yield schedule(draw, 4, links, 5 + draw % 3, tiny=True, flip=flip)
    elif suite == "grid":
        # At most 32,768 assignments. Enumerate the complete phase
        # grid before applying a change of coordinates to the MPS.
        sizes = [(5, 18, 8), (6, 22, 5), (7, 26, 4), (8, 31, 3)]
        for i in range(48):
            for flip in (False, True):
                yield schedule(seed + i, *sizes[i % len(sizes)], tiny=True, flip=flip)
    elif suite == "prices":
        # Only the objective changes. The original feasible set survives,
        # but its published optimal cost no longer applies.
        _, text = cached("miplib", "timtab1")
        for i in range(12):
            width = (0.01, 0.04, 0.12, 0.25)[i % 4]
            row = {"name": f"fare-{seed}-{i + 1}", "status": "best", "objective": ""}
            yield row, fares(text, (i + 1) * seed, width)
    elif suite == "generated":
        sizes = [*SIZES[:3], (26, 88, 30), (28, 96, 40), (24, 75, 60)]
        for i in range(30):
            yield schedule(seed + i, *sizes[i % len(sizes)])
    else:
        for draw, size in enumerate(SIZES, 824 if suite == "development" else 12031):
            yield schedule(draw, *size)


def main():
    from compare_miplib import solve_checked

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument(
        "--suite",
        choices=[
            "tiny",
            "grid",
            "development",
            "transfer",
            "public",
            "prices",
            "generated",
        ],
        default="tiny",
    )
    parser.add_argument("--seed", type=int)
    parser.add_argument(
        "--counters",
        action="store_true",
        help="include CLI hardware counters on macOS and peak RSS",
    )
    parser.add_argument("--timtab2", type=Path)
    parser.add_argument("--nodes", type=int, default=1_000_000_000)
    parser.add_argument(
        "--iterations",
        type=int,
        help="also cap simplex pivots to compare searches at equal effort",
    )
    parser.add_argument("--rounds", type=int)
    reference_option(parser)
    args = parser.parse_args()
    if args.exact_references and args.suite != "public":
        parser.error("--exact-references needs --suite public")
    if args.iterations is not None and args.iterations < 1:
        parser.error("--iterations needs a positive integer")
    if args.timtab2 and (args.suite != "public" or not args.timtab2.is_file()):
        parser.error("--timtab2 needs --suite public and the MIPLIB 2003 .mps.gz file")
    if args.seed is not None and (
        args.suite not in ("grid", "prices", "generated") or args.seed < 1
    ):
        parser.error(
            "--seed needs a positive integer and the grid, prices or generated suite"
        )
    tiny = args.suite in ("tiny", "grid")
    default_rounds = 1 if tiny or args.suite in ("prices", "generated") else 5
    rounds = args.rounds if args.rounds is not None else default_rounds
    binaries = [("jkopt", args.binary)]
    if args.baseline:
        binaries.insert(0, ("baseline", args.baseline))
    if rounds < 1 or args.nodes < 1 or any(not p.is_file() for _, p in binaries):
        parser.error("provide existing binaries and positive round and node counts")

    fields = [
        "name",
        "round",
        "solver",
        "position",
        "reference_status",
        "reference",
        "status",
        "verified",
        "accepted",
        "check",
        "objective",
        "bound",
        "gap",
        "nodes",
        "iterations",
        "first_incumbent_s",
        "solve_s",
        "wall_s",
        "residual",
        "root_bound",
        "strengthened_bound",
    ]
    if args.counters:
        fields.extend(["instructions", "cycles", "peak_mib"])
    output = csv.DictWriter(
        sys.stdout, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
    )
    output.writeheader()
    totals = defaultdict(Counter)
    cases = list(
        public(args.timtab2, exact=args.exact_references)
        if args.suite == "public"
        else models(args.suite, args.seed or DEFAULT_SEED)
    )
    for repeat in range(rounds):
        for index, (reference, text) in enumerate(cases):
            order = reversed(binaries) if (repeat + index) % 2 else binaries
            with TemporaryDirectory() as tmp:
                path = Path(tmp) / (reference["name"] + ".mps")
                path.write_text(text)
                for pos, (label, binary) in enumerate(order, 1):
                    point = Path(tmp) / f"{label}.tsv"
                    result = solve_checked(
                        binary.resolve(),
                        path,
                        reference,
                        args.nodes,
                        point,
                        counters=args.counters,
                        iterations=args.iterations,
                    )
                    result.update(
                        name=path.stem,
                        round=repeat,
                        solver=label,
                        position=pos,
                        reference_status=reference["status"],
                        reference=reference["objective"],
                    )
                    output.writerow(result)
                    sys.stdout.flush()
                    totals[label].update(
                        runs=1,
                        verified=result["verified"],
                        accepted=result["accepted"],
                        timeouts=int(result["status"] == "TimeLimit"),
                        errors=int(bool(result["check"])),
                    )
    failed = False
    for label, counts in totals.items():
        print(
            label, *(f"{key}={value}" for key, value in counts.items()), file=sys.stderr
        )
        failed |= counts["errors"] > 0 or (
            tiny and counts["accepted"] != counts["runs"]
        )
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
