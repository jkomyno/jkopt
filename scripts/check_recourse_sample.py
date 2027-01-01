# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Regenerate and independently re-solve the fixed recourse trials."""

import argparse
import csv
import math
import sys
from hashlib import sha256
from pathlib import Path
from random import Random

from check_recourse import generate, mps
from compare_known_milp import highs_objective

DATA = Path(__file__).resolve().parents[1] / "benchmarks/recourse.tsv"
BASIC = ("mixed", "split")
VARIANTS = (
    "free", "flat", "costly", "steep", "wide", "late",
    "multi", "triple", "eighth", "balanced", "tiny", "varied",
)
EXTRA = ("oblique", "overtake", "early", "bundled")
STRESS = (
    "tilted", "discount", "enter", "leap", "tiered",
    "responses", "partial", "narrow", "spread", "blended",
)
GROUPS = ("sample", "holdout", "stress", "validation")


def schedule():
    for first, count in ((4_127_340, 128), (8_237_750, 512)):
        for suite in BASIC:
            for seed in range(first, first + count):
                yield "sample", suite, seed
    for first, count in ((2_525_617, 64), (75_398_114, 96)):
        for i, suite in enumerate(VARIANTS):
            for seed in range(first + i * count, first + (i + 1) * count):
                yield "sample", suite, seed
    for suites, first, count in (
        (BASIC + VARIANTS, 265_741_953, 32),
        (EXTRA, 329_357_123, 48),
    ):
        for i, suite in enumerate(suites):
            for seed in range(first + i * count, first + (i + 1) * count):
                yield "holdout", suite, seed
    for group, first, n in (("stress", 87_394_177, 48), ("validation", 530_917_623, 80)):
        for i, suite in enumerate(STRESS):
            for seed in range(first + i * n, first + (i + 1) * n):
                yield group, suite, seed


def vary(suite, seed):
    if suite in STRESS:
        return stress(suite, seed)
    return standard(suite, seed)


def stress(suite, seed):
    multiple = suite in ("spread", "blended")
    base = "mixed" if suite == "partial" else "split"
    if multiple:
        base = "multi"
    case = standard(base, seed)
    rng = Random(seed + 192_857_761)
    rows, cols = case.rows, case.cols
    if suite == "partial":
        # Include both optional and free primary routes.
        for name, col in cols.items():
            if name.startswith("sp") and (name.endswith("_0") or rng.randrange(3) == 0):
                col.pop("obj", None)
        return case
    if suite == "narrow":
        # A non-integral cap can leave only a small fraction for the second route.
        kind, side = rows["limit"]
        amount = abs(rows["d0"][1])
        rows["limit"] = kind, math.copysign(amount - 2 ** -rng.randint(2, 8), side)
        return case
    if suite in ("responses", "blended"):
        for name, col in cols.items():
            if name.startswith("sb"):
                value = rng.randrange(-8, 24) / 8
                if value:
                    col["obj"] = value
        if suite == "responses":
            return case

    for z in range(case.resources):
        peak = cols[f"z{z}"]
        prefix = f"t{z}_"
        keys = [k for k in peak if k.startswith(prefix)]
        first = keys[0]
        used = [
            col for name, col in cols.items()
            if name.startswith(("p", "b")) and first in col
        ]
        if suite == "leap":
            # Make the next price increase early enough to skip the middle rate.
            for k in keys[2:]:
                kind, rhs = rows[k]
                rows[k] = kind, rhs / 2
        elif suite == "tiered":
            # Introduce two further load axes with distinct active routes.
            for index in range(2):
                k = prefix + str(len(keys) + index)
                kind, side = rows[keys[-1]]
                rows[k] = kind, side * (index + 2)
                peak[k] = peak[keys[-1]]
                for col in used:
                    col[k] = col[keys[-1]] * rng.choice((0.5, 1, 2, 4))
        elif suite == "enter":
            # A new marginal cost on a route with no initial usage.
            unused = [c for name, c in cols.items() if name.startswith("p") and first not in c]
            if unused:
                col = rng.choice(unused)
                k = keys[-1]
                col[k] = -peak[k] * rng.choice((0.25, 0.5, 1))
        elif suite == "discount":
            col = rng.choice(used)
            col[keys[1]] *= 1 / 8
        else:
            for k in keys[1:]:
                for col in used:
                    col[k] *= rng.choice((0.5, 0.75, 1, 1.25, 2))
    return case


def standard(suite, seed):
    if suite in BASIC:
        return generate(seed, suite)
    if suite not in VARIANTS + EXTRA:
        raise ValueError(f"unknown recourse family {suite}")
    rng = Random(seed + 9_273_450)
    base = "mixed" if suite in ("multi", "triple", "balanced", "free", "bundled") else "split"
    case = generate(seed, base)
    rows, cols = case.rows, case.cols

    def weight(name, value):
        if value:
            cols[name]["obj"] = value
        else:
            cols[name].pop("obj", None)

    if suite in ("early", "late", "wide", "steep", "flat", "varied"):
        for i in range(case.resources):
            scale = {"early": 1 / 8, "late": 4, "wide": 8}.get(suite, 1)
            if suite == "varied":
                scale = 2 ** rng.randint(-2, 3)
            for k in range(1, 4):
                key = f"t{i}_{k}"
                if key in rows:
                    sense, side = rows[key]
                    rows[key] = sense, side * scale
            price = {"steep": 8, "wide": 8, "flat": 1 / 16}.get(suite, 1)
            if suite == "varied":
                price = 2 ** rng.randint(-4, 3)
            name = f"z{i}"
            weight(name, cols[name]["obj"] * price)
    elif suite in ("free", "costly", "tiny", "balanced"):
        factor = {"free": 0, "costly": 8, "tiny": 1 / 8, "balanced": 1}[suite]
        for name, column in cols.items():
            if name.startswith("sp"):
                weight(name, column.get("obj", 0) * factor)
            if name.startswith("p") and suite == "balanced":
                weight(name, 1 / 8)
    elif suite in ("multi", "triple"):
        # Enable simultaneous splits. Offering an expensive alternative
        # leaves every demand free to choose its own active routes.
        for i in range(min(case.demands, 3 if suite == "triple" else 2)):
            key = f"pack{i}"
            rows.pop(key, None)
            for column in cols.values():
                column.pop(key, None)
            demand = abs(rows[f"d{i}"][1])
            cheap = f"p{i}_0"
            key = f"u0x{i}"
            rows[key] = "L", demand - rng.choice([0.25, 0.875, 1.5, 2.25])
            cols[cheap][key] = 1
            weight(cheap, 0.25)
            for name in cols:
                if name != cheap and name.startswith(f"p{i}_"):
                    weight(name, rng.randint(6, 11))
    elif suite == "eighth":
        sense, side = rows["limit"]
        rows["limit"] = sense, math.copysign(abs(rows["d0"][1]) * 0.875, side)
    elif suite == "bundled":
        # A response depends on a complete demand, so changing the
        # primary route need not change its induced volume.
        for k in range(case.responses):
            row = f"r{k}"
            for name, col in cols.items():
                if name.startswith("p0_"):
                    col[row] = -cols[f"b{k}_0"][row]
    else:
        # Tilt some planes independently. In the second family a later
        # plane can overtake an intermediate plane before it is active.
        for i in range(case.resources):
            first = f"t{i}_0"
            options = [c for name, c in cols.items() if name.startswith("p") and first in c]
            col = rng.choice(options)
            for k in (1, 2, 3):
                row = f"t{i}_{k}"
                if row in col and (suite == "oblique" or k == 2):
                    col[row] *= 1.5 if suite == "oblique" else 0.75
    return case


def digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def instance(record):
    suite, seed = record["name"].rsplit("-", 1)
    text = mps(vary(suite, int(seed)))
    if digest(text) != record["sha256"]:
        raise ValueError(f"changed recourse input {record['name']}")
    return text


def references(panel, path=DATA):
    if panel not in GROUPS:
        raise ValueError(f"unknown recourse panel {panel}")
    with path.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        for (group, suite, seed), record in zip(schedule(), rows, strict=True):
            name = f"{suite}-{seed}"
            if (
                record["group"] != group or record["name"] != name
                or not math.isfinite(float(record["objective"]))
                or len(record["sha256"]) != 64
            ):
                raise ValueError(f"invalid recourse reference for {name}")
            if group == panel:
                yield dict(record, manifest="recourse", status="opt")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--only", nargs="+", help="replay selected names")
    mode.add_argument("--generate", action="store_true", help="write all references to stdout")
    args = parser.parse_args()
    if args.generate:
        out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        out.writerow(("group", "name", "objective", "sha256"))
        for group, suite, seed in schedule():
            text = mps(vary(suite, seed))
            out.writerow((group, f"{suite}-{seed}", highs_objective(text), digest(text)))
        return

    requested = set(args.only or ())
    checked = set()
    for group in GROUPS:
        for record in references(group):
            name = record["name"]
            if requested and name not in requested:
                continue
            cost = highs_objective(instance(record))
            if not math.isclose(cost, float(record["objective"]), rel_tol=1e-8, abs_tol=1e-8):
                raise ValueError(f"{name} objective changed to {cost}")
            checked.add(name)
    if requested - checked:
        parser.error(f"unknown cases {sorted(requested - checked)}")
    print(f"Matched {len(checked)} independent objectives.")


if __name__ == "__main__":
    main()
