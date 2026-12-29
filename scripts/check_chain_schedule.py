"""Solve the pinned supportcase26 independently, in exact decimal and binary64 units."""

import argparse
import csv
import gzip
import hashlib
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

from report_miplib import MANIFEST, reference_rows

MODEL = (
    Path(__file__).resolve().parents[1]
    / ".cache/benchmarks/miplib/supportcase26.mps.gz"
)
SHA256 = "1973ccac4667abab6eb274f4017b72d33d35dbfddfe72eb4c893e1e2611def67"
POINT_SHA256 = "481bc142d0e1d3740d9b72b4a709d958857fab59647e69499ed582a42803938f"


@dataclass
class Schedule:
    release: list[Fraction]
    delay: tuple[Fraction, Fraction]
    rows: dict[str, dict[int, int]]
    limits: dict[str, Fraction]
    names: list[str]


def read_model(data, number):
    # Check the entire reduction against the pinned MPS. All times have
    # lower bound zero, and the last 396 columns are binary.
    columns, rest = data.split("COLUMNS\n")[1].split("RHS\n")
    rhs, bounds = rest.split("BOUNDS\n")
    rows = {f"c{i}": {} for i in range(870)}
    rows["OBJ"] = {}
    names = {}
    for line in columns.splitlines():
        col, row, value = line.split()
        if col != "MARKER":
            index = int(col[1:].split("(")[0])
            names[index] = col
            rows[row][index] = int(value)
    assert rows.pop("OBJ") == dict.fromkeys(range(40), 1)
    assert (
        len([line for line in bounds.splitlines() if line.strip().startswith("BV")])
        == 396
    )
    limits = {row: number(value) for _, row, value in map(str.split, rhs.splitlines())}
    release = [limits[f"c{i}"] for i in range(40)]
    for i in range(40):
        assert rows[f"c{i}"] == {i: 1}
    for r, i in enumerate([*range(17), *range(18, 39)], 40):
        assert rows[f"c{r}"] == {i: -1, i + 1: 1} and limits[f"c{r}"] == 2
    delay = (limits["c78"] + 10000, limits["c474"])
    assert all(4 < d < 5 for d in delay)
    for k in range(396):
        i, j = k // 22, 18 + k % 22
        first, second = f"c{78 + k}", f"c{474 + k}"
        assert rows[first] == {i: -1, j: 1, 40 + k: -10000}
        assert rows[second] == {i: 1, j: -1, 40 + k: 10000}
        assert (limits[first] + 10000, limits[second]) == delay
    return Schedule(release, delay, rows, limits, [names[i] for i in range(436)])


def solve(model):
    release, delay = model.release, model.delay
    # Adjacent jobs need 2 within a chain or the directional delay
    # between chains. A return to a chain already costs over 8. The
    # immediate predecessor therefore determines all separation limits.
    # Keep every distinct finish time, merging only identical states.
    states = {(0, None, 0): 0}
    for depth in range(40):
        following = {}
        for (left, previous, time), cost in states.items():
            for side, job in enumerate((left, 18 + depth - left)):
                if job >= (18, 40)[side]:
                    continue
                gap = (
                    0
                    if previous is None
                    else 2
                    if previous == side
                    else delay[previous]
                )
                start = max(release[job], time + gap)
                key = (left + (side == 0), side, start)
                following[key] = min(following.get(key, cost + start), cost + start)
        states = following
    # Even the latest greedy schedule finishes before 64 + 40*5.
    # No inactive inequality can cut off such a schedule.
    assert max(release) < 64
    return min(states.values())


def replay(archive, model, optimum):
    names = model.names
    directory = "solutions/supportcase26/1/"
    with ZipFile(archive) as source:
        point = gzip.decompress(source.read(directory + "supportcase26.sol.gz"))
        info = source.read(directory + "info.yaml").decode()
    if hashlib.sha256(point).hexdigest() != POINT_SHA256:
        raise ValueError("unexpected supportcase26 reference point")
    fields = dict(line.split(" : ", 1) for line in info.splitlines() if " : " in line)
    entries = [line.split() for line in point.decode().splitlines() if line.strip()]
    values = {name: Fraction(value) for name, value in entries}
    published = values.pop("=obj=")
    if len(entries) != len(names) + 1 or set(values) != set(names):
        raise ValueError("reference columns differ from the pinned input")
    x = [values[name] for name in names]
    with (Path(__file__).resolve().parents[1] / "benchmarks/miplib.tsv").open() as f:
        refs = csv.DictReader(f, delimiter="\t")
        reference = next(
            row["objective"] for row in refs if row["name"] == "supportcase26"
        )
    if published != Fraction(reference) or published != Fraction(fields["objval"]):
        raise ValueError("archive objective differs from MIPLIB")

    def worst_row():
        return max(
            (model.limits[row] - sum(x[j] * a for j, a in terms.items()), row)
            for row, terms in model.rows.items()
        )

    cost = sum(x[:40])
    integer_error, column = max(
        (abs(v - round(v)), names[j]) for j, v in enumerate(x[40:], 40)
    )
    error, row = worst_row()
    if (integer_error, error, abs(cost - published)) != tuple(
        Fraction(fields[key]) for key in ("intviol", "consviol", "objviol")
    ):
        raise ValueError("reference violations differ from the archive metadata")
    print(
        "published",
        reference,
        "sum of starts",
        Decimal(cost.numerator) / cost.denominator,
    )
    print("integer error", column, float(integer_error), "row error", row, float(error))
    x[40:] = map(round, x[40:])
    error, row = worst_row()
    print("rounded row error", row, float(error))

    # Keep all 396 rounded choices. Rebuild the earliest starts in the
    # archived order, then check every original row, including inactive ones.
    order = sorted(range(40), key=x.__getitem__)
    for k, j in enumerate(order):
        start = model.release[j]
        if k:
            i = order[k - 1]
            gap = 2 if (i < 18) == (j < 18) else model.delay[int(i >= 18)]
            start = max(start, x[i] + gap)
        x[j] = start
    if min(x) < 0 or max(x[40:]) > 1 or worst_row()[0] > 0:
        raise ValueError("rounded order does not admit the reconstructed point")
    if sum(x[:40]) != optimum or optimum != Fraction(fields["exactobjval"]):
        raise ValueError("reconstructed cost, exact archive cost and optimum disagree")
    print("reconstructed", Decimal(optimum.numerator) / optimum.denominator)


def reference_for(archive, manifest=MANIFEST):
    """Match the checked schedule to the corresponding compressed MPS."""
    digest = hashlib.sha256(archive).hexdigest()
    for row in reference_rows(manifest, exact=True):
        if row["name"] == "supportcase26" and row["sha256"] == digest:
            return Fraction(row["objective"])
    raise ValueError("no matching supportcase26 reference")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solutions", type=Path, help="replay MIPLIB solutions.zip")
    args = parser.parse_args()
    archive = MODEL.read_bytes()
    reference = reference_for(archive)
    data = gzip.decompress(archive)
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("unexpected supportcase26 input")
    for mode, parse in [
        ("decimal", Fraction),
        ("binary64", lambda s: Fraction(float(s))),
    ]:
        model = read_model(data.decode(), parse)
        optimum = solve(model)
        print(mode, optimum, float(optimum))
        if abs(optimum - reference) > Fraction(1, 10**12):
            raise ValueError("exact objective differs from the independent reference")
        if mode == "decimal" and args.solutions:
            replay(args.solutions, model, optimum)
