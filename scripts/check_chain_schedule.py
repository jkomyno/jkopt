"""Solve the pinned supportcase26 independently, in exact decimal and binary64 units."""

import gzip
import hashlib
from fractions import Fraction
from pathlib import Path

MODEL = (
    Path(__file__).resolve().parents[1]
    / ".cache/benchmarks/miplib/supportcase26.mps.gz"
)
SHA256 = "1973ccac4667abab6eb274f4017b72d33d35dbfddfe72eb4c893e1e2611def67"


def solve(data, number):
    # Check the entire reduction against the pinned MPS. All times have
    # lower bound zero, and the last 396 columns are binary.
    columns, rest = data.split("COLUMNS\n")[1].split("RHS\n")
    rhs, bounds = rest.split("BOUNDS\n")
    rows = {f"c{i}": {} for i in range(870)}
    rows["OBJ"] = {}
    for line in columns.splitlines():
        col, row, value = line.split()
        if col != "MARKER":
            rows[row][int(col[1:].split("(")[0])] = int(value)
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


if __name__ == "__main__":
    data = gzip.decompress(MODEL.read_bytes())
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("unexpected supportcase26 input")
    for mode, parse in [
        ("decimal", Fraction),
        ("binary64", lambda s: Fraction(float(s))),
    ]:
        optimum = solve(data.decode(), parse)
        print(mode, optimum, float(optimum))
        manifest = Path(__file__).resolve().parents[1] / "benchmarks/exact/miplib.tsv"
        reference = manifest.read_text().splitlines()[1].split("\t")[2]
        if abs(optimum - Fraction(reference)) > Fraction(1, 10**12):
            raise ValueError("exact objective differs from the independent reference")
