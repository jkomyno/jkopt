# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay the chromaticindex512-7 lower bound by direct enumeration."""

import csv
import itertools
from pathlib import Path
from tempfile import TemporaryDirectory

import highspy
from compare_miplib import MANIFEST, unpack

# A witness in the public MPS. The solver never sees this list.
WITNESS = {
    "c10593",
    "c5961",
    "c18903",
    "c923",
    "c33715",
    "c31300",
    "c27600",
    "c4948",
    "c19887",
    "c26273",
    "c19440",
    "c23565",
    "c25529",
    "c9042",
    "c25611",
    "c7333",
    "c20888",
}


def extract(lp):
    """Drop all other assignments. Retain only unit capacity constraints."""
    if (
        lp.sense_ != highspy.ObjSense.kMinimize
        or lp.offset_ != 0
        or any(c not in (0, 1) for c in lp.col_cost_)
        or any(x != 0 for x in lp.col_lower_)
        or any(x != 1 for x in lp.col_upper_)
        or list(lp.integrality_) != [highspy.HighsVarType.kInteger] * lp.num_col_
    ):
        raise ValueError("expected binary columns and unit switch costs")
    switches = {j for j, c in enumerate(lp.col_cost_) if c}
    rows = []
    occupied = {}
    a = lp.a_matrix_
    starts, indices, values = a.start_, a.index_, a.value_
    lower, upper = lp.row_lower_, lp.row_upper_
    for i, name in enumerate(lp.row_names_):
        terms = [(indices[k], values[k]) for k in range(starts[i], starts[i + 1])]
        if name in WITNESS:
            if not (lower[i] == upper[i] == 1 and all(v == 1 for _, v in terms)):
                raise ValueError(name)
            rows.append([j for j, _ in terms])
        elif upper[i] == 0:
            (gate,) = [j for j, v in terms if v == -1]
            if gate not in switches or any(v != 1 for j, v in terms if j != gate):
                raise ValueError(name)
            for j, _ in terms:
                if j != gate:
                    occupied.setdefault(j, []).append((gate, i))
    cols = [j for row in rows for j in row]
    if (
        len(rows) != len(WITNESS)
        or len(set(cols)) != len(cols)
        or switches.intersection(cols)
    ):
        raise ValueError("expected disjoint assignment rows")
    return switches, [[occupied[j] for j in row] for row in rows]


def feasible(rows, enabled, used=frozenset()):
    if not rows:
        return True
    return any(
        all(gate in enabled and i not in used for gate, i in choice)
        and feasible(rows[1:], enabled, used.union(i for _, i in choice))
        for choice in rows[0]
    )


def main():
    with MANIFEST.open() as source:
        row = next(
            r
            for r in csv.DictReader(source, delimiter="\t")
            if r["name"] == "chromaticindex512-7"
        )
    with TemporaryDirectory() as directory:
        path = Path(directory) / "instance.mps"
        reader = highspy.Highs()
        reader.silent()
        if (
            not unpack(row, path, 128 << 20)
            or reader.readModel(str(path)) == highspy.HighsStatus.kError
        ):
            raise ValueError("cannot read pinned model")
        reader.ensureRowwise()
        switches, rows = extract(reader.getLp())
    if len(switches) != 4 or not feasible(rows, switches):
        raise ValueError("positive control failed")
    for enabled in itertools.combinations(switches, 3):
        if feasible(rows, enabled):
            raise ValueError(f"feasible with {enabled}")
    print(f"{len(rows)} assignments require all four switches")


if __name__ == "__main__":
    main()
