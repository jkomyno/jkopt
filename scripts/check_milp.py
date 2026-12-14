# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check jkopt integer solutions against a separate MPS reader and known optima."""

import argparse
import gzip
import math
import subprocess
import tempfile
from pathlib import Path

import highspy
from run_stress import ROOT, cases


def split_indicators(path):
    """Return the MPS text without INDICATORS and that section's (row, column, value) lines."""
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as source:
        lines = source.readlines()
    kept, indicators, inside = [], [], False
    for line in lines:
        if line[:1].strip() and not line.startswith("*"):
            inside = line.split()[0].upper() == "INDICATORS"
        if not inside:
            kept.append(line)
        elif line[:1].isspace() and line.strip():
            kind, row, column, value = line.split()
            if kind.upper() != "IF" or float(value) not in (0, 1):
                raise ValueError(f"invalid indicator {line.strip()}")
            indicators.append((row, column, float(value)))
    return "".join(kept), indicators


def verify(path, point, expected):
    # HiGHS cannot read INDICATORS, so it reads the model without them and
    # each indicator row is checked only while its column takes its value.
    text, indicators = split_indicators(path)
    solver = highspy.Highs()
    solver.silent()
    with tempfile.TemporaryDirectory() as tmp:
        source = path
        if indicators:
            source = Path(tmp) / "model.mps"
            source.write_text(text)
        if solver.readModel(str(source)) == highspy.HighsStatus.kError:
            raise ValueError(f"HiGHS could not read {path}")
    solver.ensureRowwise()
    lp = solver.getLp()
    values = {}
    for line in point.read_text().splitlines():
        name, value = line.split("\t")
        if name in values or not math.isfinite(float(value)):
            raise ValueError(f"invalid solution entry {line}")
        values[name] = float(value)
    if set(values) != set(lp.col_names_):
        raise ValueError("column names differ")
    x = [values[name] for name in lp.col_names_]
    for j, kind in enumerate(lp.integrality_):
        if kind == highspy.HighsVarType.kInteger and not x[j].is_integer():
            raise ValueError(f"fractional integer column {lp.col_names_[j]}")
    a = lp.a_matrix_
    starts, indices, data = a.start_, a.index_, a.value_
    activity = [
        math.fsum(data[k] * x[indices[k]] for k in range(starts[i], starts[i + 1]))
        for i in range(lp.num_row_)
    ]
    rows = {name: i for i, name in enumerate(lp.row_names_)}
    cols = {name: j for j, name in enumerate(lp.col_names_)}
    enforced = [True] * lp.num_row_
    for row, _, _ in indicators:
        enforced[rows[row]] = False
    for row, column, value in indicators:
        enforced[rows[row]] |= x[cols[column]] == value
    violation = max(
        max(lo - v, v - hi, 0.0)
        for lo, v, hi in [
            *zip(lp.col_lower_, x, lp.col_upper_, strict=True),
            *(
                (lo, v, hi)
                for lo, v, hi, on in zip(
                    lp.row_lower_, activity, lp.row_upper_, enforced, strict=True
                )
                if on
            ),
        ]
    )
    objective = math.fsum(
        [lp.offset_, *(c * v for c, v in zip(lp.col_cost_, x, strict=True))]
    )
    if (
        not math.isfinite(violation)
        or not math.isfinite(objective)
        or violation > 1e-8
        or not math.isclose(objective, expected, rel_tol=1e-10, abs_tol=1e-8)
    ):
        raise ValueError(f"{path.name} objective {objective} violation {violation}")
    print(f"{path.stem}\t{objective:.12g}\t{violation:.8g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    parser.add_argument(
        "--incumbent",
        help="check feasibility and reported cost on a stress instance after one second",
    )
    args = parser.parse_args()
    print("name\tobjective\tviolation")
    selections = {
        "stress": ["flugpl", "gr4x6", "enlight4", "enlight_hard", "markshare_4_0"],
        "lots": [f"lots-{n}" for n in (4, 8, 16, 32, 64, 128)],
    }
    if args.incumbent:
        selections = {"stress": [args.incumbent]}
    with tempfile.TemporaryDirectory() as tmp:
        for group, names in selections.items():
            for row, path in cases(group, 3, names, "milp"):
                point = Path(tmp) / f"{path.stem}.tsv"
                result = subprocess.run(
                    [
                        args.binary,
                        "solve",
                        path,
                        "--method",
                        "milp",
                        "--solution",
                        point,
                        "--node-limit",
                        "100000",
                        "--tolerance",
                        "1e-8",
                        "--time-limit",
                        "1" if args.incumbent else "10",
                    ],
                    capture_output=True,
                    text=True,
                    timeout=15,
                    check=False,
                )
                if args.incumbent:
                    # Limited solves return code 1 even with a verified point.
                    report = dict(
                        parts[:2]
                        for line in result.stdout.splitlines()
                        if len(parts := line.split()) >= 2
                    )
                    first = float(report.get("first_incumbent_s", "nan"))
                    elapsed = float(report.get("time", "nan"))
                    if (
                        result.returncode not in (0, 1)
                        or report.get("status")
                        not in {"Optimal", "TimeLimit", "NodeLimit", "IterationLimit"}
                        or not point.exists()
                        or not 0 <= first <= elapsed < math.inf
                    ):
                        raise ValueError(result.stdout + result.stderr)
                    verify(path, point, float(report["objective"]))
                elif row["mip_status"] == "inf":
                    if (
                        result.returncode != 1
                        or "status      Infeasible" not in result.stdout
                        or point.exists()
                    ):
                        raise ValueError(result.stdout + result.stderr)
                    print(f"{path.stem}\tinfeasible\t-")
                else:
                    result.check_returncode()
                    verify(path, point, float(row["mip_optimum"]))


if __name__ == "__main__":
    main()
