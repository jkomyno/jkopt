# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check jkopt integer solutions against a separate MPS reader and known optima."""

import argparse
import math
import subprocess
import tempfile
from pathlib import Path

import highspy
from run_stress import ROOT, cases


def verify(path, point, optimum):
    solver = highspy.Highs()
    solver.silent()
    if solver.readModel(str(path)) == highspy.HighsStatus.kError:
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
    violation = max(
        max(lo - v, v - hi, 0.0)
        for lo, v, hi in [
            *zip(lp.col_lower_, x, lp.col_upper_, strict=True),
            *zip(lp.row_lower_, activity, lp.row_upper_, strict=True),
        ]
    )
    objective = math.fsum(
        [lp.offset_, *(c * v for c, v in zip(lp.col_cost_, x, strict=True))]
    )
    if violation > 1e-8 or not math.isclose(
        objective, optimum, rel_tol=1e-10, abs_tol=1e-8
    ):
        raise ValueError(f"{path.name} objective {objective} violation {violation}")
    print(f"{path.stem}\t{objective:.12g}\t{violation:.8g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    args = parser.parse_args()
    print("name\tobjective\tviolation")
    selections = {
        "stress": ["flugpl", "gr4x6", "enlight4", "enlight_hard", "markshare_4_0"],
        "lots": [f"lots-{n}" for n in (4, 8, 16, 32, 64, 128)],
    }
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
                        "10",
                    ],
                    capture_output=True,
                    text=True,
                    timeout=15,
                    check=False,
                )
                if row["mip_status"] == "inf":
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
