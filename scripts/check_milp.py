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
from fractions import Fraction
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


def exact_dot(left, right):
    """Multiply and sum the parsed binary64 inputs without rounding."""
    return sum(Fraction(a) * Fraction(b) for a, b in zip(left, right, strict=True))


def verify(path, point, expected, *, exact=False):
    dot = exact_dot if exact else math.sumprod
    # HiGHS cannot read INDICATORS, so it reads the model without them and
    # each indicator row is checked only while its column takes its value.
    text, indicators = split_indicators(path)
    solver = highspy.Highs()
    solver.silent()
    # Only reading the model. The solver's numerical factorization limits
    # should not prevent checking a finite coefficient in the original units.
    if (
        solver.setOptionValue("large_matrix_value", highspy.kHighsInf)
        != highspy.HighsStatus.kOk
    ):
        raise ValueError("could not configure the MPS checker")
    with tempfile.TemporaryDirectory() as tmp:
        source = path
        if indicators:
            source = Path(tmp) / "model.mps"
            source.write_text(text)
        status = solver.readModel(str(source))
        if status == highspy.HighsStatus.kError:
            raise ValueError(f"HiGHS could not read {path.name}")
    solver.ensureRowwise()
    lp = solver.getLp()
    if status == highspy.HighsStatus.kWarning:
        # A discarded tiny coefficient can matter at a large column value.
        from verify_maros import restore_small_entries

        _, threshold = solver.getOptionValue("small_matrix_value")
        restore_small_entries(text.encode(), lp, threshold)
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
    rows = {name: i for i, name in enumerate(lp.row_names_)}
    cols = {name: j for j, name in enumerate(lp.col_names_)}
    enforced = [True] * lp.num_row_
    for row, _, _ in indicators:
        enforced[rows[row]] = False
    for row, column, value in indicators:
        enforced[rows[row]] |= x[cols[column]] == value
    violation = max(
        (
            max(lo - v, v - hi, 0.0)
            for lo, v, hi in zip(lp.col_lower_, x, lp.col_upper_, strict=True)
        ),
        default=0.0,
    )
    for i, (lo, hi, on) in enumerate(
        zip(lp.row_lower_, lp.row_upper_, enforced, strict=True)
    ):
        if not on:
            continue
        # Include the side in the extended-precision dot product. Rounding
        # either a product or the full activity first can hide a violation.
        start, end = starts[i], starts[i + 1]
        weights = [*data[start:end], -1.0]
        point_row = [x[indices[k]] for k in range(start, end)]
        point_row.append(0.0)
        for side, sign in ((lo, -1), (hi, 1)):
            if math.isfinite(side):
                point_row[-1] = side
                distance = sign * dot(weights, point_row)
                if not math.isfinite(distance):
                    raise ValueError(f"nonfinite residual on row {i}")
                violation = max(violation, distance)
    objective = dot([lp.offset_, *lp.col_cost_], [1.0, *x])
    if (
        not math.isfinite(violation)
        or not math.isfinite(objective)
        or violation > 1e-8
        or (
            expected is not None
            and not math.isclose(objective, expected, rel_tol=1e-10, abs_tol=1e-8)
        )
    ):
        raise ValueError(f"{path.name} objective {objective} violation {violation}")
    print(f"{path.stem}\t{float(objective):.17g}\t{float(violation):.17g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--point",
        nargs=2,
        type=Path,
        metavar=("MODEL", "SOLUTION"),
        help="check a saved solution with exact rational row and objective dot products",
    )
    parser.add_argument(
        "--objective", type=float, help="expected objective for --point"
    )
    mode.add_argument(
        "--incumbent",
        help="check feasibility and reported cost on a stress instance after one second",
    )
    args = parser.parse_args()
    if args.objective is not None and not args.point:
        parser.error("--objective requires --point")
    print("name\tobjective\tviolation")
    if args.point:
        verify(*args.point, args.objective, exact=True)
        return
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
