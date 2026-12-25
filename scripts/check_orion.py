# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay exported primal points from the public Orion pilot offline."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import tempfile
from fractions import Fraction
from pathlib import Path

import highspy

ROOT = Path(__file__).resolve().parents[1]
SUITES = {"share2b.mps": "netlib", "cvxqp1_s.qps": "maros", "gen-ip002.mps": "miplib"}


def load(name, directory):
    suite = SUITES[name]
    with (ROOT / "benchmarks" / f"{suite}.tsv").open() as manifest:
        row = next(r for r in csv.DictReader(manifest, delimiter="\t")
                   if r["name"] == Path(name).stem)
    compressed = name.endswith(".mps")
    file = name + (".gz" if compressed else "")
    data = (ROOT / ".cache/benchmarks" / suite / file).read_bytes()
    if hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(f"{name} archive digest mismatch")
    path = directory / "input.mps"
    path.write_bytes(gzip.decompress(data) if compressed else data)
    reader = highspy.Highs()
    reader.silent()
    if reader.readModel(str(path)) != highspy.HighsStatus.kOk:
        raise ValueError(f"could not read {name} without warnings")
    reader.ensureRowwise()
    model = reader.getModel()
    if (model.lp_.sense_ != highspy.ObjSense.kMinimize
            or bool(model.hessian_.dim_) != (suite == "maros")
            or bool(model.lp_.integrality_) != (suite == "miplib")):
        raise ValueError(f"unexpected model class for {name}")
    return model, float(row["objective"])


def coordinates(names, record):
    """Expand only explicitly declared sparse zeros. Never round integer values."""
    pairs = record["values"]
    values = dict(pairs)
    if len(values) != len(pairs) or values.keys() - set(names):
        raise ValueError("duplicate or unknown variable")
    if len(values) != len(names) and record.get("default_value") != 0:
        raise ValueError("incomplete point")
    return [Fraction(float(values.get(k, 0))) for k in names]


def violation(v, lo, hi):
    if v < lo:
        return Fraction(float(lo)) - v
    if v > hi:
        return v - Fraction(float(hi))
    return 0


def evaluate(model, record):
    """Exact arithmetic on the binary64 coefficients and exported coordinates."""
    lp = model.lp_
    x = coordinates(lp.col_names_, record)
    error = max(map(violation, x, lp.col_lower_, lp.col_upper_))
    for j, kind in enumerate(lp.integrality_):
        if kind == highspy.HighsVarType.kInteger:
            error = max(error, abs(x[j] - round(x[j])))
        elif kind != highspy.HighsVarType.kContinuous:
            raise ValueError("unsupported domain")
    a = lp.a_matrix_
    starts, indices, coeffs = a.start_, a.index_, a.value_
    for i, (lo, hi) in enumerate(zip(lp.row_lower_, lp.row_upper_, strict=True)):
        value = sum(Fraction(coeffs[k]) * x[indices[k]] for k in range(starts[i], starts[i + 1]))
        error = max(error, violation(value, lo, hi))

    cost = Fraction(lp.offset_) + sum(Fraction(float(c)) * v
                                     for c, v in zip(lp.col_cost_, x, strict=True))
    q = model.hessian_
    if q.dim_:
        if q.format_ != highspy.HessianFormat.kTriangular or q.dim_ != len(x):
            raise ValueError("expected triangular Hessian")
        starts, indices, coeffs = q.start_, q.index_, q.value_
        for j in range(q.dim_):
            for k in range(starts[j], starts[j + 1]):
                i = indices[k]
                cost += Fraction(coeffs[k]) * x[i] * x[j] / (2 if i == j else 1)
    if not math.isclose(float(cost), record["objective"], rel_tol=1e-10, abs_tol=1e-10):
        raise ValueError("reported objective differs from point")
    return float(cost), float(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?",
                        default=ROOT / "benchmarks/results/orion")
    args = parser.parse_args()
    print("model\tsolver\ttrial\telapsed_s\tobjective\tmax_violation\treference_error")
    failed = False
    with tempfile.TemporaryDirectory() as tmp:
        for name in SUITES:
            model, reference = load(name, Path(tmp))
            for solver in ("Orion", "jkopt"):
                path = args.directory / f"{name}.{solver.lower()}.jsonl"
                lines = path.read_text().splitlines()
                expected = 5 if solver == "jkopt" and SUITES[name] != "miplib" else 1
                if len(lines) != expected:
                    raise ValueError(f"expected {expected} trials for {name} {solver}")
                for trial, line in enumerate(lines, 1):
                    r = json.loads(line)
                    if r["model"] != name or r["solver"] != solver:
                        raise ValueError(f"mislabeled point in {path}")
                    if not math.isfinite(r["elapsed"]) or r["elapsed"] < 0:
                        raise ValueError(f"invalid elapsed time in {path}")
                    cost, error = evaluate(model, r)
                    diff = abs(cost - reference) / max(1., abs(reference))
                    print(name, solver, trial, r["elapsed"], cost, error, diff, sep="\t")
                    failed |= error > 1e-6 or diff > 1e-6
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
