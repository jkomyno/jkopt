# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare two local release CLIs at fixed MILP node limits.

Run from the repository root. Each output folder contains the model bytes,
independent references, per-trial measurements and exported points.
"""

import argparse
import contextlib
import csv
import gzip
import hashlib
import io
import resource
import subprocess
import time
from pathlib import Path

import check_milp
import highspy
import numpy as np

SUITES = {
    "dev": (51240, 5),
    "fresh": (55070, 8),
    "more": (66480, 10),
    "extra": (68150, 32),
    "tiny": (74150, 64),
    "extra_small": (90900, 96),
    "controls": (63160, 4),
    "dyadic_audit": (82000, 96),
}


def write_mps(name, A, b, c, u, types, ni):
    n = A.shape[1]
    rows = ["NAME          PROBLEM", "ROWS", " N  COST"] + [
        f" {t}  R{i}" for i, t in enumerate(types)
    ]
    rows += ["COLUMNS", "    MARK0     'MARKER'                 'INTORG'"]
    for j in range(n):
        if j == ni:
            rows += ["    MARK1     'MARKER'                 'INTEND'"]
        rows += [f"    X{j}  COST  {c[j]:.17g}"] + [
            f"    X{j}  R{i}  {v:.17g}" for i, v in enumerate(A[:, j]) if v
        ]
    if ni == n:
        rows += ["    MARK1     'MARKER'                 'INTEND'"]
    rows += ["RHS"] + [f"    RHS1  R{i}  {v:.17g}" for i, v in enumerate(b)]
    rows += ["BOUNDS"] + [f" UP BND1  X{j}  {v:d}" for j, v in enumerate(u)]
    path = DATA / (name + ".mps")
    path.write_text("\n".join(rows + ["ENDATA", ""]))
    return path


def generate(family, seed):
    rng = np.random.default_rng(seed)
    m, n = 5, 13
    if family in ("tiny", "pricetest"):
        m, n = 6, 8
    u = rng.integers(2, 7, n)
    if family in ("binary", "mixed"):
        u[:] = 1
    if family in ("tiny", "pricetest"):
        u[:] = 2
    ai = rng.integers(1, 51, size=(m, n))
    c = rng.integers(2, 45, n)
    z = u // 2
    ni = n
    kinds = ["L"] * m
    if family == "pricetest":
        rng = np.random.default_rng(seed)
        ai = rng.integers(-3000, 3001, size=(6, 8))
        b = ai.sum(1) + rng.integers(10, 2501, 6)
        c = rng.integers(-50, 51, size=8)
        factor = [1.25, 0.125, 0.375, 2 ** (-20), 3.75, 0.5][(seed - 82000) % 6]
        c = c * factor
    elif family in ("signed", "tiny"):
        ai = rng.integers(-3000, 3001, size=(m, n))
        c = rng.integers(-1200, 1201, n)
        b = ai @ z + rng.integers(10, 2501, m)
    elif family == "cover":
        b = ai @ z - rng.integers(0, 30, m)
        kinds = ["G"] * m
        c = ai.sum(0) // m
    elif family == "batches":
        ai[0, :] = 1
        kinds[0] = "E"
        b = ai @ z + rng.integers(0, 40, m)
        b[0] = z.sum()
        c = 1 + (c % 10) * 5
    elif family == "quarters":
        b = ai @ z + rng.integers(0, 30, m)
        c = -1.25 * (ai.sum(0) // m)
    elif family == "mixed":
        ni = n - 3
        b = ai.sum(1) // 2
        c = -c
    else:
        b = ai @ z + rng.integers(0, 30, m)
        if family == "binary":
            b = ai.sum(1) // 2
        c = -ai.sum(0) // m
    name = f"{family}-{seed}"
    path = write_mps(name, ai, b, c, u, kinds, ni)
    if family in ("tiny", "pricetest"):
        grid = np.indices((3,) * n, dtype=np.int64).reshape(n, -1)
        ref = float((c @ grid)[np.all(ai @ grid <= b[:, None], axis=0)].min())
        return name, ref, "exhaustive"
    h = highspy.Highs()
    h.silent()
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("time_limit", 5.0)
    assert h.readModel(str(path)) == highspy.HighsStatus.kOk
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, (
        name,
        h.modelStatusToString(h.getModelStatus()),
    )
    return name, h.getObjectiveValue(), "highs"


def create(suite):
    if suite == "old":
        for row in csv.DictReader(
            Path("benchmarks/miplib.tsv").read_text().splitlines(), delimiter="\t"
        ):
            name = row["name"]
            if name in ("gen-ip002", "gen-ip054"):
                content = Path(
                    ".cache/benchmarks/miplib/" + name + ".mps.gz"
                ).read_bytes()
                assert hashlib.sha256(content).hexdigest() == row["sha256"]
                (DATA / (name + ".mps")).write_bytes(gzip.decompress(content))
                yield name, float(row["objective"]), "MIPLIB"
        return
    start, n = SUITES[suite]
    families = {
        "controls": ["binary", "mixed"],
        "tiny": ["tiny"],
        "extra_small": ["tiny"],
        "dyadic_audit": ["pricetest"],
        "extra": ["batches", "signed"],
    }.get(suite, ["pack", "cover", "batches", "quarters", "signed"])
    for family in families:
        for i in range(start, start + n):
            yield generate(family, i)


def models(suite):
    f = DIR / (suite + ".tsv")
    rows = []
    for name, ref, reference in create(suite):
        path = DATA / (name + ".mps")
        rows.append(
            [name, ref, reference, hashlib.sha256(path.read_bytes()).hexdigest()]
        )
    assert rows and (suite != "old" or len(rows) == 2)
    with f.open("w") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["name", "reference", "method", "sha256"])
        out.writerows(rows)
    return list(csv.DictReader(f.read_text().splitlines(), delimiter="\t"))


def trial(rep, revision, cap, row):
    name = row["name"]
    ref = float(row["reference"])
    tol = "0.001" if row["method"] == "MIPLIB" else "1e-8"
    path = DATA / (name + ".mps")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
    points = DIR / "points"
    points.mkdir(exist_ok=True)
    point = points / f"{name}-{revision}-{cap}-{rep}.tsv"
    args = [
        builds[revision],
        "solve",
        path,
        "--method",
        "milp",
        "--threads",
        "1",
        "--search-stats",
        "--tolerance",
        tol,
        "--time-limit",
        "15",
        "--node-limit",
        str(cap),
        "--solution",
        point,
    ]

    def cpu():
        return resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime

    start = time.monotonic()
    user = cpu()
    p = subprocess.run(args, capture_output=True, text=True, timeout=22, check=False)
    user = cpu() - user
    elapsed = time.monotonic() - start
    fields = dict(
        parts[:2]
        for line in p.stdout.replace("best bound", "bound").splitlines()
        if len(parts := line.split()) >= 2
    )
    result = {
        "build": revision,
        "name": name,
        "cap": cap,
        "rep": rep,
        "tol": tol,
        "reference": ref,
    }
    for key in (
        "status",
        "integers",
        "first_incumbent_s",
        "objective",
        "bound",
        "gap",
        "root_bound",
        "strengthened_bound",
        "tree_lps",
        "tree_lp_s",
        "mir_rounds",
        "mir_s",
        "nodes",
        "iterations",
        "time",
    ):
        result[key] = fields.get(key, "")
    result.update(
        process_s=round(elapsed, 7), user_s=round(user, 7), violation="", error=""
    )
    try:
        assert result["status"] in {
            "Optimal",
            "NodeLimit",
            "TimeLimit",
            "IterationLimit",
        } and p.returncode == (result["status"] != "Optimal"), p.stdout + p.stderr
        assert int(result["nodes"]) <= cap
        slack = {"MIPLIB": 1e-6, "highs": 1e-7, "exhaustive": 0.0}[row["method"]]
        for key in ("root_bound", "bound", "strengthened_bound"):
            assert not result[key] or float(result[key]) <= ref + slack, (
                key,
                result[key],
                ref,
            )
        assert (
            bool(result["objective"])
            == point.exists()
            == bool(result["first_incumbent_s"])
        )
        if point.exists():
            obj = float(result["objective"])
            assert obj >= ref - slack, (obj, ref)
            saved = io.StringIO()
            with contextlib.redirect_stdout(saved):
                check_milp.verify(path, point, obj, exact=True)
            result["violation"] = saved.getvalue().strip().split("\t")[-1]
            assert 0 <= float(result["first_incumbent_s"]) <= float(result["time"])
            if result["gap"]:
                computed = (obj - float(result["bound"])) / max(1.0, abs(obj))
                assert abs(computed - float(result["gap"])) < 1e-10
        if result["status"] == "Optimal":
            if row["method"] == "exhaustive":
                assert float(result["objective"]) == ref
            assert result["gap"] and float(result["gap"]) <= float(tol) + 1e-10
    except (AssertionError, KeyError, ValueError, OSError) as e:
        result["error"] = (
            type(e).__name__ + " " + str(e).replace("\n", " ").replace("\t", " ")
        )
        print("ERROR", result, flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--suites",
        nargs="+",
        choices=[*SUITES, "old"],
        default=["dev", "fresh", "more", "extra", "controls"],
    )
    parser.add_argument("--caps", nargs="+", type=int, default=[1, 10000, 100000])
    parser.add_argument("--repeats", type=int, default=5)
    options = parser.parse_args()
    if not __debug__:
        parser.error("checks require Python assertions")
    if min(*options.caps, options.repeats) <= 0:
        parser.error("node limits and repeats must be positive")
    if len(set(options.suites)) != len(options.suites) or len(set(options.caps)) != len(
        options.caps
    ):
        parser.error("suites and node limits must be unique")
    builds = {
        "before": options.before.resolve(strict=True),
        "after": options.after.resolve(strict=True),
    }
    DIR = options.out
    DIR.mkdir(parents=True, exist_ok=False)
    DATA = DIR / "models"
    DATA.mkdir()
    inputs = [r for suite in options.suites for r in models(suite)]
    rows = []
    with (DIR / "trials.tsv").open("x") as stream:
        for rep in range(options.repeats):
            for row in inputs:
                for cap in options.caps:
                    for revision in reversed(builds) if rep % 2 else builds:
                        result = trial(rep, revision, cap, row)
                        if not rows:
                            writer = csv.DictWriter(
                                stream,
                                fieldnames=result,
                                delimiter="\t",
                                lineterminator="\n",
                            )
                            writer.writeheader()
                        writer.writerow(result)
                        stream.flush()
                        rows.append(result)
            print(f"Finished round {rep + 1} of {options.repeats}", flush=True)
    assert rows and not any(r["error"] for r in rows)
