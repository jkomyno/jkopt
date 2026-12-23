"""Validate the two CPU engines before timing fixed batches from a common state."""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
from statistics import median
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BLOOD = HERE.parents[1]
ROOT = BLOOD.parent
BUILD = ROOT / ".cache/blood-port/engine-bench"
PROGRAMS = {name: BUILD / name for name in ("rust", "blood")}
sys.path.insert(0, str(BLOOD))
from cases import generate


def digest(data):
    return hashlib.sha256(data).hexdigest()


def hashes():
    source = [
        HERE / name
        for name in ("runner.rs", "runner.blood", "package.blood", "build.sh", "measure.py")
    ]
    source.extend(HERE.parent / name for name in (
        "ref_engine.blood", "ref_split.blood", "math.blood", "scaling.blood",
    ))
    source.extend(BLOOD / name for name in ("mps.blood", "model.blood", "cases.py"))
    source.extend(ROOT / name for name in (
        "scripts/generated_lps.py", "src/pdlp/engine.rs", "src/pdlp/split.rs",
        "src/pdlp/scaling.rs", "src/sparse.rs", "src/mps.rs", "src/scalar.rs",
        "Cargo.lock", "Cargo.toml",
    ))
    return {
        "source": {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in source},
        "binaries": {k: digest(v.read_bytes()) for k, v in PROGRAMS.items()},
    }


def run(name, case, mode, batches):
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = subprocess.run(
        [PROGRAMS[name], case.path, mode, str(batches)], capture_output=True, timeout=30
    )
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result.returncode:
        raise RuntimeError(f"{name} {case.path.stem}: {result.stderr[:300]!r}")
    cpu = (after.ru_utime - usage.ru_utime) + (after.ru_stime - usage.ru_stime)
    ns, payload = result.stdout.split(b"\n", 1)
    return int(ns), round(cpu * 1e9), payload


def match(case, label, expected, actual):
    if expected != actual:
        line = next((i for i, (a, b) in enumerate(
            zip(expected.splitlines(), actual.splitlines()), start=1
        ) if a != b), "missing")
        raise ValueError(f"{case.path.stem} {label} trace mismatch on line {line}")


def validate(case, batches):
    _, _, rust = run("rust", case, "trace", batches)
    _, _, blood = run("blood", case, "trace", batches)
    match(case, "Rust/Blood", rust, blood)
    # Skip the input dump in timed runs. Keep steps, warmup movement,
    # every timed movement and the last readback for every timed trial.
    lines = rust.splitlines(keepends=True)
    label = next(i for i, line in enumerate(lines) if line in (
        b"linear\n", b"diagonal\n", b"split\n",
    ))
    cache = lines[label:label + 3]
    start = label + 3 + 3 * (batches + 1)
    if len(lines) != start + batches + 4:
        raise ValueError(f"{case.path.name} incomplete trace")
    dims = [len(case.cost), len(case.rows), 1]
    widths = [3, 5] + dims * (batches + 1) + [5] * batches + dims
    for line, width in zip(lines[label + 1:-1], widths, strict=True):
        if len(line.split()) != width:
            raise ValueError(f"{case.path.name} bad checkpoint width")
    # Rust has already checked that every checkpoint value is finite.
    expected = b"".join(cache + lines[start:])
    return expected, {
        "name": case.path.stem, "family": case.family, "engine": cache[0].decode().strip(),
        "integer_relaxation": case.method == "milp", "input": digest(case.path.read_bytes()),
        "trace": digest(rust), "timed_output": digest(expected),
    }


def summarize(rows):
    ratios = [median(r["rust"]["engine_ns"]) / median(r["blood"]["engine_ns"]) for r in rows]
    print(f"{len(rows)} models, median paired Rust/Blood elapsed ratio {median(ratios):.4f}")
    for kind in sorted({r["engine"] for r in rows}):
        values = [v for v, r in zip(ratios, rows) if r["engine"] == kind]
        print(f"{kind}: {len(values)}, median {median(values):.4f}")


def measure(args, directory):
    subprocess.run(["git", "diff", "--exit-code", "v0.1.3", "--", "Cargo.toml", "Cargo.lock", "src"],
                   cwd=ROOT, check=True)
    version = subprocess.check_output(["git", "rev-parse", "v0.1.3^{commit}"], cwd=ROOT, text=True)
    if version.strip() != "3d36484194948a87a15cf5006ed9a8645bc3b1e2":
        raise RuntimeError("expected jkopt v0.1.3")
    cases = list(generate(directory))
    inputs = [digest(c.path.read_bytes()) for c in cases]
    with (ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl").open() as stream:
        known = json.loads(next(stream))["inputs"]
    if inputs != known or len(set(inputs)) != 200:
        raise ValueError("the 200 input digests do not match the previous suite")
    if args.short:
        cases = [case for case in cases if case.path.stem.endswith("-00")]
    metadata = dict(
        schema=1, jkopt=version.strip(), platform=platform.platform(), cpu_count=os.cpu_count(),
        engine="single-thread f64 CPU PDHG", short=args.short, inputs=inputs,
        trials=args.trials, batches=args.batches, batch_steps=64, warmup_batches=1, **hashes(),
    )
    if args.output and args.output.exists():
        raise FileExistsError(f"choose a new path for results, {args.output} already exists")
    traces = []
    for case in cases:
        traces.append(validate(case, args.batches))
    print("Validated all traces", Counter(r["engine"] for _, r in traces), flush=True)
    if args.check_only:
        return
    rows = []
    # Each child starts a new session. Alternate order within and across cases.
    with args.output.open("x") as out:
        print(json.dumps(metadata), file=out, flush=True)
        for i, (case, (expected, row)) in enumerate(zip(cases, traces, strict=True)):
            for name in PROGRAMS:
                row[name] = dict(engine_ns=[], process_cpu_ns=[])
            row["first"] = []
            for trial in range(args.trials):
                order = list(PROGRAMS)
                if (trial + i) % 2:
                    order.reverse()
                row["first"].append(order[0])
                for name in order:
                    ns, cpu, payload = run(name, case, "time", args.batches)
                    match(case, f"{name} trial {trial}", expected, payload)
                    if ns <= 0 or cpu <= 0:
                        raise ValueError("clock resolution insufficient")
                    row[name]["engine_ns"].append(ns)
                    row[name]["process_cpu_ns"].append(cpu)
            rows.append(row)
            print(json.dumps(row), file=out, flush=True)
            if (i + 1) % 20 == 0:
                print(i + 1, case.path.stem, flush=True)
        if any(metadata[k] != v for k, v in hashes().items()):
            raise RuntimeError("code or executable changed during measurements")
    summarize(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path)
    parser.add_argument("--short", action="store_true", help="use one model of each family")
    parser.add_argument("--check-only", action="store_true", help="validate all traces without timing")
    parser.add_argument("--batches", type=int, default=32)
    parser.add_argument("--trials", type=int, default=6)
    args = parser.parse_args()
    if args.check_only == bool(args.output):
        parser.error("provide either a new output file or --check-only")
    if not (1 <= args.batches <= 4096 and 1 <= args.trials <= 100):
        parser.error("expected 1–4096 batches and 1–100 trials")
    with tempfile.TemporaryDirectory() as work:
        measure(args, Path(work))
