"""Time fresh solver sessions after exact replay of all 200 models."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
from statistics import median
import subprocess
import sys
import tempfile

from replay import FINAL, HERE, OUT, ROOT, compare, digest, generate, validate

TRIALS = 6
SOLVES = 6


def timeout(*_):
    raise TimeoutError("process exceeded 60 seconds")


def measure(exe, case):
    command = [exe, case.path, case.method, str(SOLVES), str(FINAL)]
    with tempfile.TemporaryFile() as output:
        with subprocess.Popen(command, stdout=output) as child:
            signal.alarm(60)
            try:
                _, status, usage = os.wait4(child.pid, 0)
                child.returncode = os.waitstatus_to_exitcode(status)
            except TimeoutError:
                child.kill()
                raise
            finally:
                signal.alarm(0)
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
        output.seek(0)
        lines = output.read().splitlines()
    ns = list(map(int, lines[:SOLVES]))
    if len(lines) != 5 + SOLVES or min(ns) <= 0:
        raise ValueError(f"{exe} malformed result for {case.path}")
    return dict(session_ns=ns, process_cpu_ns=round((usage.ru_utime + usage.ru_stime) * 1e9),
                rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)), lines[SOLVES:]


def hashes():
    return {name: digest(OUT / name) for name in ("rust", "blood")}


def gate(cases, replay):
    with replay.open() as stream:
        metadata = json.loads(next(stream))
        rows = list(map(json.loads, stream))
    if (any(digest(ROOT / p) != h for p, h in metadata["source"].items())
            or metadata["binaries"] != hashes() or metadata["continuous"] or metadata["holdout"] or
            metadata["driver"] != digest(HERE / "replay.py") or metadata["final"] != FINAL or
            metadata["hooks"] != digest(OUT / "trace")):
        raise ValueError("replay does not cover the current solver builds")
    with (ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl").open() as stream:
        inputs = json.loads(next(stream))["inputs"]
    if len(set(inputs)) != 200 or inputs != [digest(c.path) for c in cases]:
        raise ValueError("input set changed")
    for case, row in zip(cases, rows, strict=True):
        if (row["mismatches"] or row["sha256"] != digest(case.path) or not row["final_match"]
                or row["rust"] != row["blood"] or row["method"] != case.method):
            raise ValueError(f"unmatched replay on {case.path.stem}")
        if case.method == "milp" and (row["progress_rust"] != row["progress_blood"]
                                      or row["progress_checks"] != row["checkpoints"]):
            raise ValueError(f"unmatched MILP progress on {case.path.stem}")
    return rows


def benchmark(directory, replay, output):
    cases = list(generate(directory))
    rows = gate(cases, replay)
    metadata = dict(platform=platform.platform(), binaries=hashes(), replay=digest(replay),
                    driver=digest(Path(__file__)), trials=TRIALS, solves=SOLVES, warmup=1,
                    tolerance=1e-6, iteration_limit=FINAL)
    with output.open("x") as stream:
        print(json.dumps(metadata), file=stream, flush=True)
        for i, (case, expected) in enumerate(zip(cases, rows, strict=True)):
            record = dict(name=case.path.stem, family=case.family, method=case.method,
                          sha256=expected["sha256"], rust=[], blood=[], first=[])
            for trial in range(TRIALS):
                order = ["rust", "blood"]
                if (trial + i) % 2:
                    order.reverse()
                record["first"].append(order[0])
                results = {}
                for name in order:
                    sample, results[name] = measure(OUT / name, case)
                    record[name].append(sample)
                difference = compare(results["rust"], results["blood"])
                if difference:
                    raise ValueError((case.path.stem, trial, difference))
                validate(case, results["rust"])
                answer = hashlib.sha256(b"\n".join(results["rust"])).hexdigest()
                if answer != expected["answer"]:
                    raise ValueError(f"replay answer changed on {case.path.stem}")
                record["answer"] = answer
            print(json.dumps(record), file=stream, flush=True)
            if (i + 1) % 20 == 0:
                print(i + 1, case.path.stem, flush=True)
    if metadata["binaries"] != hashes() or metadata["replay"] != digest(replay):
        raise ValueError("replay or binary changed during measurement")


def summary(path):
    with path.open() as f:
        meta = json.loads(next(f))
        rows = list(map(json.loads, f))
    if len(rows) != 200 or len({r["sha256"] for r in rows}) != 200:
        raise ValueError("incomplete run")

    def get(row, name, key):
        data = row[name]
        if len(data) != meta["trials"]:
            raise ValueError("incomplete pair")
        if key == "session_ns":
            return median(median(v[key][meta["warmup"] :]) for v in data)
        return median(v[key] for v in data)

    for family in ["all", *dict.fromkeys(r["family"] for r in rows)]:
        group = [r for r in rows if family == "all" or r["family"] == family]
        print(family, len(group), end=" ")
        for key in ("session_ns", "process_cpu_ns", "rss_bytes"):
            ratio = [get(r, "rust", key) / get(r, "blood", key) for r in group]
            print(key, f"{median(ratio):.4f}", sum(v >= 2 for v in ratio), end=" ")
        print()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--replay", type=Path, default=OUT / "replay.jsonl")
    parser.add_argument("--summary", action="store_true")
    args = parser.parse_args()
    if not args.summary:
        signal.signal(signal.SIGALRM, timeout)
        with tempfile.TemporaryDirectory() as work:
            benchmark(Path(work), args.replay, args.output)
    summary(args.output)
