"""Alternate two release CLIs on pinned Netlib inputs, checking every result."""

import argparse
import hashlib
import json
import statistics
import subprocess
from pathlib import Path


def compare(before, after, model, threads, precision):
    path = Path(".cache/benchmarks/netlib") / f"{model}.mps"
    options = [
        "solve",
        str(path),
        "--threads",
        str(threads),
        "--precision",
        precision,
        "--iteration-limit",
        "512",
        "--tolerance",
        "1e-10",
        "--check-every",
        "64",
    ]
    samples = [[], []]
    reference = None
    for trial in range(11):
        for index in (0, 1) if trial % 2 else (1, 0):
            run = subprocess.run(
                [(before, after)[index], *options],
                check=False,
                text=True,
                capture_output=True,
            )
            if run.returncode != 1 or "IterationLimit" not in run.stdout:
                raise RuntimeError(run)
            *result, timing = run.stdout.replace(
                "dual bound", "dual estimate"
            ).splitlines()
            if reference is None:
                reference = result
            if result != reference:
                raise ValueError((reference, result))
            if trial:
                samples[index].append(float(timing.split()[1]) * 1000)

    return {
        "model": model,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "threads": threads,
        "precision": precision,
        "result": reference,
        "before_ms": samples[0],
        "after_ms": samples[1],
        "median_ms": list(map(statistics.median, samples)),
        "p95_ms": list(map(max, samples)),  # nearest rank with ten samples
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before")
    parser.add_argument("after")
    args = parser.parse_args()
    for model in ["adlittle", "25fv47", "dfl001"]:
        for threads in [1, 2, 4]:
            for precision in ["f64", "f32"]:
                row = compare(args.before, args.after, model, threads, precision)
                print(json.dumps(row), flush=True)
