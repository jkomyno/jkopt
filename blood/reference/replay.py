"""Compare the release library and Blood on the original 200 hashed inputs.

No tolerances apply to differential checks. Even signed zero is significant.
"""

import argparse
from collections import Counter
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import platform
from random import Random
import struct
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / ".cache/blood-port/matched"
sys.path.insert(0, str(HERE.parent))
from cases import generate, _lp, _milp, _qp
from compare import digest

FIELDS = ("status and counters", "objectives and residuals", "x", "y", "basis")
LIMITS = (0, 1, 2, 3, 7, 8, 9, 10, 17, 18, 24, 25, 32, 42, 63, 64, 65, 100, 127, 255, 512, 1000)
FINAL = 1_000_000


def f64(bits):
    return struct.unpack("<d", int(bits).to_bytes(8, "little"))[0]


def run(exe, path, method, limits):
    data = subprocess.check_output(
        [exe, path, method, "1", *map(str, limits)], timeout=90
    )
    if method == "input":
        return data
    lines = data.splitlines()
    if len(lines) != 6 * len(limits):
        raise ValueError(f"{exe} produced {len(lines)} lines on {path}")
    return [lines[i + 1:i + 6] for i in range(0, len(lines), 6)]


def compare(left, right):
    for field, a, b in zip(FIELDS, left, right, strict=True):
        if a != b:
            for i, (x, y) in enumerate(zip_longest(a.split(), b.split())):
                if x != y:
                    return dict(field=field, index=i, rust=x and x.decode(), blood=y and y.decode())
            raise ValueError(f"unmatched formatting in {field}")
    return None


def state_digest(states):
    return hashlib.sha256(b"\n".join(line for state in states for line in state)).hexdigest()


def compare_steps(case, blood, final, steps):
    """Compare every observed x in original units, independent of check frequency."""
    width = 8 * (1 + len(case.cost))
    with tempfile.TemporaryFile() as a, tempfile.TemporaryFile() as b:
        subprocess.run([OUT / "trace", case.path, str(final)], stdout=a, check=True, timeout=60)
        subprocess.run([blood, case.path, "trace", "1", str(final)], stdout=b, check=True, timeout=60)
        a.seek(0)
        b.seek(0)
        trace = hashlib.sha256()
        observed = 0
        while True:
            left, right = a.read(64 * width), b.read(64 * width)
            if left != right:
                pos = next(i for i, (x, y) in enumerate(zip_longest(left, right)) if x != y)
                raise ValueError(f"{case.path.stem} hook step {observed + pos // width + 1}, "
                                 f"word {(pos % width) // 8} differs")
            if not left:
                break
            trace.update(left)
            if len(left) % width:
                raise ValueError("truncated trace")
            for offset in range(0, len(left), width):
                observed += 1
                if struct.unpack_from("<Q", left, offset)[0] != observed:
                    raise ValueError("missing step in trace")
        # A simplex polish can consume iterations without issuing a PDHG hook.
        if case.q and observed != steps:
            raise ValueError(f"expected {steps} QP steps, received {observed}")
        return dict(observed=observed, trace=trace.hexdigest())


def validate(case, result):
    if result[0].split()[0] != b"Optimal":
        raise ValueError(f"Rust did not solve {case.path}")
    point = {f"x{i}": f64(v) for i, v in enumerate(result[2].split())}
    case.validate(point, f64(result[1].split()[0]))


def replay(case, rust, blood, continuous):
    method = "pdhg" if continuous else case.method
    item = dict(name=case.path.stem, family=case.family, method=method, sha256=digest(case.path))
    model = run(rust, case.path, "input", [])
    if not model or model != run(blood, case.path, "input", []):
        raise ValueError(f"parsed problem differs on {case.path}")
    item["model"] = hashlib.sha256(model).hexdigest()
    final = FINAL if not continuous else LIMITS[-1]
    answer, = run(rust, case.path, method, [final])
    if not continuous:
        validate(case, answer)
    steps = int(answer[0].split()[1])
    if method == "pdhg":
        item.update(compare_steps(case, blood, final, steps))
    if method in ("simplex", "milp"):
        limits = [*range(steps + (2 if method == "milp" else 1)), final]
    else:
        limits = sorted({*LIMITS, max(0, steps - 1), steps, final})
    left = run(rust, case.path, method, limits)
    right = run(blood, case.path, method, limits)
    if left[-1] != answer:
        raise ValueError(f"Rust replay changed on {case.path}")
    item.update(answer=state_digest([answer]), checkpoints=len(limits), rust=state_digest(left), blood=state_digest(right),
                rust_final=left[-1][0].decode(), blood_final=right[-1][0].decode())
    differences = []
    for limit, a, b in zip(limits, left, right, strict=True):
        mismatch = compare(a, b)
        if mismatch:
            differences.append(dict(limit=limit, **mismatch))
    if method == "milp":
        # Request the optional Rust Control stats separately from timed solves.
        progress = run(rust, case.path, "progress", limits)
        other = run(blood, case.path, "progress", limits)
        item.update(progress_checks=len(limits), progress_rust=state_digest(progress),
                    progress_blood=state_digest(other))
        for limit, original, a, b in zip(limits, left, progress, other, strict=True):
            if original[:3] != a[:3]:
                raise ValueError(f"Control changed solution on {case.path}, limit {limit}")
            mismatch = compare(a, b)
            if mismatch:
                mismatch["field"] = {"y": "root bounds", "basis": "LP and MIR counts"}.get(
                    mismatch["field"], mismatch["field"])
                differences.append(dict(limit=limit, **mismatch))
    item["mismatches"] = len(differences)
    if differences:
        item["first"] = differences[0]
    item["final_match"] = left[-1] == right[-1]
    return item


def holdout(cases):
    """Use a second fixed seed for each size without changing the original suite."""
    builders = {"simplex": _lp, "milp": _milp, "pdhg": _qp}
    for model in cases:
        k = int(model.path.stem.rsplit("-", 1)[1])
        rng = Random("holdout/" + model.path.stem)
        case = builders[model.method](model.path, model.family, k, rng)
        case.write()
        yield case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--continuous", action="store_true",
                        help="Additional PDHG check through 1,000 steps, relaxing integer columns")
    parser.add_argument("--holdout", action="store_true", help="Repeat the suite with fresh seeds")
    opts = parser.parse_args()
    binaries = {name: OUT / name for name in ("rust", "blood")}
    sources = [*sorted(HERE.glob("*.blood")), HERE / "runner.rs", HERE / "trace.rs",
               HERE / "build.sh", HERE.parent / "mps.blood", HERE.parent / "model.blood",
               HERE.parent / "cases.py", ROOT / "scripts/generated_lps.py"]
    metadata = dict(platform=platform.platform(), reference="v0.1.3", tolerance=1e-6,
                    source={str(f.relative_to(ROOT)): digest(f) for f in sources},
                    commit=subprocess.check_output(["git", "rev-parse", "v0.1.3^{commit}"], text=True).strip(),
                    binaries={k: digest(v) for k, v in binaries.items()},
                    driver=digest(Path(__file__)), hooks=digest(OUT / "trace"),
                    continuous=opts.continuous, holdout=opts.holdout,
                    limits=LIMITS, final=LIMITS[-1] if opts.continuous else FINAL)
    src = ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl"
    with src.open() as stream:
        hashes = json.loads(next(stream))["inputs"]
    name = "continuous" if opts.continuous else "replay"
    path = opts.out or OUT / (name + ("-holdout" if opts.holdout else "") + ".jsonl")
    passed, total = Counter(), Counter()
    with tempfile.TemporaryDirectory() as tmp, path.open("w") as out:
        cases = list(generate(Path(tmp)))
        if len(set(hashes)) != 200 or hashes != [digest(c.path) for c in cases]:
            raise ValueError("the 200 inputs have changed")
        if opts.holdout:
            cases = list(holdout(cases))
            fresh = {digest(c.path) for c in cases}
            if len(fresh - set(hashes)) != 200:
                raise ValueError("holdout must contain 200 distinct new inputs")
        print(json.dumps(metadata), file=out)
        for case in cases:
            item = replay(case, **binaries, continuous=opts.continuous)
            print(json.dumps(item), file=out, flush=True)
            total[case.family] += 1
            if item["mismatches"]:
                print(case.path.name, item["first"], flush=True)
            else:
                passed[case.family] += 1
            if total[case.family] == sum(c.family == case.family for c in cases):
                print(case.family, passed[case.family], "/", total[case.family], flush=True)
    if metadata["binaries"] != {k: digest(v) for k, v in binaries.items()}:
        raise ValueError("binary changed during replay")
    print(f"{passed.total()} of {total.total()} models matched at every checkpoint")
    return int(passed != total)


if __name__ == "__main__":
    sys.exit(main())
