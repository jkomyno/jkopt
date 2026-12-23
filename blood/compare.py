"""Measure fresh CLI processes on the same files. Run on macOS or Linux."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import signal
from statistics import median
import subprocess
import sys
import tempfile
import time


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def timeout(*_):
    raise TimeoutError("exceeded 10 seconds")


def measure(exe, case, directory):
    path = directory / "point.tsv"
    path.unlink(missing_ok=True)
    command = [exe, "solve", case.path, "--method", case.method,
               "--tolerance", "1e-6", "--iteration-limit", "1000000", "--solution", path]
    with tempfile.TemporaryFile() as output:
        start = time.perf_counter_ns()
        with subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT) as proc:
            signal.alarm(10)
            try:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
            except TimeoutError:
                proc.kill()
                raise
            finally:
                signal.alarm(0)
            wall = time.perf_counter_ns() - start
        output.seek(0)
        report = output.read().decode()
    fields = dict(line.split(None, 1) for line in report.splitlines() if len(line.split()) >= 2)
    if proc.returncode or fields.get("status") != "Optimal":
        raise ValueError(f"exit {proc.returncode} {report[:400]}")
    if case.method != "milp" and "f64 on cpu" not in fields["iterations"]:
        raise ValueError(f"unconfirmed CPU or precision in {fields['iterations']}")
    objective = float(fields["objective"])
    point = {}
    for line in path.read_text().splitlines():
        name, value = line.split("\t")
        if name in point or not math.isfinite(float(value)):
            raise ValueError(line)
        point[name] = float(value)
    if not point or not math.isfinite(objective):
        raise ValueError("invalid answer")
    case.validate(point, objective)
    return dict(cpu_us=round(1e6 * (usage.ru_utime + usage.ru_stime)), wall_us=wall / 1000,
                rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
                solve_us=1e6 * float(fields["time"].split()[0]),
                iterations=int(fields["iterations"].split()[0]), objective=objective)


def summarize(rows):
    valid = [r for r in rows if not r["errors"]]
    print(f"{len(valid)}/{len(rows)} matched cases")
    for key in ("cpu_us", "wall_us", "rss_bytes"):
        def values(row, side):
            return [sample[key] for sample in row[side]]
        pairs = [(values(r, "rust"), values(r, "blood")) for r in valid]
        if not pairs or min(min(a + b) for a, b in pairs) <= 0:
            print(key, "missing or below clock resolution")
            continue
        ratios = [median(a) / median(b) for a, b in pairs]
        rounds = [median(a[i] / b[i] for a, b in pairs) for i in range(len(pairs[0][0]))]
        print(key, "median of case medians", *(median(map(median, side)) for side in zip(*pairs)),
              "Rust/Blood", round(median(ratios), 4), "round range", min(rounds), max(rounds),
              ">=2x", sum(r >= 2 for r in ratios), "Blood lower in all trials",
              sum(max(b) < min(a) for a, b in pairs))
    return len(valid) == len(rows)


def main():
    import cases
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("blood", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--limit", type=int, default=200, choices=range(1, 201), metavar="N")
    args = parser.parse_args()
    signal.signal(signal.SIGALRM, timeout)
    binaries = {"rust": args.rust.resolve(), "blood": args.blood.resolve()}
    metadata = dict(platform=platform.platform(), load=os.getloadavg(), cores=os.cpu_count(),
                    binaries={k: [digest(p), p.stat().st_size] for k, p in binaries.items()},
                    generator=digest(Path(cases.__file__)), driver=digest(Path(__file__)))
    libraries = [p for pattern in ("jkopt-*.dylib", "libwgpu_native.*", "jkopt-*.so")
                 for p in binaries["blood"].parent.glob(pattern)]
    metadata["optional_libraries"] = {p.name: [digest(p), p.stat().st_size] for p in libraries}
    if binaries["rust"].samefile(binaries["blood"]):
        parser.error("provide separate executables")
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        suite = list(cases.generate(directory))
        bodies = {c.path.read_bytes().split(b"\n", 1)[1] for c in suite}
        if len(suite) != 200 or len(bodies) != 200:
            raise ValueError("expected 200 unique inputs")
        metadata["inputs"] = [digest(c.path) for c in suite]
        if args.results.exists():
            lines = args.results.read_text().splitlines()
            old = json.loads(lines[0])
            if any(old[k] != v for k, v in metadata.items() if k != "load"):
                parser.error("results belong to a different build, host or suite")
            rows = [json.loads(line) for line in lines[1:]]
            if [r["name"] for r in rows] != [c.path.stem for c in suite[:len(rows)]]:
                parser.error("results do not match suite order")
        else:
            args.results.write_text(json.dumps(metadata) + "\n")
        with args.results.open("a") as out:
            for index, case in enumerate(suite[:args.limit]):
                if index < len(rows):
                    continue
                row = dict(name=case.path.stem, family=case.family, method=case.method,
                           rust=[], blood=[], errors=[])
                for trial in range(5):
                    order = list(binaries)
                    if (index + trial) % 2:
                        order.reverse()
                    for side in order:
                        try:
                            row[side].append(measure(binaries[side], case, directory))
                        except (TimeoutError, ValueError, AssertionError, OSError, KeyError) as e:
                            row["errors"].append(f"{side}: {e!r}")
                    if row["errors"]:
                        break
                    a, b = [row[k][-1]["objective"] for k in binaries]
                    if not math.isclose(a, b, rel_tol=1e-5, abs_tol=1e-5):
                        row["errors"].append(f"objectives differ: {a} vs {b}")
                        break
                print(json.dumps(row), file=out, flush=True)
                rows.append(row)
                if row["errors"] or len(rows) % 20 == 0:
                    print(len(rows), row["name"], row["errors"], flush=True)
    if any(digest(path) != metadata["binaries"][k][0] for k, path in binaries.items()):
        raise RuntimeError("binary changed during measurement")
    return 0 if summarize(rows[:args.limit]) else 1


if __name__ == "__main__":
    sys.exit(main())
