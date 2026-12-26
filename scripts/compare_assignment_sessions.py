# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Choose a session backend from local calibration and test it on new square assignments."""

import argparse
import csv
import io
import math
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from statistics import median
from time import perf_counter

from assignment_updates import cases


def choose(history, size, levels, count, device="auto"):
    """Use a nearby measured size for this cost alphabet and batch length."""
    if device != "auto":
        return device
    sizes = {n for n, k, length, _ in history if k == levels and length == count}
    if not sizes or size < min(sizes) or size > max(sizes):
        return "cpu"
    nearest = min(sizes, key=lambda n: (abs(math.log(size / n)), n))
    cpu, metal = (history.get((nearest, levels, count, name), [])
                  for name in ("cpu", "metal"))
    if len(cpu) != len(metal) or len(metal) < 5 or any(t is None for t in metal):
        return "cpu"
    if any(t is None for t in cpu):
        return "metal"
    # Require a measurable saving and a majority of paired wins.
    wins = sum(m < c for c, m in zip(cpu, metal, strict=True))
    return "metal" if wins * 2 > len(cpu) and median(metal) < .9 * median(cpu) else "cpu"


def record(row, size, index, device):
    if (row["mode"] != "session" or int(row["round"]) != index
            or int(row["size"]) != size):
        raise ValueError(f"mismatched {device} session result")
    if row["checked"] != "true" or row["status"] != "Optimal":
        return None
    if device == "cpu":
        seconds = float(row["audited_microseconds"]) * 1e-6
        valid = (row["device"] == "cpu:1" and row["precision"] == "f64"
                 and float(row["violation"]) == 0
                 and 0 <= float(row["microseconds"]) <= float(row["audited_microseconds"]))
    else:
        seconds = float(row["total_s"])
        valid = -1e-10 <= float(row["gap"]) <= 1e-4
    if not valid or not 0 <= seconds <= 3 or float(row["objective_error"]) != 0:
        return None
    return seconds


def measure(binary, device, file, size, pairs):
    command = [binary, "--updates", "--size", str(size), "--pairs", str(pairs),
               "--cost-file", file, "--session-only"]
    if device == "cpu":
        command += ["--devices", "cpu", "--tolerance", "1e-4"]
    start = perf_counter()
    try:
        run = subprocess.run(command, capture_output=True, text=True, timeout=4 * pairs + 15)
    except subprocess.TimeoutExpired:
        return [None] * pairs, perf_counter() - start, "Killed"
    wall = perf_counter() - start
    rows = list(csv.DictReader(io.StringIO(run.stdout), delimiter="\t"))
    if len(rows) != pairs:
        print(f"{device} exited {run.returncode}, {len(rows)}/{pairs} results. "
              f"{run.stderr[-300:]}", file=sys.stderr)
        return [None] * pairs, wall, "Incomplete"
    times = [record(row, size, i, device) for i, row in enumerate(rows)]
    if run.returncode and not (device == "metal" and run.returncode == 1 and None in times):
        return [None] * pairs, wall, "Failed"
    return times, wall, "Checked" if None not in times else "Rejected"


def batches(args, path):
    history = defaultdict(list)
    process_history = defaultdict(list)
    batch_size = max(args.lengths)
    devices = ["cpu", "metal"] if args.device == "auto" else [args.device]
    for phase, sizes, seed in (("train", args.train, args.seed), ("test", args.test, args.seed + 1)):
        if phase == "train" and args.device != "auto":
            continue
        for size in sizes:
            for levels in args.levels:
                # The choice sees no test prices or objective. Each process
                # starts with a new session and returns all requested prefixes.
                routes = {length: choose(history, size, levels, length, args.device)
                          for length in args.lengths} if phase == "test" else {}
                # Only the entire batch has a measured process lifetime.
                process_route = (choose(process_history, size, levels, batch_size, args.device)
                                 if phase == "test" else "")
                for trial in range(1, args.rounds + 1):
                    number = seed + 2 * ((2 * size + int(levels == 32)) * args.rounds + trial)
                    with path.open("w") as stream:
                        for optimum, cost in cases(size, batch_size, number, levels):
                            print(levels, optimum, " ".join(map(str, cost.ravel().tolist())),
                                  file=stream)
                    order = devices if trial % 2 else devices[::-1]
                    for position, device in enumerate(order, 1):
                        times, wall, status = measure(getattr(args, device), device, path,
                                                      size, batch_size)
                        if phase == "train":
                            key = (size, levels, batch_size, device)
                            process_history[key].append(wall if status == "Checked" else None)
                        for count in args.lengths:
                            prefix = times[:count]
                            checked = count - prefix.count(None)
                            elapsed = sum(prefix) if checked == count else None
                            if phase == "train":
                                history[size, levels, count, device].append(elapsed)
                            yield dict(phase=phase, size=size, levels=levels, trial=trial,
                                       seed=number, position=position, device=device, count=count,
                                       checked=checked, seconds=elapsed, first_s=times[0],
                                       process_s=wall, process_status=status,
                                       choice=routes.get(count, ""),
                                       process_choice=process_route if count == batch_size else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=Path, help="release assignment benchmark")
    parser.add_argument("--metal", type=Path, help="optimized standalone Swift auction")
    parser.add_argument("--train", type=int, nargs="+", default=[64, 128, 256, 512, 708, 768])
    parser.add_argument("--test", type=int, nargs="+", default=[96, 192, 320, 480, 640, 736])
    parser.add_argument("--levels", type=int, nargs="+", choices=(32, 65536), default=[32, 65536])
    parser.add_argument("--lengths", type=int, nargs="+", default=[1, 4, 16])
    parser.add_argument("--seed", type=int, default=540124)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--device", choices=("auto", "cpu", "metal"), default="auto")
    args = parser.parse_args()
    for device in ["cpu", "metal"] if args.device == "auto" else [args.device]:
        path = getattr(args, device)
        if path is None or not path.is_file():
            parser.error(f"--{device} executable required")
        setattr(args, device, path.resolve())
    if (args.rounds < 1 or args.seed < 0 or min(args.lengths) < 1
            or any(not 2 <= n <= 768 for n in args.train + args.test)
            or any(len(set(v)) != len(v) for v in
                   (args.train + args.test if args.device == "auto" else args.test,
                    args.levels, args.lengths))):
        parser.error("need distinct train and test sizes in 2..768, positive counts and unique levels")
    with tempfile.TemporaryDirectory() as work:
        writer = None
        for row in batches(args, Path(work) / "costs"):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, row, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
