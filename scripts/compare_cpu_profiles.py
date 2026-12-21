"""Rotate CLI profiles on fixed work budgets and record macOS peak RSS."""

import argparse
import csv
import gzip
from pathlib import Path
import re
import subprocess
import sys
import tempfile

DATA = Path(__file__).resolve().parents[1] / ".cache/benchmarks"
CASES = (
    ("netlib/fit2p.mps", "auto", 0),
    ("netlib/bnl1.mps", "hsd", 8000),
    ("netlib/ship12l.mps", "pdhg", 1500),
    ("assignment/assignment-708.mps", "auto", 0),
    ("maros/qpcboei2.qps", "pdhg", 150000),
    ("maros/qgrow22.qps", "pdhg", 6000),
    ("maros/aug3dqp.qps", "pdhg", 1500),
    ("miplib/timtab1.mps", "milp", 100),
    ("miplib/assign1-5-8.mps", "milp", 5),
)


def measure(binary, path, method, count):
    cmd = ["/usr/bin/time", "-l", binary, "solve", path, "--method", method,
           "--tolerance", "1e-6", "--time-limit", "4"]
    if count:
        cmd.extend(["--node-limit" if method == "milp" else "--iteration-limit", str(count)])
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=12)
    rss = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)
    if proc.returncode not in (0, 1) or not rss:
        raise ValueError((path, proc.returncode, proc.stderr))
    data = {t[0]: t[1] for line in proc.stdout.splitlines() if len(t := line.split()) > 1}
    residuals = re.search(r"primal (.*), dual (.*), gap (.*)", proc.stdout)
    return [data["status"], data["iterations"], data["time"], int(rss[1]),
            data.get("objective", "-"), *(residuals.groups() if residuals else ["-"] * 3)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs="+", help="label=path to a saved CLI binary")
    parser.add_argument("--rounds", type=int, default=5)
    args = parser.parse_args()
    if sys.platform != "darwin" or args.rounds < 1:
        parser.error("requires macOS time -l and at least one round")
    builds = {}
    for arg in args.binaries:
        label, _, path = arg.partition("=")
        if not label or label in builds or not Path(path).is_file():
            parser.error(f"expected a distinct label and existing binary, got {arg}")
        builds[label] = Path(path).resolve()
    labels = list(builds)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow("round profile model method status iterations seconds rss objective primal dual gap".split())
    with tempfile.TemporaryDirectory() as folder:
        for trial in range(args.rounds):
            for i, (name, method, count) in enumerate(CASES):
                path = DATA / name
                if not path.exists():
                    packed = path.with_suffix(path.suffix + ".gz")
                    path = Path(folder) / path.name
                    if not path.exists():
                        path.write_bytes(gzip.decompress(packed.read_bytes()))
                start = (trial + i) % len(labels)
                for label in labels[start:] + labels[:start]:
                    result = measure(builds[label], path, method, count)
                    writer.writerow([trial + 1, label, path.stem, method, *result])
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
