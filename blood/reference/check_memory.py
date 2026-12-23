"""Check 100 fresh solves per process under macOS leaks for all 12 families."""

import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from replay import FINAL, OUT, digest, generate
from time_solves import gate, hashes

SOLVES = 100


def check(directory, output):
    cases = list(generate(directory))
    replay = OUT / "replay.jsonl"
    rows = gate(cases, replay)
    last = {c.family: (c, row) for c, row in zip(cases, rows, strict=True)}
    if len(last) != 12:
        raise ValueError("family set changed")
    with output.open("x") as stream:
        print(json.dumps(dict(binaries=hashes(), driver=digest(Path(__file__)),
                              solves=SOLVES, replay=digest(replay))), file=stream)
        for case, row in last.values():
            for name in ("rust", "blood"):
                cmd = ["leaks", "--atExit", "--", OUT / name, case.path, case.method,
                       str(SOLVES), str(FINAL)]
                result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        text=True, timeout=90)
                match = re.search(r"(\d+) leaks? for (\d+) total leaked bytes", result.stdout)
                if not match:
                    raise ValueError(result.stdout[-2000:])
                leaks, size = map(int, match.groups())
                print(json.dumps(dict(name=case.path.stem, sha256=row["sha256"], runner=name,
                                      leaks=leaks, bytes=size)), file=stream, flush=True)
                print(case.path.stem, name, leaks, size, flush=True)
                if result.returncode or leaks or size:
                    raise ValueError(result.stdout[-2000:])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        check(Path(work), Path(sys.argv[1]))
