"""Cross-check every LP pair against the original MPS in Python and Rust."""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from bit_cost import encoding
from grid_certificate import forced, require
from run_fraction_replay import inputs


def run(stream, reverse):
    pairs = {}
    for p in map(json.loads, stream):
        forced(p)
        require(p["name"] not in pairs, "duplicate")
        pairs[p["name"]] = p
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        paths = []
        for suite in ("development", "stress", "holdout"):
            for path in inputs(suite, root):
                if path.stem not in pairs:
                    continue
                paths.append(path)
                p = pairs.pop(path.stem)
                x, d = p["x"], p["dx"]
                parts, _ = encoding(x, d, True)
                require(
                    all(n * d == b * v for (n, b), v in zip(parts, x, strict=True)),
                    "conversion",
                )
                if max(d.bit_length(), *(v.bit_length() for v in x)) > 127:
                    d, x = 0, [0] * len(x)
                fields = [d, p["dy"], *x, *p["y"], *(t for part in parts for t in part)]
                (root / (path.stem + ".pair")).write_text(" ".join(map(str, fields)))
        require(paths and not pairs, "missing model")
        env = os.environ.copy()
        env["JKOPT_PAIR_DIR"] = work
        env.pop("JKOPT_LOCAL_FIRST", None)
        if reverse:
            env["JKOPT_LOCAL_FIRST"] = "1"
        result = subprocess.run(
            [
                "target/release/examples/cert_repair",
                "--local",
                *sorted(paths, reverse=reverse),
            ],
            check=True,
            env=env,
            capture_output=True,
            text=True,
        )
        require(len(result.stdout.splitlines()) == len(paths) + 1, "skipped input")
        print(result.stdout, end="")


if __name__ == "__main__":
    run(sys.stdin, "--reverse" in sys.argv)
