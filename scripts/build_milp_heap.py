"""Build a single-threaded solver measurement tool against a checkout.

Place the counting allocator only in a temporary Cargo project. Use the same
locked solver dependencies as the checkout. Pass the binary [--iterations N] NODES
for MILP or --simplex for LP, followed by one or more MPS paths.
With --timing, build without the counter and pass the binary NODES ROUNDS
and MPS paths to measure repeated batches of MILP solves after parsing.
"""

import argparse
import json
import shutil
import subprocess
import tempfile
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COUNTER = (
    "allocation-counter",
    "0.8.1",
    "beb9e990c0a33699f1984d85a6abead615ccc72dd8130bf3e15dcabe2ca149c9",
)


def locked(path):
    packages = tomllib.loads(path.read_text())["package"]
    return {
        (p["name"], p["version"], p.get("checksum")) for p in packages if "source" in p
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timing", action="store_true", help="time pre-parsed MILP batches")
    parser.add_argument("checkout", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = args.checkout.resolve(strict=True)
    if args.output.exists():
        parser.error(f"output already exists at {args.output}")
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent.resolve()) as tmp:
        work = Path(tmp)
        manifest = work / "Cargo.toml"
        name = "jkopt-batch" if args.timing else "jkopt-heap"
        counter = "" if args.timing else f'allocation-counter = "={COUNTER[1]}"\n'
        manifest.write_text(
            f'[package]\nname = "{name}"\nversion = "0.0.0"\nedition = "2024"\n'
            "publish = false\n\n[workspace]\n\n[dependencies]\n"
            f"{counter}"
            f'jkopt = {{ path = {json.dumps(str(source), ensure_ascii=False)}, features = ["direct"] }}\n'
        )
        (work / "src").mkdir()
        harness = (
            ROOT / "benchmarks/harnesses/milp_batch.rs"
            if args.timing
            else ROOT / "benchmarks/harnesses/milp_heap.rs"
        )
        shutil.copyfile(harness, work / "src/main.rs")
        lock = work / "Cargo.lock"
        shutil.copyfile(source / "Cargo.lock", lock)
        allowed = locked(lock)
        if not args.timing:
            allowed.add(COUNTER)
        cargo = ["mise", "exec", "--", "cargo"]
        flags = ["--manifest-path", str(manifest)]
        subprocess.run(
            [*cargo, "metadata", *flags, "--format-version", "1"],
            stdout=subprocess.DEVNULL,
            check=True,
            cwd=ROOT,
        )
        selected = locked(lock)
        if not selected <= allowed:
            raise ValueError(f"unmatched solver dependencies: {selected - allowed}")
        if (COUNTER in selected) != (not args.timing):
            raise ValueError("unexpected allocation counter selection")
        build = subprocess.check_output(
            [
                *cargo,
                "build",
                *flags,
                "--locked",
                "--release",
                "--message-format=json-render-diagnostics",
            ],
            cwd=ROOT,
            text=True,
        )
        for line in build.splitlines():
            item = json.loads(line)
            if item.get("executable") and item["target"]["name"] == name:
                with (
                    Path(item["executable"]).open("rb") as src,
                    args.output.open("xb") as dst,
                ):
                    shutil.copyfileobj(src, dst)
                args.output.chmod(0o755)
                return
        raise RuntimeError(f"Cargo produced no {name} executable")


if __name__ == "__main__":
    main()
