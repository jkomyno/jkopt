"""Build the single-threaded MILP and simplex allocation probe against a checkout.

Place the counting allocator only in a temporary Cargo project. Use the same
locked solver dependencies as the checkout. Pass the binary [--iterations N] NODES
for MILP or --simplex for LP, followed by one or more MPS paths.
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
        manifest.write_text(
            '[package]\nname = "jkopt-heap"\nversion = "0.0.0"\nedition = "2024"\n'
            "publish = false\n\n[workspace]\n\n[dependencies]\n"
            f'allocation-counter = "={COUNTER[1]}"\n'
            f'jkopt = {{ path = {json.dumps(str(source), ensure_ascii=False)}, features = ["direct"] }}\n'
        )
        (work / "src").mkdir()
        shutil.copyfile(
            ROOT / "benchmarks/harnesses/milp_heap.rs", work / "src/main.rs"
        )
        lock = work / "Cargo.lock"
        shutil.copyfile(source / "Cargo.lock", lock)
        allowed = locked(lock) | {COUNTER}
        cargo = ["mise", "exec", "--", "cargo"]
        flags = ["--manifest-path", str(manifest)]
        subprocess.run(
            [*cargo, "metadata", *flags, "--format-version", "1"],
            stdout=subprocess.DEVNULL,
            check=True,
            cwd=ROOT,
        )
        selected = locked(lock)
        if COUNTER not in selected or not selected <= allowed:
            raise ValueError(
                f"unmatched allocation probe dependencies: {selected - allowed}"
            )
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
            if item.get("executable") and item["target"]["name"] == "jkopt-heap":
                with (
                    Path(item["executable"]).open("rb") as src,
                    args.output.open("xb") as dst,
                ):
                    shutil.copyfileobj(src, dst)
                args.output.chmod(0o755)
                return
        raise RuntimeError("Cargo produced no allocation probe")


if __name__ == "__main__":
    main()
