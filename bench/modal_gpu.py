# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["modal==1.7.1"]
# ///
"""Run an explicitly requested CUDA sample in one bounded Modal container."""

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[1]
SUFFIX = {"assignment": ".mps", "netlib": ".mps.gz", "maros": ".qps", "cblib": ".cbf.gz", "infeasible": ".mps"}


def stage(directory, cells):
    # Only tracked build and adapter sources, plus the selected public datasets.
    files = subprocess.check_output([
        "git", "ls-files", "--", "Cargo.toml", "Cargo.lock", "src/*.rs", "embedded/Cargo.toml",
        "embedded/src/*.rs", "capi/Cargo.toml", "capi/src/*.rs", "benchmarks/harnesses/*.rs",
        "bench/solve.py", "scripts/*.py",
    ], cwd=ROOT, text=True).splitlines()
    for suite, name in {(c["suite"], c["instance"]["instance"]) for c in cells}:
        if Path(name).name != name or suite not in SUFFIX:
            raise ValueError("unexpected dataset")
        files.extend([f"benchmarks/{suite}.tsv", f".cache/benchmarks/{suite}/{name}{SUFFIX[suite]}"])
    for path in set(files):
        source = ROOT / path
        if source.is_symlink() or not source.resolve().is_relative_to(ROOT):
            raise ValueError(f"unexpected source: {path}")
        target = directory / path
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)


def run_cuda(cells):
    worker = ".cache/bench/bin/direct-cuda/trace"
    subprocess.run([worker, "--probe", "cuda"], check=True, timeout=30)
    gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                                  text=True).strip()
    cpu = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith("model name"))
    yield dict(cpu=cpu, gpu=gpu, cores=len(os.sched_getaffinity(0)),
               memory_gib=round(int(Path("/proc/meminfo").read_text().split()[1]) / 2**20),
               os=f"linux {platform.release()}", arch=platform.machine())
    for cell in cells:
        start = time.monotonic()
        result = subprocess.check_output([
            "uv", "run", "--offline", "--script", "bench/solve.py", "solve", "--solver", "jkopt",
            "--variant", "cuda-f64", "--option", "device=cuda", "--suite", cell["suite"],
            "--instance", cell["instance"]["instance"], "--limit", str(cell["limit_s"]),
            "--tolerance", str(cell["tolerance"]),
        ], text=True, timeout=120 + 2 * cell["limit_s"])
        yield dict(json.loads(result), trial=cell["trial"], position=cell["position"],
                   wall_ms=(time.monotonic() - start) * 1000)


def build_image(directory):
    return (modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu22.04", add_python="3.12")
            .apt_install("build-essential", "git", "curl", "pkg-config", "libssl-dev")
            .pip_install("uv==0.13.13")
            .run_commands("curl -fsSL https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain 1.100.0")
            .workdir("/jkopt")
            .add_local_dir(directory, "/jkopt", copy=True)
            .run_commands(
                "uv run --script bench/solve.py versions",
                "mkdir -p .cache/bench/bin/direct-cuda && "
                "/root/.cargo/bin/cargo bench --locked --bench trace --features direct,cuda --no-run && "
                "cp target/release/deps/trace-???????????????? .cache/bench/bin/direct-cuda/trace",
            ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modal", action="store_true", required=True)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    manifest = directory / "manifest.json"
    meta = json.loads(manifest.read_text())
    cells = json.load(sys.stdin)
    if not cells or any(c["spec"]["variant"] != "cuda-f64" for c in cells):
        parser.error("expected a CUDA-only plan")
    with tempfile.TemporaryDirectory() as tmp:
        stage(Path(tmp), cells)
        app = modal.App("jkopt-bench")
        remote = app.function(image=build_image(tmp), gpu="A100", timeout=1800,
                              serialized=True, include_source=False, max_containers=1)(run_cuda)
        with modal.enable_output(), app.run():
            results = remote.remote_gen(cells)
            meta["machine"] = next(results)
            manifest.write_text(json.dumps(meta, indent=2) + "\n")
            with (directory / "rows.jsonl").open("x") as rows:
                for i, row in enumerate(results, 1):
                    row.update(schema=meta["schema"], run=meta["run"], version=meta["solvers"]["jkopt"])
                    print(json.dumps(row), file=rows, flush=True)
                    print(f"[{i}/{len(cells)}] {row['instance']} {row['status']}", flush=True)


if __name__ == "__main__":
    main()
