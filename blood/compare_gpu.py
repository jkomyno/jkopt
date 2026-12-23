"""Pair fresh Rust wgpu and Blood wgpu or Metal processes on deterministic LPs.

Both measurements include device startup. CLI wall time also includes MPS parsing
and TSV output. Neither measurement isolates time executing GPU commands.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import re
import subprocess
import tempfile
import time
from pathlib import Path
from statistics import median

WIDTH = 32
RHS = 1 + (WIDTH - 1) / 64
TOL = 1e-6
OPTIONS = [
    "--method",
    "pdhg",
    "--precision",
    "f32",
    "--tolerance",
    str(TOL),
    "--check-every",
    "32",
    "--iteration-limit",
    "5000",
]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def generate(path, n):
    # A has a unit diagonal and 31 cyclic neighbours at 1/64 each.
    # Every row and column sums to RHS. Summing Ax <= RHS gives sum x <= n.
    # Strict diagonal dominance makes x=1 the unique attaining point.
    with path.open("w") as out:
        out.write(f"NAME ring{n}\nROWS\n N cost\n")
        for i in range(n):
            out.write(f" L r{i}\n")
        out.write("COLUMNS\n")
        for j in range(n):
            out.write(f" x{j} cost {-RHS} r{j} 1\n")
            for k in range(1, WIDTH):
                out.write(f" x{j} r{(j - k) % n} 0.015625\n")
        out.write("RHS\n")
        for i in range(n):
            out.write(f" rhs r{i} {RHS}\n")
        out.write("BOUNDS\n")
        for j in range(n):
            out.write(f" UP bounds x{j} 3\n")
        out.write("ENDATA\n")


def validate(path, n, objective):
    values = {}
    for line in path.read_text().splitlines():
        key, value = line.split("\t")
        if key in values or not math.isfinite(float(value)):
            raise ValueError(f"invalid solution row {line}")
        values[key] = float(value)
    if len(values) != n:
        raise ValueError("unexpected number of solution entries")
    x = [values[f"x{i}"] for i in range(n)]
    error = max(abs(v - 1) for v in x)
    actual = -RHS * math.fsum(x)
    if (
        error > 1e-4
        or not math.isclose(actual, objective, rel_tol=1e-9)
        or not math.isclose(actual, -RHS * n, rel_tol=5 * TOL)
    ):
        raise ValueError(
            f"point error {error}, objective {objective}, expected {-RHS * n}"
        )
    return error


def measure(binary, device, model, n):
    point = model.with_suffix(".tsv")
    point.unlink(missing_ok=True)
    command = [
        binary,
        "solve",
        model,
        *OPTIONS,
        "--device",
        device,
        "--solution",
        point,
    ]
    started = time.perf_counter_ns()
    run = subprocess.run(
        command, check=False, capture_output=True, text=True, timeout=60
    )
    wall_ns = time.perf_counter_ns() - started
    fields = dict(
        line.split(None, 1)
        for line in run.stdout.splitlines()
        if len(line.split()) >= 2
    )
    if run.returncode or fields.get("status") != "Optimal":
        raise RuntimeError(f"{device} exit {run.returncode} {run.stdout} {run.stderr}")
    if f"f32 on {device}" not in fields["iterations"]:
        raise RuntimeError(f"unconfirmed device in {fields['iterations']}")
    residuals = [
        float(v)
        for v in re.findall(r"(?:primal|dual|gap) ([^, ]+)", fields["residuals"])
    ]
    if len(residuals) != 3 or not all(0 <= v <= TOL for v in residuals):
        raise ValueError(f"invalid residuals {residuals}")
    objective = float(fields["objective"])
    error = validate(point, n, objective)
    return {
        "device": device,
        "wall_ns": wall_ns,
        "solve_s": float(fields["time"].split()[0]),
        "iterations": int(fields["iterations"].split()[0]),
        "objective": objective,
        "residuals": residuals,
        "max_x_error": error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("blood", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--blood-device", default="wgpu", choices=["wgpu", "metal"])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument(
        "--sizes", type=int, nargs="+", default=[257, 1027, 4099, 16387]
    )
    args = parser.parse_args()
    if args.rounds < 1 or min(args.sizes) < WIDTH:
        parser.error("positive round count and at least 32 columns required")
    binaries = {"rust": args.rust.resolve(), "blood": args.blood.resolve()}
    devices = {"rust": "wgpu", "blood": args.blood_device}
    if binaries["rust"].samefile(binaries["blood"]):
        parser.error("two different binaries required")
    display = subprocess.check_output(
        ["system_profiler", "SPDisplaysDataType", "-json"], text=True
    )
    gpu = [d["sppci_model"] for d in json.loads(display)["SPDisplaysDataType"]]
    names = (["jkopt-metal.dylib"] if args.blood_device == "metal"
             else ["jkopt-wgpu.dylib", "libwgpu_native.dylib"])
    libraries = [binaries["blood"].with_name(name) for name in names]
    metadata = {
        "libraries": {p.name: [digest(p), p.stat().st_size] for p in libraries},
        "devices": devices,
        "bytes": {k: v.stat().st_size for k, v in binaries.items()},
        "platform": platform.platform(),
        "gpu": gpu,
        "options": OPTIONS,
        "load": os.getloadavg(),
        "driver": digest(Path(__file__)),
        "binaries": {k: digest(v) for k, v in binaries.items()},
    }
    with tempfile.TemporaryDirectory() as work, args.results.open("x") as out:
        for index, n in enumerate(args.sizes):
            model = Path(work) / f"ring{n}.mps"
            generate(model, n)
            row = {
                "n": n,
                "nnz": WIDTH * n,
                "model": digest(model),
                "metadata": metadata,
                "rust": [],
                "blood": [],
                "order": [],
                "errors": [],
            }
            for trial in range(args.rounds):
                order = list(binaries)
                if (trial + index) % 2:
                    order.reverse()
                row["order"].append(order)
                for side in order:
                    try:
                        sample = measure(binaries[side], devices[side], model, n)
                        row[side].append(dict(trial=trial, **sample))
                    except (
                        ValueError,
                        KeyError,
                        OSError,
                        RuntimeError,
                        subprocess.TimeoutExpired,
                    ) as exc:
                        row["errors"].append(
                            {"trial": trial, "side": side, "error": str(exc)}
                        )
                if row["errors"]:
                    break
            print(json.dumps(row, allow_nan=False), file=out, flush=True)
            if row["errors"]:
                raise RuntimeError(row["errors"])
            for metric in ("wall_ns", "solve_s"):
                a, b = [median(t[metric] for t in row[d]) for d in binaries]
                print(
                    f"{n} {metric} Rust={a:g} Blood={b:g} Rust/Blood={a / b:.3f}",
                    flush=True,
                )
    if any(digest(p) != metadata["libraries"][p.name][0] for p in libraries):
        raise RuntimeError("driver changed during measurement")
    if any(digest(path) != metadata["binaries"][k] for k, path in binaries.items()):
        raise RuntimeError("binary changed during measurement")


if __name__ == "__main__":
    main()
