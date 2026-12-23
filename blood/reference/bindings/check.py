"""Compare all three bindings with the untouched Rust release."""

from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import FINAL, OUT, ROOT, compare, digest, f64, generate, run, state_digest, validate
from time_solves import gate

LIB = OUT / "bindings"
sys.path.insert(0, str(OUT))
from bindings._abi import jkopt_reference

METHODS = {"pdhg": 1, "simplex": 2, "milp": 5}


def test(directory):
    cases = list(generate(directory))
    rows = gate(cases, OUT / "replay.jsonl")
    exe = directory / "client"
    subprocess.run(["cc", "-Wall", "-Wextra", "-Werror", "-std=c11", "-I", LIB, HERE / "check.c",
                    "-L", LIB, "-lreference", "-Wl,-rpath," + str(LIB), "-o", exe], check=True)
    manifest = directory / "models.json"
    manifest.write_text(json.dumps([(str(c.path), METHODS[c.method]) for c in cases]))
    subprocess.run(["node", HERE / "check.mjs", LIB, manifest], check=True, timeout=180)
    results = OUT / "clients.jsonl"
    counts = Counter()
    files = [LIB / name for name in ("_abi.py", "_buffers.py", "abi.mjs", "reference.h",
                                     "reference.wasm", "reference.mjs")]
    files.append(LIB / ("libreference.dylib" if sys.platform == "darwin" else "libreference.so"))
    sources = [p for p in HERE.iterdir() if p.is_file() and p.suffix != ".md"]
    sources.append(ROOT / "blood/bindings/generator/main.blood")
    with results.open("w") as log:
        print(json.dumps(dict(artifacts={p.name: digest(p) for p in files},
                              node=subprocess.check_output(["node", "--version"], text=True).strip(),
                              source={str(p.relative_to(ROOT)): digest(p) for p in sorted(sources)},
                              replay=digest(OUT / "replay.jsonl"))), file=log)
        for c, expected in zip(cases, rows, strict=True):
            data = c.path.read_bytes()
            cfg = [METHODS[c.method], FINAL]
            output = bytearray()
            n = jkopt_reference(data, cfg, output)
            if n < 1:
                raise ValueError((c.path.name, n))
            output = bytearray(n)
            if jkopt_reference(data, cfg, output) != n:
                raise ValueError(c.path.name)
            native = subprocess.check_output([exe, c.path, str(cfg[0])], timeout=30)
            wasm = Path(str(c.path) + ".out").read_bytes()
            js = Path(str(c.path) + ".js").read_bytes()
            result = dict(name=c.path.stem, sha256=expected["sha256"], rust=expected["answer"])
            for name, value in (("c", native), ("python", bytes(output)), ("wasm", wasm), ("js_math", js)):
                answer = value.splitlines()
                result[name] = state_digest([answer])
                if result[name] == result["rust"]:
                    counts[name] += 1
                else:
                    reference, = run(OUT / "rust", c.path, c.method, [FINAL])
                    diff = compare(reference, answer)
                    result[name + "_first"] = diff
                    if name != "js_math" or answer[0] != reference[0] or reference[4] != answer[4]:
                        raise ValueError((c.path.name, name, diff))
                    result[name + "_max_abs"] = [
                        max((abs(f64(a) - f64(b)) for a, b in
                             zip(x.split(), y.split(), strict=True)), default=0.0)
                        for x, y in zip(reference[1:4], answer[1:4], strict=True)
                    ]
                    validate(c, answer)
            print(json.dumps(result), file=log, flush=True)
    print("Exact matches out of 200", dict(counts))
    if any(counts[name] != 200 for name in ("c", "python", "wasm")):
        raise ValueError("answer bit patterns differ")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        test(Path(work))
