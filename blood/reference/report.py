"""Audit the archived run and print median paired Rust/Blood ratios."""

import json
from pathlib import Path
from statistics import median

from replay import ROOT, HERE, digest


def read(name):
    file = ROOT / f"benchmarks/results/blood-reference-{name}-0.1.3-m5-pro.jsonl"
    with file.open() as stream:
        header = json.loads(next(stream))
        rows = list(map(json.loads, stream))
    if len(rows) != 200 or len({r["name"] for r in rows}) != 200:
        raise ValueError(f"{name} incomplete")
    for path, sha in header.get("source", {}).items():
        if digest(ROOT / path) != sha:
            raise ValueError(f"{name} source changed since measurement: {path}")
    return header, rows, digest(file)


def check():
    engine, batches, _ = read("engine")
    longer, extended, _ = read("engine-long")
    solver, sessions, _ = read("solver")
    replay, original, sha = read("replay")
    with (ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl").open() as f:
        inputs = json.loads(next(f))["inputs"]
    if (engine["inputs"] != inputs or len(set(inputs)) != 200 or engine["jkopt"] != replay["commit"]
            or solver["replay"] != sha or solver["binaries"] != replay["binaries"]
            or solver["driver"] != digest(HERE / "time_solves.py")):
        raise ValueError("unmatched metadata")
    if (engine["batches"] != 32 or longer["batches"] != 256 or
            any(engine[k] != longer[k] for k in ("binaries", "source", "inputs", "batch_steps")) or
            [r["input"] for r in extended] != inputs):
        raise ValueError("unmatched engine runs")
    for group in (batches, extended):
        for key in ("engine_ns", "process_cpu_ns"):
            ratios = [median(r["rust"][key]) / median(r["blood"][key]) for r in group]
            print(key, median(ratios), "above 1", sum(x > 1 for x in ratios))
    leak_file = ROOT / "benchmarks/results/blood-reference-leaks-0.1.3-m5-pro.jsonl"
    with leak_file.open() as stream:
        leaks, *checks = map(json.loads, stream)
    last = {r["family"]: r["sha256"] for r in original}
    if (leaks["binaries"] != solver["binaries"] or leaks["replay"] != sha or
            leaks["driver"] != digest(HERE / "check_memory.py") or leaks["solves"] != 100 or
            {(r["sha256"], r["runner"]) for r in checks} !=
            {(h, lang) for h in last.values() for lang in ("rust", "blood")} or
            len(checks) != 24 or any(r["leaks"] or r["bytes"] for r in checks)):
        raise ValueError("incomplete or failed leak checks")
    native, clients, _ = read("clients")
    browser, chrome, _ = read("browser")
    if (browser["wasm"] != native["artifacts"]["reference.wasm"]
            or native["replay"] != sha or browser["replay"] != sha
            or browser["driver"] != digest(HERE / "check_browser.py")):
        raise ValueError("unmatched binding runs")
    for a, b, c in zip(original, clients, chrome, strict=True):
        if (b["sha256"] != a["sha256"] or c["sha256"] != a["sha256"]
                or any(b[k] != a["answer"] for k in ("c", "python", "wasm", "rust"))
                or c["browser"] != a["answer"] or c["rust"] != a["answer"]):
            raise ValueError(f"unmatched client record on {a['name']}")
    diffs = [b["js_math_max_abs"] for b in clients if b["js_math"] != b["rust"]]
    print("Node Math discrepancies", len(diffs), "maxima", list(map(max, zip(*diffs))))
    for name in ("replay", "holdout", "continuous"):
        meta, rows, _ = read(name)
        hashes = [x["sha256"] for x in rows]
        if (meta["driver"] != digest(HERE / "replay.py") or meta["binaries"] != solver["binaries"]
                or meta["hooks"] != replay["hooks"] or meta["continuous"] != (name == "continuous")
                or meta["holdout"] != (name == "holdout")):
            raise ValueError(f"unmatched metadata for {name}")
        if name == "holdout":
            if len(set(hashes) - set(inputs)) != 200:
                raise ValueError("holdout overlaps benchmark")
        elif hashes != inputs:
            raise ValueError(f"{name} inputs changed")
        for r in rows:
            if (r["rust"] != r["blood"] or r["mismatches"] or not r["final_match"]
                    or (r["method"] == "milp" and (r["progress_rust"] != r["progress_blood"]
                        or r["progress_checks"] != r["checkpoints"]))):
                raise ValueError(f"{name} mismatch on {r['name']}")
        print(name, *(f"{k}={sum(x.get(k, 0) for x in rows)}"
                      for k in ("checkpoints", "progress_checks", "observed")))
    for a, b, c in zip(original, batches, sessions, strict=True):
        if (a["sha256"] != b["input"] or b["input"] != c["sha256"] or c["answer"] != a["answer"]
                or a["family"] != c["family"] or a["family"] != b["family"]):
            raise ValueError(f"mismatched inputs or solution on {a['name']}")
        for sample in (b, c):
            if sorted(sample["first"]) != ["blood"] * 3 + ["rust"] * 3:
                raise ValueError("unbalanced measurements")
        for lang in ("rust", "blood"):
            if (len(c[lang]) != 6 or len(b[lang]["engine_ns"]) != 6 or
                    any(len(v["session_ns"]) != 6 for v in c[lang])):
                raise ValueError("incomplete measurements")
    return batches, sessions


def metrics(batch, session, lang):
    trials = session[lang]
    return (median(batch[lang]["engine_ns"]),
            median(median(v["session_ns"][1:]) for v in trials),
            median(v["process_cpu_ns"] for v in trials),
            median(v["rss_bytes"] for v in trials))


if __name__ == "__main__":
    batches, sessions = check()
    print("family | models | engine | session | process CPU | peak RSS")
    for family in ["all", *dict.fromkeys(r["family"] for r in sessions)]:
        group = [(x, y) for x, y in zip(batches, sessions)
                 if family == "all" or y["family"] == family]
        ratios = [[a / b for a, b in zip(metrics(x, y, "rust"), metrics(x, y, "blood"))]
                  for x, y in group]
        print(family, len(group), *(f"{median(col):.3f}" for col in zip(*ratios)), sep=" | ")
        if family == "all":
            for col in zip(*ratios):
                print("median", median(col), "above 1", sum(x > 1 for x in col),
                      "at least 2", sum(x >= 2 for x in col))
            for lang in ("rust", "blood"):
                print(lang, "medians (ns or bytes)",
                      *map(median, zip(*(metrics(x, y, lang) for x, y in group))))
