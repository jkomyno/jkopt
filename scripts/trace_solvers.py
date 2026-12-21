# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "scipy==1.18.1", "clarabel==0.11.1"]
# ///
"""Time fresh solves and separately sample the same native workers on Apple Silicon."""

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import os
import random
import subprocess
import tempfile
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
from time import perf_counter

import compare_cblib as cones
import compare_miplib as mip
import generated_lps
import highspy
import numpy as np
import trace_cases
import verify_maros
from compare_netlib import ROOT, measure, rational_primal, read_point

CACHE = ROOT / ".cache/benchmarks"
BIN = ROOT / ".cache/trace/bin"
SUITES = {
    "netlib": "lp",
    "generated": "lp",
    "infeasible": "lp",
    "convex": "qp",
    "maros": "qp",
    "lots": "milp",
    "allocations": "milp",
    "timing": "milp",
    "cblib": "socp",
    "stress": "",
    "unseen": "milp",
    "transfer": "milp",
    "difficult": "milp",
    "holdout": "milp",
    "miplib": "milp",
    "controls": "",
    "warm": "qp",
    "ipm": "lp",
}


def permutations(root, model="stocfor2", label="forest", count=10, *, start_seed=0):
    """Shuffle constraint rows and whole columns, fixing the objective in place."""
    case, source = next(
        pair for pair in cases("netlib", root) if pair[0]["name"] == model
    )
    original, _ = prepare(case, source, root, 128 << 20)
    lines = original.read_text().splitlines()
    start, end = lines.index("COLUMNS"), lines.index("RHS")
    positions = [i for i in range(lines.index("ROWS") + 1, start) if lines[i].split()[0] != "N"]
    rows = [lines[i] for i in positions]
    columns = [
        list(group)
        for _, group in itertools.groupby(
            lines[start + 1 : end], key=lambda v: v.split()[0]
        )
    ]
    path = root / f"{label}.mps"
    for seed in range(start_seed, start_seed + count):
        rng = random.Random(seed)
        rng.shuffle(rows)
        for i, row in zip(positions, rows, strict=True):
            lines[i] = row
        rng.shuffle(columns)
        entries = itertools.chain.from_iterable(columns)
        data = "\n".join(
            [*lines[:start + 1], *entries, *lines[end:], ""]
        ).encode()
        path.write_bytes(data)
        yield (
            dict(case, name=f"{label}-{seed}", sha256=hashlib.sha256(data).hexdigest()),
            path,
        )


def reordered(root, start_seed=0):
    for model in ("woodw", "greenbeb"):
        yield from permutations(root, model, model, 3, start_seed=start_seed)


GENERATED_SUITES = {
    "reordered": reordered,
    "reordered-extra": lambda root: reordered(root, start_seed=100),
    "budgets": trace_cases.budgets,
    "portfolios": trace_cases.portfolios,
    "coupled": trace_cases.coupled,
    "nested": trace_cases.nested,
}


def cases(suite, tmp):
    if suite in GENERATED_SUITES:
        yield from GENERATED_SUITES[suite](tmp)
        return
    if suite == "ipm":
        for case, path in cases("netlib", tmp):
            case["ipm"] = True
            yield case, path
        return
    if suite == "warm":
        previous = None
        for case, path in cases("convex", tmp):
            if case["name"].startswith("lipmwalk"):
                if previous:
                    yield {**case, "previous": previous}, path
                previous = case, path
        return
    directory = CACHE / suite
    if suite == "controls":
        yield from trace_cases.controls(tmp)
    elif suite == "generated":
        directory = tmp
        for variant in ("", "narrow", "mixed", "small_mixed", "chains", "cascade"):
            flags = {variant + "_only": True} if variant else {}
            path = generated_lps.generate(directory, 122041, 2, **flags)
            yield from records(path, directory, suite)
    else:
        folder = ROOT / (".cache" if suite in ("allocations", "timing") else "benchmarks")
        yield from records(folder / f"{suite}.tsv", directory, suite)


def records(path, directory, suite):
    with path.open() as f:
        for case in csv.DictReader((s for s in f if not s.startswith("#")), delimiter="\t"):
            if case["name"].lower().startswith("cryptanalysis"):
                continue
            kind = SUITES[suite] or case["kind"]
            suffix = {"qp": ".qps", "socp": ".cbf.gz"}.get(kind, ".mps")
            if suite == "netlib" or (kind == "milp" and suite not in ("lots", "stress")):
                suffix += ".gz"
            case["kind"] = kind
            case["status"] = case.get("mip_status", case.get("status", ""))
            case["objective"] = case.get("mip_optimum", case.get("objective", ""))
            yield case, directory / (case["name"] + suffix)


def prepare(case, source, tmp, cap):
    if "previous" in case:
        prev, old = case["previous"]
        data = old.read_bytes()
        if hashlib.sha256(data).hexdigest() != prev["sha256"]:
            raise ValueError("previous step digest mismatch")
        (tmp / "previous.mps").write_bytes(verify_maros.disambiguate_rhs(data))
    if case["kind"] == "socp":
        m = cones.model(source) if case.get("planted") else cones.load(case)
        data, transform = cones.jkopt_input(m)
        path = tmp / "cone.txt"
        path.write_text(data)
        return path, (m, transform)
    with source.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if digest != (case.get("mps_sha256") or case["sha256"]):
        raise ValueError(f"{source.name} digest mismatch")
    if source.suffix == ".gz":
        path = tmp / "input.mps"
        with gzip.open(source) as src, path.open("wb") as out:
            while chunk := src.read(1 << 20):
                if out.tell() + len(chunk) > cap:
                    raise ValueError("TooLarge")
                out.write(chunk)
    elif source.stat().st_size > cap:
        raise ValueError("TooLarge")
    elif case["kind"] == "qp":
        path = tmp / "input.mps"
        path.write_bytes(verify_maros.disambiguate_rhs(source.read_bytes()))
    else:
        path = source
    return path, None


def native(binary, case, path, tmp, limits, tol, window):
    point = tmp / f"{binary}.point"
    samples = tmp / f"{binary}.pc"
    env = os.environ.copy()
    if window:
        env.update(DYLD_INSERT_LIBRARIES=str(BIN / "sample.dylib"), JKOPT_SAMPLES=str(samples))
    kind = "lp-ipm" if case.get("ipm") and binary == "highs-run" else case["kind"]
    args = [BIN / binary, kind, path, str(limits.limit), str(tol), str(window), point]
    if "previous" in case:
        args.append(tmp / "previous.mps")
    large = path.stat().st_size > 128 << 20
    deadline = perf_counter() + (limits.wall or 10 + 3 * limits.limit + window)
    with subprocess.Popen(
        args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env
    ) as proc:
        while True:
            left = deadline - perf_counter()
            try:
                output, err = proc.communicate(timeout=min(left, 0.1) if large else left)
                break
            except subprocess.TimeoutExpired:
                if perf_counter() >= deadline:
                    proc.kill()
                    return {"status": "WallLimit"}
                # Large stress models can expand far beyond the input during setup.
                rss = subprocess.run(
                    ["ps", "-o", "rss=", "-p", str(proc.pid)],
                    capture_output=True,
                    check=False,
                    text=True,
                )
                if rss.stdout.strip() and int(rss.stdout) > 3 * 1024**2:
                    proc.kill()
                    return {"status": "MemoryLimit"}
    if proc.returncode:
        return {"status": f"Exit{proc.returncode}", "error": err.strip()[:160]}
    fields = output.strip().split("\t")
    first = fields.pop() if kind == "milp" and len(fields) == 9 else "-"
    epoch, ns, status, iters, nodes, cost, bound, method = fields
    if window:
        counts = Counter()
        start = int(epoch)
        with samples.open() as f:
            for line in f:
                stamp, symbol = line.rstrip().split("\t", 1)
                if start <= int(stamp) < start + int(ns):
                    counts[symbol] += 1
        return {"status": status, "counts": counts}
    row = {
        "status": status,
        "seconds": int(ns) * 1e-9,
        "iterations": int(iters),
        "nodes": int(nodes),
        "method": method,
    }
    if first != "-":
        row["first_incumbent_ms"] = int(first) / 1e6
    for key, value in (("objective", cost), ("bound", bound)):
        if math.isfinite(float(value)):
            row[key] = float(value)
    return row


def verify(case, row, path, point, cone, tol):
    if case["kind"] == "milp":
        sign = -1 if mip.maximizes(path) else 1
        row["sense"] = sign
        if error := mip.audit(case, row, sign):
            raise ValueError(error)
        if "objective" in row:
            with redirect_stdout(io.StringIO()):
                mip.verify(path, point, row["objective"])
            row["feasible"] = True
        return row["status"] == "Optimal" and row.get("feasible", False)
    if row["status"] != "Optimal":
        return False
    if cone:
        m, transform = cone
        values = np.loadtxt(point)
        x = values[: m.c.size]
        return check_cone(row, m, x, transform(values[m.c.size :]), tol, case)
    h = highspy.Highs()
    h.silent()
    if h.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError("checker read failed")
    h.ensureRowwise()
    lp = h.getLp()
    nnz = case.get("nnz_a", case.get("nnz"))
    if nnz and len(lp.a_matrix_.value_) != int(nnz):
        verify_maros.restore_small_entries(
            path.read_bytes(), lp, h.getOptionValue("small_matrix_value")[1]
        )
    if nnz and (lp.num_row_, lp.num_col_, len(lp.a_matrix_.value_)) != (
        int(case["rows"]),
        int(case["cols"]),
        int(nnz),
    ):
        raise ValueError("checker dimensions differ")
    _, x, y = read_point(point, lp)
    qx = verify_maros.product(h.getModel().hessian_, np.asarray(x))
    p, d, g, obj = measure(lp, x, y, qx)
    row.update(primal=p, dual=d, gap=g)
    if case.get("audit_primal") and math.isfinite(p):
        row["rational_primal"] = rational_primal(lp, x)
    if "budget_data" in case and all(map(math.isfinite, (p, d, g))):
        row["rational_gap"] = trace_cases.budget_gap(case["budget_data"], x, y)
        if row["rational_gap"] > tol:
            return False
    if case["objective"]:
        ref = float(case["objective"])
        row["ref_error"] = abs(obj - ref) / max(1, abs(ref))
    return (
        math.isclose(obj, row["objective"], rel_tol=tol, abs_tol=tol)
        and all(math.isfinite(v) and v <= tol for v in (p, d, g))
        and (case["kind"] != "lp" or row.get("ref_error", 0) <= tol)
        and (not case.get("planted") or row["ref_error"] <= tol)
    )


def check_cone(row, model, x, y, tol, case):
    p, c, d, g, obj = cones.check(model, x, y)
    row.update(primal=max(p, c), dual=d, gap=g, objective=obj)
    if case.get("planted"):
        ref = case["objective"]
        row["ref_error"] = abs(obj - ref) / max(1, abs(ref))
        if not math.isfinite(row["ref_error"]) or row["ref_error"] > tol:
            return False
    return all(math.isfinite(v) and v <= tol for v in (p, c, d, g))


def clarabel(model, limit, tol, case):
    run, point = cones.clarabel_solver(model, tol, limit)
    start = perf_counter()
    result = run()
    elapsed = perf_counter() - start
    status, ok, x, y = point(result)
    row = {"status": status, "seconds": elapsed, "iterations": result.iterations}
    row["checked"] = ok and check_cone(row, model, x, y, tol, case)
    return row


def trial(case, path, cone, tmp, args, index):
    tol = 1e-6 if case["kind"] in ("qp", "socp") and not case.get("planted") else 1e-8
    tol = case.get("tolerance", tol)
    solvers = ["jkopt", "clarabel" if cone else "highs-run"]
    if index % 2:
        solvers.reverse()
    result = {
        "kind": case["kind"],
        "name": case["name"],
        "tolerance": tol,
        "limit": args.limit,
        "window": args.window,
        "first": solvers[0],
    }
    for name in solvers:
        if name == "clarabel":
            result[name] = clarabel(cone[0], args.limit, tol, case)
            continue
        row = native(name, case, path, tmp, args, tol, 0)
        result[name] = row
        if "seconds" in row:
            if path.stat().st_size > 128 << 20 and row["seconds"] > args.limit:
                row.update(checked=False, error="over budget, skipped large point check")
                continue
            try:
                row["checked"] = bool(verify(case, row, path, tmp / f"{name}.point", cone, tol))
            except (ValueError, OSError, KeyError) as error:
                row.update(checked=False, error=str(error)[:160])
    if cone and args.clarabel_timers:
        # Clarabel reports nested phase durations, unlike the native PC counts.
        # Keep this extra construction and solve outside all timed comparisons.
        print(f"Clarabel profile {case['name']}", flush=True)
        run, _ = cones.clarabel_solver(cone[0], tol, args.limit)
        run(timers=True)
    for name in solvers:
        if name != "clarabel" and "seconds" in result[name]:
            result[name]["profile"] = native(name, case, path, tmp, args, tol, args.window)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--suite", nargs="+", choices=[*SUITES, *GENERATED_SUITES], default=list(SUITES))
    parser.add_argument("--name", nargs="+")
    parser.add_argument(
        "--clarabel-timers", action="store_true",
        help="print Clarabel's phase timers during a separate replay of each SOCP",
    )
    parser.add_argument("--limit", type=float, default=0.05)
    parser.add_argument(
        "--wall", type=float, help="override the external native process timeout in seconds"
    )
    parser.add_argument("--window", type=float, default=0.03)
    parser.add_argument("--max-mib", type=int, default=128)
    parser.add_argument("--rounds", type=int, default=1)
    args = parser.parse_args()
    if not all(
        math.isfinite(v) and v > 0 for v in (args.limit, args.window, args.max_mib, args.rounds)
    ):
        parser.error("budgets and rounds must be positive and finite")
    if args.wall is not None and not args.limit + args.window < args.wall < math.inf:
        parser.error("wall must exceed the solver limit plus the sampling window")
    args.out.mkdir(exist_ok=True, parents=True)
    metadata = args.out / "config.txt"
    hashes = {
        name: hashlib.sha256((BIN / name).read_bytes()).hexdigest()
        for name in ("jkopt", "highs-run", "sample.dylib")
    }
    budget = {"limit": args.limit, "window": args.window, "cap": args.max_mib, "binaries": hashes}
    if args.wall is not None:
        budget["wall"] = args.wall
    config = json.dumps(budget, sort_keys=True)
    if metadata.exists() and metadata.read_text() != config:
        parser.error("use a new output directory for changed budgets or binaries")
    if not metadata.exists():
        if any(args.out.glob("*.json")):
            parser.error("existing results lack configuration")
        metadata.write_text(config)
    for r in range(args.rounds):
        for suite in args.suite:
            with tempfile.TemporaryDirectory() as work:
                for i, (case, source) in enumerate(cases(suite, Path(work))):
                    name = case["name"]
                    if args.name and name not in args.name:
                        continue
                    dest = args.out / f"{suite}.{name}.{r}.json"
                    if dest.exists():
                        continue
                    print(suite, name, r, flush=True)
                    with tempfile.TemporaryDirectory() as tmp:
                        try:
                            path, cone = prepare(case, source, Path(tmp), args.max_mib << 20)
                        except (OSError, ValueError) as error:
                            row = {"name": name, "kind": case["kind"], "error": str(error)}
                        else:
                            row = trial(case, path, cone, Path(tmp), args, i + r)
                    row.update(
                        suite=suite,
                        round=r,
                        family=case.get("suite", suite),
                        limit=args.limit,
                        window=args.window,
                    )
                    pending = dest.with_suffix(".tmp")
                    pending.write_text(json.dumps(row, default=float))
                    pending.replace(dest)


if __name__ == "__main__":
    main()
