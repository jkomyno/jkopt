"""Turn trace_solvers.py results into trial and case tables, keeping failures visible."""

import argparse
import csv
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from statistics import median

from pareto_report import dominates


def compact(symbol):
    """Short display labels only. Generic Rust iterator bodies can name the closure owner."""
    if "jkopt::" in symbol:
        owner = symbol[symbol.index("jkopt::") :]
        return (
            owner.split("::<")[0]
            .split("::{")[0]
            .split(",")[0]
            .replace(">::", "::")
            .replace("> as core::iter::traits::iterator::Iterator", "")
            .strip(">")
            .removeprefix("jkopt::pdlp::")[:120]
        )
    return re.sub(r"<[^<>]*>", "", symbol.split("(")[0].split("::<")[0])[:120] or "?"


def demangle(names):
    if not names:
        return {}
    text = "\n".join(names) + "\n"
    for tool in ("rustfilt", "c++filt"):
        text = subprocess.run([tool], input=text, text=True, capture_output=True, check=True).stdout
    return dict(zip(names, map(compact, text.splitlines()), strict=True))


def hotspots(counts, labels):
    bins = Counter()
    for symbol, count in counts.items():
        bins[labels[symbol]] += count
    return " | ".join(f"{n / bins.total():.1%} {name}" for name, n in bins.most_common(3))


@cache
def manifest_families(suite):
    manifest = Path(__file__).resolve().parents[1] / "benchmarks" / f"{suite}.tsv"
    with manifest.open() as f:
        return {r["name"]: r["suite"] for r in csv.DictReader(f, delimiter="\t")}


def family(d):
    suite = d["suite"]
    if suite == "cblib":
        return re.split(r"[-_0-9]", d["name"], maxsplit=1)[0]
    if suite == "generated":
        return re.split(r"-\d", d["name"])[0]
    if suite in ("controls", "timing", "allocations"):
        return d["name"].split("-")[0]
    if suite in ("stress", "convex"):
        return manifest_families(suite)[d["name"]]
    return suite


def passed(row, limit):
    return bool(row.get("checked") and 0 < row["seconds"] <= limit)


def delta_pct(value, reference):
    """Signed change in percent. A zero reference has no relative scale."""
    if reference == 0:
        return "-"
    change = 100 * (value / reference - 1)
    return change if math.isfinite(change) else "-"


def checked_error(run, kind):
    """Use the worst scaled KKT residual or a MILP's relative bound gap."""
    if kind == "milp":
        if "bound" not in run:
            return None
        return abs(run["objective"] - run["bound"]) / max(1, abs(run["objective"]))
    return max(run["primal"], run["dual"], run["gap"])


def deltas(local, peer, kind):
    """Compare equally weighted, matched successful trials, after objective checks."""
    result = {}
    for key in ("seconds", "primal", "dual", "gap"):
        if key != "seconds" and kind == "milp":
            continue
        a, b = (median(r[key] for r in runs) for runs in (local, peer))
        label = "time" if key == "seconds" else key
        result[label + "_delta_pct"] = delta_pct(a, b)
    for key in ("rational_gap", "rational_primal"):
        if all(key in r for r in (*local, *peer)):
            a, b = (median(r[key] for r in runs) for runs in (local, peer))
            result[key + "_delta_pct"] = delta_pct(a, b)
    for label, runs in (("jk", local), ("peer", peer)):
        errors = [checked_error(r, kind) for r in runs]
        if None in errors:
            return result
        result[label + "_error"] = median(errors)
    result["error_delta_pct"] = delta_pct(result["jk_error"], result["peer_error"])
    return result


def summary(group, labels):
    first = group[0]
    peer = "clarabel" if first["kind"] == "socp" else "highs-run"
    common = {
        "kind": first["kind"],
        "suite": first["suite"],
        "family": family(first),
        "name": first["name"],
        "peer": peer.removesuffix("-run"),
        "rounds": len(group),
        "limit": first.get("limit", "-"),
        "sample_window": first.get("window", "-"),
        "tolerance": first.get("tolerance", "-"),
    }
    trials, answer = [], dict(common)
    paired = []
    times, metrics = [], []
    for key, solver in (("jk", "jkopt"), ("ref", peer)):
        runs, samples = [], Counter()
        for d in group:
            run = d.get(solver, {"status": d.get("error", "missing")})
            runs.append(run)
            profile = run.get("profile", {})
            counts = profile.get("counts", {})
            samples.update(counts)
            trial = dict(
                common,
                trial=d["round"],
                solver=solver.removesuffix("-run"),
                first=int(d.get("first") == solver),
                status=run["status"],
                passed=int(passed(run, d.get("limit", 0))),
                profile_status=profile.get("status", "-"),
                samples=sum(counts.values()),
                hotspots=hotspots(counts, labels) or "-",
            )
            for field in (
                "seconds",
                "iterations",
                "nodes",
                "method",
                "objective",
                "bound",
                "sense",
                "primal",
                "dual",
                "gap",
                "rational_gap",
                "rational_primal",
                "ref_error",
                "feasible",
                "checked",
                "error",
            ):
                trial[field] = run.get(field, "-")
            trial["error"] = " ".join(trial["error"].split()) or "-"
            trials.append(trial)
        elapsed = [r["seconds"] for r in runs if "seconds" in r]
        times.append(elapsed)
        passed_all = all(passed(r, d.get("limit", 0)) for d, r in zip(group, runs, strict=True))
        answer[key + "_pass"] = int(passed_all)
        answer[key + "_status"] = "/".join(sorted({r["status"] for r in runs}))
        answer[key + "_ms"] = round(1000 * median(elapsed), 6) if len(elapsed) == len(runs) else "-"
        answer[key + "_samples"] = samples.total()
        answer[key + "_hotspots"] = hotspots(samples, labels) or "-"
        if passed_all:
            paired.append(runs)
            axes = ["seconds"]
            if first["kind"] != "milp":
                axes.extend(["primal", "dual", "gap"])
            metrics.append(tuple(median(r[k] for r in runs) for k in axes))
    answer.update(
        faster="-", time_and_residuals="-", jk_over_ref="-", jk_excess_ms="-", separated="-",
        time_delta_pct="-", jk_error="-", peer_error="-", error_delta_pct="-",
        primal_delta_pct="-", dual_delta_pct="-", gap_delta_pct="-",
        rational_gap_delta_pct="-",
        rational_primal_delta_pct="-",
    )
    if len(metrics) == 2:
        tol = first["tolerance"]
        if any(
            not math.isclose(
                d["jkopt"]["objective"], d[peer]["objective"], rel_tol=tol, abs_tol=tol
            )
            for d in group
        ):
            answer["faster"] = "objective mismatch"
        else:
            answer.update(deltas(*paired, first["kind"]))
            a, b = metrics
            answer.update(
                faster="jkopt" if a[0] < b[0] else common["peer"] if a[0] > b[0] else "tie",
                jk_over_ref=round(a[0] / b[0], 5),
                jk_excess_ms=round((a[0] - b[0]) * 1000, 6),
            )
            if first["kind"] != "milp":
                answer["time_and_residuals"] = (
                    "jkopt"
                    if dominates(a, b)
                    else common["peer"]
                    if dominates(b, a)
                    else "tradeoff"
                    if a != b
                    else "tie"
                )
            if len(group) > 1:
                x, y = times
                answer["separated"] = int(max(x) < min(y) or max(y) < min(x))
    return answer, trials


def family_profiles(groups, labels):
    # Each input has one vote, regardless of timeout, repetitions or sample count.
    totals = defaultdict(Counter)
    for group in groups:
        d = group[0]
        for solver in ("jkopt", "highs-run"):
            counts = Counter()
            for trial in group:
                counts.update(trial.get(solver, {}).get("profile", {}).get("counts", {}))
            key = d["kind"], d["suite"], family(d), solver
            n = counts.total()
            for symbol, count in counts.items():
                totals[key][symbol] += count / n
    return {key: hotspots(counts, labels) for key, counts in totals.items()}


def families(rows, profiles, losses):
    groups = defaultdict(list)
    for row in rows:
        groups[row["kind"], row["suite"], row["family"]].append(row)
    for (kind, suite, name), items in sorted(groups.items()):
        peer = items[0]["peer"]
        # Equal weight per model. Missing pairs and zero denominators
        # are excluded from that metric only, with the counts exposed.
        times = [r["time_delta_pct"] for r in items if r["time_delta_pct"] != "-"]
        errors = [r["error_delta_pct"] for r in items if r["error_delta_pct"] != "-"]
        yield {
            "kind": kind,
            "suite": suite,
            "family": name,
            "peer": peer,
            "cases": len(items),
            "time_pairs": len(times),
            "median_time_delta_pct": median(times) if times else "-",
            "error_pairs": len(errors),
            "median_error_delta_pct": median(errors) if errors else "-",
            "jk_traced": sum(r["jk_samples"] > 0 for r in items),
            "peer_traced": sum(r["ref_samples"] > 0 for r in items),
            "jk_pass": sum(r["jk_pass"] for r in items),
            "peer_pass": sum(r["ref_pass"] for r in items),
            "jk_faster": sum(r["faster"] == "jkopt" for r in items),
            "peer_faster": sum(r["faster"] == peer for r in items),
            "jk_dominates": sum(r["time_and_residuals"] == "jkopt" for r in items),
            "peer_dominates": sum(r["time_and_residuals"] == peer for r in items),
            "peer_only": sum(bool(r["ref_pass"] and not r["jk_pass"]) for r in items),
            "lost_ms": round(sum(r["jk_excess_ms"] for r in items if r["faster"] == peer), 5),
            "jk_hotspots": profiles.get((kind, suite, name, "jkopt"), "-"),
            "peer_hotspots": profiles.get((kind, suite, name, "highs-run"), "-"),
            "jk_when_slower": losses.get((kind, suite, name, "jkopt"), "-"),
            "peer_when_faster": losses.get((kind, suite, name, "highs-run"), "-"),
        }


def write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    groups = defaultdict(list)
    symbols = set()
    for path in sorted(args.raw.glob("*.json")):
        d = json.loads(path.read_text())
        groups[d["suite"], d["name"]].append(d)
        for key in ("jkopt", "highs-run"):
            symbols.update(d.get(key, {}).get("profile", {}).get("counts", {}))
    if not groups:
        parser.error("no traces")
    if len({len(group) for group in groups.values()}) != 1:
        parser.error("incomplete sweep, unequal trial counts")
    labels = demangle(sorted(symbols))
    cases, trials = [], []
    for group in groups.values():
        if sorted(d["round"] for d in group) != list(range(len(group))):
            parser.error("missing or duplicate rounds")
        if len({(d.get("limit"), d.get("window"), d.get("tolerance")) for d in group}) != 1:
            parser.error("inconsistent settings")
        case, rows = summary(group, labels)
        cases.append(case)
        trials.extend(rows)
    args.out.mkdir(exist_ok=True, parents=True)
    write(args.out / "cases.tsv", cases)
    write(args.out / "trials.tsv", trials)
    profiles = family_profiles(groups.values(), labels)
    losses = family_profiles(
        (groups[r["suite"], r["name"]] for r in cases if r["faster"] == r["peer"]), labels
    )
    write(args.out / "families.tsv", list(families(cases, profiles, losses)))


if __name__ == "__main__":
    main()
