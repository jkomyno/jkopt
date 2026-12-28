# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Audit repeated MIPLIB pairs and summarize first points, gap crossings and failures."""

import argparse
import csv
import hashlib
import math
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from statistics import median

import report_miplib as mip
from run_stress import GAP_TIMES, ROOT

BENCH = ROOT / "benchmarks"
RESULTS = BENCH / "results"
WORKERS = ("baseline", "jkopt")
PANEL_ORDERS = {"compact": ("original",), "orion": ("original", "reverse", "741607")}


def manifest(panel):
    if panel == "compact":
        selected = {
            (r["manifest"], r["name"])
            for r in mip.read(RESULTS / "solver-audit" / "mip-final.tsv")
        }
    else:
        selected = {
            ("orion-frozen", r["name"]) for r in mip.read(BENCH / "orion-frozen.tsv")
        }
    cases = {}
    for group in sorted({group for group, _ in selected}):
        for row in mip.read(BENCH / (group + ".tsv")):
            name = row["name"]
            if (group, name) in selected:
                cases[name] = {"manifest": group, **row}
    if len(cases) != len(selected):
        raise ValueError(f"duplicate or missing names in {panel} manifest")
    return cases


def family(binary, general, continuous):
    if not binary + general:
        return "continuous"
    prefix = "mixed" if continuous else "pure"
    return prefix + ("-integer" if general else "-binary")


def classify(case):
    import highspy
    from check_milp import split_indicators

    path = ROOT / ".cache/benchmarks" / case["manifest"] / (case["name"] + ".mps.gz")
    if hashlib.sha256(path.read_bytes()).hexdigest() != case["sha256"]:
        raise ValueError(f"archive mismatch for {case['name']}")
    model = highspy.Highs()
    model.silent()
    text, indicators = split_indicators(path)
    with tempfile.TemporaryDirectory() as work:
        if indicators:
            path = Path(work) / "model.mps"
            path.write_text(text)
        if model.readModel(str(path)) == highspy.HighsStatus.kError:
            raise ValueError(f"unreadable model {case['name']}")
    lp = model.getLp()
    binary = general = 0
    kind = highspy.HighsVarType
    for i, t in enumerate(lp.integrality_):
        if t == kind.kInteger:
            if 0 <= lp.col_lower_[i] and lp.col_upper_[i] <= 1:
                binary += 1
            else:
                general += 1
        elif t != kind.kContinuous:
            raise ValueError(f"unsupported domain in {case['name']}")
    return binary, general, lp.num_col_ - binary - general


def inventory():
    for panel in ("compact", "orion"):
        for name, case in manifest(panel).items():
            b, g, c = classify(case)
            yield {
                "panel": panel,
                "manifest": case["manifest"],
                "name": name,
                "sha256": case["sha256"],
                "binary": b,
                "general": g,
                "continuous": c,
                "family": family(b, g, c),
            }


def families(rows, cases):
    result = {}
    for item in rows:
        name = item["name"]
        case = cases[name]
        sizes = [int(item[k]) for k in ("binary", "general", "continuous")]
        if (
            name in result
            or min(sizes) < 0
            or item["family"] != family(*sizes)
            or any(item[k] != case[k] for k in ("manifest", "sha256"))
        ):
            raise ValueError(f"inconsistent inventory for {name}")
        result[name] = item["family"]
    if result.keys() != cases.keys():
        raise ValueError("incomplete family inventory")
    return result


def normalized(rows, cases):
    """Combine raw tables, retaining the exact fields of each solver run."""
    fields = None
    for row in rows:
        name = row["name"]
        if name not in cases:
            raise ValueError(f"unknown model {name}")
        source = cases[name]["manifest"]
        if row.get("manifest", source) != source:
            raise ValueError(f"inconsistent source for {name}")
        if ("row_order" in row) != ("column_order" in row):
            raise ValueError(f"incomplete order for {name}")
        data = {"manifest": source, **row}
        for key in ("row_order", "column_order"):
            data[key] = data.pop(key, "original")
        if fields is None:
            fields = set(data)
        if set(data) != fields or None in data or None in data.values():
            raise ValueError(f"inconsistent columns for {name}")
        yield data


def events(row):
    """Missing timestamps give no evidence that a target was reached on time."""
    previous = float(row.get("first_incumbent_s") or 0)
    for key in GAP_TIMES:
        if not row.get(key):
            previous = math.inf
            continue
        time = float(row[key])
        if not math.isfinite(time) or not previous <= time <= float(row["solve_s"]):
            raise ValueError(f"invalid gap timestamps for {row['name']}")
        previous = time
    violation = row["point_violation"]
    if violation and not 0 <= float(violation) <= 1e-8:
        raise ValueError("invalid point violation")
    if mip.usable(row, "objective") and not violation:
        raise ValueError("checked objective lacks a point audit")


def groups(rows, cases, orders, rounds, *, seconds=1):
    if rounds < 1:
        raise ValueError("expected at least one round")
    if not 0 < seconds < math.inf:
        raise ValueError("expected a positive, finite solve limit")
    wall_limits = {float(row["wall_limit_s"]) for row in rows}
    if len(wall_limits) != 1 or not 0 < wall_limits.pop() < math.inf:
        raise ValueError(
            "expected one positive wall limit across all rounds and orders"
        )
    by_order = defaultdict(list)
    for row in rows:
        if (
            row["row_order"] != row["column_order"]
            or row["manifest"] != cases[row["name"]]["manifest"]
            or float(row["limit_s"]) != seconds
        ):
            raise ValueError("unexpected order, input archive or time limit")
        events(row)
        by_order[row["column_order"]].append(row)
    if set(by_order) != set(orders):
        raise ValueError("incomplete set of orders")
    for order, data in by_order.items():
        by_round = defaultdict(list)
        for row in data:
            by_round[int(row["round"])].append(row)
        if set(by_round) != set(range(1, rounds + 1)):
            raise ValueError("incomplete set of rounds")
        previous = {}
        for k in range(1, rounds + 1):
            pairs = by_round[k]
            if mip.validate(pairs, cases.values()) != list(WORKERS):
                raise ValueError("expected two local builds")
            positions = {}
            for row in pairs:
                key = row["name"], row["solver"]
                p = int(row["position"])
                if p not in (1, 2) or previous.get(key) == p:
                    raise ValueError("pair did not rotate")
                positions[key] = p
            if any(positions[n, WORKERS[0]] == positions[n, WORKERS[1]] for n in cases):
                raise ValueError("duplicate position in pair")
            previous = positions
        yield order, data


def summarize(rows):
    values = mip.summarize(rows)
    optima = [r for r in rows if r["reference_status"] == "opt"]
    gaps = [
        max(0, float(r["gap"])) if mip.usable(r, "gap") else math.inf for r in optima
    ]
    violations = [float(r["point_violation"]) for r in rows if r["point_violation"]]
    result = {
        "trials": len(rows),
        "accepted": values["accepted"],
        "timeouts": sum(r["status"] == "TimeLimit" for r in rows),
        "late": sum(bool(r["solve_s"]) and not mip.on_time(r) for r in rows),
        "failed_checks": values["checks_failed"],
        "input_failures": sum(r["status"] in ("InputError", "TooLarge") for r in rows),
        "other_stops": sum(
            r["status"] not in ("Optimal", "Infeasible", "TimeLimit") for r in rows
        ),
        "points": values["points"],
        "on_time_points": values["on_time_points"],
        "bounds": values["bounds"],
        "optima": len(optima),
        "finite_gaps": sum(map(math.isfinite, gaps)),
        "missing_last": median(gaps) if gaps else "",
        "violations": len(violations),
        "worst_violation": max(violations, default=""),
        "rss_samples": values["rss_samples"],
        "peak_mib": values["peak_mib"],
    }
    for key in ("first_incumbent_s", *GAP_TIMES):
        times = [
            float(r[key])
            for r in rows
            if mip.usable(r, key)
            and mip.usable(r, "objective")
            and (key == "first_incumbent_s" or mip.usable(r, "bound"))
            and 0 <= float(r[key]) <= float(r["limit_s"])
        ]
        result[key + "_count"] = len(times)
        result[key] = median(times) if times else ""
    return result


def model_medians(rows, field, rounds):
    """Report each side only if every round has a checked value."""
    by_name = defaultdict(lambda: {worker: [] for worker in WORKERS})
    for row in rows:
        if field == "gap" and row["reference_status"] != "opt":
            continue
        runs = by_name[row["name"]]
        if mip.usable(row, field) and row.get("sense"):
            runs[row["solver"]].append(row)
    for name, runs in sorted(by_name.items()):
        senses = {r["sense"] for group in runs.values() for r in group}
        if len(senses) > 1 or senses - {"min", "max"}:
            raise ValueError(f"inconsistent objective senses across rounds for {name}")
        sense = next(iter(senses), "")
        yield name, tuple(
            {
                "sense": sense,
                "rounds": len(group),
                field: median(float(r[field]) for r in group) if len(group) == rounds else "",
            }
            for group in runs.values()
        )


def median_report(rows, cases, orders, rounds):
    """Keep incomparable and rejected outcomes visible beside median changes."""
    for order, data in groups(rows, cases, orders, rounds):
        for field in ("objective", "bound", "gap"):
            for name, (a, b) in model_medians(data, field, rounds):
                if a["rounds"] == b["rounds"] == rounds:
                    change = mip.verdict(b, a, field)
                elif a["rounds"] == rounds:
                    change = "baseline-only"
                elif b["rounds"] == rounds:
                    change = "jkopt-only"
                else:
                    change = "incomplete"
                yield {
                    "order": order,
                    "name": name,
                    "metric": field,
                    "baseline_rounds": a["rounds"],
                    "jkopt_rounds": b["rounds"],
                    "baseline": a[field],
                    "jkopt": b[field],
                    "change": change,
                }


def paired(rows):
    """Compare checked rounds individually and by model median."""
    rounds = len({int(r["round"]) for r in rows})
    stats = {worker: {} for worker in WORKERS}
    for field in ("objective", "root_bound", "strengthened_bound", "bound", "gap"):
        if field in ("root_bound", "strengthened_bound"):
            data = [dict(r, bound=r.get(field)) for r in rows]
            metric = "bound"
        else:
            data, metric = rows, field
        trials = [dict(r, name=(r["name"], int(r["round"]))) for r in data]
        pairs = list(mip.pairs(trials, metric))
        if field == "gap":
            pairs = [(a, b) for a, b in pairs if a["reference_status"] == "opt"]
        medians = [
            (b, a)
            for _, (a, b) in model_medians(data, metric, rounds)
            if a["rounds"] == b["rounds"] == rounds
        ]
        for index, worker in enumerate(("jkopt", "baseline")):
            if field == "gap":
                gaps = [max(0, float(p[index]["gap"])) for p in pairs]
                stats[worker]["median_common_gap"] = median(gaps) if gaps else ""
            for key, sample in ((field, pairs), (field + "_median", medians)):
                stats[worker][key + "_pairs"] = len(sample)
                stats[worker][key + "_wins"] = sum(
                    mip.verdict(p[index], p[1 - index], metric) == "win" for p in sample
                )
    return stats


def report(rows, cases, labels, orders, rounds):
    for order, data in groups(rows, cases, orders, rounds):
        for label in ["all", *sorted(set(labels.values()))]:
            section = [r for r in data if label == "all" or labels[r["name"]] == label]
            comparisons = paired(section)
            for worker in WORKERS:
                part = [r for r in section if r["solver"] == worker]
                yield {
                    "order": order,
                    "family": label,
                    "solver": worker,
                    **summarize(part),
                    **comparisons[worker],
                }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=("inventory", "compact", "orion"))
    parser.add_argument("results", type=Path, nargs="*")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--combine",
        action="store_true",
        help="emit validated trials instead of the summary",
    )
    mode.add_argument(
        "--medians", action="store_true", help="show checked medians by model and input order"
    )
    parser.add_argument("--rounds", default=5, type=int)
    args = parser.parse_args()
    if args.panel == "inventory":
        if args.medians:
            parser.error("--medians requires paired results")
        rows = list(inventory())
    else:
        if not args.results:
            parser.error("provide a combined paired results table")
        cases = manifest(args.panel)
        orders = PANEL_ORDERS[args.panel]
        trials = list(
            normalized((r for path in args.results for r in mip.read(path)), cases)
        )
        if args.medians:
            rows = list(median_report(trials, cases, orders, args.rounds))
        else:
            index = mip.read(RESULTS / "climb/mip-families.tsv")
            labels = families([r for r in index if r["panel"] == args.panel], cases)
            rows = list(report(trials, cases, labels, orders, args.rounds))
            if args.combine:
                rows = trials
    out = csv.DictWriter(sys.stdout, rows[0], delimiter="\t", lineterminator="\n")
    out.writeheader()
    out.writerows(rows)


if __name__ == "__main__":
    main()
