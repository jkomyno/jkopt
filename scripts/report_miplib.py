"""Validate a paired MIPLIB sweep against all or a specified set of inputs."""

import argparse
import csv
import math
from collections import Counter
from decimal import Decimal
from pathlib import Path
from statistics import fmean, median

TOL = 1e-8
MANIFEST = Path(__file__).resolve().parents[1] / "benchmarks" / "miplib.tsv"


def slack(reference):
    """Allow the solver tolerance or half a unit in the last printed digit."""
    value = Decimal(reference)
    exponent = value.as_tuple().exponent
    exact = exponent <= 0 and value == value.to_integral_value()
    rounding = 0.0 if exact else float(Decimal(1).scaleb(exponent) / 2)
    return max(TOL * max(1.0, abs(float(value))), rounding)


def audit(row, run, sign=1, *, gap=None):
    """Describe the first false claim in a run, or return an empty string.

    Use sign -1 for maximization, so that bounds are always lower bounds here.
    """
    status, known = run["status"], row["status"]
    cost = sign * float(run["objective"]) if "objective" in run else math.inf
    bound = sign * float(run["bound"]) if "bound" in run else -math.inf
    if math.isnan(cost) or math.isnan(bound) or cost == -math.inf:
        return "objective or bound is not a number"
    scale = TOL * max(1.0, abs(cost)) if math.isfinite(cost) else 0.0
    if bound > cost + scale:
        return "bound crosses the objective"
    # Legacy studies allow rounding at their 1e-8 gap. The comparison target
    # affects only gap closure, never the bound or reference checks.
    allowed = scale * (1 + 1e-6) if gap is None else gap * max(1.0, abs(cost))
    if status == "Optimal" and not (
        math.isfinite(cost) and math.isfinite(bound) and cost - bound <= allowed
    ):
        return "optimal status without a closed gap"
    if status == "Infeasible" and math.isfinite(cost):
        return "infeasible status with a solution"
    if known == "inf" and (math.isfinite(cost) or status in ("Optimal", "Unbounded")):
        return "reference is infeasible"
    if known in ("opt", "best") and status == "Infeasible":
        return "reference is feasible"
    if known == "opt" and status == "Unbounded":
        return "reference is bounded"
    if known not in ("opt", "best") or not row["objective"]:
        return ""
    reference = sign * float(row["objective"])
    # The generator knows the full value. Removing trailing zeroes in
    # a saved table must never loosen the objective or bound check.
    margin = (
        TOL * max(1.0, abs(reference))
        if row.get("manifest") == "generated"
        else slack(row["objective"])
    )
    if bound > reference + margin:
        return "bound excludes the reference"
    if known == "opt" and cost < reference - margin:
        return "objective beats the known optimum"
    if gap is None and status == "Optimal" and cost > reference + margin:
        return "optimal status above the reference"
    return ""


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def reference_rows(path, exact=False):
    """Apply independently checked objectives only to matching input archives."""
    rows = read(path)
    overlay = path.parent / "exact" / path.name
    if not exact or not overlay.exists():
        return rows
    indexed = {r["name"]: r for r in rows}
    if len(indexed) != len(rows):
        raise ValueError(f"duplicate input in {path}")
    seen = set()
    for correction in read(overlay):
        name = correction["name"]
        original = indexed.get(name)
        if (name in seen or original is None or correction["status"] != "opt"
                or any(correction[k] != original[k] for k in ("sha256", "status", "development"))
                or not math.isfinite(float(correction["objective"]))):
            raise ValueError(f"invalid exact reference for {name} in {overlay}")
        seen.add(name)
        original["objective"] = correction["objective"]
    return rows


def reference_option(parser):
    parser.add_argument("--exact-references", action="store_true",
                        help="apply matching objectives in exact/ beside each manifest")


def usable(row, field):
    return (
        not row["check"] and row.get(field) not in (None, "") and math.isfinite(float(row[field]))
    )


def validate(rows, manifest):
    by_name = {r["name"]: r for r in manifest}
    solvers = sorted({r["solver"] for r in rows})
    if len(solvers) < 2 or "jkopt" not in solvers:
        raise ValueError("expected jkopt and at least one comparison solver")
    if len({(r["limit_s"], r["wall_limit_s"]) for r in rows}) != 1:
        raise ValueError("inconsistent time limits")
    counts = Counter((r["name"], r["solver"]) for r in rows)
    expected = Counter((name, s) for name in by_name for s in solvers)
    if counts != expected:
        raise ValueError(f"missing {expected - counts}, unexpected {counts - expected}")
    for r in rows:
        m = by_name[r["name"]]
        if (r["development"], r["reference_status"], r["reference"]) != (
            m["development"],
            m["status"],
            m["objective"],
        ):
            raise ValueError(f"reference differs for {r['name']}")
        passed = (
            not r["check"]
            and r["status"]
            == {"opt": "Optimal", "best": "Optimal", "inf": "Infeasible"}[m["status"]]
            and on_time(r)
        )
        if int(r["accepted"]) != passed:
            raise ValueError(f"inconsistent acceptance for {r['name']} {r['solver']}")
        if r.get("first_incumbent_s") and not (
            r["objective"] and 0 <= float(r["first_incumbent_s"]) <= float(r["solve_s"])
        ):
            raise ValueError(f"invalid first incumbent time for {r['name']}")
    return solvers


def summarize(rows):
    # Failures pay the full time limit. Use a one-second shift throughout.
    charged = [
        float(r["solve_s"] if r["accepted"] == "1" else r["limit_s"]) for r in rows
    ]
    shifted = math.expm1(fmean(map(math.log1p, charged)))
    peaks = [float(r["peak_mib"]) for r in rows if r["peak_mib"]]
    gaps = [float(r["gap"]) for r in rows if usable(r, "gap")]
    first = [
        float(r["first_incumbent_s"])
        for r in rows
        if r.get("first_incumbent_s") and r["objective"] and not r["check"]
    ]
    return {
        "models": len(rows),
        "accepted": sum(int(r["accepted"]) for r in rows),
        "points": sum(usable(r, "objective") for r in rows),
        "on_time_points": sum(usable(r, "objective") and on_time(r) for r in rows),
        "bounds": sum(usable(r, "bound") for r in rows),
        "gap_samples": len(gaps),
        "median_gap": median(gaps) if gaps else "-",
        "timed_points": len(first),
        "median_first_s": median(first) if first else "-",
        "checks_failed": sum(bool(r["check"]) for r in rows),
        "shifted_s": f"{shifted:.6f}",
        "rss_samples": len(peaks),
        "median_mib": median(peaks) if peaks else "-",
        "peak_mib": max(peaks, default="-"),
    }


def gap_coverage(rows):
    """Score validated runs on known optima, including missing and rejected gaps."""
    solvers = {r["solver"] for r in rows}
    by_name = {}
    for r in rows:
        if r["reference_status"] == "opt":
            gap = max(0., float(r["gap"])) if usable(r, "gap") else math.inf
            by_name.setdefault(r["name"], {})[r["solver"]] = gap
    common = [runs for runs in by_name.values()
              if all(math.isfinite(runs.get(s, math.inf)) for s in solvers)]
    result = {}
    for solver in sorted(solvers):
        gaps = [runs.get(solver, math.inf) for runs in by_name.values()]
        finite = [v for v in gaps if math.isfinite(v)]
        result[solver] = {
            "optima": len(gaps),
            "finite": len(finite),
            "median": median(finite) if finite else "-",
            "common": len(common),
            "median_common": median(r[solver] for r in common) if common else "-",
            "median_missing_last": median(gaps) if gaps else "-",
        }
    return result


def shared_coverage(rows):
    """Count accepted returns and feasible objectives on shared unflagged inputs.

    The legacy " proofs" keys count acceptances, including reference agreement.
    """
    by_name = {}
    for r in rows:
        if not r["check"] and r["status"] not in {
            "InputError",
            "Unsupported",
            "HarnessError",
        }:
            by_name.setdefault(r["name"], {})[r["solver"]] = r

    counts = {}
    for runs in by_name.values():
        if "jkopt" not in runs:
            continue
        for solver, other in runs.items():
            if solver == "jkopt":
                continue
            tally = counts.setdefault(solver, Counter())
            tally["models"] += 1
            for r in (runs["jkopt"], other):
                tally[r["solver"] + " proofs"] += int(r["accepted"])
                tally[r["solver"] + " points"] += usable(r, "objective")
    return {solver: dict(tally) for solver, tally in counts.items()}


def pairs(rows, field):
    """Yield a pair only if both results are finite and unflagged."""
    by_name = {}
    for r in rows:
        if usable(r, field) and r.get("sense"):
            by_name.setdefault(r["name"], {})[r["solver"]] = r
    for name, runs in by_name.items():
        ours = runs.get("jkopt")
        for solver, other in runs.items():
            if ours is None or solver == "jkopt":
                continue
            if ours["sense"] != other["sense"] or ours["sense"] not in ("min", "max"):
                raise ValueError(f"invalid objective sense for {name}")
            yield ours, other


def paired_speedups(rows, field="solve_s"):
    """Reference time divided by jkopt time on jointly accepted returns."""
    if field not in ("solve_s", "wall_s"):
        raise ValueError(f"unsupported time field {field}")
    samples = {}
    for ours, other in pairs(rows, field):
        if ours["accepted"] != "1" or other["accepted"] != "1":
            continue
        a, b = float(ours[field]), float(other[field])
        if a > 0 and b > 0:
            samples.setdefault(other["solver"], []).append(b / a)
    return {
        solver: {
            "pairs": len(ratios),
            "faster": sum(r > 1 for r in ratios),
            "at_least_100x": sum(r >= 100 for r in ratios),
            "median": median(ratios),
        }
        for solver, ratios in samples.items()
    }


def verdict(ours, other, field):
    a, b = float(ours[field]), float(other[field])
    if math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-8):
        return "tie"
    # A maximization problem has an upper bound. Gaps are already normalized.
    smaller = field == "gap" or ours["sense"] == ("max" if field == "bound" else "min")
    return "win" if (a < b) == smaller else "loss"


def paired_wins(rows, field):
    """Compare finite, unflagged results on the common support of each pair."""
    if field not in ("objective", "bound", "gap"):
        raise ValueError(f"unsupported comparison field {field}")
    wins = {}
    for ours, other in pairs(rows, field):
        solver = other["solver"]
        tally = wins.setdefault(f"jkopt vs {solver}", Counter())
        result = verdict(ours, other, field)
        tally[{"win": "jkopt", "loss": solver, "tie": "tie"}[result]] += 1
    return {k: dict(v) for k, v in wins.items()}


def paired_joint(rows):
    """Count objective and bound outcomes jointly on pairs with two usable gaps."""
    wins = {}
    for ours, other in pairs(rows, "gap"):
        if all(usable(r, k) for r in (ours, other) for k in ("objective", "bound")):
            outcome = (verdict(ours, other, "objective"), verdict(ours, other, "bound"))
            wins.setdefault(other["solver"], Counter())[outcome] += 1
    return wins


def on_time(row):
    try:
        elapsed, limit = float(row.get("solve_s")), float(row.get("limit_s"))
    except (TypeError, ValueError):
        return False
    return math.isfinite(limit) and 0 <= elapsed <= limit


def paired_costs(rows):
    """Compare jkopt with each other solver where both returned a checked point."""
    return paired_wins(rows, "objective")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sweep", type=Path)
    parser.add_argument("--round", type=int, help="select one repetition of a multi-round sweep")
    parser.add_argument("--names", nargs="+", help="require exactly these models")
    parser.add_argument("--manifest", type=Path, action="append",
                        help="repeat for disjoint panels (default miplib.tsv)")
    reference_option(parser)
    args = parser.parse_args()
    rows = read(args.sweep)
    if args.round is not None:
        rows = [r for r in rows if r.get("round", "1") == str(args.round)]
        if not rows or args.round < 1:
            parser.error("unknown sweep round")
    elif len({r.get("round") for r in rows}) > 1:
        parser.error("select an individual sweep with --round")
    manifest = [r for path in args.manifest or [MANIFEST] for r in reference_rows(path, args.exact_references)]
    if args.names:
        names = set(args.names)
        manifest = [r for r in manifest if r["name"] in names]
        if len(manifest) != len(names):
            parser.error("unknown input in --names")
    if len({r["name"] for r in manifest}) != len(manifest):
        parser.error("duplicate input across manifests")
    solvers = validate(rows, manifest)
    print("Legacy acceptances include reference agreement on infeasibility. No general MILP tree replay was performed.")
    for label, dev in [("all", None), ("development", "1"), ("other", "0")]:
        cohort = [r for r in rows if dev is None or r["development"] == dev]
        if not cohort:
            continue
        for solver, stats in gap_coverage(cohort).items():
            print(label, solver, "known-optimum gaps", stats)
        for s in solvers:
            runs = [r for r in cohort if r["solver"] == s]
            print(label, s, *(f"{k}={v}" for k, v in summarize(runs).items()))
            print(" ", dict(sorted(Counter(r["status"] for r in runs).items())))
        for s, coverage in sorted(shared_coverage(cohort).items()):
            labels = {k.replace(" proofs", " accepted"): v for k, v in coverage.items()}
            print(label, "shared inputs with", s, labels)
        timely = [r for r in cohort if on_time(r)]
        for scope, results in (("final", cohort), ("on-time", timely)):
            for field in ("objective", "bound", "gap"):
                if wins := paired_wins(results, field):
                    print(label, scope, f"paired {field} wins", wins)
            for solver, counts in sorted(paired_joint(results).items()):
                print(label, scope, solver, "objective/bound", counts.total(), dict(counts))
        for field in ("solve_s", "wall_s"):
            if speedups := paired_speedups(cohort, field):
                print(label, f"paired accepted speedups ({field})", speedups)
    failures = [r for r in rows if r["check"]]
    for r in failures:
        print(r["name"], r["solver"], r["check"])
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
