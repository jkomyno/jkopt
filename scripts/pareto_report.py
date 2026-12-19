"""Compare coverage and paired median times in the checked benchmark archives."""

import argparse
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import median

RESULTS = Path(__file__).resolve().parents[1] / "benchmarks/results/pareto"


def checked_time(suite, row):
    if "accepted" in row:
        return float(row["solve_s"]) if row["accepted"] == "1" else None
    if row["verified"] != "True":
        return None
    if (
        suite.startswith(("netlib", "generated"))
        and not float(row["objective_error"]) <= 1e-8
    ):
        return None
    return float(row["seconds"])


def dominates(a, b):
    """Minimize all recorded metrics, requiring at least one strict improvement."""
    return a != b and all(x <= y for x, y in zip(a, b, strict=True))


def compare(suite, local, rounds, resources=False, losses=False, strict=False, quality=False,
            ranges=False):
    if ranges and (resources or losses or strict or quality):
        raise ValueError("timing ranges are a separate comparison mode")
    if quality and (resources or losses or strict):
        raise ValueError("quality is a separate comparison mode")
    samples = defaultdict(lambda: defaultdict(dict))
    excluded = set()
    with (RESULTS / f"{suite}.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            key = row.get("manifest"), row["name"]
            if row.get("status") in ("LicenseLimit", "LicenseError"):
                excluded.add((row["solver"], key))
            trial = int(row.get("round", row.get("trial", "1")))
            group = samples[row["solver"]][key]
            if trial in group:
                raise ValueError(f"duplicate trial for {suite} {key}")
            try:
                elapsed = checked_time(suite, row)
            except (KeyError, TypeError, ValueError) as error:
                raise ValueError(f"invalid solve record for {suite} {key}") from error
            if elapsed is not None and not (isfinite(elapsed) and elapsed >= 0):
                raise ValueError(f"invalid solve time for {suite} {key}")
            if elapsed is None:
                group[trial] = None
                continue
            fields = ()
            if resources:
                fields = ("wall_s", "peak_mib")
            elif quality:
                fields = ("primal", "dual", "gap")
                if "cone" in row:
                    fields += ("cone",)
            try:
                values = (elapsed, *(float(row[field]) for field in fields))
            except (KeyError, TypeError, ValueError) as error:
                raise ValueError(f"invalid measurement for {suite} {key}") from error
            if not all(isfinite(x) and x >= 0 for x in values):
                raise ValueError(f"invalid measurement for {suite} {key}")
            group[trial] = values

    times = {}
    for solver, cases in samples.items():
        times[solver] = {}
        for case, values in cases.items():
            if set(values) != set(range(1, rounds + 1)):
                raise ValueError(f"incomplete trials for {suite} {solver} {case}")
            if None not in values.values():
                if ranges:
                    seconds = [trial[0] for trial in values.values()]
                    times[solver][case] = min(seconds), max(seconds)
                else:
                    times[solver][case] = tuple(map(median, zip(*values.values(), strict=True)))

    ours = times.pop(local)
    if strict and not times:
        raise ValueError(f"no peer for {suite}")
    for solver, theirs in times.items():
        cases = samples[solver].keys()
        if not cases <= samples[local].keys():
            raise ValueError(f"missing local cases for {solver}")
        if strict:
            for case in sorted(samples[local]):
                a, b = ours.get(case), theirs.get(case)
                if case not in cases:
                    reason = "unpaired"
                elif (solver, case) in excluded:
                    reason = (
                        "license_exclusion" if a is not None else "unverified_and_license_exclusion"
                    )
                elif a is None:
                    reason = "both_unverified" if b is None else "unverified"
                elif b is None or dominates(a, b):
                    continue
                elif a == b:
                    reason = "tied"
                else:
                    reason = "dominated" if dominates(b, a) else "tradeoff"
                manifest, name = case
                yield (
                    suite,
                    solver,
                    manifest or "",
                    name,
                    reason,
                    a[0] if a else "",
                    b[0] if b else "",
                    *(a[1:] if resources and a else ("", "")),
                    *(b[1:] if resources and b else ("", "")),
                )
            continue
        if losses:
            for case in sorted(theirs):
                if case not in ours or dominates(theirs[case], ours[case]):
                    manifest, name = case
                    yield (
                        suite,
                        solver,
                        manifest or "",
                        name,
                        "slower" if case in ours else "unverified",
                        ours[case][0] if case in ours else "",
                        theirs[case][0],
                    )
            continue
        both = ours.keys() & theirs.keys()
        if ranges:
            faster = sum(ours[k][1] < theirs[k][0] for k in both)
            slower = sum(theirs[k][1] < ours[k][0] for k in both)
        else:
            faster = sum(dominates(ours[k], theirs[k]) for k in both)
            slower = sum(dominates(theirs[k], ours[k]) for k in both)
        yield (
            suite,
            solver,
            len(cases),
            len(ours.keys() & cases),
            len(theirs),
            len(both),
            faster,
            slower,
            len(both) - faster - slower,
            sum((solver, case) in excluded for case in cases),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--ranges",
        action="store_true",
        help="count a lead only if every observed time beats every peer time on that model",
    )
    mode.add_argument(
        "--quality",
        action="store_true",
        help="compare solve time, primal and dual residuals, gap and any cone residual jointly",
    )
    mode.add_argument(
        "--resources",
        action="store_true",
        help="compare solve time, process wall time and peak RSS jointly on MILPs",
    )
    mode.add_argument(
        "--losses",
        action="store_true",
        help="list cases where a verified peer was faster or jkopt missed a check",
    )
    mode.add_argument(
        "--require-dominance",
        action="store_true",
        help="fail on any unresolved case, using all available MILP resource metrics",
    )
    parser.add_argument(
        "--suite", action="append", help="limit output to named archives"
    )
    options = parser.parse_args()
    failed = False
    requested = set(options.suite or [])
    seen = set()
    resources = options.resources
    multi = resources or options.quality
    if options.require_dominance:
        print(
            "suite",
            "peer",
            "manifest",
            "name",
            "reason",
            "jkopt_s",
            "peer_s",
            "jkopt_wall_s",
            "jkopt_peak_mib",
            "peer_wall_s",
            "peer_peak_mib",
            sep="\t",
        )
    elif options.losses:
        print(
            "suite", "peer", "manifest", "name", "reason", "jkopt_s", "peer_s", sep="\t"
        )
    else:
        print(
            "suite",
            "peer",
            "models",
            "jkopt",
            "peer_checked",
            "both",
            "dominates" if multi else "faster",
            "dominated" if multi else "slower",
            "incomparable_or_tied" if multi else ("overlap" if options.ranges else "tied"),
            "license_exclusions",
            sep="\t",
        )
    for args in [
        ("miplib-audit-reference", "jkopt", 1),
        ("miplib-full", "jkopt", 1),
        ("cblib-audit-timeouts", "jkopt", 2),
        ("maros-audit-timeouts", "jkopt", 2),
        ("cblib-audit-retest", "jkopt", 5),
        ("cblib-full", "jkopt", 2),
        ("miplib-audit-retest", "jkopt", 5),
        ("miplib-holdout", "jkopt", 1),
        ("generated-fresh-audit", "auto", 4),
        ("maros-equality-focus", "jkopt", 5),
        ("maros-price-focus", "jkopt", 5),
        ("maros-price-full", "jkopt", 5),
        ("maros-endpoint-focus", "jkopt", 5),
        ("maros-endpoint-full", "jkopt", 5),
        ("maros-curvature-focus", "jkopt", 5),
        ("maros-curvature-full", "jkopt", 5),
        ("maros-centering-focus", "jkopt", 5),
        ("maros-centering-full", "jkopt", 5),
        ("maros-coupling-focus", "jkopt", 7),
        ("maros-storage-full", "jkopt", 5),
        ("maros-storage-focus", "jkopt", 5),
        ("maros-storage-retest", "jkopt", 9),
        ("maros-reservation", "jkopt", 9),
        ("maros-condensed", "jkopt", 5),
        ("maros-condensed-focus", "jkopt", 25),
        ("maros-condensed-strict", "jkopt", 11),
        ("maros-condensed-repeat", "jkopt", 21),
        ("maros-ldlt", "jkopt", 5),
        ("maros-ldlt-focus", "jkopt", 17),
        ("maros-ldlt-repeat", "jkopt", 25),
        ("maros-rows", "jkopt", 5),
        ("maros-rows-focus", "jkopt", 15),
        ("maros-rows-repeat", "jkopt", 21),
        ("maros-scaling", "jkopt", 5),
        ("maros-scaling-focus", "jkopt", 13),
        ("maros-scaling-inline", "jkopt", 13),
        ("maros-scaling-repeat", "jkopt", 9),
        ("maros-active", "jkopt", 5),
        ("maros-active-focus", "jkopt", 11),
        ("maros-active-strict", "jkopt", 5),
        ("maros-active-repeat", "jkopt", 15),
        ("maros-accuracy-repeat", "jkopt", 7),
        ("maros-accuracy", "jkopt", 3),
        ("maros-accuracy-focus", "jkopt", 9),
        ("netlib-repeat", "auto", 3),
        ("netlib-steps", "auto", 3),
        ("maros-margins-repeat", "jkopt", 3),
        ("maros-margins-focus", "jkopt", 9),
        ("maros-margins", "jkopt", 3),
        ("maros-refinement-focus", "jkopt", 9),
        ("netlib-trials", "auto", 3),
        ("netlib-green", "auto", 7),
        ("maros-refinement", "jkopt", 3),
        ("maros-sparse-focus", "jkopt", 5),
        ("maros-sparse-full", "jkopt", 5),
        ("netlib-adaptive-full", "auto", 5),
        ("maros-flow-focus", "jkopt", 5),
        ("maros-flow-full", "jkopt", 5),
        ("maros-adaptive-focus", "jkopt", 5),
        ("maros-adaptive-full", "jkopt", 5),
        ("maros-structured-focus", "jkopt", 5),
        ("maros-structured-retest", "jkopt", 11),
        ("maros-structured-full", "jkopt", 2),
        ("maros-projection-focus", "jkopt", 7),
        ("maros-projection-repeat", "jkopt", 7),
        ("maros-projection-full", "jkopt", 2),
        ("maros-full", "jkopt", 2),
        ("maros-audit-retest", "jkopt", 5),
        ("netlib-audit-retest", "auto", 5),
        ("generated-audit-retest", "auto", 8),
        ("netlib-highs-full", "auto", 3),
        ("generated-highs-full", "auto", 4),
        ("netlib-pairs", "final", 3),
        ("netlib", "auto", 2),
        ("generated", "auto", 2),
        ("compact", "jkopt", 1),
        ("paths", "jkopt", 3),
        ("maros", "jkopt", 1),
        ("cblib", "jkopt", 1),
        ("compact-update", "jkopt", 1),
        ("allocations", "jkopt", 3),
        ("maros-load", "jkopt", 2),
        ("maros-update", "jkopt", 2),
        ("maros-five", "jkopt", 2),
        ("maros-retest", "jkopt", 5),
        ("cblib-update", "after", 1),
        ("netlib-pricing", "auto", 2),
        ("netlib-unboxed-guard", "auto", 12),
        ("netlib-unboxed-controls", "auto", 12),
        ("netlib-short-row-controls", "auto", 12),
        ("netlib-screened", "auto", 2),
        ("netlib-screened-all", "auto", 12),
        ("generated-screened-cascade", "auto", 8),
        ("generated-screened-signed", "auto", 4),
        ("generated-screened-large", "auto", 4),
        ("generated-screened-controls", "auto", 4),
        ("generated-screened-chains", "auto", 4),
        ("generated-screened-replay", "auto", 4),
        ("generated-screened-holdout", "auto", 4),
        ("netlib-packed-eta-controls", "auto", 12),
        ("netlib-packed-eta", "auto", 2),
        ("netlib-packed-eta-focus", "auto", 12),
        ("netlib-packed-eta-retest", "auto", 12),
        ("netlib-packed-eta-margin", "auto", 48),
        ("netlib-packed-eta-large", "auto", 8),
        ("netlib-packed-eta-all", "auto", 12),
        ("generated-packed-eta-cascade", "auto", 8),
        ("generated-packed-eta-projection", "auto", 12),
        ("generated-packed-eta-signed", "auto", 4),
        ("generated-packed-eta-large", "auto", 4),
        ("generated-packed-eta-controls", "auto", 4),
        ("netlib-short-row", "auto", 2),
        ("netlib-short-row-focus", "auto", 12),
        ("netlib-short-row-retest", "auto", 12),
        ("netlib-short-row-margin", "auto", 48),
        ("netlib-short-row-large", "auto", 8),
        ("netlib-short-row-all", "auto", 12),
        ("generated-short-row-cascade", "auto", 8),
        ("generated-short-row-projection", "auto", 12),
        ("generated-short-row-signed", "auto", 4),
        ("generated-short-row-large", "auto", 4),
        ("generated-short-row-controls", "auto", 4),
        ("netlib-unboxed", "auto", 2),
        ("netlib-unboxed-focus", "auto", 12),
        ("netlib-unboxed-retest", "auto", 12),
        ("netlib-unboxed-all", "auto", 12),
        ("generated-unboxed-signed", "auto", 4),
        ("generated-unboxed-large", "auto", 4),
        ("generated-unboxed-controls", "auto", 4),
        ("netlib-forcing", "auto", 2),
        ("netlib-forcing-controls", "auto", 12),
        ("netlib-forcing-focus", "auto", 12),
        ("netlib-forcing-retest", "auto", 12),
        ("netlib-forcing-all", "auto", 12),
        ("generated-forcing-signed", "auto", 4),
        ("generated-forcing-large", "auto", 4),
        ("generated-forcing-controls", "auto", 4),
        ("netlib-triangular", "auto", 2),
        ("netlib-triangular-focus", "auto", 12),
        ("netlib-triangular-retest", "auto", 12),
        ("netlib-triangular-all", "auto", 12),
        ("generated-triangular-signed", "auto", 4),
        ("generated-triangular-large", "auto", 4),
        ("generated-triangular-controls", "auto", 4),
        ("netlib-active", "auto", 2),
        ("netlib-active-retest", "auto", 12),
        ("netlib-active-all", "auto", 12),
        ("generated-active-signed", "auto", 8),
        ("generated-active-large", "auto", 8),
        ("generated-active-repeat", "auto", 8),
        ("generated-active-scale", "auto", 4),
        ("generated-active-stress", "auto", 4),
        ("generated-active-long", "auto", 1),
        ("generated-active-controls", "auto", 4),
        ("netlib-packedrows", "auto", 2),
        ("netlib-packedrows-next", "auto", 8),
        ("netlib-packedrows-focus", "auto", 8),
        ("netlib-packedrows-peer", "auto", 4),
        ("netlib-packedrows-retest", "auto", 12),
        ("generated-packedrows-peer", "auto", 4),
        ("generated-packedrows-narrow", "auto", 8),
        ("generated-packedrows-fresh", "auto", 8),
        ("generated-packedrows-mixed", "auto", 8),
        ("generated-packedrows-held", "auto", 8),
        ("generated-packedrows-seeds", "auto", 4),
        ("generated-packedrows-repeat", "auto", 4),
        ("generated-packedrows-small", "auto", 8),
        ("netlib-packedrows-all", "auto", 12),
        ("netlib-packedrows-controls", "auto", 12),
        ("generated-packedrows-unseen", "auto", 8),
        ("netlib-seeded", "auto", 2),
        ("netlib-seeded-next", "auto", 8),
        ("netlib-seeded-focus", "auto", 8),
        ("netlib-seeded-peer", "auto", 4),
        ("netlib-seeded-retest", "auto", 12),
        ("generated-seeded-peer", "auto", 4),
        ("generated-seeded-narrow", "auto", 8),
        ("generated-seeded-fresh", "auto", 8),
        ("generated-seeded-mixed", "auto", 8),
        ("generated-seeded-held", "auto", 8),
        ("generated-seeded-seeds", "auto", 4),
        ("generated-seeded-repeat", "auto", 4),
        ("generated-seeded-small", "auto", 8),
        ("netlib-seeded-all", "auto", 12),
        ("netlib-seeded-controls", "auto", 12),
        ("netlib-margin", "auto", 2),
        ("netlib-margin-next", "auto", 8),
        ("netlib-margin-focus", "auto", 8),
        ("netlib-margin-peer", "auto", 4),
        ("netlib-margin-retest", "auto", 12),
        ("generated-margin-peer", "auto", 4),
        ("generated-margin-narrow", "auto", 8),
        ("generated-margin-fresh", "auto", 8),
        ("generated-margin-mixed", "auto", 8),
        ("generated-margin-held", "auto", 8),
        ("generated-margin-seeds", "auto", 4),
        ("generated-margin-repeat", "auto", 4),
        ("generated-margin-small", "auto", 8),
        ("netlib-margin-all", "auto", 12),
        ("netlib-margin-controls", "auto", 12),
        ("netlib-monotone", "auto", 2),
        ("netlib-monotone-next", "auto", 8),
        ("netlib-monotone-focus", "auto", 8),
        ("netlib-monotone-peer", "auto", 4),
        ("netlib-monotone-retest", "auto", 12),
        ("netlib-monotone-controls", "auto", 12),
        ("generated-monotone-peer", "auto", 4),
        ("generated-monotone-narrow", "auto", 8),
        ("generated-monotone-fresh", "auto", 8),
        ("generated-monotone-mixed", "auto", 8),
        ("generated-monotone-held", "auto", 8),
        ("generated-monotone-seeds", "auto", 4),
        ("generated-monotone-repeat", "auto", 4),
        ("generated-monotone-small", "auto", 8),
        ("netlib-weights", "auto", 2),
        ("netlib-weights-next", "auto", 8),
        ("netlib-weights-focus", "auto", 8),
        ("netlib-weights-peer", "auto", 4),
        ("netlib-weights-retest", "auto", 12),
        ("netlib-weights-slowdowns", "auto", 12),
        ("netlib-weights-controls", "auto", 12),
        ("generated-weights-peer", "auto", 4),
        ("generated-weights-narrow", "auto", 8),
        ("generated-weights-fresh", "auto", 8),
        ("generated-weights-mixed", "auto", 8),
        ("generated-weights-held", "auto", 8),
        ("generated-weights-seeds", "auto", 4),
        ("generated-weights-repeat", "auto", 4),
        ("generated-weights-small", "auto", 8),
        ("netlib-thin", "auto", 2),
        ("netlib-thin-next", "auto", 8),
        ("netlib-thin-focus", "auto", 8),
        ("netlib-thin-peer", "auto", 4),
        ("netlib-thin-retest", "auto", 12),
        ("netlib-thin-slowdowns", "auto", 12),
        ("generated-thin-peer", "auto", 4),
        ("generated-thin-narrow", "auto", 8),
        ("generated-thin-fresh", "auto", 8),
        ("generated-thin-mixed", "auto", 8),
        ("generated-thin-held", "auto", 8),
        ("generated-thin-seeds", "auto", 4),
        ("generated-thin-repeat", "auto", 4),
        ("generated-thin-small", "auto", 8),
        ("netlib-wide", "auto", 2),
        ("netlib-wide-next", "auto", 8),
        ("netlib-wide-focus", "auto", 8),
        ("netlib-wide-peer", "auto", 4),
        ("netlib-wide-retest", "auto", 12),
        ("generated-wide-peer", "auto", 4),
        ("generated-wide-narrow", "auto", 8),
        ("generated-wide-fresh", "auto", 8),
        ("generated-wide-mixed", "auto", 8),
        ("generated-wide-held", "auto", 8),
        ("generated-wide-seeds", "auto", 4),
        ("netlib-balance", "auto", 2),
        ("netlib-balance-slow", "auto", 8),
        ("netlib-balance-focus", "auto", 8),
        ("netlib-balance-peer", "auto", 4),
        ("netlib-balance-retest", "auto", 12),
        ("generated-balance-peer", "auto", 4),
        ("generated-balance-narrow", "auto", 8),
        ("generated-balance-fresh", "auto", 8),
        ("generated-balance-mixed", "auto", 8),
        ("generated-balance-held", "auto", 8),
        ("generated-balance-seeds", "auto", 4),
        ("netlib-corner", "auto", 2),
        ("netlib-corner-large", "auto", 4),
        ("netlib-corner-slow", "auto", 8),
        ("netlib-corner-focus", "auto", 8),
        ("netlib-corner-peer", "auto", 4),
        ("netlib-corner-retest", "auto", 12),
        ("generated-corner-peer", "auto", 4),
        ("generated-corner-narrow", "auto", 8),
        ("generated-corner-fresh", "auto", 8),
        ("generated-corner-mixed", "auto", 8),
        ("generated-corner-held", "auto", 8),
        ("generated-corner-seeds", "auto", 4),
        ("netlib-presolve", "auto", 2),
        ("netlib-presolve-focus", "auto", 8),
        ("netlib-presolve-peer", "auto", 4),
        ("netlib-presolve-retest", "auto", 12),
        ("generated-presolve-peer", "auto", 4),
        ("generated-presolve-narrow", "auto", 8),
        ("generated-presolve-fresh", "auto", 8),
        ("generated-presolve-mixed", "auto", 8),
        ("netlib-starts", "auto", 2),
        ("netlib-starts-focus", "auto", 8),
        ("netlib-starts-peer", "auto", 4),
        ("netlib-starts-retest", "auto", 16),
        ("generated-starts-peer", "auto", 4),
        ("generated-starts-narrow", "auto", 8),
        ("generated-starts-fresh", "auto", 8),
        ("netlib-rows-pilot", "auto", 8),
        ("netlib-rows", "auto", 2),
        ("netlib-rows-focus", "auto", 8),
        ("netlib-rows-peer", "auto", 4),
        ("generated-rows-peer", "auto", 4),
        ("generated-narrow-before", "auto", 4),
        ("generated-narrow", "auto", 4),
        ("generated-narrow-retest", "auto", 16),
        ("netlib-rows-retest", "auto", 16),
        ("netlib-advance", "auto", 2),
        ("netlib-transpose", "auto", 6),
        ("netlib-advance-peer", "auto", 4),
        ("netlib-advance-retest", "auto", 16),
        ("generated-advance-peer", "auto", 4),
        ("compact-advance", "jkopt", 1),
        ("assignment-gurobi", "jkopt", 2),
        ("netlib-gurobi", "auto", 4),
        ("generated-gurobi", "auto", 4),
        ("compact-gurobi", "jkopt", 1),
        ("compact-retest", "jkopt", 3),
        ("timing-gurobi", "jkopt", 1),
        ("allocations-gurobi", "jkopt", 1),
    ]:
        if requested and args[0] not in requested:
            continue
        has_resources = args[0] in (
            "miplib-audit-reference",
            "miplib-full",
            "miplib-audit-retest",
            "miplib-holdout",
            "compact",
            "compact-update",
            "compact-advance",
            "paths",
            "allocations",
            "compact-gurobi",
            "compact-retest",
            "timing-gurobi",
            "allocations-gurobi",
        )
        if options.quality and not args[0].startswith(("netlib", "generated", "maros", "cblib")):
            continue
        if resources and not has_resources:
            continue
        seen.add(args[0])
        for result in compare(
            *args,
            resources=has_resources and (resources or options.require_dominance),
            quality=options.quality,
            ranges=options.ranges,
            losses=options.losses,
            strict=options.require_dominance,
        ):
            failed |= options.require_dominance
            print(*result, sep="\t")
    if requested - seen:
        parser.error(f"unknown or inapplicable suites: {sorted(requested - seen)}")
    if failed:
        raise SystemExit(1)
