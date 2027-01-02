"""Rotate fresh MILP workers against reference optima and the original MPS rows."""

import argparse
import csv
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def highs_objective(text):
    """Solve an independent numerical reference with no objective gap allowance."""
    import highspy

    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "reference.mps"
        path.write_text(text)
        reference = highspy.Highs()
        reference.silent()
        reference.setOptionValue("threads", 1)
        reference.setOptionValue("mip_feasibility_tolerance", 1e-10)
        reference.setOptionValue("primal_feasibility_tolerance", 1e-10)
        reference.setOptionValue("dual_feasibility_tolerance", 1e-10)
        reference.setOptionValue("mip_rel_gap", 0)
        reference.setOptionValue("mip_abs_gap", 0)
        if reference.readModel(str(path)) != highspy.HighsStatus.kOk:
            raise ValueError("invalid reference input")
        reference.run()
        if reference.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError("unclosed reference")
        return reference.getObjectiveValue()


def seeded_panel(generate, optimum):
    """Pair each generated instance with its exact optimum, one seed at a time."""
    def panel(suite, seed, count):
        for k in range(seed, seed + count):
            case = generate(k, suite)
            yield k, case, optimum(case)

    return panel


def panel_options(description, suites, seed):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("binaries", type=Path, nargs="+")
    parser.add_argument("--suite", choices=suites, default=suites[0])
    parser.add_argument("--seed", type=int, default=seed)
    parser.add_argument("--count", type=int, default=24)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--orders", nargs="+", default=["original", "reverse"])
    parser.add_argument("--nodes", type=int, nargs="+", default=[1, 100000])
    opts = parser.parse_args()
    if min(opts.count, opts.rounds, *opts.nodes) < 1:
        parser.error("counts, rounds and node limits must be positive")
    for label in opts.orders:
        if label not in ("original", "reverse"):
            try:
                int(label)
            except ValueError:
                parser.error("orders must be original, reverse or an integer seed")
    return opts


RESULT_FIELDS = (
    "order",
    "node_limit",
    "round",
    "position",
    "build",
    "exact",
    "status",
    "objective",
    "bound",
    "gap",
    "nodes",
    "iterations",
    "first_incumbent_s",
    "solve_s",
    "wall_s",
    "peak_mib",
    "residual",
    "root_bound",
    "strengthened_bound",
    "verified",
    "accepted",
    "check",
)


def run_panel(opts, cases, mps, dimensions, *, reference_field="exact", counters=False):
    """Use None for a proven empty feasible set, never for a missing reference."""
    from compare_miplib import solve_checked

    builds = [p.resolve() for p in opts.binaries]
    errors = 0
    out = None
    columns = list(RESULT_FIELDS)
    if counters:
        columns.extend(("instructions", "cycles"))
    columns[columns.index("exact")] = reference_field
    for seed, case, value in cases(opts.suite, opts.seed, opts.count):
        fields = dimensions(case)
        if out is None:
            out = csv.DictWriter(
                sys.stdout,
                ("suite", "seed", *fields, *columns),
                delimiter="\t",
                lineterminator="\n",
                restval="-",
                extrasaction="ignore",
            )
            out.writeheader()
        reference = {
            "status": "inf" if value is None else "opt",
            # A printed reference gets half a unit of its last digit in
            # audit(). Keep all 17 significant digits even for values
            # such as 1.5, where trimming zeros would allow 0.05 of error.
            "objective": "" if value is None else format(float(value), ".16e"),
            "original": mps(case),
        }
        for label in opts.orders:
            if label == "original":
                text = reference["original"]
            else:
                text = mps(case, label if label == "reverse" else int(label))
            with TemporaryDirectory() as work:
                path = Path(work) / "model.mps"
                path.write_text(text)
                for cap_id, nodes in enumerate(opts.nodes):
                    for repeat in range(opts.rounds):
                        for pos in range(len(builds)):
                            index = (pos + seed + repeat) % len(builds)
                            point = path.with_name(
                                f"point-{cap_id}-{repeat}-{index}.tsv"
                            )
                            result = solve_checked(
                                builds[index], path, reference, nodes, point, counters=counters
                            )
                            errors += bool(result["check"])
                            result.update(
                                fields,
                                suite=opts.suite,
                                seed=seed,
                                order=label,
                                node_limit=nodes,
                                round=repeat + 1,
                                position=pos + 1,
                                build=index,
                                check=result["check"] or "-",
                            )
                            result[reference_field] = "inf" if value is None else str(value)
                            out.writerow(result)
                            sys.stdout.flush()
    if errors:
        raise SystemExit(f"{errors} failed claims")
