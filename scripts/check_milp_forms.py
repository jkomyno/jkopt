# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Replay the frozen MILP sample, timing one CPU thread and checking both references."""

import argparse
import csv
import hashlib
import io
import json
import os
import re
import sys
import tempfile
from contextlib import redirect_stdout
from functools import lru_cache
from pathlib import Path

import check_optional_paths
import check_schedule_sample
import check_slack_steps
from mps_forms import add_copies, add_objective, add_slacks, reindex, signature, vary
from mps_order import reorder_columns, reorder_rows
from mps_prices import restore_prices, transfer_prices
from report_miplib import TOL, audit, reference_rows
from report_miplib_progress import BENCH, ROOT, manifest

SAMPLE = BENCH / "results/sampling/2026-12-25/rows.jsonl"
TRANSFER = ("transfer-dev", "transfer-holdout")
SLACK_FORMS = ("slack", "expanded", "mixed", "mixed-objective")
COMPLEMENTED = ("complement", "mixed-complement")
REPRICED = ("prices", "mixed-prices", "combined")
COPIED = ("copies", "units", "mixed-copies", "mixed-prices", "mixed-units", "combined")
RECOURSE = ("recourse-sample", "recourse-holdout", "recourse-stress", "recourse-validation")
GENERAL_ONLY = ("origins", "positive-origins")
ORIGINS = (*GENERAL_ONLY, "mixed-origins", "combined")
SHIFTED = ("shifted", "mixed-shifted", "mixed-copies", "mixed-prices", "mixed-units", *ORIGINS)
PROJECTED = (*SLACK_FORMS, "objective", *COMPLEMENTED, *SHIFTED, "copies", "units", "prices")
GENERATED = (
    "generated",
    "delivery",
    "shipments",
    "shipment-crossings",
    "fleet",
    "volume",
    "horizon",
    "long-fleet",
    "fleet-pools",
    "fleet-busy",
    "scaled-fleet",
    "renewal",
    "limits",
    "cycles",
    "stock-cycles",
    "supplier-choices",
    "stock-incentives",
    "split-bills",
    "switch-paths",
    "branched-paths",
    "mesh-paths",
    "covers",
    "grouped-covers",
    "overlap-covers",
    "linked-covers",
    "penalty-small",
    "penalty-groups",
    "inventory",
    "stock-prices",
    "shared-lots",
    "line-balance",
    "bottlenecks",
    "early-orders",
    "purchases",
    "networks",
    "signed-orders",
    "allowances",
    "returns",
    "line-units",
    "setup-prices",
    "horizons",
    "ties-short",
    "ties-medium",
    "ties-long",
    "ties-dense",
    "line-prices",
    "line-profiles",
    "stock-bands",
    "local-costs",
    "costed-covers",
    "adjacent-covers",
    "tree-choices",
    "peak-loads",
    "capacity-choices",
    "interval-tilings",
    "schedule-small",
    "spacing",
    "separations",
    "affine-separations",
    "dependencies",
    "load-moves",
    "full-cases",
    "transport",
    "lanes",
    "scaled-transport",
    "large-transport",
    "branches",
    "long-branches",
    "terminals",
    "distribution",
    "sequences",
    "job-starts",
    "start-windows",
    "selections",
    "selection-limits",
    "parity-costs",
    "parity-paths",
    "parity-strips",
    *check_optional_paths.PANELS,
    *check_slack_steps.PANELS,
    "products",
    "weighted-products",
    "overloads",
    "allocations",
    "large-allocations",
    "group-costs",
    "partitions",
    "shifts",
    "large-shifts",
    "irregular-shifts",
    "spanning-shifts",
    "ramp-choices",
    "ramp-units",
    "ramp-permits",
    "reserves",
    "lot-network",
    "fleet-stock",
    "extended-stock",
    "fleet-discounts",
    "same-day",
)
FIELDS = (
    "round",
    "form",
    "order",
    "manifest",
    "name",
    "build",
    "position",
    "status",
    "reference_status",
    "reference",
    "audited_reference",
    "sense",
    "objective",
    "bound",
    "gap",
    "residual",
    "nodes",
    "iterations",
    "node_limit",
    "limit_s",
    "tolerance",
    "instructions",
    "cycles",
    "peak_mib",
    "first_incumbent_s",
    "solve_s",
    "wall_s",
    "accepted",
    "audited",
    "check",
    "audited_check",
    "detail",
    "complemented",
)


def fields_for(style):
    fields = (*FIELDS, "translated") if style in SHIFTED else FIELDS
    if style in ORIGINS:
        fields = (*fields, "general_shifts")
    fields = (*fields, "copies") if style in COPIED else fields
    return (*fields, "repriced") if style in REPRICED else fields


def generated(seed, count, panel="generated"):
    """Use generated instances with independently enumerated optima."""
    import check_balances
    import check_batches
    import check_depots
    import check_networks
    import check_renewals
    import check_start_choices

    families = (
        (check_balances, "small"),
        (check_batches, "limited"),
        (check_depots, "dense"),
        (check_depots, "sparse"),
        (check_networks, "cycle"),
        (check_renewals, "ageing"),
        (check_start_choices, "direct-windows"),
        (check_start_choices, "peak-windows"),
    )
    if panel in ("transport", "lanes", "scaled-transport"):
        import check_transport

        suites = {
            "transport": check_transport.SUITES,
            "lanes": check_transport.EXTENDED,
            "scaled-transport": check_transport.SUITES + check_transport.EXTENDED,
        }[panel]
        families = [(check_transport, suite) for suite in suites]
    elif panel == "same-day":
        import check_same_day

        families = [(check_same_day, suite) for suite in check_same_day.SUITES]
    elif panel in ("fleet-stock", "extended-stock"):
        import check_fleet_stock

        suites = check_fleet_stock.SUITES if panel == "fleet-stock" else check_fleet_stock.EXTENDED
        families = [(check_fleet_stock, suite) for suite in suites]
    elif panel == "fleet-discounts":
        import check_fleet_discounts as discounts

        families = [(discounts, suite) for suite in discounts.SUITES]
    elif panel == "lot-network":
        import check_lot_network

        families = [(check_lot_network, suite) for suite in check_lot_network.SUITES]
    elif panel == "reserves":
        families = [
            (check_depots, suite) for suite in ("dense-reserves", "sparse-reserves")
        ]
    elif panel in ("branches", "long-branches", "terminals", "distribution"):
        import check_branch_flows as routes

        suites = {
            "branches": routes.SMALL,
            "long-branches": routes.LARGE,
            "terminals": routes.TERMINALS,
            "distribution": routes.DISTRIBUTION,
        }[panel]
        families = [(routes, suite) for suite in suites]
    elif panel in ("ramp-choices", "ramp-units", "ramp-permits"):
        import check_ramp_choices as ramps

        suites = ramps.PERMITS if panel == "ramp-permits" else ramps.SUITES
        families = [(ramps, suite) for suite in suites]
    elif panel in ("shifts", "large-shifts", "irregular-shifts", "spanning-shifts"):
        import check_shift_windows as shifts

        suites = {
            "shifts": shifts.SUITES,
            "large-shifts": shifts.LARGE,
            "irregular-shifts": shifts.IRREGULAR,
            "spanning-shifts": shifts.SPANNING,
        }[panel]
        families = [(shifts, suite) for suite in suites]
    elif panel in ("allocations", "large-allocations"):
        import check_fairness as fair

        suites = fair.SUITES if panel == "allocations" else fair.LARGE
        families = [(fair, suite) for suite in suites]
    elif panel == "overloads":
        import check_overloads

        families = [(check_overloads, suite) for suite in check_overloads.SUITES]
    elif panel == "weighted-products":
        import check_weighted_products as weighted

        families = [(weighted, suite) for suite in weighted.SUITES]
    elif panel == "products":
        import check_product_bounds as products

        families = [(products, suite) for suite in products.SUITES]
    elif panel in ("parity-costs", "parity-paths", "parity-strips"):
        import check_parity_costs

        suites = {
            "parity-costs": check_parity_costs.SUITES,
            "parity-paths": check_parity_costs.SPARSE,
            "parity-strips": check_parity_costs.STRIPS,
        }[panel]
        families = [(check_parity_costs, suite) for suite in suites]
    elif panel in check_optional_paths.PANELS:
        families = [
            (check_optional_paths, suite) for suite in check_optional_paths.PANELS[panel]
        ]
    elif panel in check_slack_steps.PANELS:
        families = [(check_slack_steps, suite) for suite in check_slack_steps.suites(panel)]
    elif panel in ("selections", "selection-limits"):
        import check_selections as choices

        suites = choices.SUITES if panel == "selections" else choices.LIMITS
        families = [(choices, suite) for suite in suites]
    elif panel in ("job-starts", "start-windows"):
        import check_job_starts

        suites = (
            check_job_starts.SUITES
            if panel == "job-starts"
            else check_job_starts.WINDOWS
        )
        families = [(check_job_starts, suite) for suite in suites]
    elif panel == "sequences":
        import check_merges

        families = [(check_merges, suite) for suite in check_merges.SUITES]
    elif panel in ("group-costs", "partitions"):
        import check_group_costs as costs

        suites = costs.PARTITIONS if panel == "partitions" else costs.SUITES
        families = [(costs, suite) for suite in suites]
    elif panel == "large-transport":
        import check_transport_scale

        families = [
            (check_transport_scale, suite) for suite in check_transport_scale.SHAPES
        ]
    elif panel == "full-cases":
        import check_full_cases

        families = [(check_full_cases, suite) for suite in check_full_cases.SUITES]
    elif panel == "load-moves":
        import check_load_moves

        families = [(check_load_moves, suite) for suite in check_load_moves.SUITES]
    elif panel == "spacing":
        import check_spacing

        families = [(check_spacing, suite) for suite in check_spacing.SUITES]
    elif panel == "separations":
        import check_separations

        families = [(check_separations, suite) for suite in check_separations.SUITES]
    elif panel == "affine-separations":
        import check_affine_separations

        families = [(check_affine_separations, suite) for suite in check_affine_separations.SUITES]
    elif panel == "dependencies":
        import check_dependencies

        families = [(check_dependencies, suite) for suite in check_dependencies.SUITES]
    elif panel == "interval-tilings":
        import check_interval_tilings

        families = [(check_interval_tilings, suite) for suite in check_interval_tilings.SUITES]
    elif panel == "schedule-small":
        families = [(check_schedule_sample, suite) for suite in check_schedule_sample.GRIDS]
    elif panel == "capacity-choices":
        import check_capacity_choices

        families = [(check_capacity_choices, suite) for suite in check_capacity_choices.SUITES]
    elif panel == "peak-loads":
        import check_peak_loads

        families = [(check_peak_loads, suite) for suite in check_peak_loads.SUITES]
    elif panel == "tree-choices":
        import check_tree_choices

        families = [(check_tree_choices, suite) for suite in check_tree_choices.SUITES]
    elif panel == "adjacent-covers":
        import check_adjacent_covers

        families = [(check_adjacent_covers, suite) for suite in check_adjacent_covers.SUITES]
    elif panel == "costed-covers":
        import check_costed_covers

        families = [(check_costed_covers, suite) for suite in check_costed_covers.SUITES]
    elif panel == "line-balance":
        import check_line_balance

        families = [(check_line_balance, suite) for suite in check_line_balance.SUITES]
    elif panel == "bottlenecks":
        import check_bottlenecks

        families = [(check_bottlenecks, suite) for suite in check_bottlenecks.SUITES]
    elif panel == "early-orders":
        import check_early_orders

        families = [(check_early_orders, suite) for suite in check_early_orders.SUITES]
    elif panel in ("purchases", "networks"):
        import check_purchases

        suites = (
            check_purchases.NETWORKS if panel == "networks" else check_purchases.SUITES
        )
        families = [(check_purchases, suite) for suite in suites]
    elif panel in ("signed-orders", "allowances", "returns"):
        import check_signed_orders

        suites = {
            "signed-orders": check_signed_orders.SUITES,
            "allowances": check_signed_orders.FEES,
            "returns": check_signed_orders.RETURNS,
        }[panel]
        families = [(check_signed_orders, suite) for suite in suites]
    elif panel == "line-units":
        import check_line_units

        families = [(check_line_units, suite) for suite in check_line_units.SUITES]
    elif panel == "horizons" or panel.startswith("ties-"):
        import check_horizons

        suites = check_horizons.SUITES
        if panel != "horizons":
            size = panel.removeprefix("ties-")
            suites = [f"{size}-{kind}" for kind in check_horizons.KINDS]
        families = [(check_horizons, suite) for suite in suites]
    elif panel == "setup-prices":
        import check_setup_prices

        families = [(check_setup_prices, suite) for suite in check_setup_prices.SUITES]
    elif panel == "local-costs":
        import check_local_costs

        families = [(check_local_costs, suite) for suite in check_local_costs.SUITES]
    elif panel == "stock-bands":
        import check_stock_bands

        families = [(check_stock_bands, suite) for suite in check_stock_bands.SUITES]
    elif panel == "line-profiles":
        import check_line_profiles

        families = [(check_line_profiles, suite) for suite in check_line_profiles.SUITES]
    elif panel == "line-prices":
        import check_line_prices

        families = [(check_line_prices, suite) for suite in check_line_prices.SUITES]
    elif panel == "shared-lots":
        import check_shared_lots

        families = [(check_shared_lots, suite) for suite in check_shared_lots.SUITES]
    elif panel in ("inventory", "stock-prices"):
        import check_lot_flows

        suites = (
            check_lot_flows.SUITES
            if panel == "inventory"
            else check_lot_flows.PRICE_SUITES
        )
        families = [(check_lot_flows, suite) for suite in suites]
    elif panel in ("stock-cycles", "supplier-choices", "stock-incentives", "split-bills"):
        import check_stock_cycles as stock

        suites = {
            "stock-cycles": stock.SUITES,
            "supplier-choices": stock.EXCLUSIVE,
            "stock-incentives": stock.SIGNED,
            "split-bills": stock.SPLIT,
        }[panel]
        families = [(stock, suite) for suite in suites]
    elif panel in ("covers", "grouped-covers", "overlap-covers", "linked-covers"):
        import check_switch_covers as covers

        suites = {
            "covers": covers.SMALL,
            "grouped-covers": covers.GROUPED,
            "overlap-covers": covers.OVERLAP,
            "linked-covers": covers.LINKED,
        }[panel]
        families = [(covers, suite) for suite in suites]
    elif panel in ("penalty-small", "penalty-groups"):
        import check_penalties as penalties

        suites = penalties.SMALL if panel == "penalty-small" else penalties.GROUPS
        families = [(penalties, suite) for suite in suites]
    elif panel in ("switch-paths", "branched-paths", "mesh-paths"):
        import check_switch_paths as paths

        suites = {
            "switch-paths": paths.PATHS,
            "branched-paths": paths.BRANCHED,
            "mesh-paths": paths.MESH,
        }[panel]
        families = [(paths, suite) for suite in suites]
    elif panel == "cycles":
        families = [(check_networks, suite) for suite in check_networks.CYCLES]
    elif panel == "limits":
        import check_shared_limits

        families = [
            (check_shared_limits, suite) for suite in check_shared_limits.SUITES
        ]
    elif panel == "renewal":
        families = [(check_renewals, suite) for suite in check_renewals.SUITES]
    elif panel in ("shipments", "shipment-crossings"):
        import check_shipments as source

        suites = source.SUITES if panel == "shipments" else source.CROSSINGS
        families = [(source, suite) for suite in suites]
    elif panel == "delivery":
        import check_backlogs
        import check_supply

        families = [
            *((check_supply, suite) for suite in check_supply.SUITES),
            *((check_backlogs, suite) for suite in ("single", "shared", "exclusive")),
        ]
    elif panel in (
        "volume", "fleet", "horizon", "long-fleet", "scaled-fleet", "fleet-pools", "fleet-busy",
    ):
        if panel == "volume":
            import check_vehicle_volumes as source
        elif panel == "fleet":
            import check_shared_vehicles as source
        else:
            import check_fleet_horizons as source

        if panel == "fleet-busy":
            suites = source.BUSY
        elif panel == "fleet-pools":
            suites = source.POOLS
        elif panel == "long-fleet":
            suites = source.LONG
        elif panel == "scaled-fleet":
            suites = source.SCALED
        else:
            suites = source.SUITES
        families = [(source, suite) for suite in suites]

    for k in range(seed, seed + count):
        for module, suite in families:
            if panel == "products":
                model, value = module.priced(suite, k, k)
            elif panel == "selection-limits":
                model = module.limits(k, suite)
                value = module.minimum(model)
            else:
                model = module.generate(k, suite)
                if panel in ("scaled-transport", "ramp-units"):
                    model = module.scaled(model, k)
                    suite = f"scaled-{suite}"
                value = module.optimum(model)
            if panel == "scaled-fleet":
                model, factor = module.scaled(model, k)
                value *= factor
                suite = f"scaled-{suite}"
            name = suite
            if panel != "generated":
                name = f"{module.__name__.removeprefix('check_')}-{suite}"
            empty = value is None and panel in (
                "selection-limits", "stock-bands", "local-costs", "lot-network"
            )
            reference = {
                "manifest": "generated",
                "name": f"{name}-{k}",
                "status": "inf" if empty else "opt",
                "objective": "" if empty else format(float(value), ".17g"),
                "original": module.mps(model),
            }
            yield reference, reference


# The solver and heap replays visit thousands of the same seeds
# in separate suites. Keep their small immutable answers across
# suites, with a bound for long-lived reporting processes.
@lru_cache(maxsize=16_384)
def _reference_batch(seed, panel):
    # Every form and every LP cap of a generated problem share the same
    # independently computed answers. Keep only the scores for one seed
    # per entry. Regenerate the actual models for every solver run.
    return tuple(
        (r["name"], r["status"], r["objective"])
        for r, _ in generated(seed, 1, panel)
    )


def generated_references(seed, count, panel):
    for k in range(seed, seed + count):
        for name, status, objective in _reference_batch(k, panel):
            ref = {
                "manifest": "generated", "name": name,
                "status": status, "objective": objective,
            }
            yield ref, ref


def transfer_group(name):
    """Keep obvious relatives together. A prefix cannot identify all related models."""
    prefix = re.match("[a-z]+", name.lower())
    return prefix.group() if prefix else "#"


def transfer_cases(compact, panel):
    # Frozen exclusions let replay work without the input cache. These are all
    # nine pinned MPS files exceeding prepare()'s 128 MiB extraction limit.
    oversized = {
        "neos-5114902-kasavu", "roi5alpha10n8", "s250r10", "s100", "supportcase19",
        "neos-2075418-temuka", "neos-3402454-bohle", "square41", "square47",
    }
    seen = {transfer_group(name) for name in compact}
    cases = {}
    for row in reference_rows(BENCH / "miplib.tsv"):
        name = row["name"]
        if name in compact or name in oversized:
            continue
        group = transfer_group(name)
        # Exclude the two cryptanalysis problems from this transfer study.
        if group == "cryptanalysiskb":
            continue
        key = hashlib.sha256(f"jkopt-milp-transfer-1/{group}".encode()).digest()
        held = group not in seen and key[0] >= 128
        if held == (panel == "transfer-holdout"):
            cases[name] = dict(row, manifest="miplib")
    return cases


def inputs(panel):
    if panel in check_schedule_sample.PANELS:
        return [(record, record) for record in check_schedule_sample.references(panel)]
    if panel in RECOURSE:
        from check_recourse_sample import references

        return [(record, record) for record in references(panel.removeprefix("recourse-"))]
    if panel == "shipment-sample":
        from check_shipment_sample import references

        return [(record, record) for record in references()]
    cases = manifest("compact")
    if panel in TRANSFER:
        cases = transfer_cases(cases, panel)
    if panel == "sample":
        with SAMPLE.open() as f:
            names = [
                (r["suite"], r["instance"])
                for r in map(json.loads, f)
                if r["family"] == "milp" and r["solver"] == "jkopt"
            ]
        if (
            len(names) != 24
            or len(set(names)) != 24
            or any(cases[name]["manifest"] != group for group, name in names)
        ):
            raise ValueError("the archived sample does not match the panel")
        cases = {name: cases[name] for _, name in names}
    exact = {}
    for group in {r["manifest"] for r in cases.values()}:
        for r in reference_rows(BENCH / f"{group}.tsv", exact=True):
            exact[group, r["name"]] = r
    return [(r, exact[r["manifest"], name]) for name, r in cases.items()]


def score(case, run, sign, error):
    problem = error or audit(case, run, sign, gap=TOL)
    if run["status"] == "Infeasible":
        matches = case["status"] == "inf"
    else:
        matches = (
            run["status"] == "Optimal"
            and case["status"] == "opt"
            and bool(case["objective"])
            and "residual" in run
        )
        if matches and not problem:
            problem = audit(case, run, sign)
    return int(
        matches and not problem and 0 <= float(run.get("solve_s", "inf")) <= 1
    ), problem


def measure(problem, solution, objective):
    from check_milp import verify

    with redirect_stdout(io.StringIO()) as checked:
        verify(problem, solution, float(objective), exact=True)
    return checked.getvalue().strip().split("\t")[-1]


def check(run, original, point, case, exact, *, expanded=None, changes=None):
    from compare_miplib import maximizes

    sign = -1 if maximizes(original) else 1
    error = ""
    if "objective" in run:
        try:
            objective = run["objective"]
            if expanded is None:
                run["residual"] = measure(original, point, objective)
            else:
                full = measure(expanded, point, objective)
                names = signature(original)[2]
                reduced = point.with_name("original-" + point.name)
                projected = []
                for line in point.read_text().splitlines():
                    key, value = line.split("\t")
                    if changes and key in changes:
                        move = changes[key]
                        value = str(move.sign * (float(value) - move.origin))
                    if key in names:
                        projected.append(f"{key}\t{value}\n")
                reduced.write_text("".join(projected))
                run["residual"] = max(
                    full, measure(original, reduced, objective), key=float
                )
        except (ValueError, OSError) as exc:
            error = str(exc)
    if run["status"] == "Infeasible" and point.exists():
        error = "infeasible status with a solution"
    run["accepted"], run["check"] = score(case, run, sign, error)
    run["audited"], run["audited_check"] = score(exact, run, sign, error)
    run["sense"] = "max" if sign < 0 else "min"
    if "objective" in run and "bound" in run:
        cost, bound = float(run["objective"]), float(run["bound"])
        run["gap"] = sign * (cost - bound) / max(1.0, abs(cost))


def form(original, target, style, order, *, fields=None):
    if style == "ordered" and order == "original":
        return original, {}
    expected = signature(original)
    changes = {}
    source = original
    witness = []
    if style in REPRICED:
        witness = transfer_prices(original, target, int(order))
        source = target
        if fields is not None:
            fields["repriced"] = len(witness)
    if style in COMPLEMENTED or style in SHIFTED:
        changes = reindex(
            source,
            target,
            int(order),
            expected[2],
            shift=style in SHIFTED and style not in GENERAL_ONLY,
            reverse=style not in ("shifted", *GENERAL_ONLY),
            general=style in ORIGINS,
            positive=style == "positive-origins",
        )
        source = target
    copies = {}
    if style in ("ordered", "complement", "shifted", "prices", *GENERAL_ONLY):
        reorder_rows(source, target, order)
        reorder_columns(target, target, order)
    elif style == "objective":
        add_objective(original, target, int(order))
    elif style in ("copies", "units"):
        copies = add_copies(original, target, int(order), expected[2], units=style == "units")
    elif style in PROJECTED:
        if style != "slack":
            vary(source, target, int(order), duplicate=True, split=True, odd=True)
            source = target
        add_slacks(source, target, int(order), partial=style.startswith("mixed"))
        if style.startswith("mixed-") or style == "combined":
            add_objective(target, target, int(order))
        if style in COPIED:
            copies = add_copies(
                target, target, int(order), expected[2], units=style in ("mixed-units", "combined")
            )
    elif style in ("split", "odd"):
        vary(
            original, target, int(order), duplicate=True, split=True, odd=style == "odd"
        )
    else:
        vary(original, target, int(order), duplicate=style == "redundant")
    keep = expected[2] if style in PROJECTED else None
    if fields is not None and style in COPIED:
        fields["copies"] = len(copies)
    result = signature(target, project=keep, changes=changes, copies=copies)
    if witness:
        result = restore_prices(result, witness)
    if expected != result:
        raise ValueError(f"{style} changed the model in {original.name}, seed {order}")
    return target, changes


def selection(parser, argv=None, *, default_nodes=1_000_000_000, replay=False):
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument(
        "--panel",
        choices=(
            "sample", "compact", "shipment-sample", *TRANSFER,
            *RECOURSE, *check_schedule_sample.PANELS, *GENERATED,
        ),
        default="sample",
    )
    parser.add_argument(
        "--seed", type=int, help="first seed for independently generated cases"
    )
    parser.add_argument(
        "--count", type=int, help="number of generated cases per family"
    )
    parser.add_argument(
        "--form",
        choices=("ordered", "signed", "redundant", "split", "odd", *PROJECTED),
        default="ordered",
    )
    parser.add_argument(
        "--only",
        nargs="+",
        metavar="NAME",
        help="restrict the comparison to these exact case names, in panel order",
    )
    parser.add_argument("--orders", nargs="+")
    parser.add_argument("--nodes", type=int, default=default_nodes)
    args = parser.parse_args(argv)
    if args.rounds < 1 or args.nodes < 1:
        parser.error("rounds and node limits must be positive")
    orders = args.orders or (
        ["original", "reverse", "174387"] if args.form == "ordered" else ["174387"]
    )
    for order in orders:
        if order not in ("original", "reverse") or args.form != "ordered":
            try:
                int(order)
            except ValueError:
                parser.error(f"{args.form} requires integer seeds")
    if args.panel in GENERATED:
        count = args.count if args.count is not None else 24
        if count < 1:
            parser.error("--count must be positive")
        source = generated_references if replay else generated
        cases = list(source(641731 if args.seed is None else args.seed, count, args.panel))
    else:
        if args.seed is not None or args.count is not None:
            parser.error("--seed and --count require a generated panel")
        cases = inputs(args.panel)
    if args.only:
        wanted = set(args.only)
        if len(wanted) != len(args.only):
            parser.error("repeated --only case")
        missing = wanted.difference(c["name"] for c, _ in cases)
        if missing:
            parser.error("unknown --only cases: " + ", ".join(sorted(missing)))
        cases = [(c, ref) for c, ref in cases if c["name"] in wanted]
    return args, cases, orders


def trials(args, cases, orders, *, paired):
    """Keep the saved references and alternating order identical on replay."""
    labels = ("jkopt", "baseline") if paired else ("jkopt",)
    for trial in range(1, args.rounds + 1):
        for k, order in enumerate(orders):
            for i, (case, exact) in enumerate(cases):
                pair = labels if (i + k + trial) % 2 else labels[::-1]
                fields = {
                    "round": trial,
                    "form": args.form,
                    "order": order,
                    "manifest": case["manifest"],
                    "name": case["name"],
                    "reference_status": case["status"],
                    "node_limit": args.nodes,
                    "limit_s": 1,
                    "tolerance": TOL,
                    "reference": case["objective"],
                    "audited_reference": exact["objective"],
                }
                yield case, exact, fields, pair


def executable(name):
    binary = Path(name).resolve()
    if not binary.is_file() or not os.access(binary, os.X_OK):
        raise argparse.ArgumentTypeError(
            f"missing executable or execute permission for {binary}"
        )
    return binary


def prepare(case, tmp, style, order, *, fields=None):
    """Read the pinned input and validate any changes to its coordinates."""
    from compare_miplib import unpack

    group, name = case["manifest"], case["name"]
    original = tmp / f"{name}.mps"
    if group == "generated":
        original.write_text(case["original"])
    elif group == "schedules":
        original.write_text(check_schedule_sample.instance(case))
    elif group == "recourse":
        from check_recourse_sample import instance

        original.write_text(instance(case))
    elif group == "shipments":
        from check_shipment_sample import instance

        original.write_text(instance(case)[1])
    elif not unpack(case, original, 128 << 20, ROOT / ".cache/benchmarks" / group):
        raise ValueError(f"input too large for {name}")
    path, changes = form(original, tmp / "variant.mps", style, order, fields=fields)
    return original, path, changes


def main():
    from compare_miplib import run_local

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=executable)
    parser.add_argument("--baseline", type=executable)
    args, cases, orders = selection(parser)
    builds = {"jkopt": args.binary}
    if args.baseline:
        builds["baseline"] = args.baseline
    out = csv.DictWriter(
        sys.stdout,
        fields_for(args.form),
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    out.writeheader()
    for case, exact, fields, pair in trials(
        args, cases, orders, paired=bool(args.baseline)
    ):
        with tempfile.TemporaryDirectory() as tmp:
            original, path, changes = prepare(
                case, Path(tmp), args.form, fields["order"], fields=fields
            )
            for position, label in enumerate(pair, 1):
                point = Path(tmp) / f"{label}.tsv"
                run = run_local(builds[label], path, args.nodes, point, counters=True)
                check(
                    run,
                    original,
                    point,
                    case,
                    exact,
                    changes=changes,
                    expanded=path if args.form in PROJECTED else None,
                )
                out.writerow(
                    dict(
                        run,
                        **fields,
                        complemented=sum(v.sign < 0 for v in changes.values()),
                        translated=sum(v.lower != 0 for v in changes.values()),
                        general_shifts=sum(not v.binary for v in changes.values()),
                        build=label,
                        position=position,
                    )
                )
                sys.stdout.flush()


if __name__ == "__main__":
    main()
