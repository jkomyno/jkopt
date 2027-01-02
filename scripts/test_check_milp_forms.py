# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Negative controls for equivalent MILPs and separate reference audits."""

import argparse
import io
import math
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

from check_milp_forms import (
    check,
    executable,
    form,
    generated,
    inputs,
    score,
    selection,
)
from mps_forms import Coordinate, add_copies, scaled, signature, vary

MODEL = """NAME tiny
ROWS
 N cost
 L cap
 G floor
 E fix
COLUMNS
 M1 'MARKER' 'INTORG'
 x cost -1 cap 2
 x floor 1
 M2 'MARKER' 'INTEND'
 y cost 3D-1 fix 1
 y floor -1 cap -2
RHS
 rhs cap 5 floor 1
 rhs fix 0
BOUNDS
 UP BND x 4
ENDATA
"""


class FormsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.model = Path(tmp.name) / "tiny.mps"
        self.model.write_text(MODEL)
        self.changed = Path(tmp.name) / "variant.mps"

    def test_exact_row_prices_match_objective_offset_and_both_domains(self):
        from mps_prices import restore_prices, transfer_prices

        data = (
            MODEL.replace("3D-1", "3D-0")
            .replace("x floor 1", "x floor 1 fix -2")
            .replace("rhs fix 0", "rhs fix 3 cost 0.125")
            .replace("BND x 4", "BND x 1")
        )
        self.model.write_text(data)
        expected = signature(self.model)
        for seed in range(20):
            witness = transfer_prices(self.model, self.changed, seed)
            if witness:
                break
        self.assertEqual(len(witness), 1)
        parsed = signature(self.changed)
        self.assertNotEqual(parsed[1], expected[1])
        self.assertNotEqual(parsed[2], expected[2])
        self.assertEqual(restore_prices(parsed, witness), expected)

        for style in ("prices", "mixed-prices"):
            fields = {}
            form(self.model, self.changed, style, seed, fields=fields)
            self.assertEqual(fields["repriced"], 1)

        terms, value, multiplier = witness[0]
        for wrong in [(terms, value + 1, multiplier), ({"x": -2}, value, multiplier)]:
            with self.assertRaisesRegex(ValueError, "equality"):
                restore_prices(parsed, [wrong])
        bad = [(terms, value, -multiplier)]
        self.assertNotEqual(restore_prices(parsed, bad), expected)

    def test_combined_changes_reverse_in_order_and_recheck_the_price(self):
        from check_milp_forms import fields_for

        self.model.write_text(
            MODEL.replace("3D-1", "3D-0")
            .replace("x floor 1", "x floor 1 fix -2")
            .replace("rhs fix 0", "rhs fix 3 cost 0.125")
        )
        self.assertEqual(
            fields_for("combined")[-4:],
            ("translated", "general_shifts", "copies", "repriced"),
        )
        counts = {}
        _, changes = form(self.model, self.changed, "combined", 0, fields=counts)
        self.assertEqual(counts, {"copies": 1, "repriced": 1})
        self.assertFalse(changes["x"].binary)
        self.assertNotEqual(changes["x"].lower, 0)
        self.assertNotIn(" L ", self.changed.read_text())
        self.assertNotIn(" G ", self.changed.read_text())

        def change_price(*args, **kwargs):
            self.assertTrue(kwargs["units"])
            copies = add_copies(*args, **kwargs)
            data = self.changed.read_text()
            self.assertIn("aux_value cost -1", data)
            self.changed.write_text(data.replace("aux_value cost -1", "aux_value cost -2"))
            return copies

        with patch("check_milp_forms.add_copies", change_price):
            with self.assertRaisesRegex(ValueError, "changed the model"):
                form(self.model, self.changed, "combined", 0)

    def test_a_rounded_price_or_offset_cannot_license_a_change(self):
        from decimal import Decimal
        from mps_prices import exact, transfer_prices

        self.assertIsNone(exact(Decimal("0.1"), Decimal(1), Decimal(1)))
        for text in (
            MODEL.replace("3D-1", "1D-1"),
            MODEL.replace("3D-1", "1").replace("rhs fix 0", "rhs fix 1 cost 0.1"),
        ):
            self.model.write_text(text)
            for seed in range(8):
                self.assertEqual(transfer_prices(self.model, self.changed, seed), [])
                self.assertEqual(self.changed.read_bytes(), self.model.read_bytes())

    def test_price_transfers_require_unambiguous_equations(self):
        from mps_prices import read

        for bad in (
            MODEL.replace(" E fix", " E fix\n E fix"),
            MODEL.replace(" y floor", " y fix 2\n y floor"),
            MODEL.replace("rhs fix 0", "rhs fix 0 fix 1"),
            MODEL.replace(" x floor", " x cost 5\n x floor"),
            MODEL.replace("BOUNDS", "RANGES"),
        ):
            with self.assertRaises(ValueError):
                read(bad.splitlines())

    def test_signed_lot_networks_match_exhaustive_rendered_models(self):
        from itertools import product

        import check_lot_network as lots

        # Given the two lot counts, both throughput endpoints are multiples
        # of a quarter. Enumerating this grid suffices even for continuous q.
        for flags in product((False, True), repeat=4):
            stages = (
                lots.Stage(1, 2, (), 2, 1, 1, *flags[:2]),
                lots.Stage(2, 3, ((0, 2),), 3, 2, 1, *flags[2:]),
            )
            for limit in (2, 3):
                network = lots.Network(stages, limit, bounded=True)
                self.model.write_text(lots.mps(network))
                _, offset, columns, rows = signature(self.model)
                domains = []
                for name, (_, lo, hi, _) in columns.items():
                    grid = 4 if name.startswith("q") else 1
                    domains.append([
                        Fraction(k, grid) for k in range(int(lo * grid), int(hi * grid) + 1)
                    ])
                best = None
                for choice in product(*domains):
                    x = dict(zip(columns, choice, strict=True))
                    for terms, side, bound in rows:
                        value = sum(a * x[j] for j, a in terms)
                        if (value < bound if side == "lower" else value > bound):
                            break
                    else:
                        cost = offset + sum(Fraction(c[3]) * x[j] for j, c in columns.items())
                        best = cost if best is None else min(cost, best)
                self.assertEqual(lots.optimum(network), best, (flags, limit))

    def test_same_day_costs_match_small_vehicle_enumeration(self):
        import check_same_day as same_day
        import check_shared_vehicles as fleet

        for n, goods, sizes in [(1, 2, (1, 2)), (2, 2, (1, 1)), (1, 4, (1, 1))]:
            demand = (1,) * (n * goods)
            regular = fleet.Truck(2, (13, 17)[:n])
            capacities = (2, 4) if sizes == (1, 2) else (1, 2)
            for capacity in capacities:
                discount = fleet.Truck(capacity, (7, 9)[:n])
                day = fleet.Date(
                    demand, (300,) * len(demand),
                    tuple(fleet.by_class(demand, n)), (discount, regular, regular),
                )
                data = fleet.Schedule(n, sizes, [day, day], False)
                self.assertEqual(same_day.optimum(data), fleet.optimum(data))
                free = day._replace(penalty=(0,) * len(demand))
                delayed = data._replace(days=[free, free])
                self.assertEqual(fleet.optimum(delayed), 0)
                with self.assertRaises(ValueError):
                    same_day.optimum(delayed)

    def test_same_day_cases_survive_combined_rewrites(self):
        import check_same_day as same_day

        cases = list(generated(729149, 1, "same-day"))
        for suite, (case, _) in zip(same_day.SUITES, cases, strict=True):
            model = same_day.generate(729149, suite)
            self.assertEqual(case["original"], same_day.mps(model))
            self.assertEqual(int(case["objective"]), same_day.optimum(model))
            self.model.write_text(case["original"])
            form(self.model, self.changed, "combined", 978425)

    def test_separate_inventory_pools_survive_combined_rewrites(self):
        import check_fleet_horizons as h

        for panel, suites in (("fleet-pools", h.POOLS), ("fleet-busy", h.BUSY)):
            cases = generated(804957, 1, panel)
            for suite, (case, _) in zip(suites, cases, strict=True):
                model = h.generate(804957, suite)
                self.assertEqual(case["original"], h.mps(model))
                self.assertAlmostEqual(float(case["objective"]), float(h.optimum(model)))
                self.model.write_text(case["original"])
                form(self.model, self.changed, "combined", 719432)

    def test_generate_discount_calendar_references(self):
        import check_fleet_discounts as discounts

        cases = list(generated(112377, 1, "fleet-discounts"))
        for (case, _), suite in zip(cases, discounts.SUITES, strict=True):
            model = discounts.generate(112377, suite)
            self.assertEqual(case["original"], discounts.mps(model))
            self.assertEqual(int(case["objective"]), discounts.optimum(model))

    def test_opening_inventory_prices_match_small_vehicle_enumeration(self):
        import check_fleet_stock as stock
        import check_shared_vehicles as fleet

        regular = fleet.Truck(2, (9, 5))
        discount = fleet.Truck(2, (2, 4))
        for supply in [(1, 2), (2, 1), (2, 2)]:
            for penalty in [(2, 5, 1, 6), (11, 0, 7, 1)]:
                day = fleet.Date((1,) * 4, penalty, supply, (discount, regular, regular))
                later = day._replace(supply=(0, 0), penalty=penalty[::-1])
                model = fleet.Schedule(2, (1, 1), [day, later], False)
                self.assertEqual(stock.optimum(model), fleet.optimum(model))
                with self.assertRaises(ValueError):
                    stock.optimum(model._replace(days=[day, day]))
                with self.assertRaises(ValueError):
                    stock.optimum(model._replace(sizes=(3, 3)))

    def test_opening_inventory_cases_survive_combined_rewrites(self):
        import check_fleet_stock as stock

        for label, suites in (("fleet-stock", stock.SUITES), ("extended-stock", stock.EXTENDED)):
            cases = generated(6241728, 1, label)
            for suite, (case, _) in zip(suites, cases, strict=True):
                model = stock.generate(6241728, suite)
                self.assertEqual(case["original"], stock.mps(model))
                self.assertEqual(int(case["objective"]), stock.optimum(model))
                if suite in stock.EXTENDED:
                    self.assertEqual(len(model.days), stock.EXTENDED[suite])
                self.model.write_text(case["original"])
                form(self.model, self.changed, "combined", 874151)

    def test_lot_network_suites_include_resource_infeasibility(self):
        import check_lot_network as lots

        cases = list(generated(198715, 1, "lot-network"))
        for suite, (case, _) in zip(lots.SUITES, cases, strict=True):
            self.assertEqual(case["status"], "inf" if suite == "capped" else "opt")
            self.model.write_text(case["original"])
            form(self.model, self.changed, "combined", 9461)

    def test_local_and_cyclic_three_position_costs_match_enumeration(self):
        import check_parity_costs as costs

        refs = list(generated(829451, 1, "parity-strips"))
        for suite, (reference, _) in zip(costs.STRIPS, refs, strict=True):
            case = costs.generate(829451, suite)
            block, = case.blocks
            self.assertEqual(reference["original"], costs.mps(case))
            self.assertEqual(int(reference["objective"]), costs.sequence(block))
            self.assertLessEqual(case.shared + block.width, 64)
            for n in range(5, 11):
                terms = [t for t in block.terms if t[1] < 1 << n]
                last = 1 << (n - 1)
                if suite == "loops":
                    terms.extend([(7, last | 1, 0), (5, last | 2, 1), (12, last // 2 | 1, 0)])
                if suite == "wrapped":
                    terms.extend([(7, last | 1, 1), (5, last | 3, 0), (12, last | last // 2 | 1, 1)])
                small = costs.Block(n, tuple(terms))
                exact = costs.optimum(case._replace(suite="small", blocks=(small,)))
                self.assertEqual(costs.sequence(small), exact, (suite, n))

    def test_long_pair_references_match_small_exhaustive_forests(self):
        import check_parity_costs as costs

        for suite in costs.SPARSE:
            case = costs.generate(519284, suite)
            block, = case.blocks
            for n in range(4, 12):
                terms = [t for t in block.terms if t[1] < 1 << n]
                if "cycle" in suite or suite in ("ring", "shared-loop"):
                    if not any(t[1] == (1 << (n - 1)) | 1 for t in terms):
                        terms.append((8, (1 << (n - 1)) | 1, n % 2))
                small = costs.Block(n, tuple(terms))
                exact = costs.optimum(case._replace(suite="small", blocks=(small,)))
                self.assertEqual(costs.forest(small), exact)
            self.assertLessEqual(case.shared + block.width, 64)
            self.assertGreaterEqual(block.width, 24)

    def test_parity_reference_matches_a_separate_integer_solve(self):
        import check_parity_costs as costs
        import highspy

        for suite in costs.SUITES:
            # Exercise each serializer on a small exhaustive instance,
            # including overlap through two shared binary inputs.
            model = costs.generate(34568, "small")._replace(suite=suite, shared=2)
            self.model.write_text(costs.mps(model))
            changed, _ = form(self.model, self.changed, "mixed-origins", 756819)
            with self.subTest(suite=suite):
                solver = highspy.Highs()
                solver.setOptionValue("output_flag", False)
                solver.setOptionValue("threads", 1)
                solver.setOptionValue("mip_rel_gap", 0.0)
                self.assertEqual(solver.readModel(str(changed)), highspy.HighsStatus.kOk)
                self.assertEqual(solver.run(), highspy.HighsStatus.kOk)
                self.assertEqual(solver.getModelStatus(), highspy.HighsModelStatus.kOptimal)
                self.assertAlmostEqual(solver.getObjectiveValue(), costs.optimum(model), places=6)

    def test_parity_references_use_every_block_and_both_phases(self):
        import check_parity_costs as costs

        a = costs.Block(2, ((5, 1, 0), (7, 2, 0), (11, 3, 1)))
        b = costs.Block(1, ((2, 1, 1), (6, 1, 0)))
        case = costs.Case(1, "overlap", 24, (a, b))
        self.assertEqual(costs.optimum(case), 7)
        cases = list(generated(92461, 1, "parity-costs"))
        self.assertEqual(len(cases), len(costs.SUITES))
        for (reference, _), suite in zip(cases, costs.SUITES, strict=True):
            model = costs.generate(92461, suite)
            self.assertEqual(reference["original"], costs.mps(model))
            self.assertEqual(int(reference["objective"]), costs.optimum(model))
            self.assertLessEqual(model.shared + sum(b.width for b in model.blocks), 64)

    def test_purchased_capacity_references_match_an_independent_integer_solve(self):
        import highspy

        seen = set()
        for panel, count in (
            ("purchases", 8),
            ("networks", 6),
            ("signed-orders", 3),
            ("allowances", 3),
            ("returns", 3),
        ):
            cases = list(generated(571811, 1, panel))
            self.assertEqual(len(cases), count)
            for case, _ in cases:
                with self.subTest(case=case["name"]):
                    self.assertNotIn(case["name"], seen)
                    seen.add(case["name"])
                    self.model.write_text(case["original"])
                    for style in ("mixed-prices", "mixed-complement"):
                        changed, _ = form(self.model, self.changed, style, 684592)
                        h = highspy.Highs()
                        h.setOptionValue("output_flag", False)
                        h.setOptionValue("threads", 1)
                        h.setOptionValue("mip_rel_gap", 0.0)
                        self.assertEqual(
                            h.readModel(str(changed)), highspy.HighsStatus.kOk
                        )
                        self.assertEqual(h.run(), highspy.HighsStatus.kOk)
                        self.assertEqual(
                            h.getModelStatus(), highspy.HighsModelStatus.kOptimal
                        )
                        self.assertAlmostEqual(
                            h.getObjectiveValue(), float(case["objective"]), places=6
                        )

    def test_long_jobs_match_exhaustive_start_choices(self):
        import check_shift_windows as shifts
        import check_start_choices as starts

        for suite in shifts.SPANNING:
            for seed in range(619035, 619043):
                case = shifts.generate(seed, suite)
                self.assertEqual(case.direct, suite.startswith("direct-"))
                self.assertEqual(case.peak, suite.endswith("-peak"))
                self.assertLessEqual(max(max(j.starts) + j.duration for j in case.jobs), 256)
                self.assertEqual(shifts.optimum(case), starts.optimum(case))

        cases = list(generated(619045, 1, "spanning-shifts"))
        self.assertEqual(len(cases), len(shifts.SPANNING))

    def test_generated_placements_survive_moved_costs_and_new_columns(self):
        for panel in ("separations", "dependencies", "affine-separations"):
            changed = 0
            for case, _ in generated(98019, 1, panel):
                self.model.write_text(case["original"])
                fields = {}
                form(self.model, self.changed, "mixed-prices", 610987, fields=fields)
                changed += fields["repriced"]
            self.assertGreater(changed, 0)

    def test_binary_complement_moves_both_row_sides_and_objective_offset(self):
        self.model.write_text(
            MODEL.replace("BND x 4", "BND x 1").replace(
                "rhs fix 0", "rhs fix 0 cost 0.125"
            )
        )
        expected = signature(self.model)
        for style in ("complement", "mixed-complement"):
            model, changes = form(self.model, self.changed, style, 0)
            self.assertEqual(changes, {"x": Coordinate(-1, 1)})
            self.assertNotEqual(signature(model)[1], expected[1])
            self.assertEqual(
                signature(model, project=expected[2], changes=changes), expected
            )
            self.assertNotEqual(signature(model, project=expected[2]), expected)
            with self.assertRaises(ValueError):
                signature(model, project=expected[2], changes={"y": Coordinate(-1, 1)})

    def test_inexact_shift_keeps_whole_column_in_its_original_orientation(self):
        # The decimal side 0.1 and its binary64 representation shift by
        # two different deltas if we simply write -1.9.
        for text in (
            MODEL,
            MODEL.replace("BND x 4", "BND x 1").replace("cap 5", "cap 0.1"),
        ):
            self.model.write_text(text)
            _, changes = form(self.model, self.changed, "complement", 0)
            self.assertEqual(changes, {})
            self.assertEqual(signature(self.model), signature(self.changed))

    def test_check_both_coordinates_of_complemented_solutions(self):
        self.model.write_text(MODEL.replace("BND x 4", "BND x 1"))
        model, changes = form(self.model, self.changed, "complement", 0)
        self.assertEqual(changes, {"x": Coordinate(-1, 1)})
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-1"}
        for x, mapping, want in [(0, changes, 1), (0, {}, 0), (1, changes, 0)]:
            point.write_text(f"x\t{x}\ny\t0\n")
            run = {"status": "Optimal", "objective": -1, "bound": -1, "solve_s": 0.1}
            check(
                run,
                self.model,
                point,
                reference,
                reference,
                expanded=model,
                changes=mapping,
            )
            self.assertEqual((run["accepted"], run["audited"]), (want, want))

    def test_reversed_endpoint_never_changes_the_optimization_sense(self):
        self.model.write_text(MODEL.replace("BND x 4", "BND x 1"))
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-1"}
        model, changes = form(self.model, self.changed, "complement", 0)
        point.write_text("x\t0\ny\t0\n")
        run = {"status": "NodeLimit", "objective": -1, "bound": -1.5, "solve_s": 0.1}
        check(
            run,
            self.model,
            point,
            reference,
            reference,
            expanded=model,
            changes=changes,
        )
        self.assertEqual((run["sense"], run["gap"]), ("min", 0.5))

    def test_shifted_integer_bounds_include_implicit_and_explicit_bits(self):
        for bounds in ("", "BOUNDS\n BV BND x\n", "BOUNDS\n UP BND x 1\n"):
            self.model.write_text(MODEL.split("BOUNDS")[0] + bounds + "ENDATA\n")
            expected = signature(self.model)
            for style, seed, move in [
                ("shifted", 0, Coordinate(1, 2)),
                ("shifted", 7, Coordinate(1, -3)),
                ("mixed-shifted", 0, Coordinate(-1, -6)),
                ("mixed-shifted", 5, Coordinate(-1, 10)),
            ]:
                path, changes = form(self.model, self.changed, style, seed)
                self.assertEqual(changes, {"x": move})
                self.assertEqual(
                    signature(path, project=expected[2], changes=changes), expected
                )
                self.assertNotEqual(signature(path, project=expected[2]), expected)
                with self.assertRaisesRegex(ValueError, "domain"):
                    signature(
                        path,
                        project=expected[2],
                        changes={"x": Coordinate(move.sign, move.origin + 1)},
                    )

    def test_move_general_integer_and_continuous_bounds_without_rounding(self):
        self.model.write_text(
            MODEL.replace("3D-1", "3D-0").replace(
                " UP BND x 4", " LI BND x -3\n UI BND x 4\n LO BND y -5"
            )
        )
        expected = signature(self.model)
        for style in ("origins", "mixed-origins"):
            path, changes = form(self.model, self.changed, style, 7)
            self.assertEqual(
                changes,
                {"x": Coordinate(1, -3, False), "y": Coordinate(1, 9, False)},
            )
            self.assertEqual(
                signature(path, project=expected[2], changes=changes), expected
            )
            wrong = dict(changes, y=Coordinate(1, 8, False))
            self.assertNotEqual(
                signature(path, project=expected[2], changes=wrong), expected
            )

        path, changes = form(self.model, self.changed, "positive-origins", 7)
        self.assertEqual(
            changes, {"x": Coordinate(1, 13, False), "y": Coordinate(1, 9, False)}
        )
        self.assertEqual(
            signature(path, project=expected[2], changes=changes), expected
        )

        path, changes = form(self.model, self.changed, "origins", 7)
        bounds = signature(path)[2]
        self.assertEqual(bounds["x"][1:3], (-6, 1))
        self.assertEqual(bounds["y"][1:3], (4, math.inf))
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-2"}
        point.write_text("x\t-1\ny\t9\n")
        for mapping, want in [(changes, 1), ({}, 0)]:
            run = {"status": "Optimal", "objective": -2, "bound": -2, "solve_s": 0.1}
            check(
                run,
                self.model,
                point,
                reference,
                reference,
                expanded=path,
                changes=mapping,
            )
            self.assertEqual((run["accepted"], run["audited"]), (want, want))

    def test_keep_inexact_costs_and_nonintegral_or_fixed_bounds(self):
        for text in (
            MODEL,
            MODEL.replace("3D-1", "1").replace("BOUNDS", "BOUNDS\n LO BND y -1.5"),
            MODEL.replace("3D-1", "1").replace("BOUNDS", "BOUNDS\n FX BND y 0"),
        ):
            self.model.write_text(text)
            path, changes = form(self.model, self.changed, "origins", 7)
            self.assertEqual(changes, {"x": Coordinate(1, -3, False)})
            self.assertEqual(signature(path, changes=changes), signature(self.model))

    def test_translation_rejects_rounding_on_rows_and_prices(self):
        base = MODEL.replace("BND x 4", "BND x 1")
        for text in (
            base.replace("cap 5", "cap 0.1"),
            base.replace("rhs fix 0", "rhs fix 0 cost 0.1"),
        ):
            self.model.write_text(text)
            path, changes = form(self.model, self.changed, "shifted", 0)
            self.assertFalse(changes)
            self.assertEqual(signature(path), signature(self.model))

    def test_shifted_solution_checked_before_and_after_translation(self):
        self.model.write_text(MODEL.replace("BND x 4", "BND x 1"))
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-1"}
        for seed in (0, 7):
            model, changes = form(self.model, self.changed, "shifted", seed)
            lower = changes["x"].lower
            for value, mapping, want in [
                (lower + 1, changes, 1),
                (lower + 1, {}, 0),
                (lower, changes, 0),
            ]:
                point.write_text(f"x\t{value}\ny\t0\n")
                run = {
                    "status": "Optimal",
                    "objective": -1,
                    "bound": -1,
                    "solve_s": 0.1,
                }
                check(
                    run,
                    self.model,
                    point,
                    reference,
                    reference,
                    expanded=model,
                    changes=mapping,
                )
                self.assertEqual((run["accepted"], run["audited"]), (want, want))

    def test_empty_rows_keep_zero_slack_and_the_sign_of_any_constant(self):
        def empty(kind, side):
            return MODEL.replace(" E fix", f" E fix\n {kind} void").replace(
                "rhs fix 0", f"rhs fix 0 void {side}"
            )

        keys = set()
        for side in (-5, 0, 3):
            self.model.write_text(empty("L", side))
            self.changed.write_text(empty("G", -7 * side))
            self.assertEqual(signature(self.model), signature(self.changed))
            keys.add(frozenset(signature(self.model)[3]))
            for seed in range(10):
                form(self.model, self.changed, "mixed-complement", seed)
        self.assertEqual(len(keys), 3)

    def test_signed_copies_keep_the_original_bounds_and_integrality(self):
        for seed in range(10):
            form(self.model, self.changed, "redundant", seed)
        self.assertIn("copy_", self.changed.read_text())
        self.assertEqual(scaled("-1.25D+1", -0.5), "6.25")
        with self.assertRaises(ValueError):
            scaled("5e-324", 0.25)

    def test_column_copies_can_carry_either_sign_and_the_cost(self):
        for text in (MODEL, MODEL.split("BOUNDS")[0] + "ENDATA\n"):
            self.model.write_text(text)
            before = signature(self.model)
            seen = set()
            for seed in range(10):
                copies = add_copies(self.model, self.changed, seed, before[2])
                self.assertEqual(signature(self.changed, copies=copies), before)
                seen.update(copies.values())
            self.assertEqual(seen, {("x", 1), ("x", -1), ("y", 1), ("y", -1)})
        self.model.write_text(MODEL.replace("BND x 4", "BND x 1"))
        for style in ("copies", "mixed-copies"):
            for seed in range(10):
                fields = {}
                form(self.model, self.changed, style, seed, fields=fields)
                self.assertEqual(fields, {"copies": 1})

    def test_copy_units_preserve_every_occurrence_and_price(self):
        before = signature(self.model)
        factors = set()
        for seed in range(32):
            copies = add_copies(self.model, self.changed, seed, before[2], units=True)
            self.assertEqual(signature(self.changed, copies=copies), before)
            for name, (base, factor) in copies.items():
                factors.add(factor)
                with self.assertRaises(ValueError):
                    signature(self.changed, copies={name: (base, factor * 2)})
            for style in ("units", "mixed-units"):
                form(self.model, self.changed, style, seed)
        self.assertTrue(any(f.denominator % 2 and f.denominator > 1 for f in factors))
        self.assertTrue(any(abs(f) > 1 for f in factors))
        self.assertTrue(any(f < 0 for f in factors))

    def test_fractional_copy_checks_the_relation_row_and_price_independently(self):
        # 7z = 3x. The objective uses z, the capacity uses x and z
        # carries a term in the floor row. Neither unit divides the other.
        original = MODEL.replace("x cost -1 cap 2", "x cost -3 cap 2").replace(
            "x floor 1", "x floor 3"
        )
        self.model.write_text(original)
        expected = signature(self.model)
        rewritten = (
            original.replace(" E fix", " E fix\n E scale")
            .replace("x cost -3 cap 2", "x scale -3 cap 2")
            .replace(" x floor 3\n", "")
            .replace("RHS", " z scale 7 cost -7\n z floor 7\nRHS")
            .replace("ENDATA", " FR BND z\nENDATA")
        )
        copies = {"z": ("x", Fraction(3, 7))}
        self.changed.write_text(rewritten)
        self.assertEqual(signature(self.changed, copies=copies), expected)
        for term in ("cost -7", "floor 7"):
            self.changed.write_text(rewritten.replace(term, term + ".000000000000001"))
            self.assertNotEqual(signature(self.changed, copies=copies), expected)
        self.changed.write_text(rewritten.replace("scale 7", "scale 7.000000000000001"))
        with self.assertRaises(ValueError):
            signature(self.changed, copies=copies)

    def test_copy_requires_a_free_domain_and_exact_signed_equality(self):
        before = signature(self.model)
        copies = add_copies(self.model, self.changed, 1, before[2])
        text = self.changed.read_text()
        self.assertIn("copy_0 cost 1", text)
        for old, new in (
            ("FR BND copy_0", "LO BND copy_0 0"),
            ("copy_0 join_0 1", "copy_0 join_0 -1"),
            (" E join_0", " L join_0"),
            ("rhs fix 0", "rhs fix 0 join_0 1"),
        ):
            with self.subTest(old=old), self.assertRaises(ValueError):
                self.changed.write_text(text.replace(old, new))
                signature(self.changed, copies=copies)
        self.changed.write_text(text.replace("copy_0 cost 1", "copy_0 cost 2"))
        self.assertNotEqual(signature(self.changed, copies=copies), before)

    def test_copy_is_checked_before_discarding_it(self):
        form(self.model, self.changed, "copies", 0)
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-2"}
        for value, expected in ((-2, 1), (-1, 0)):
            point.write_text(f"x\t2\ny\t0\ncopy_0\t{value}\n")
            run = {"status": "Optimal", "objective": -2, "bound": -2, "solve_s": 0.1}
            check(run, self.model, point, reference, reference, expanded=self.changed)
            self.assertEqual((run["accepted"], run["audited"]), (expected, expected))

    def test_split_equalities_need_both_sides_even_after_reordering(self):
        for rhs in ("0", "7", "-1.25"):
            self.model.write_text(MODEL.replace("rhs fix 0", f"rhs fix {rhs}"))
            for seed in range(10):
                form(self.model, self.changed, "split", seed)
                text = self.changed.read_text()
                self.assertNotIn(" E fix", text)
                self.assertIn("lower_fix", text)
                stripped = "\n".join(
                    line for line in text.splitlines() if "lower_fix" not in line
                )
                self.changed.write_text(stripped + "\n")
                self.assertNotEqual(signature(self.model), signature(self.changed))

    def test_odd_factors_preserve_decimal_and_binary64_rows(self):
        # The decimal 0.1 is not exact in binary64. Its entire row
        # can still be multiplied by signed powers of two.
        self.model.write_text(MODEL.replace("floor 1", "floor 0.1"))
        for seed in range(10):
            form(self.model, self.changed, "odd", seed)
            for name, coefficient in (("cap", 2), ("floor", Fraction(1, 10))):
                (value,) = [
                    fields[2]
                    for line in self.changed.read_text().splitlines()
                    if (fields := line.split())[:2] == ["x", name]
                ]
                numerator = abs((Fraction(value) / coefficient).numerator)
                odd = numerator // (numerator & -numerator)
                if name == "cap":
                    self.assertIn(odd, (3, 5, 7))
                else:
                    self.assertEqual(odd, 1)

    def test_free_objective_preserves_costs_offset_and_unused_rows(self):
        for text in (
            MODEL,
            MODEL.replace(" N cost", " N cost\n N unused").replace(
                "rhs fix 0", "rhs fix 0 cost 0.125"
            ),
            MODEL.replace("BOUNDS\n UP BND x 4\n", ""),
        ):
            self.model.write_text(text)
            for style in ("objective", "mixed-objective"):
                for seed in range(10):
                    form(self.model, self.changed, style, seed)
                    self.assertIn("aux_value", self.changed.read_text())

    def test_limited_or_reused_objective_is_not_projectable(self):
        form(self.model, self.changed, "objective", 3)
        text = self.changed.read_text()
        expected = signature(self.model)
        for old, new in (
            ("FR BND aux_value", "UP BND aux_value 1"),
            ("COLUMNS", "COLUMNS\n    aux_value floor 1"),
            ("rhs fix 0", "rhs fix 0 aux_price 1"),
        ):
            self.assertIn(old, text)
            self.changed.write_text(text.replace(old, new))
            with self.assertRaises(ValueError):
                signature(self.changed, project=expected[2])
        self.changed.write_text(text.replace("aux_value cost -1", "aux_value cost 1"))
        self.assertNotEqual(signature(self.changed, project=expected[2]), expected)

    def test_cost_variable_is_checked_before_discarding_it(self):
        form(self.model, self.changed, "objective", 3)
        point = self.model.with_suffix(".tsv")
        reference = {"status": "opt", "objective": "-2"}
        for value, expected in ((2, 1), (3, 0)):
            point.write_text(f"x\t2\ny\t0\naux_value\t{value}\n")
            run = {"status": "Optimal", "objective": -2, "bound": -2, "solve_s": 0.1}
            check(
                run=run,
                original=self.model,
                point=point,
                case=reference,
                exact=reference,
                expanded=self.changed,
            )
            self.assertEqual((run["accepted"], run["audited"]), (expected, expected))

    def test_slack_projection_requires_a_nonnegative_free_singleton(self):
        for style in ("slack", "expanded"):
            form(self.model, self.changed, style, 9231)
        form(self.model, self.changed, "slack", 9231)
        text = self.changed.read_text()
        names = signature(self.model)[2]
        for old, new in (
            (" UP BND x 4", " UP BND x 4\n UP BND aux_0 10"),
            ("aux_0 cap 3", "aux_0 cap 3 cost 1"),
            ("aux_0 cap 3", "aux_0 cap 3 fix 1"),
        ):
            self.assertIn(old, text)
            self.changed.write_text(text.replace(old, new))
            with self.assertRaises(ValueError):
                signature(self.changed, project=names)
        self.model.write_text(MODEL.replace(" x ", " aux_0 "))
        with self.assertRaises(ValueError):
            form(self.model, self.changed, "slack", 1)

    def test_mixed_projection_keeps_some_inequalities_implicit(self):
        form(self.model, self.changed, "mixed", 3)
        rows = self.changed.read_text().split("COLUMNS")[0].splitlines()
        self.assertTrue(any(row.strip().startswith("E ") for row in rows))
        self.assertTrue(any(row.strip().startswith(("L ", "G ")) for row in rows))
        names = signature(self.model)[2]
        self.assertGreater(len(signature(self.changed)[2]), len(names))
        self.assertEqual(signature(self.model), signature(self.changed, project=names))

    def test_slack_points_must_pass_before_and_after_projection(self):
        form(self.model, self.changed, "slack", 9231)
        point = self.model.with_suffix(".tsv")
        ref = {"status": "opt", "objective": "-2"}
        for y, good in ((1 / 3, 1), (0, 0)):
            point.write_text(f"x\t2\ny\t0\naux_0\t{y}\naux_1\t{1 / 7}\n")
            run = {"status": "Optimal", "objective": -2, "bound": -2, "solve_s": 1}
            check(run, self.model, point, ref, ref, expanded=self.changed)
            self.assertEqual((run["accepted"], run["audited"]), (good, good))

    def test_split_names_cannot_replace_input_rows(self):
        self.model.write_text(MODEL.replace("floor", "lower_fix"))
        with self.assertRaises(ValueError):
            form(self.model, self.changed, "split", 7)

    def test_changes_to_rhs_objective_or_domains_are_detected(self):
        def damage(source, target, seed, *, duplicate):
            target.write_text(source.read_text().replace("cap 5", "cap 6"))

        with patch("check_milp_forms.vary", damage), self.assertRaises(ValueError):
            form(self.model, self.changed, "signed", 7)
        for old, new in (
            ("x 4", "x 5"),
            ("cost -1", "cost -2"),
            ("1 cap 2", "1 cap 3"),
        ):
            self.changed.write_text(MODEL.replace(old, new))
            self.assertNotEqual(signature(self.model), signature(self.changed))

    def test_an_unsupported_section_cannot_be_silently_removed(self):
        self.model.write_text(MODEL.replace("BOUNDS", "RANGES\n rng cap 1\nBOUNDS"))
        with self.assertRaises(ValueError):
            vary(self.model, self.changed, 5, duplicate=False)

    def test_reference_corrections_never_excuse_a_bad_point_or_time(self):
        point = self.model.with_suffix(".tsv")
        point.write_text("x\t2\ny\t0\n")
        original = {"status": "opt", "objective": "-2.001"}
        exact = {"status": "opt", "objective": "-2"}
        result = {"status": "Optimal", "objective": -2, "bound": -2, "solve_s": 1}
        run = dict(result)
        check(run, self.model, point, original, exact)
        self.assertEqual((run["accepted"], run["audited"]), (0, 1))
        self.assertNotEqual(run["check"], "")
        self.assertEqual(run["audited_check"], "")
        late = dict(result, solve_s=1.0001)
        check(late, self.model, point, original, exact)
        self.assertEqual(late["audited"], 0)
        point.write_text("x\t1.5\ny\t0\n")
        bad = dict(result)
        check(bad, self.model, point, original, exact)
        self.assertEqual((bad["accepted"], bad["audited"]), (0, 0))

    def test_generated_reference_has_no_last_digit_allowance(self):
        for sign in [1, -1]:
            run = {"status": "Optimal", "solve_s": 0.1, "residual": 0}
            case = {"objective": "1.5", "status": "opt"}
            close = dict(run, objective=1.5 + 1e-9, bound=1.5 + 1e-9)
            wrong = dict(run, objective=1.51, bound=1.51)
            # Published references can be rounded to a tenth.
            self.assertEqual(score(case, wrong, sign, ""), (1, ""))
            case["manifest"] = "generated"
            self.assertEqual(score(case, close, sign, ""), (1, ""))
            self.assertEqual(score(case, wrong, sign, "")[0], 0)
            limit = {"status": "NodeLimit", "bound": 1.5 + sign * 0.01}
            self.assertEqual(score(case, limit, sign, "")[1], "bound excludes the reference")

    def test_infeasibility_requires_a_matching_reference(self):
        run = {"status": "Infeasible", "solve_s": 0.25}
        self.assertEqual(score({"status": "inf"}, run, 1, ""), (1, ""))
        self.assertEqual(score({"status": "opt"}, run, 1, "")[0], 0)

    def test_generated_cases_retain_their_exact_references_across_forms(self):
        cases = list(generated(584321, 1))
        self.assertEqual(len({case["name"] for case, _ in cases}), 8)
        for case, reference in cases:
            self.assertEqual(case, reference)
            self.assertEqual(case["status"], "opt")
            self.assertTrue(math.isfinite(float(case["objective"])))
            self.model.write_text(case["original"])
            form(self.model, self.changed, "mixed-objective", 827145)

    def test_delivery_panel_has_distinct_names_and_independent_targets(self):
        cases = list(generated(87191, 1, "delivery"))
        names = {case["name"] for case, _ in cases}
        self.assertIn("backlogs-shared-87191", names)
        self.assertIn("supply-shared-87191", names)
        self.assertEqual(len(names), 8)
        for case, exact in cases:
            self.assertEqual(case, exact)
            self.assertTrue(math.isfinite(float(case["objective"])))
            self.model.write_text(case["original"])
            form(self.model, self.changed, "mixed-complement", 43103)

    def test_generated_targets_survive_permutation_and_sign_changes(self):
        for panel, count in (
            ("fleet", 6),
            ("volume", 5),
            ("horizon", 7),
            ("long-fleet", 4),
            ("scaled-fleet", 6),
            ("renewal", 4),
            ("limits", 4),
            ("cycles", 4),
            ("inventory", 4),
            ("stock-prices", 4),
            ("transport", 4),
            ("lanes", 4),
            ("scaled-transport", 8),
            ("peak-loads", 3),
            ("capacity-choices", 6),
            ("interval-tilings", 6),
            ("spacing", 3),
            ("separations", 5),
            ("affine-separations", 3),
            ("dependencies", 2),
            ("load-moves", 8),
            ("full-cases", 3),
        ):
            _, cases, _ = selection(
                argparse.ArgumentParser(),
                ["--panel", panel, "--seed", "517987", "--count", "1"],
            )
            self.assertEqual(len({case["name"] for case, _ in cases}), count)
            for case, exact in cases:
                self.assertEqual(case, exact)
                self.assertTrue(math.isfinite(float(case["objective"])))
                self.model.write_text(case["original"])
                form(self.model, self.changed, "mixed-complement", 713901)

    def test_missing_build_cannot_start_a_table(self):
        for path in (self.model, self.model.parent, self.model.with_suffix(".missing")):
            with self.assertRaises(argparse.ArgumentTypeError):
                executable(path)
        self.assertEqual(executable(sys.executable), Path(sys.executable).resolve())

    def test_only_uses_exact_names_and_keeps_panel_order(self):
        panel = inputs("sample")
        first, last = panel[0][0]["name"], panel[-1][0]["name"]
        _, picked, _ = selection(argparse.ArgumentParser(), ["--only", last, first])
        self.assertEqual(picked, [panel[0], panel[-1]])
        for names in ([first, first], [first, "not_a_model"]):
            with self.assertRaises(SystemExit), redirect_stderr(io.StringIO()):
                selection(argparse.ArgumentParser(), ["--only", *names])

    def test_frozen_inputs(self):
        self.assertEqual(len(inputs("sample")), 24)
        self.assertEqual(len(inputs("compact")), 72)


if __name__ == "__main__":
    unittest.main()
