"""Controls for the separately scored MILP trials."""

import csv
import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from check_milp_forms import FIELDS, trials
from report_milp_forms import main, summary, validate


class RecountTest(unittest.TestCase):
    def setUp(self):
        opts = SimpleNamespace(rounds=2, nodes=1, form="ordered")
        case = {"name": "tiny", "status": "opt", "manifest": "test", "objective": "10"}
        self.grid = list(
            trials(
                opts, [(case, dict(case, objective="11"))], ["original"], paired=True
            )
        )
        self.rows = []
        for _, _, fields, pair in self.grid:
            for i, label in enumerate(pair, 1):
                row = dict.fromkeys(FIELDS, "")
                row.update({k: str(v) for k, v in fields.items()})
                row.update(
                    build=label,
                    position=str(i),
                    sense="min",
                    status="Optimal",
                    objective="11",
                    bound="11",
                    gap="0",
                    residual="0",
                    solve_s="1",
                    nodes="1",
                    iterations="0",
                    complemented="0",
                    accepted="0",
                    check="bound excludes the reference",
                    audited="1",
                )
                self.rows.append(row)

    def test_interleaving_and_two_catalogues(self):
        self.assertEqual(
            [r["build"] for r in self.rows], ["jkopt", "baseline", "baseline", "jkopt"]
        )
        results = validate(self.rows, self.grid)
        self.assertEqual(results["jkopt"], [self.rows[0], self.rows[3]])
        self.rows[0].update(solve_s="1.00001", audited="0")
        validate(self.rows, self.grid)

    @patch("builtins.print")
    def test_loss_counts_even_if_another_trial_improves(self, _):
        self.assertFalse(summary(validate(self.rows, self.grid)))
        for row in (self.rows[0], self.rows[2]):
            row.update(solve_s="1.1", audited="0")
        self.assertTrue(summary(validate(self.rows, self.grid)))

    def test_missing_duplicate_and_swapped_trials(self):
        for bad in (
            self.rows[:-1],
            [self.rows[0], *self.rows],
            self.rows + self.rows[-1:],
            self.rows[::-1],
        ):
            with self.assertRaises(ValueError):
                validate(bad, self.grid)

    def test_coordinate_counts_must_be_present_and_match(self):
        for key in ("translated", "copies"):
            for row in self.rows:
                row[key] = "23"
            validate(self.rows, self.grid)
            for value in ("", "22", "-1"):
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    validate(
                        [dict(self.rows[0], **{key: value}), *self.rows[1:]], self.grid
                    )

    def test_invalid_claims_and_counters(self):
        for key, value in (
            ("reference", "11"),
            ("audited_reference", "10"),
            ("tolerance", "1e-6"),
            ("limit_s", "2"),
            ("solve_s", "1.00001"),
            ("wall_s", "inf"),
            ("accepted", "1"),
            ("audited", "0"),
            ("check", ""),
            ("bound", "10"),
            ("gap", "1e-6"),
            ("residual", ""),
            ("residual", "nan"),
            ("nodes", "2"),
            ("complemented", "1"),
            ("iterations", "-1"),
            ("instructions", "-1"),
        ):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                validate(
                    [dict(self.rows[0], **{key: value}), *self.rows[1:]], self.grid
                )

    def test_point_rejection_applies_to_both_scores(self):
        self.rows[0].update(
            residual="", check="bad point", audited_check="bad point", audited="0"
        )
        validate(self.rows, self.grid)
        self.rows[0]["audited"] = "1"
        with self.assertRaises(ValueError):
            validate(self.rows, self.grid)


def check_saved(test, name, options, counts):
    tables = Path(__file__).resolve().parents[1] / "benchmarks/results/milp"
    with test.subTest(name=name), redirect_stdout(io.StringIO()) as output:
        mode = "--single" if len(counts) == 2 else "--fail-on-loss"
        test.assertEqual(main([str(tables / f"{name}.tsv"), mode, *options.split()]), 0)
        scores = tuple(
            int(fields[1])
            for line in output.getvalue().splitlines()
            if len(fields := line.split()) == 2 and fields[0] in ("accepted", "audited")
        )
        test.assertEqual(scores, counts)


class SavedComparisons(unittest.TestCase):
    def test_saved_coordinates(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "shift": (23, 24, 4, 4),
            "mixed": (46, 48, 7, 7),
            "controls": (46, 48, 46, 48),
            "core": (512, 512, 30, 30),
            "renew": (288, 288, 288, 288),
            "move": (224, 224, 10, 10),
            "sites": (288, 288, 46, 46),
            "prices": (192, 192, 25, 25),
            "full": (96, 96, 96, 96),
            "stock": (40, 40, 40, 40),
            "compact": (156, 168, 156, 168),
            "fixed": (0, 0, 0, 0),
            "cap": (47, 51, 47, 51),
            "fresh": (115, 120),
            "zero-two": (0, 0, 0, 0),
            "mas": (0, 0, 0, 0),
            "neos": (0, 0, 0, 0),
            "routes": (0, 0, 0, 0),
            "neos-small": (0, 0, 0, 0),
        }
        self.check_saved_suite("coordinates", expected)

    def test_saved_transport(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 156, 168),
            "fixed": (48, 52, 47, 51),
            "compact-mixed": (40, 42, 39, 41),
            "shipment": (10, 10, 0, 0),
            "shipment-fixed": (6, 6, 0, 0),
            "rewrite-signed": (1, 1, 0, 0),
            "rewrite-redundant": (1, 1, 0, 0),
            "rewrite-split": (3, 3, 0, 0),
            "rewrite-odd": (2, 2, 0, 0),
            "rewrite-slack": (3, 3, 0, 0),
            "rewrite-mixed": (2, 2, 0, 0),
            "rewrite-objective": (3, 3, 0, 0),
            "rewrite-mixed-objective": (2, 2, 0, 0),
            "rewrite-complement": (3, 3, 0, 0),
            "rewrite-mixed-complement": (2, 2, 0, 0),
            "rewrite-shifted": (3, 3, 0, 0),
            "rewrite-mixed-shifted": (2, 2, 0, 0),
            "degree": (10, 10, 10, 10),
            "cycles": (120, 120, 97, 97),
            "cycles-mixed": (80, 80, 68, 68),
            "other": (512, 512, 512, 512),
            "transport": (144, 144, 144, 144),
            "transportchange": (96, 96, 96, 96),
            "lanes": (144, 144, 65, 65),
            "laneschange": (96, 96, 47, 47),
            "scaled": (288, 288, 12, 12),
            "scaled-mixed": (256, 256, 6, 6),
            "large-118731": (128, 128, 16, 16),
            "large-760137": (512, 512, 65, 65),
            "large-435303": (640, 640, 81, 81),
            "fresh-orig": (256, 256, 33, 33),
            "fresh-mixed": (256, 256, 34, 34),
            "repeat-gen-ip054": (0, 0, 0, 0),
            "repeat-mas74": (0, 0, 0, 0),
            "repeat-tr12-30": (0, 0, 0, 0),
            "repeat-mixed-assign1-5-8": (0, 0, 0, 0),
            "repeat-mixed-gen-ip054": (0, 0, 0, 0),
            "repeat-mixed-mas74": (0, 0, 0, 0),
            "repeat-mixed-supportcase20": (0, 0, 0, 0),
        }
        self.check_saved_suite("transport", expected)

    def test_saved_copies(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (48, 52, 48, 52),
            "compact-mixed": (41, 43, 41, 43),
            "copies": (69, 72, 11, 11),
            "mixed-copies": (69, 72, 8, 8),
            "single": (17, 18, 1, 1),
            "single-mixed": (17, 18, 1, 1),
            "wider": (53, 57, 6, 6),
            "wider-mixed": (39, 41, 4, 4),
            "general": (256, 256, 16, 16),
            "general-mixed": (256, 256, 20, 20),
            "renewal": (384, 384, 6, 6),
            "renewal-mixed": (384, 384, 3, 3),
            "stock": (128, 128, 0, 0),
            "stock-mixed": (128, 128, 0, 0),
            "transport": (128, 128, 4, 4),
            "transport-mixed": (128, 128, 4, 4),
            "fresh": (864, 864, 864, 864),
            "fresh-mixed": (864, 864, 864, 864),
            "fresh-life": (192, 192, 192, 192),
            "fresh-life-mixed": (192, 192, 192, 192),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (0, 0, 0, 0),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (0, 0, 0, 0),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
        }
        self.check_saved_suite("copies", expected)

    def test_saved_routes(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (48, 52, 48, 52),
            "compact-mixed": (42, 44, 41, 43),
            "copies": (69, 72, 69, 72),
            "mixed-copies": (69, 72, 69, 72),
            "wider": (54, 58, 53, 57),
            "wider-mixed": (41, 43, 39, 41),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (0, 0, 0, 0),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (1, 1, 0, 0),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
            "limited-mixed": (31, 33, 30, 32),
            "limited-copies": (30, 32, 28, 30),
            "gates-ordered": (16, 16, 11, 11),
            "gates-signed": (12, 12, 6, 6),
            "gates-redundant": (12, 12, 8, 8),
            "gates-split": (12, 12, 8, 8),
            "gates-odd": (12, 12, 7, 7),
            "gates-slack": (12, 12, 8, 8),
            "gates-mixed": (12, 12, 9, 9),
            "gates-objective": (12, 12, 9, 9),
            "gates-mixed-objective": (12, 12, 10, 10),
            "gates-complement": (12, 12, 1, 1),
            "gates-mixed-complement": (12, 12, 5, 5),
            "gates-shifted": (12, 12, 8, 8),
            "gates-mixed-shifted": (12, 12, 4, 4),
            "gates-expanded": (12, 12, 9, 9),
            "gates-copies": (12, 12, 6, 6),
            "gates-mixed-copies": (12, 12, 1, 1),
            "reserves-ordered": (192, 192, 192, 192),
            "reserves-complement": (192, 192, 27, 27),
            "reserves-mixed-complement": (192, 192, 27, 27),
            "reserves-mixed-shifted": (192, 192, 19, 19),
            "reserves-mixed-copies": (192, 192, 19, 19),
            "branches-ordered": (336, 336, 177, 177),
            "long-branches-ordered": (192, 192, 6, 6),
            "terminals-ordered": (192, 192, 158, 158),
            "distribution-ordered": (120, 120, 42, 42),
            "branches-copies": (224, 224, 120, 120),
            "long-branches-copies": (128, 128, 4, 4),
            "terminals-copies": (128, 128, 8, 8),
            "distribution-copies": (80, 80, 18, 18),
            "branches-mixed-copies": (224, 224, 117, 117),
            "long-branches-mixed-copies": (128, 128, 4, 4),
            "terminals-mixed-copies": (128, 128, 95, 95),
            "distribution-mixed-copies": (80, 80, 26, 26),
            "held-terminals": (128, 128, 13, 13),
            "held-distribution": (72, 72, 29, 29),
            "held-fees": (152, 152, 12, 12),
            "held-stops": (84, 84, 29, 29),
            "held-deliveries": (160, 160, 160, 160),
            "held-renewal": (96, 96, 96, 96),
            "held-general": (256, 256, 256, 256),
        }
        self.check_saved_suite("routes", expected)

    def test_saved_shifts(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (48, 52, 48, 52),
            "compact-mixed": (42, 44, 42, 44),
            "copies": (69, 72, 69, 72),
            "mixed-copies": (69, 72, 69, 72),
            "wider": (54, 58, 54, 58),
            "wider-mixed": (41, 43, 41, 43),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (0, 0, 0, 0),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (1, 1, 1, 1),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
            "schedule-ordered": (18, 18, 18, 18),
            "schedule-signed": (12, 12, 12, 12),
            "schedule-redundant": (12, 12, 12, 12),
            "schedule-split": (12, 12, 12, 12),
            "schedule-odd": (12, 12, 12, 12),
            "schedule-slack": (12, 12, 12, 12),
            "schedule-mixed": (12, 12, 12, 12),
            "schedule-objective": (12, 12, 12, 12),
            "schedule-mixed-objective": (12, 12, 12, 12),
            "schedule-complement": (12, 12, 12, 12),
            "schedule-mixed-complement": (12, 12, 12, 12),
            "schedule-shifted": (12, 12, 12, 12),
            "schedule-mixed-shifted": (12, 12, 12, 12),
            "schedule-expanded": (12, 12, 12, 12),
            "schedule-copies": (12, 12, 12, 12),
            "schedule-mixed-copies": (12, 12, 12, 12),
            "small-ordered": (288, 288, 288, 288),
            "small-signed": (192, 192, 192, 192),
            "small-mixed": (192, 192, 192, 192),
            "small-complement": (192, 192, 192, 192),
            "small-shifted": (192, 192, 192, 192),
            "small-mixed-shifted": (192, 192, 192, 192),
            "small-mixed-copies": (192, 192, 192, 192),
            "large-ordered": (216, 216, 0, 0),
            "large-mixed-shifted": (144, 144, 0, 0),
            "large-mixed-copies": (144, 144, 0, 0),
            "irregular-ordered": (216, 216, 0, 0),
            "irregular-mixed-shifted": (144, 144, 0, 0),
            "irregular-mixed-copies": (144, 144, 0, 0),
            "fresh-small": (120, 120, 120, 120),
            "fresh-large": (120, 120, 0, 0),
            "fresh-irregular": (120, 120, 0, 0),
            "held-deliveries": (160, 160, 160, 160),
            "held-renewal": (96, 96, 96, 96),
            "held-general": (256, 256, 256, 256),
        }
        self.check_saved_suite("shifts", expected)

    def test_saved_groups(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (49, 53, 48, 52),
            "compact-mixed": (47, 51, 42, 44),
            "copies": (69, 72, 69, 72),
            "mixed-copies": (69, 72, 69, 72),
            "wider": (54, 58, 54, 58),
            "wider-mixed": (46, 50, 41, 43),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (0, 0, 0, 0),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (2, 2, 1, 1),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
            "pump-limit": (20, 20, 0, 0),
            "pump-plain": (9, 9, 9, 9),
            "pump-bar": (0, 0, 0, 0),
            "pump-stress-complement": (5, 6, 2, 2),
            "pump-stress-mixed-complement": (3, 4, 0, 0),
            "pump-stress-mixed-shifted": (3, 4, 0, 0),
            "pump-stress-mixed-copies": (3, 4, 0, 0),
            "pump-base": (48, 48, 48, 48),
            "public-ordered": (10, 14, 10, 14),
            "public-signed": (15, 21, 0, 0),
            "public-redundant": (15, 21, 0, 0),
            "public-split": (15, 21, 0, 0),
            "public-odd": (15, 21, 0, 0),
            "public-complement": (15, 21, 0, 3),
            "public-shifted": (15, 21, 15, 21),
            "public-mixed-shifted": (15, 21, 0, 0),
            "public-mixed-copies": (15, 21, 0, 0),
            "public-objective": (15, 21, 15, 21),
            "public-mixed-objective": (15, 21, 0, 0),
            "public-mixed-complement": (15, 21, 0, 0),
            "public-mixed": (15, 21, 0, 0),
            "public-slack": (15, 21, 15, 21),
            "public-expanded": (15, 21, 0, 0),
            "public-copies": (15, 21, 15, 21),
            "generated-sequences-ordered": (64, 64, 34, 34),
            "generated-sequences-signed": (64, 64, 0, 0),
            "generated-sequences-mixed-shifted": (64, 64, 0, 0),
            "generated-sequences-mixed-copies": (64, 64, 0, 0),
            "generated-selections-ordered": (48, 48, 14, 14),
            "generated-selections-signed": (48, 48, 14, 14),
            "generated-selections-mixed-shifted": (48, 48, 14, 14),
            "generated-selections-mixed-copies": (48, 48, 14, 14),
            "generated-group-costs-ordered": (48, 48, 48, 48),
            "generated-group-costs-signed": (48, 48, 0, 0),
            "generated-group-costs-mixed-shifted": (48, 48, 1, 1),
            "generated-group-costs-mixed-copies": (48, 48, 2, 2),
            "generated-partitions-ordered": (48, 48, 48, 48),
            "generated-partitions-signed": (48, 48, 0, 0),
            "generated-partitions-mixed-shifted": (48, 48, 0, 0),
            "generated-partitions-mixed-copies": (48, 48, 0, 0),
            "generated-job-starts-ordered": (48, 48, 16, 16),
            "generated-job-starts-signed": (48, 48, 0, 0),
            "generated-job-starts-mixed-shifted": (48, 48, 0, 0),
            "generated-job-starts-mixed-copies": (48, 48, 0, 0),
            "generated-start-windows-ordered": (48, 48, 4, 4),
            "generated-start-windows-signed": (48, 48, 0, 0),
            "generated-start-windows-mixed-shifted": (48, 48, 0, 0),
            "generated-start-windows-mixed-copies": (48, 48, 0, 0),
            "generated-products-ordered": (64, 64, 64, 64),
            "generated-products-signed": (64, 64, 20, 20),
            "generated-products-mixed-shifted": (64, 64, 20, 20),
            "generated-products-mixed-copies": (64, 64, 20, 20),
            "generated-weighted-products-ordered": (48, 48, 7, 7),
            "generated-weighted-products-signed": (48, 48, 0, 0),
            "generated-weighted-products-mixed-shifted": (48, 48, 0, 0),
            "generated-weighted-products-mixed-copies": (48, 48, 0, 0),
            "generated-overloads-ordered": (64, 64, 7, 7),
            "generated-overloads-signed": (64, 64, 17, 17),
            "generated-overloads-mixed-shifted": (64, 64, 11, 11),
            "generated-overloads-mixed-copies": (64, 64, 7, 7),
            "generated-allocations-ordered": (64, 64, 48, 48),
            "generated-allocations-signed": (64, 64, 4, 4),
            "generated-allocations-mixed-shifted": (64, 64, 4, 4),
            "generated-allocations-mixed-copies": (64, 64, 4, 4),
            "generated-large-allocations-ordered": (48, 48, 10, 10),
            "generated-large-allocations-signed": (48, 48, 0, 0),
            "generated-large-allocations-mixed-shifted": (48, 48, 0, 0),
            "generated-large-allocations-mixed-copies": (48, 48, 0, 0),
            "held-sequences-mixed-complement": (48, 48, 0, 0),
            "held-selections-mixed-complement": (36, 36, 14, 14),
            "held-group-costs-mixed-complement": (36, 36, 0, 0),
            "held-partitions-mixed-complement": (36, 36, 1, 1),
            "held-job-starts-mixed-complement": (36, 36, 0, 0),
            "held-start-windows-mixed-complement": (36, 36, 0, 0),
            "held-products-mixed-complement": (48, 48, 7, 7),
            "held-weighted-products-mixed-complement": (36, 36, 6, 6),
            "held-overloads-mixed-complement": (48, 48, 11, 11),
            "held-allocations-mixed-complement": (48, 48, 5, 5),
            "held-large-allocations-mixed-complement": (36, 36, 0, 0),
            "control-deliveries": (160, 160, 160, 160),
            "control-renewal": (96, 96, 96, 96),
            "control-general": (256, 256, 256, 256),
            "control-shifts": (120, 120, 120, 120),
            "repeatcheck-spread": (0, 0, 0, 0),
        }
        self.check_saved_suite("groups", expected)

    def test_saved_choices(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (162, 174, 159, 171),
            "fixed": (49, 53, 49, 53),
            "compact-mixed": (48, 52, 47, 51),
            "copies": (69, 72, 69, 72),
            "mixed-copies": (69, 72, 69, 72),
            "wider": (54, 58, 54, 58),
            "wider-mixed": (47, 51, 46, 50),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (1, 1, 0, 0),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (2, 2, 2, 2),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
            "pump-limit": (20, 20, 20, 20),
            "pump-plain": (9, 9, 9, 9),
            "pump-bar": (0, 0, 0, 0),
            "pump-stress-complement": (6, 7, 5, 6),
            "pump-stress-mixed-complement": (4, 5, 3, 4),
            "pump-stress-mixed-shifted": (4, 5, 3, 4),
            "pump-stress-mixed-copies": (4, 5, 3, 4),
            "pump-base": (48, 48, 48, 48),
            "public-pack-ordered": (9, 9, 6, 6),
            "public-pack-signed": (6, 6, 4, 4),
            "public-pack-mixed-shifted": (6, 6, 4, 4),
            "public-pack-mixed-copies": (6, 6, 4, 4),
            "public-pack-mixed-complement": (6, 6, 4, 4),
            "public-line-ordered": (0, 0, 0, 0),
            "public-line-signed": (0, 0, 0, 0),
            "public-line-mixed-shifted": (0, 0, 0, 0),
            "public-line-mixed-copies": (0, 0, 0, 0),
            "public-line-mixed-complement": (0, 0, 0, 0),
            "public-root-ordered": (3, 3, 2, 2),
            "public-root-signed": (2, 2, 2, 2),
            "public-root-mixed-shifted": (2, 2, 0, 0),
            "public-root-mixed-copies": (2, 2, 0, 0),
            "public-root-mixed-complement": (2, 2, 0, 0),
            "public-close-ordered": (6, 6, 3, 3),
            "public-close-signed": (4, 4, 2, 2),
            "public-close-mixed-shifted": (4, 4, 2, 2),
            "public-close-mixed-copies": (4, 4, 2, 2),
            "public-close-mixed-complement": (4, 4, 2, 2),
            "public-hold-split": (4, 4, 2, 2),
            "public-hold-odd": (4, 4, 2, 2),
            "public-hold-redundant": (4, 4, 2, 2),
            "public-hold-complement": (4, 4, 2, 2),
            "public-hold-copies": (4, 4, 2, 2),
            "public-hold-mixed-objective": (4, 4, 2, 2),
            "public-hold-objective": (4, 4, 2, 2),
            "public-hold-slack": (4, 4, 2, 2),
            "public-hold-shifted": (4, 4, 2, 2),
            "public-hold-expanded": (4, 4, 2, 2),
            "public-hold-mixed": (4, 4, 2, 2),
            "public-extra-redundant": (4, 4, 2, 2),
            "public-extra-objective": (4, 4, 2, 2),
            "public-extra-odd": (4, 4, 2, 2),
            "public-extra-split": (4, 4, 2, 2),
            "public-extra-shifted": (4, 4, 2, 2),
            "public-extra-complement": (4, 4, 2, 2),
            "public-activation": (5, 5, 5, 5),
            "generated-partitions-ordered": (48, 48, 48, 48),
            "generated-partitions-signed": (48, 48, 48, 48),
            "generated-partitions-mixed-shifted": (48, 48, 48, 48),
            "generated-partitions-mixed-copies": (48, 48, 48, 48),
            "generated-overloads-ordered": (64, 64, 64, 64),
            "generated-overloads-signed": (64, 64, 64, 64),
            "generated-overloads-mixed-shifted": (64, 64, 64, 64),
            "generated-overloads-mixed-copies": (64, 64, 64, 64),
            "generated-selections-ordered": (48, 48, 48, 48),
            "generated-selections-signed": (48, 48, 48, 48),
            "generated-selections-mixed-shifted": (48, 48, 48, 48),
            "generated-selections-mixed-copies": (48, 48, 48, 48),
            "generated-selection-limits-ordered": (48, 48, 38, 38),
            "generated-selection-limits-signed": (48, 48, 38, 38),
            "generated-selection-limits-mixed-shifted": (48, 48, 38, 38),
            "generated-selection-limits-mixed-copies": (48, 48, 38, 38),
            "generated-costed-covers-ordered": (48, 48, 12, 12),
            "generated-costed-covers-signed": (48, 48, 11, 11),
            "generated-costed-covers-mixed-shifted": (48, 48, 10, 10),
            "generated-costed-covers-mixed-copies": (48, 48, 10, 10),
            "generated-adjacent-covers-ordered": (48, 48, 48, 48),
            "generated-adjacent-covers-signed": (46, 46, 42, 42),
            "generated-adjacent-covers-mixed-shifted": (45, 45, 42, 42),
            "generated-adjacent-covers-mixed-copies": (45, 45, 39, 39),
            "generated-shared-lots-ordered": (64, 64, 0, 0),
            "generated-shared-lots-signed": (64, 64, 0, 0),
            "generated-shared-lots-mixed-shifted": (64, 64, 0, 0),
            "generated-shared-lots-mixed-copies": (64, 64, 0, 0),
            "generated-line-prices-ordered": (48, 48, 2, 2),
            "generated-line-prices-signed": (48, 48, 0, 0),
            "generated-line-prices-mixed-shifted": (48, 48, 0, 0),
            "generated-line-prices-mixed-copies": (48, 48, 0, 0),
            "held-partitions-mixed-complement": (36, 36, 36, 36),
            "held-overloads-mixed-complement": (48, 48, 48, 48),
            "held-selections-mixed-complement": (36, 36, 36, 36),
            "held-selection-limits-mixed-complement": (36, 36, 30, 30),
            "held-costed-covers-mixed-complement": (36, 36, 0, 0),
            "held-adjacent-covers-mixed-complement": (34, 34, 34, 34),
            "held-shared-lots-mixed-complement": (48, 48, 0, 0),
            "held-line-prices-mixed-complement": (36, 36, 0, 0),
            "control-deliveries": (160, 160, 160, 160),
            "control-renewal": (96, 96, 96, 96),
            "control-general": (256, 256, 256, 256),
            "control-shifts": (120, 120, 120, 120),
            "control-inventory-mixed-shifted": (48, 48, 48, 48),
            "control-group-costs-mixed-shifted": (36, 36, 36, 36),
            "control-weighted-products-mixed-shifted": (36, 36, 36, 36),
        }
        self.check_saved_suite("choices", expected)

    def test_saved_frontiers(self):
        expected = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (162, 174, 162, 174),
            "fixed": (49, 53, 49, 53),
            "compact-mixed": (48, 52, 48, 52),
            "copies": (69, 72, 69, 72),
            "mixed-copies": (69, 72, 69, 72),
            "wider": (54, 58, 54, 58),
            "wider-mixed": (47, 51, 47, 51),
            "repeat-sample": (36, 36, 36, 36),
            "repeat-mixed": (36, 36, 36, 36),
            "repeat-bounds": (0, 0, 0, 0),
            "repeat-sets": (0, 0, 0, 0),
            "repeat-pack": (0, 0, 0, 0),
            "repeat-spread": (0, 0, 0, 0),
            "repeat-routes": (0, 0, 0, 0),
            "repeat-travel": (0, 0, 0, 0),
            "repeat-caps": (1, 1, 1, 1),
            "repeat-other": (0, 0, 0, 0),
            "repeat-stages": (0, 0, 0, 0),
            "repeat-values": (0, 0, 0, 0),
            "repeat-mixed-small": (2, 2, 2, 2),
            "repeat-mixed-large": (0, 0, 0, 0),
            "repeat-mixed-activations": (0, 0, 0, 0),
            "pump-limit": (20, 20, 20, 20),
            "pump-plain": (9, 9, 9, 9),
            "pump-bar": (0, 0, 0, 0),
            "pump-stress-complement": (6, 7, 6, 7),
            "pump-stress-mixed-complement": (4, 5, 4, 5),
            "pump-stress-mixed-shifted": (4, 5, 4, 5),
            "pump-stress-mixed-copies": (4, 5, 4, 5),
            "pump-base": (48, 48, 48, 48),
            "public-root-ordered": (3, 3, 3, 3),
            "public-root-signed": (2, 2, 2, 2),
            "public-root-mixed-shifted": (2, 2, 2, 2),
            "public-root-mixed-copies": (2, 2, 2, 2),
            "public-root-mixed-complement": (2, 2, 2, 2),
            "public-close-ordered": (6, 6, 6, 6),
            "public-close-signed": (4, 4, 4, 4),
            "public-close-mixed-shifted": (4, 4, 4, 4),
            "public-close-mixed-copies": (4, 4, 4, 4),
            "public-close-mixed-complement": (4, 4, 4, 4),
            "public-hold-split": (4, 4, 4, 4),
            "public-hold-odd": (4, 4, 4, 4),
            "public-hold-redundant": (4, 4, 4, 4),
            "public-hold-complement": (4, 4, 4, 4),
            "public-hold-copies": (4, 4, 4, 4),
            "public-hold-mixed-objective": (4, 4, 4, 4),
            "public-hold-objective": (4, 4, 4, 4),
            "public-hold-slack": (4, 4, 4, 4),
            "public-hold-shifted": (4, 4, 4, 4),
            "public-hold-expanded": (4, 4, 4, 4),
            "public-hold-mixed": (4, 4, 4, 4),
            "generated-costed-covers-ordered": (48, 48, 48, 48),
            "generated-costed-covers-signed": (48, 48, 48, 48),
            "generated-costed-covers-mixed-shifted": (48, 48, 48, 48),
            "generated-costed-covers-mixed-copies": (48, 48, 48, 48),
            "generated-adjacent-covers-ordered": (48, 48, 48, 48),
            "generated-adjacent-covers-signed": (48, 48, 46, 46),
            "generated-adjacent-covers-mixed-shifted": (48, 48, 45, 45),
            "generated-adjacent-covers-mixed-copies": (48, 48, 45, 45),
            "generated-trees-ordered": (60, 60, 60, 60),
            "generated-trees-mixed-shifted": (60, 60, 60, 60),
            "generated-trees-mixed-copies": (60, 60, 60, 60),
            "generated-trees-mixed-objective": (60, 60, 60, 60),
            "generated-trees-odd": (60, 60, 60, 60),
            "held-costed-covers-mixed-complement": (36, 36, 36, 36),
            "held-adjacent-covers-mixed-complement": (36, 36, 34, 34),
            "held-chain-extra-odd": (72, 72, 70, 70),
            "held-chain-extra-mixed-objective": (72, 72, 69, 69),
            "held-chain-extra-mixed-shifted": (72, 72, 68, 68),
            "held-chain-extra-mixed-copies": (72, 72, 72, 72),
            "held-chain-plus-ordered": (60, 60, 60, 60),
            "held-chain-plus-signed": (60, 60, 60, 60),
            "held-chain-plus-mixed-shifted": (60, 60, 60, 60),
            "held-chain-plus-mixed-copies": (60, 60, 60, 60),
            "held-chain-plus-mixed-complement": (60, 60, 60, 60),
            "held-chain-last-mixed-copies": (96, 96, 95, 95),
            "held-chain-last-mixed-shifted": (96, 96, 96, 96),
            "held-chain-next-odd": (72, 72, 71, 71),
            "held-chain-next-mixed-objective": (72, 72, 72, 72),
            "held-extra-tree-ordered": (96, 96, 80, 80),
            "held-extra-tree-signed": (96, 96, 32, 32),
            "held-extra-tree-mixed-shifted": (96, 96, 26, 26),
            "held-extra-tree-mixed-copies": (96, 96, 39, 39),
            "held-extra-tree-mixed-complement": (96, 96, 41, 41),
            "held-extra-tree-mixed-objective": (96, 96, 40, 40),
            "held-blind-adjacent-covers-expanded": (60, 60, 8, 8),
            "held-blind-tree-choices-expanded": (60, 60, 25, 25),
            "held-blind-adjacent-covers-mixed": (60, 60, 2, 2),
            "held-blind-tree-choices-mixed": (60, 60, 45, 45),
            "held-blind-adjacent-covers-redundant": (60, 60, 0, 0),
            "held-blind-tree-choices-redundant": (60, 60, 18, 18),
            "held-blind-adjacent-covers-complement": (60, 60, 12, 12),
            "held-blind-tree-choices-complement": (60, 60, 42, 42),
            "control-deliveries": (160, 160, 160, 160),
            "control-renewal": (96, 96, 96, 96),
            "control-general": (256, 256, 256, 256),
            "control-shifts": (120, 120, 120, 120),
            "control-inventory-mixed-shifted": (48, 48, 48, 48),
            "control-group-costs-mixed-shifted": (36, 36, 36, 36),
            "control-weighted-products-mixed-shifted": (36, 36, 36, 36),
            "control-partitions-mixed-copies": (48, 48, 48, 48),
            "control-overloads-mixed-copies": (64, 64, 64, 64),
            "control-selections-mixed-copies": (48, 48, 48, 48),
            "control-selection-limits-mixed-copies": (48, 48, 48, 48),
            "control-shared-lots-mixed-copies": (64, 64, 64, 64),
            "control-line-prices-mixed-copies": (48, 48, 48, 48),
        }
        self.check_saved_suite("frontiers", expected)

    def check_saved_suite(self, suite, expected):
        directory = (
            Path(__file__).resolve().parents[1] / "benchmarks/results/milp" / suite
        )
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] == "jkopt":
                    name = run["table"]
                    check_saved(
                        self, f"{suite}/{name}", run["options"], expected.pop(name)
                    )
        self.assertFalse(expected)

    def test_completeness_and_pass_counts(self):
        for name, options, counts in (
            ("sample/ordered", "--rounds 3", (207, 216, 93, 93)),
            (
                "sample/compact",
                "--panel compact --rounds 3 --orders original",
                (153, 165, 99, 108),
            ),
            (
                "sample/generated",
                "--panel generated --form mixed-complement --orders 851383 392561 --seed 237589 --count 32 --nodes 1",
                (512, 512, 52, 52),
            ),
            (
                "sample/combined",
                "--form mixed-complement --orders 893213 672317 583039 572839 103139",
                (115, 120),
            ),
            (
                "delivery/orders",
                "--panel delivery --form ordered --seed 804253 --count 30 --orders original reverse 102067 --nodes 1",
                (720, 720, 15, 15),
            ),
            (
                "delivery/rewrites",
                "--panel delivery --form mixed-complement --seed 425936 --count 30 --orders 75449 670403 --nodes 1",
                (480, 480, 10, 10),
            ),
            (
                "delivery/sample",
                "--panel sample --orders original reverse 174387",
                (69, 72, 69, 72),
            ),
            ("delivery/compact", "--panel compact --orders original", (51, 55, 51, 55)),
            (
                "delivery/combined",
                "--panel sample --form mixed-complement --orders 348703 184791",
                (46, 48, 46, 48),
            ),
            (
                "delivery/root",
                "--panel compact --orders original --nodes 1",
                (40, 44, 40, 44),
            ),
            (
                "fleet/sample",
                "--panel sample --orders original reverse 174387 --rounds 2",
                (138, 144, 138, 144),
            ),
            (
                "fleet/combined",
                "--panel sample --form mixed-complement --orders 241937 728711 500471",
                (69, 72, 69, 72),
            ),
            (
                "fleet/root",
                "--panel compact --orders original --nodes 1",
                (40, 44, 40, 44),
            ),
            (
                "fleet/compact",
                "--panel compact --orders original --rounds 3",
                (156, 168, 153, 165),
            ),
            (
                "fleet/fixed800",
                "--panel compact --only aligninq ran14x18-disj-8 --nodes 800 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "fleet/fixed32000",
                "--panel compact --only mas74 mas76 --nodes 32000 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "fleet/fixed1600",
                "--panel compact --only neos17 tr12-30 --nodes 1600 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "fleet/fixed48000",
                "--panel compact --only gen-ip002 gen-ip054 --nodes 48000 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "fleet/berkel",
                "--panel compact --only neos-4954672-berkel --form mixed-complement --orders 491117 201919 359237 611623 920573",
                (5, 5, 0, 0),
            ),
            (
                "calendars/compact",
                "--panel compact --orders original --rounds 3",
                (156, 168, 156, 168),
            ),
            (
                "calendars/sample",
                "--panel sample --orders original reverse 174387 --rounds 2",
                (138, 144, 138, 144),
            ),
            (
                "calendars/rewrite",
                "--panel sample --form mixed-complement --orders 911547 217661 708419",
                (69, 72, 69, 72),
            ),
            (
                "calendars/fleet",
                "--panel compact --only neos-4954672-berkel --orders original reverse 174387 435511 470194 --rounds 3",
                (15, 15, 15, 15),
            ),
            (
                "calendars/small",
                "--panel compact --only neos-4954672-berkel --nodes 512 --orders original reverse 174387 435511 470194 --rounds 2",
                (10, 10, 0, 0),
            ),
            (
                "calendars/cap",
                "--panel compact --only neos-4954672-berkel --nodes 4096 --orders original reverse 174387 435511 470194 --rounds 2",
                (10, 10, 0, 0),
            ),
            (
                "calendars/alias",
                "--panel compact --only neos-4954672-berkel --form mixed-complement --orders 201139 908861 451513 49013 680383 --rounds 2",
                (10, 10, 10, 10),
            ),
            (
                "calendars/fixed800",
                "--panel compact --only ran14x18-disj-8 --nodes 800 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "calendars/fixed32000",
                "--panel compact --only mas74 mas76 --nodes 32000 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "calendars/fixed48000",
                "--panel compact --only gen-ip002 gen-ip054 --nodes 48000 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
            (
                "calendars/fixed160",
                "--panel compact --only neos-1396125 --nodes 160 --orders original reverse 174387 --rounds 2",
                (0, 0, 0, 0),
            ),
        ):
            check_saved(self, name, options, counts)


if __name__ == "__main__":
    unittest.main()
