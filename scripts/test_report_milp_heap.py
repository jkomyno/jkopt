import argparse
import csv
import unittest
from pathlib import Path

from check_milp_forms import selection, trials
from compare_milp_heap import FIELDS, record, validate
from report_miplib import audit


class HeapRecord(unittest.TestCase):
    def test_node_cap_and_complete_record(self):
        heading = "\t".join(FIELDS) + "\n"
        row = "test\tNodeLimit\t\t12\t\t8\t15\t24\t343048\t337920\n"
        data = record(heading + row, "test", 8)
        self.assertEqual(data["peak_live_bytes"], "337920")
        self.assertEqual(data["objective"], "")
        record(heading + row.replace("NodeLimit", "Infeasible"), "test", 9)
        for malformed in (
            "",
            row[:-3] + "\t",
            row + row,
            row.replace("343048", "12"),
            row.replace("337920", "-1"),
            row.replace("test", "other"),
            row.replace("NodeLimit", "TimeLimit"),
            row.replace("\t8\t", "\t9\t"),
            row.replace("\t8\t", "\t7\t"),
        ):
            with self.subTest(line=malformed), self.assertRaises(ValueError):
                record(heading + malformed, "test", 8)

    def test_saved_pairs_cover_the_grid_and_keep_memory_within_baseline(self):
        directory = (
            Path(__file__).resolve().parents[1] / "benchmarks/results/milp/coordinates"
        )
        expected = {
            "heap-64": 6,
            "heap-512": 12,
            "heap-10000": 2,
            "heap-limits": 12,
            "heap-renewal": 12,
            "heap-shift": 12,
            "heap-periods": 6,
            "heap-fleet": 1,
            "heap-grid": 12,
            "repeat-heap-64": 6,
            "repeat-heap-512": 12,
            "repeat-heap-10000": 2,
        }
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] != "jkopt-heap":
                    continue
                name = run["table"]
                with self.subTest(table=name):
                    self.check_table(
                        directory / f"{name}.tsv", run["options"], expected.pop(name)
                    )
        self.assertFalse(expected)

    def test_saved_transport_heap(self):
        # Pair count and recorded increases in calls, total and peak bytes.
        expected = {
            "heap-cycle": (20, 0, 0, 0),
            "heap-cycled": (20, 0, 0, 0),
            "heap-degree": (3, 0, 0, 0),
            "heap-pub": (3, 0, 0, 0),
            "heap-transport": (16, 0, 0, 0),
            "heap-transportmix": (16, 0, 0, 0),
            "heap-lanes": (16, 0, 0, 0),
            "heap-lanesmix": (16, 0, 0, 0),
            "heap-sample": (24, 0, 0, 0),
            "heap-public": (1, 0, 0, 0),
            "heap-narrow": (64, 0, 0, 3),
            "heap-large-118731": (128, 1, 10, 25),
            "heap-large-760137": (512, 5, 23, 54),
            "heap-large-435303": (640, 6, 27, 71),
            "heap-fresh-orig": (256, 3, 7, 18),
            "heap-fresh-mixed": (256, 0, 11, 28),
            "heap-compact": (72, 0, 0, 0),
            "heap-different": (1, 0, 0, 0),
        }
        # Both rewritten problems have multiple optimal shipping plans.
        # Pin the two changes in residual even though both are below 1e-14.
        residuals = {
            "transport_scale-sparse-718069": (0.0, 1.7763568394002505e-15),
            "transport_scale-low-718073": (
                7.105427357601002e-15,
                1.1102230246251565e-16,
            ),
        }
        for run, case, a, b in self.saved_pairs("transport", expected):
            name = run["table"]
            if name in ("heap-sample", "heap-different"):
                self.assertEqual(a, b)
            elif run["baseline"] == "bb76af7b":
                for key in (
                    "status",
                    "objective",
                    "bound",
                    "nodes",
                    "iterations",
                ):
                    self.assertEqual(a[key], b[key], (name, case["name"], key))
                if a["violation"] != b["violation"]:
                    self.assertEqual(
                        (float(a["violation"]), float(b["violation"])),
                        residuals.pop(case["name"]),
                    )
        self.assertFalse(residuals)

    def test_saved_copies_heap(self):
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-copies": (24, 3, 3, 3),
            "heap-mixed": (24, 1, 1, 1),
            "heap-generated": (128, 0, 0, 0),
            "heap-renewal": (96, 0, 0, 0),
            "heap-transport": (128, 0, 0, 0),
            "heap-late-original": (72, 0, 0, 0),
            "heap-late-copies": (24, 0, 0, 0),
            "heap-late-mixed": (24, 0, 0, 0),
            "heap-late-generated": (128, 0, 0, 0),
            "heap-late-renewal": (96, 0, 0, 0),
            "heap-late-transport": (128, 0, 0, 0),
        }
        # Both sets of runs include the same intermediate binary.
        # Check its records in order, including all allocation counts.
        from collections import deque

        middle = {}
        for run, case, a, b in self.saved_pairs("copies", expected):
            name = run["table"]
            if name.startswith("heap-late-"):
                prior = name.replace("heap-late-", "heap-")
                self.assertEqual(middle[prior].popleft(), (run["options"], a))
            else:
                middle.setdefault(name, deque()).append((run["options"], b))
            if run["table"] in ("heap-original", "heap-late-original"):
                for key in ("objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (case["name"], key))
            if a["status"] in ("Optimal", "Infeasible"):
                self.assertEqual(a["status"], b["status"], case["name"])

        self.assertTrue(all(not entries for entries in middle.values()))

    def test_saved_routes_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 0, 0, 0),
            "heap-gates-ordered": (16, 0, 0, 0),
            "heap-gates-mixed-shifted": (12, 0, 0, 0),
            "heap-gates-copies": (12, 0, 0, 0),
            "heap-gates-mixed-copies": (12, 0, 0, 0),
            "heap-reserves-ordered": (56, 0, 0, 0),
            "heap-reserves-mixed-copies": (56, 0, 0, 0),
            "heap-branches-ordered": (112, 0, 0, 0),
            "heap-branches-mixed-copies": (112, 0, 0, 0),
            "heap-long-branches-ordered": (112, 0, 0, 0),
            "heap-long-branches-mixed-copies": (112, 0, 0, 0),
            "heap-terminals-ordered": (56, 0, 0, 0),
            "heap-terminals-mixed-copies": (56, 0, 0, 0),
            "heap-distribution-ordered": (56, 0, 0, 0),
            "heap-distribution-mixed-copies": (56, 0, 0, 0),
        }
        self.check_controls_and_optima("routes", expected)

    def test_saved_shifts_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 0, 0, 0),
            "heap-schedule-ordered": (18, 0, 0, 0),
            "heap-schedule-mixed-shifted": (12, 0, 0, 0),
            "heap-schedule-copies": (12, 0, 0, 0),
            "heap-schedule-mixed-copies": (12, 0, 0, 0),
            "heap-small-ordered": (168, 0, 0, 0),
            "heap-small-mixed-copies": (168, 0, 0, 0),
            "heap-large-ordered": (24, 0, 0, 0),
            "heap-large-mixed-copies": (24, 0, 0, 0),
            "heap-irregular-ordered": (24, 0, 0, 0),
            "heap-irregular-mixed-copies": (24, 0, 0, 0),
        }
        self.check_controls_and_optima("shifts", expected)

    def check_controls_and_optima(self, suite, expected):
        controls = {"heap-original", "heap-mixed", "heap-copies"}
        for run, case, a, b in self.saved_pairs(suite, expected):
            name = run["table"]
            if name in controls:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (name, case["name"], key))
            else:
                self.assertEqual(b["status"], "Optimal", case["name"])
                self.assertEqual(b["objective"], b["bound"])
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))

    def test_saved_groups_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 12, 12, 1),
            "heap-mixed": (24, 6, 8, 1),
            "heap-copies": (24, 6, 7, 1),
            "heap-public-ordered": (14, 0, 0, 0),
            "heap-public-signed": (21, 0, 0, 0),
            "heap-public-mixed-shifted": (21, 0, 0, 0),
            "heap-public-mixed-copies": (21, 0, 0, 0),
            "heap-public-mixed-complement": (21, 0, 0, 0),
            "heap-sequences-ordered": (16, 0, 0, 0),
            "heap-sequences-mixed-copies": (16, 0, 0, 0),
            "heap-selections-ordered": (12, 0, 0, 0),
            "heap-selections-mixed-copies": (12, 0, 0, 0),
            "heap-group-costs-ordered": (12, 0, 0, 0),
            "heap-group-costs-mixed-copies": (12, 0, 0, 0),
            "heap-partitions-ordered": (12, 0, 0, 0),
            "heap-partitions-mixed-copies": (12, 0, 0, 0),
            "heap-job-starts-ordered": (12, 0, 0, 0),
            "heap-job-starts-mixed-copies": (12, 0, 0, 0),
            "heap-start-windows-ordered": (12, 0, 0, 0),
            "heap-start-windows-mixed-copies": (12, 0, 0, 0),
            "heap-products-ordered": (16, 0, 0, 0),
            "heap-products-mixed-copies": (16, 0, 0, 0),
            "heap-weighted-products-ordered": (12, 0, 0, 0),
            "heap-weighted-products-mixed-copies": (12, 0, 0, 0),
            "heap-overloads-ordered": (16, 0, 0, 0),
            "heap-overloads-mixed-copies": (16, 0, 0, 0),
            "heap-allocations-ordered": (16, 0, 0, 0),
            "heap-allocations-mixed-copies": (16, 0, 0, 0),
            "heap-large-allocations-ordered": (12, 0, 0, 0),
            "heap-large-allocations-mixed-copies": (12, 0, 0, 0),
            "heap-check-spread": (1, 1, 1, 0),
        }
        controls = {"heap-original", "heap-mixed", "heap-copies", "heap-check-spread"}
        for run, case, a, b in self.saved_pairs("groups", expected):
            name = run["table"]
            instance = case["name"]
            if name == "heap-original" and instance == "22433":
                self.assertEqual((a["status"], b["status"]), ("NodeLimit", "Optimal"))
                self.assertEqual((b["objective"], b["bound"]), ("21477", "21477"))
                self.assertLess(int(b["nodes"]), int(a["nodes"]))
            elif name == "heap-original" and instance == "supportcase26":
                self.assertEqual(b["status"], "Optimal")
                self.assertAlmostEqual(float(b["objective"]), float(a["objective"]))
                self.assertAlmostEqual(float(b["bound"]), float(a["bound"]))
            elif name == "heap-original" and instance == "tr12-30":
                self.assertEqual((a["objective"], b["objective"]), ("172791", "175319"))
                self.assertEqual((a["bound"], b["bound"]), ("123558", "123558"))
            elif name in controls:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (name, instance, key))
            else:
                self.assertEqual(b["status"], "Optimal", case["name"])
                self.assertAlmostEqual(float(b["objective"]), float(b["bound"]))
                self.assertLessEqual(float(b["violation"]), 1e-8, instance)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))

    def test_saved_choices_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 1),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 1, 1, 0),
            "heap-public-pack-ordered": (9, 0, 0, 0),
            "heap-public-pack-signed": (6, 0, 0, 0),
            "heap-public-pack-mixed-shifted": (6, 0, 0, 0),
            "heap-public-pack-mixed-copies": (6, 0, 0, 0),
            "heap-public-line-ordered": (3, 0, 0, 0),
            "heap-public-line-signed": (2, 0, 0, 0),
            "heap-public-line-mixed-shifted": (2, 0, 0, 0),
            "heap-public-line-mixed-copies": (2, 0, 0, 0),
            "heap-public-root-ordered": (6, 0, 2, 3),
            "heap-public-root-signed": (4, 2, 1, 1),
            "heap-public-root-mixed-shifted": (4, 0, 0, 0),
            "heap-public-root-mixed-copies": (4, 0, 0, 0),
            "heap-public-close": (6, 0, 0, 3),
            "heap-public-close-mixed": (2, 0, 0, 0),
            "heap-partitions-ordered": (30, 0, 0, 0),
            "heap-partitions-mixed-shifted": (15, 0, 0, 0),
            "heap-partitions-mixed-copies": (15, 0, 0, 0),
            "heap-overloads-ordered": (40, 0, 0, 0),
            "heap-overloads-mixed-shifted": (20, 0, 0, 0),
            "heap-overloads-mixed-copies": (20, 0, 0, 0),
            "heap-selections-ordered": (30, 0, 0, 0),
            "heap-selections-mixed-shifted": (15, 10, 15, 5),
            "heap-selections-mixed-copies": (15, 10, 15, 5),
            "heap-selection-limits-ordered": (30, 0, 0, 0),
            "heap-selection-limits-mixed-shifted": (15, 6, 6, 0),
            "heap-selection-limits-mixed-copies": (15, 6, 6, 0),
            "heap-costed-covers-ordered": (30, 0, 0, 0),
            "heap-costed-covers-mixed-shifted": (15, 0, 0, 0),
            "heap-costed-covers-mixed-copies": (15, 0, 0, 0),
            "heap-adjacent-covers-ordered": (30, 12, 17, 13),
            "heap-adjacent-covers-mixed-shifted": (15, 1, 1, 0),
            "heap-adjacent-covers-mixed-copies": (15, 1, 2, 0),
            "heap-shared-lots-ordered": (40, 0, 0, 0),
            "heap-shared-lots-mixed-shifted": (20, 0, 0, 0),
            "heap-shared-lots-mixed-copies": (20, 0, 0, 0),
            "heap-line-prices-ordered": (30, 0, 0, 0),
            "heap-line-prices-mixed-shifted": (15, 0, 0, 0),
            "heap-line-prices-mixed-copies": (15, 0, 0, 0),
            "heap-check-spread": (1, 0, 0, 0),
            "heap-check-roots": (18, 0, 0, 0),
        }
        controls = {"heap-mixed", "heap-copies", "heap-check-spread", "heap-check-roots"}
        for run, case, a, b in self.saved_pairs("choices", expected):
            name = run["table"]
            instance = case["name"]
            if instance == "tr12-30":
                self.assertEqual(b["status"], "NodeLimit")
                self.assertEqual(b["nodes"], "64")
                self.assertEqual((b["objective"], b["bound"]), ("130967", "130153"))
                self.assertLess(float(b["objective"]), float(a["objective"]))
                self.assertGreater(float(b["bound"]), float(a["bound"]))
                self.assertLess(int(b["iterations"]), int(a["iterations"]))
            elif instance == "aligninq" and b["nodes"] == "64":
                self.assertEqual(b["status"], "NodeLimit")
                self.assertEqual((b["objective"], b["bound"]), ("2713", "2682"))
            elif name in controls or (
                name == "heap-original" and instance not in ("22433", "stein9inf")
            ):
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (name, instance, key))
            elif name.startswith("heap-adjacent-covers-") and b["status"] == "NodeLimit":
                self.assertEqual(instance, "adjacent_covers-overlap-803648")
                self.assertEqual(b["nodes"], "64")
                self.assertLess(float(b["bound"]), float(case["objective"]))
                self.assertGreaterEqual(float(b["objective"]), float(case["objective"]))
            elif case["status"] == "inf":
                self.assertEqual(b["status"], "Infeasible", instance)
                self.assertEqual((b["objective"], b["bound"]), ("", ""))
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))
            else:
                self.assertEqual(b["status"], "Optimal", instance)
                self.assertAlmostEqual(float(b["objective"]), float(b["bound"]))
                self.assertLessEqual(float(b["violation"]), 1e-8, instance)
                if instance in ("aligninq", "22433"):
                    cost = 2713 if instance == "aligninq" else 21477
                    self.assertAlmostEqual(float(b["objective"]), cost)
                elif not name.startswith("heap-adjacent-covers-"):
                    self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))

    def test_saved_frontiers_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 0, 0, 0),
            "heap-public-root-ordered": (6, 0, 0, 0),
            "heap-public-root-signed": (4, 0, 0, 0),
            "heap-public-root-mixed-shifted": (4, 0, 0, 0),
            "heap-public-root-mixed-copies": (4, 0, 0, 0),
            "heap-public-close": (6, 0, 0, 0),
            "heap-public-close-mixed": (2, 0, 0, 0),
            "heap-check-spread": (1, 0, 0, 0),
            "heap-check-roots": (18, 0, 0, 0),
            "heap-trees-ordered": (15, 0, 0, 0),
            "heap-trees-mixed-shifted": (15, 0, 0, 0),
            "heap-trees-mixed-copies": (15, 0, 0, 0),
            "heap-extra-tree-ordered": (24, 0, 0, 2),
            "heap-extra-tree-signed": (24, 0, 0, 0),
            "heap-extra-tree-mixed-shifted": (24, 0, 0, 0),
            "heap-extra-tree-mixed-copies": (24, 0, 0, 0),
            "heap-extra-tree-mixed-complement": (24, 0, 0, 0),
            "heap-extra-tree-mixed-objective": (24, 0, 0, 0),
            "heap-costed-covers-ordered": (30, 0, 0, 0),
            "heap-costed-covers-mixed-shifted": (15, 0, 0, 0),
            "heap-costed-covers-mixed-copies": (15, 0, 0, 0),
            "heap-adjacent-covers-ordered": (30, 0, 0, 0),
            "heap-adjacent-covers-mixed-shifted": (15, 0, 0, 0),
            "heap-adjacent-covers-mixed-copies": (15, 0, 0, 0),
            "heap-adjacent-extended": (30, 0, 0, 0),
            "heap-blind-adjacent-covers-expanded": (15, 0, 0, 0),
            "heap-blind-tree-choices-expanded": (15, 0, 0, 0),
            "heap-blind-adjacent-covers-mixed": (15, 0, 0, 0),
            "heap-blind-tree-choices-mixed": (15, 0, 0, 0),
            "heap-blind-adjacent-covers-redundant": (15, 0, 0, 0),
            "heap-blind-tree-choices-redundant": (15, 0, 0, 0),
            "heap-blind-adjacent-covers-complement": (15, 0, 0, 0),
            "heap-blind-tree-choices-complement": (15, 0, 0, 0),
            "heap-adjacent-last-mixed-copies": (48, 0, 0, 0),
            "heap-adjacent-last-mixed-shifted": (48, 0, 0, 0),
            "heap-adjacent-next-odd": (36, 0, 0, 0),
            "heap-adjacent-next-mixed-objective": (36, 0, 0, 0),
            "heap-check-berkel": (2, 0, 0, 0),
            "heap-check-heap-hard": (42, 0, 0, 0),
            "heap-check-guard-mixed-complement": (2, 0, 0, 0),
            "heap-check-guard-mixed-copies": (2, 0, 0, 0),
            "heap-check-guard-mixed-shifted": (2, 0, 0, 0),
        }
        for run, case, a, b in self.saved_pairs("frontiers", expected):
            instance = case["name"]
            if case["manifest"] == "generated":
                self.assertEqual(b["status"], "Optimal", instance)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), instance)
                self.assertAlmostEqual(float(b["objective"]), float(case["objective"]))
                self.assertAlmostEqual(float(b["bound"]), float(case["objective"]))
                self.assertLessEqual(float(b["violation"]), 1e-8, instance)
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (run["table"], instance, key))

    def test_saved_restored_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 0, 0, 0),
            "heap-check-heap-hard": (42, 0, 0, 0),
            "heap-public-ordered": (24, 0, 0, 0),
            "heap-public-odd": (12, 0, 0, 0),
            "heap-public-mixed": (12, 0, 0, 0),
            "heap-public-mixed-objective": (12, 0, 0, 0),
            "heap-public-shifted": (12, 0, 0, 0),
            "heap-public-mixed-shifted": (12, 0, 0, 0),
            "heap-public-copies": (12, 0, 0, 0),
            "heap-public-mixed-copies": (12, 0, 0, 0),
            "heap-peak-loads-ordered": (45, 0, 0, 0),
            "heap-peak-loads-complement": (15, 0, 0, 0),
            "heap-peak-loads-mixed-shifted": (15, 0, 0, 0),
            "heap-peak-loads-mixed-copies": (15, 0, 0, 0),
            "heap-spacing-ordered": (54, 0, 0, 0),
            "heap-spacing-complement": (18, 0, 0, 0),
            "heap-spacing-mixed-shifted": (18, 0, 0, 0),
            "heap-spacing-mixed-copies": (18, 0, 0, 0),
            "heap-full-cases-ordered": (54, 0, 0, 0),
            "heap-full-cases-complement": (18, 0, 0, 0),
            "heap-full-cases-mixed-shifted": (18, 0, 0, 0),
            "heap-full-cases-mixed-copies": (18, 0, 0, 0),
            "heap-load-moves-ordered": (144, 0, 0, 0),
            "heap-load-moves-complement": (48, 0, 0, 0),
            "heap-load-moves-mixed-shifted": (48, 0, 0, 0),
            "heap-load-moves-mixed-copies": (48, 0, 0, 0),
            "heap-check-units": (4, 0, 0, 0),
        }
        for run, case, a, b in self.saved_pairs("restored", expected):
            instance = case["name"]
            if case["manifest"] == "generated" or instance in (
                "bppc4-08", "pigeon-08", "enlight8", "enlight_hard", "f2gap401600", "f2gap801600",
            ):
                self.assertEqual(b["status"], "Optimal", instance)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), instance)
                self.assertEqual(b["objective"], b["bound"], instance)
                if case["manifest"] == "generated":
                    self.assertEqual(float(b["objective"]), float(case["objective"]))
                else:
                    self.assertEqual(audit(case, b), "", instance)
                self.assertLessEqual(float(b["violation"]), 1e-8, instance)
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (run["table"], instance, key))

    def test_saved_lines_heap(self):
        # Pair count and increases in allocations, bytes and live peak.
        expected = {
            "heap-original": (72, 0, 0, 0),
            "heap-mixed": (24, 0, 0, 0),
            "heap-copies": (24, 0, 0, 0),
            "heap-public-ordered": (4, 0, 0, 0),
            "heap-public-signed": (2, 0, 0, 0),
            "heap-public-expanded": (2, 0, 0, 0),
            "heap-public-mixed-objective": (2, 0, 0, 0),
            "heap-public-mixed-shifted": (2, 0, 0, 0),
            "heap-public-mixed-copies": (2, 0, 0, 0),
            "heap-public-deeper": (3, 0, 0, 0),
            "heap-line-stock": (72, 0, 0, 0),
            "heap-line-peak": (96, 0, 0, 0),
            "heap-line-coords": (24, 0, 0, 0),
            "heap-line-coords2": (36, 0, 0, 0),
            "heap-line-price": (96, 0, 0, 0),
            "heap-line-shared": (96, 0, 0, 0),
            "heap-fresh-cx": (288, 0, 0, 0),
            "heap-fresh-px": (256, 0, 0, 0),
            "heap-fresh-cm": (720, 0, 0, 0),
            "heap-fresh-pm": (576, 0, 0, 0),
            "heap-early-native": (50, 0, 0, 0),
            "heap-early-rewrite": (15, 0, 0, 0),
            "heap-early-vary": (100, 0, 0, 0),
            "heap-units-base": (80, 0, 0, 0),
            "heap-units-copy": (24, 0, 0, 0),
            "heap-units-hold": (176, 0, 0, 0),
            "heap-units-shift": (112, 0, 0, 0),
            "heap-prices-original": (125, 0, 1, 1),
            "heap-prices-rewrite": (15, 0, 0, 0),
            "heap-prices-independent": (250, 0, 0, 0),
            "heap-prices-held": (700, 0, 2, 2),
            "heap-prices-stress": (180, 0, 0, 0),
            "heap-prices-added": (290, 0, 1, 2),
            "heap-prices-combined": (120, 0, 0, 0),
            "heap-held-prices": (275, 0, 1, 1),
            "heap-held-line": (252, 0, 0, 0),
            "heap-held-stages": (240, 0, 0, 0),
            "heap-held-early": (170, 0, 0, 0),
            "heap-held-scaled": (360, 0, 0, 0),
        }
        for run, case, a, b in self.saved_pairs("lines", expected):
            instance = case["name"]
            if instance == "line_units-long-626189":
                self.assertEqual(b["status"], "NodeLimit")
                self.assertEqual(float(b["objective"]), float(case["objective"]))
                self.assertEqual(float(b["bound"]), 1724929)
                self.assertLessEqual(float(b["violation"]), 1e-8)
            elif case["manifest"] == "generated" or instance == "tr12-30":
                self.assertEqual(b["status"], "Optimal", instance)
                if instance.startswith("setup_prices-"):
                    self.assertLessEqual(int(b["nodes"]), 1, instance)
                else:
                    self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), instance)
                self.assertAlmostEqual(float(b["objective"]), float(case["objective"]))
                self.assertAlmostEqual(float(b["bound"]), float(case["objective"]))
                self.assertLessEqual(float(b["violation"]), 1e-8, instance)
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (run["table"], instance, key))

    def saved_pairs(self, suite, expected):
        directory = (
            Path(__file__).resolve().parents[1] / "benchmarks/results/milp" / suite
        )
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] != "jkopt-heap":
                    continue
                name = run["table"]
                count, *increases = expected.pop(name)
                changes = [0, 0, 0]
                table = directory / f"{name}.tsv"
                for _, case, a, b in paired_results(self, table, run["options"], count):
                    yield run, case, a, b
                    for i, key in enumerate(
                        ("allocations", "total_bytes", "peak_live_bytes")
                    ):
                        changes[i] += int(b[key]) > int(a[key])
                self.assertEqual(changes, increases, name)
        self.assertFalse(expected)

    def check_table(self, table, options, count):
        for args, case, a, b in paired_results(self, table, options, count):
            if args.nodes == 64:
                for key in ("objective", "bound", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (case["name"], key))


def paired_results(test, table, options, count):
    args, cases, orders = selection(argparse.ArgumentParser(), options.split())
    with table.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        test.assertEqual(
            reader.fieldnames,
            ["round", "form", "order", "node_limit", "build", *FIELDS],
        )
        test.assertEqual(count, len(cases) * args.rounds * len(orders))
        for case, _, fields, pair in trials(args, cases, orders, paired=True):
            values = {}
            for label in pair:
                row = next(reader)
                test.assertEqual(row["build"], label)
                test.assertNotIn(None, row)
                for key in ["name", "round", "form", "order", "node_limit"]:
                    test.assertEqual(row[key], str(fields[key]))
                data = {k: row[k] for k in FIELDS}
                values[label] = validate(data, case["name"], args.nodes)
            a, b = values["baseline"], values["jkopt"]
            yield args, case, a, b
        test.assertIsNone(next(reader, None))
