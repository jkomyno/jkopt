import argparse
import csv
import unittest
from pathlib import Path

from check_milp_forms import selection, trials
from compare_milp_heap import FIELDS, record, validate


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
        directory = (
            Path(__file__).resolve().parents[1] / "benchmarks/results/milp/transport"
        )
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
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] != "jkopt-heap":
                    continue
                name = run["table"]
                count, *increases = expected.pop(name)
                changes = [0, 0, 0]
                table = directory / f"{name}.tsv"
                for _, case, a, b in self.paired_results(table, run["options"], count):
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
                    for i, key in enumerate(
                        ("allocations", "total_bytes", "peak_live_bytes")
                    ):
                        changes[i] += int(b[key]) > int(a[key])
                self.assertEqual(changes, increases, name)
        self.assertFalse(expected)
        self.assertFalse(residuals)

    def check_table(self, table, options, count):
        for args, case, a, b in self.paired_results(table, options, count):
            if args.nodes == 64:
                for key in ("objective", "bound", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (case["name"], key))

    def paired_results(self, table, options, count):
        args, cases, orders = selection(argparse.ArgumentParser(), options.split())
        with table.open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            self.assertEqual(
                reader.fieldnames,
                ["round", "form", "order", "node_limit", "build", *FIELDS],
            )
            self.assertEqual(count, len(cases) * args.rounds * len(orders))
            for case, _, fields, pair in trials(args, cases, orders, paired=True):
                values = {}
                for label in pair:
                    row = next(reader)
                    self.assertEqual(row["build"], label)
                    self.assertNotIn(None, row)
                    for key in ["name", "round", "form", "order", "node_limit"]:
                        self.assertEqual(row[key], str(fields[key]))
                    data = {k: row[k] for k in FIELDS}
                    values[label] = validate(data, case["name"], args.nodes)
                a, b = values["baseline"], values["jkopt"]
                yield args, case, a, b
            self.assertIsNone(next(reader, None))
