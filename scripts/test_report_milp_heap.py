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

    def check_table(self, table, options, count):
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
                if args.nodes == 64:
                    for key in ("objective", "bound", "nodes", "iterations"):
                        self.assertEqual(a[key], b[key])
                for key in ("allocations", "total_bytes", "peak_live_bytes"):
                    self.assertLessEqual(int(b[key]), int(a[key]), (case["name"], key))
            self.assertIsNone(next(reader, None))
