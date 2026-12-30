"""Recount the archived duration solves, phase grids and heap probes."""

import csv
import math
import unittest
from pathlib import Path
from unittest.mock import patch

from check_timetables import DEFAULT_SEED, models, public
from report_miplib import TOL, audit
from test_report_milp_forms import check_saved
from test_report_milp_heap import paired_results

RESULTS = Path(__file__).resolve().parents[1] / "benchmarks/results/milp/windings"


class TimetableTrials(unittest.TestCase):
    def test_comparisons(self):
        # Supplied and audited passes for the new build, then the baseline.
        scores = {
            "sample": (138, 144, 138, 144),
            "sample-mixed": (69, 72, 69, 72),
            "compact": (159, 171, 159, 171),
            "fixed": (48, 52, 48, 52),
            "compact-mixed": (41, 43, 41, 43),
            "duration": (12, 12, 12, 12),
            "limited": (0, 0, 0, 0),
            "rewrite-signed": (4, 4, 4, 4),
            "rewrite-redundant": (4, 4, 4, 4),
            "rewrite-split": (4, 4, 4, 4),
            "rewrite-odd": (4, 4, 4, 4),
            "rewrite-slack": (4, 4, 4, 4),
            "rewrite-mixed": (4, 4, 4, 4),
            "rewrite-objective": (4, 4, 4, 4),
            "rewrite-mixed-objective": (4, 4, 4, 4),
            "rewrite-complement": (4, 4, 4, 4),
            "rewrite-mixed-complement": (4, 4, 4, 4),
            "rewrite-shifted": (4, 4, 4, 4),
            "rewrite-mixed-shifted": (4, 4, 4, 4),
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
        }
        heaps = {
            "heap-duration": 6,
            "heap-shift": 4,
            "heap-limited": 6,
            "heap-observe": 6,
            "heap-compact": 72,
        }
        schedules = {
            "time-public": (10, 10, 10, 0),
            "time-tiny": (96, 96, 96, 0),
            "time-grid": (96, 96, 96, 0),
            "time-prices": (24, 22, 22, 0),
            "time-generated": (60, 50, 50, 0),
            "time-limited": (5, 1, 1, 4),
            "time-pricing": (12, 1, 1, 11),
            "time-networks": (30, 15, 15, 15),
            "time-places": (30, 8, 8, 22),
        }
        with (RESULTS / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                name = run["table"]
                opts = run["options"]
                table = RESULTS / f"{name}.tsv"
                with self.subTest(table=name):
                    self.assertEqual(
                        (run["baseline"], run["candidate"]), ("8c98e2e2", "f31fae63")
                    )
                    if run["tool"] == "jkopt":
                        check_saved(self, f"windings/{name}", opts, scores.pop(name))
                    elif run["tool"] == "jkopt-heap":
                        for _, case, a, b in paired_results(
                            self, table, opts, heaps.pop(name)
                        ):
                            with self.subTest(model=case["name"]):
                                for key in ("status", "objective", "violation"):
                                    self.assertEqual(a[key], b[key])
                                for key in (
                                    "allocations",
                                    "total_bytes",
                                    "peak_live_bytes",
                                    "iterations",
                                    "nodes",
                                ):
                                    self.assertLessEqual(int(b[key]), int(a[key]), key)
                                if (
                                    case["name"] in ("timtab1", "timtab1CUTS")
                                    and a["bound"]
                                ):
                                    self.assertGreaterEqual(
                                        float(b["bound"]), float(a["bound"])
                                    )
                                else:
                                    self.assertEqual(a["bound"], b["bound"])
                    else:
                        self.assertEqual(run["tool"], "check_timetables")
                        self.check_schedules(table, opts.split(), schedules.pop(name))
        self.assertFalse(scores or heaps or schedules)

    def test_matched_caps_and_public_search_costs(self):
        completed = 0
        for table in sorted(RESULTS.glob("*.tsv")):
            name = table.stem
            pricing = name == "duration" or name.startswith("rewrite-")
            if not (
                pricing or name in {"limited", "fixed"} or name.startswith("repeat-")
            ):
                continue
            with table.open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    a, b = sorted(pair, key=lambda row: row["build"])
                    with self.subTest(table=name, model=a["name"]):
                        for key in ("status", "objective", "residual", "nodes"):
                            self.assertEqual(a[key], b[key])
                        if name == "limited":
                            self.assertGreater(float(b["bound"]), float(a["bound"]))
                        else:
                            self.assertEqual(a["bound"], b["bound"])
                        if pricing:
                            self.assertEqual(a["iterations"], b["iterations"])
                            self.assertLess(
                                int(b["instructions"]), int(a["instructions"])
                            )
                            completed += 1
        self.assertEqual(completed, 60)

    def check_schedules(self, table, opts, counts):
        suite = opts[opts.index("--suite") + 1]
        seed = int(opts[opts.index("--seed") + 1]) if "--seed" in opts else DEFAULT_SEED
        rounds = int(opts[opts.index("--rounds") + 1])
        cap = int(opts[opts.index("--nodes") + 1])
        self.assertIn("--counters", opts)
        self.assertEqual("--exact-references" in opts, suite == "public")
        # No public archives are required to rebuild the row identities.
        # The tiny and grid panels regenerate each exhaustive optimum here.
        with (
            patch("check_timetables.read", return_value=""),
            patch("check_timetables.permute", return_value=""),
        ):
            cases = list(
                public(None, exact=True) if suite == "public" else models(suite, seed)
            )
        self.assertEqual(len(cases) * rounds, counts[0])
        wins = {"baseline": 0, "jkopt": 0}
        raised = 0
        with table.open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            for repeat in range(rounds):
                for i, (case, _) in enumerate(cases):
                    pair = {}
                    order = ("baseline", "jkopt")
                    if (repeat + i) % 2:
                        order = order[::-1]
                    for pos, label in enumerate(order, 1):
                        row = next(rows)
                        self.assertEqual(
                            (row["solver"], row["round"], row["position"]),
                            (label, str(repeat), str(pos)),
                        )
                        self.assertEqual(
                            (row["name"], row["reference_status"], row["reference"]),
                            (case["name"], case["status"], case["objective"]),
                        )
                        self.assertEqual(row["check"], "")
                        self.assertIn(
                            row["status"], ("Optimal", "TimeLimit", "NodeLimit")
                        )
                        self.assertEqual(row["verified"], "1")
                        self.assertLessEqual(0, float(row["residual"]))
                        self.assertLessEqual(float(row["residual"]), TOL)
                        self.assertLessEqual(0, float(row["solve_s"]))
                        self.assertTrue(math.isfinite(float(row["objective"])))
                        self.assertEqual(
                            audit(case, {k: v for k, v in row.items() if v}), ""
                        )
                        self.assertLessEqual(int(row["nodes"]), cap)
                        self.assertGreater(int(row["instructions"]), 0)
                        passed = (
                            row["status"] == "Optimal" and float(row["solve_s"]) <= 1
                        )
                        self.assertEqual(row["accepted"], str(int(passed)))
                        wins[label] += passed
                        pair[label] = row
                    a, b = pair["baseline"], pair["jkopt"]
                    self.assertGreaterEqual(b["accepted"], a["accepted"])
                    self.assertEqual(a["objective"], b["objective"])
                    self.assertGreaterEqual(float(b["bound"]), float(a["bound"]) - 1e-8)
                    if cap < 1_000_000_000:
                        self.assertLessEqual(int(b["iterations"]), int(a["iterations"]))
                        raised += float(b["bound"]) > float(a["bound"]) + 1e-8
            self.assertIsNone(next(rows, None))
        self.assertEqual((wins["baseline"], wins["jkopt"], raised), counts[1:])


if __name__ == "__main__":
    unittest.main()
