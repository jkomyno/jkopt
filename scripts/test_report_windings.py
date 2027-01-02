"""Recount the archived duration solves, phase grids and heap probes."""

import csv
import math
import unittest
from pathlib import Path
from unittest.mock import patch

from check_timetables import DEFAULT_SEED, models, public
from report_miplib import TOL, audit
from saved_milp import TABLES, check_saved, paired_results, saved_runs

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

    def test_pivot_work_and_recovery(self):
        schedules = {
            "time-tiny": (96, 96, 96, 0),
            "time-grid": (96, 96, 96, 0),
            "time-fares": (24, 20, 20, 0),
            "time-generated": (60, 50, 50, 0),
            "time-networks": (30, 15, 15, 0),
            "time-pricing": (12, 1, 1, 0),
        }
        suite = "steps"
        point_checks = partial = repeats = 0
        with (TABLES / suite / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                name = run["table"]
                old = "099fb01d" if name.startswith("repeat-") else "73335373"
                self.assertEqual((run["baseline"], run["candidate"]), (old, "ee42a6a1"))
                table = TABLES / suite / f"{name}.tsv"
                if run["tool"] == "check_timetables":
                    self.check_schedules(
                        table,
                        run["options"].split(),
                        schedules.pop(name),
                        better_points=2 if name == "time-fares" else 0,
                        same_work=True,
                    )
        self.assertFalse(schedules)

        for run, counts in saved_runs(self, suite, "jkopt", 36, (2280, 2377, 2280, 2377)):
            name = run["table"]
            check_saved(self, f"{suite}/{name}", run["options"], counts)
            with (TABLES / suite / f"{name}.tsv").open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    a, b = sorted(pair, key=lambda row: row["build"])
                    if name == "repeat-load" and b["name"] == "sp98ir":
                        partial += 1
                        self.assertEqual(a["status"], "NumericalError")
                        self.assertEqual(b["status"], "TimeLimit")
                        self.assertLessEqual(float(b["residual"]), TOL)
                        self.assertLessEqual(float(b["bound"]), float(b["reference"]))
                        self.assertLessEqual(float(b["reference"]), float(b["objective"]))
                        continue
                    if name == "repeat-load" and b["name"] == "bppc8-02":
                        repeats += 1
                        self.assertEqual(b["status"], "Optimal")
                        self.assertEqual(float(b["objective"]), 507)
                        self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))
                        continue
                    point_checks += 1
                    for key in (
                        "status", "objective", "residual", "bound", "nodes", "iterations"
                    ):
                        self.assertEqual(a[key], b[key], (name, b["name"], key))
                    if b["name"] == "timtab1":
                        self.assertLess(int(b["instructions"]), int(a["instructions"]))
        self.assertEqual((point_checks, partial, repeats), (2372, 5, 5))

        for run, counts in saved_runs(self, suite, "jkopt-heap", 6, (34, 0, 0, 0)):
            table = TABLES / suite / (run["table"] + ".tsv")
            for _, _, a, b in paired_results(self, table, run["options"], counts[0]):
                self.assertEqual(a, b)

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

    def test_dual_screening(self):
        schedules = {
            # Pairs, baseline passes, current passes, stronger bounds.
            "time-tiny": (96, 96, 96, 0),
            "time-grid": (96, 96, 96, 0),
            "time-fares": (24, 22, 22, 0),
            "time-generated": (60, 50, 50, 2),
            "time-networks": (30, 15, 16, 3),
            "time-pricing": (12, 1, 2, 1),
            "fresh-grid": (96, 96, 96, 0),
            "seconds-networks": (90, 81, 84, 3),
            "seconds-fares": (36, 33, 36, 3),
            "nodes-networks": (60, 44, 46, 6),
            "nodes-fares": (24, 10, 16, 8),
            "pivots-networks": (60, 38, 38, 2),
            "pivots-fares": (24, 0, 0, 0),
        }
        suite = "dualcheck"
        directory = TABLES / suite
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                name = run["table"]
                self.assertEqual((run["baseline"], run["candidate"]), ("7fe4c338", "9065e295"))
                if run["tool"] == "check_timetables":
                    opts = run["options"].split()
                    self.assertEqual("--iterations" in opts, name.startswith("pivots-"))
                    self.check_schedules(
                        directory / f"{name}.tsv",
                        opts,
                        schedules.pop(name),
                        better_points=2 if name == "nodes-networks" else 0,
                        screening=True,
                    )
        self.assertFalse(schedules)

        layouts = set()
        totals = [0] * 4
        for run, counts in saved_runs(self, suite, "jkopt", 19, (225,) * 4):
            name = run["table"]
            check_saved(self, f"{suite}/{name}", run["options"], counts)
            with (directory / f"{name}.tsv").open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    a, b = sorted(pair, key=lambda row: row["build"])
                    self.assertEqual(a["name"], "timtab1")
                    layouts.add((a["form"], a["order"]))
                    for key in ("status", "objective", "residual", "bound"):
                        self.assertEqual(a[key], b[key])
                    for key in ("nodes", "iterations", "instructions"):
                        self.assertLess(int(b[key]), int(a[key]))
                    for i, row in enumerate((a, b)):
                        totals[i] += int(row["nodes"])
                        totals[2 + i] += int(row["iterations"])
        self.assertEqual(len(layouts), 220)
        self.assertEqual(totals, [2_094_576, 1_883_977, 39_948_908, 39_738_309])

        for run, counts in saved_runs(self, suite, "jkopt-heap", 6, (34, 0, 0, 0)):
            table = directory / (run["table"] + ".tsv")
            for _, _, a, b in paired_results(self, table, run["options"], counts[0]):
                for key in ("status", "objective", "violation", "bound"):
                    self.assertEqual(a[key], b[key])
                for key in ("allocations", "peak_live_bytes", "nodes"):
                    self.assertLessEqual(int(b[key]), int(a[key]))
                self.assertLess(int(b["total_bytes"]), int(a["total_bytes"]))

    def check_duration_builds(self, suite, expected_work):
        directory = TABLES / suite
        layouts = set()
        totals = [0, 0]
        for run, counts in saved_runs(self, suite, "jkopt", 22, (246,) * 4):
            name = run["table"]
            check_saved(self, f"{suite}/{name}", run["options"], counts)
            with (directory / f"{name}.tsv").open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    a, b = sorted(pair, key=lambda row: row["build"])
                    self.assertEqual(a["name"], "timtab1")
                    layouts.add((a["form"], a["order"]))
                    for key in ("status", "objective", "residual", "bound"):
                        self.assertEqual(a[key], b[key])
                    for key in ("nodes", "iterations"):
                        self.assertLessEqual(int(b[key]), int(a[key]))
                        if suite == "durations":
                            self.assertEqual(a[key], b[key])
                    self.assertLess(int(b["instructions"]), int(a["instructions"]))
                    totals[0] += int(b["nodes"])
                    totals[1] += int(b["iterations"])
        self.assertEqual(len(layouts), 241)
        self.assertEqual(totals, expected_work)

        improved = 0
        for run, counts in saved_runs(self, suite, "jkopt-heap", 9, (52, 0, 0, 0)):
            table = directory / (run["table"] + ".tsv")
            for _, _, a, b in paired_results(self, table, run["options"], counts[0]):
                for key in ("status", "objective", "violation"):
                    self.assertEqual(a[key], b[key])
                for key in ("bound", "nodes", "iterations"):
                    if suite == "durations":
                        self.assertEqual(a[key], b[key])
                self.assertGreaterEqual(float(b["bound"]), float(a["bound"]))
                improved += float(b["bound"]) > float(a["bound"]) + TOL
                for key in ("allocations", "total_bytes", "peak_live_bytes", "nodes", "iterations"):
                    self.assertLessEqual(int(b[key]), int(a[key]))
        self.assertEqual(improved, 6 if suite == "crossings" else 0)

    def test_duration_checkpoints(self):
        suite = "durations"
        self.check_duration_builds(suite, [2_059_670, 43_415_934])
        directory = TABLES / suite

        # Pairs, previous and current passes, differing timeout bounds.
        schedules = {
            "time-tiny": (96, 96, 96, 0),
            "time-grid": (96, 96, 96, 0),
            "time-fares": (24, 22, 22, 0),
            "time-generated": (60, 50, 50, 1),
            "time-networks": (30, 16, 16, 0),
            "time-pricing": (12, 2, 2, 0),
            "fresh-grid": (96, 96, 96, 0),
            "seconds-networks": (90, 84, 84, 0),
            "pivots-networks": (60, 38, 38, 0),
            "nodes-networks": (60, 46, 46, 0),
            "seconds-fares": (36, 36, 36, 0),
            "pivots-fares": (24, 0, 0, 0),
            "nodes-fares": (24, 16, 16, 0),
            "transfer-grid": (96, 96, 96, 0),
            "transfer-fares": (24, 24, 24, 0),
            "transfer-networks": (60, 50, 50, 1),
        }
        expected = {}
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] == "check_timetables":
                    name = run["table"]
                    self.check_schedules(
                        directory / f"{name}.tsv", run["options"].split(),
                        schedules.pop(name), replays=expected,
                    )
        self.assertFalse(schedules)

        with (directory / "replay.tsv").open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            for a, b in zip(rows, rows, strict=True):
                key = (a["table"], a["name"], a["stage"], a["limit"])
                observed = expected.pop(key)
                self.assertEqual((a["solver"], b["solver"]), ("baseline", "jkopt"))
                for field in ("table", "name", "stage", "limit"):
                    self.assertEqual(a[field], b[field])
                for row in (a, b):
                    for field in ("objective", "bound", "residual", "nodes", "iterations"):
                        self.assertEqual(row[field], observed[field])
                    self.assertEqual(row["status"], "IterationLimit")
                    self.assertEqual(row["iterations"], row["limit"])
                    self.assertGreater(int(row["instructions"]), 0)
                self.assertLess(int(b["instructions"]), int(a["instructions"]))
        self.assertFalse(expected)

    def test_two_row_prices(self):
        self.check_duration_builds("crossings", [2_059_572, 43_415_738])
        directory = TABLES / "crossings"
        # Trial count, accepted before and after, stronger bounds.
        schedules = {
            "open-short-generated": (30, 0, 0, 30),
            "open-short-prices": (12, 0, 0, 12),
            "open-middle-generated": (30, 17, 17, 13),
            "open-middle-prices": (12, 0, 0, 12),
            "open-long-generated": (30, 21, 21, 9),
            "open-long-prices": (12, 5, 5, 7),
            "hidden-short-generated": (30, 0, 0, 29),
            "hidden-short-prices": (12, 0, 0, 12),
            "hidden-middle-generated": (30, 16, 16, 14),
            "hidden-middle-prices": (12, 0, 0, 12),
            "hidden-long-generated": (30, 27, 27, 3),
            "hidden-long-prices": (12, 6, 6, 6),
            "time-tiny": (96, 96, 96, 0),
            "time-grid": (96, 96, 96, 0),
            "time-fares": (24, 22, 22, 2),
            "time-generated": (60, 50, 50, 10),
            "time-networks": (30, 16, 16, 14),
            "time-pricing": (12, 2, 2, 10),
            "fresh-grid": (96, 96, 96, 0),
            "seconds-networks": (90, 84, 84, 6),
            "pivots-networks": (60, 38, 38, 22),
            "nodes-networks": (60, 46, 46, 14),
            "seconds-fares": (36, 36, 36, 0),
            "pivots-fares": (24, 0, 0, 24),
            "nodes-fares": (24, 16, 16, 8),
            "transfer-grid": (96, 96, 96, 0),
            "transfer-fares": (24, 24, 24, 0),
            "transfer-networks": (60, 50, 50, 9),
        }
        deadlines = {}
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] == "check_timetables":
                    name = run["table"]
                    self.check_schedules(
                        directory / f"{name}.tsv", run["options"].split(),
                        schedules.pop(name), priced=deadlines,
                    )
        self.assertFalse(schedules)
        self.assertEqual(len(deadlines), 56)
        weaker = sum(
            float(row["bound"]) + TOL < float(deadlines[(*key[:3], "baseline")]["bound"])
            for key, row in deadlines.items() if key[-1] == "jkopt"
        )
        self.assertEqual(weaker, 1)
        # Each deadline supplies two pivot budgets. Interrupting a solve
        # at a pivot can stop on the other side of a branch, so compare
        # the two replays with each other at that exact limit.
        with (directory / "replay.tsv").open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            for a, b in zip(rows, rows, strict=True):
                key = (a["table"], a["name"], a["round"], a["stage"])
                original = deadlines.pop(key)
                self.assertEqual((a["solver"], b["solver"]), ("baseline", "jkopt"))
                for k in ("table", "name", "round", "stage", "limit"):
                    self.assertEqual(a[k], b[k])
                for row in (a, b):
                    self.assertEqual(row["iterations"], original["iterations"])
                    self.assertEqual(row["limit"], original["iterations"])
                    self.assertEqual(row["status"], "IterationLimit")
                    self.assertEqual(row["objective"], original["objective"])
                    self.assertEqual(row["residual"], original["residual"])
                    self.assertGreater(int(row["instructions"]), 0)
                self.assertGreater(float(b["bound"]), float(a["bound"]) + TOL)
                self.assertLessEqual(float(b["bound"]), float(b["objective"]) + TOL)
        self.assertFalse(deadlines)

    def test_saved_origins_walks(self):
        directory = TABLES / "origins"
        expected = {
            (suite, seed, cap, steps)
            for suite in ("generated", "prices")
            for seed in (27603911, 55271985, 23477992)
            for cap, steps in (
                (1, 0), (4, 0), (8, 0), (9, 0), (12, 0),
                (16, 0), (18, 0), (1, 32), (1, 128),
            )
        }
        expected.add(("grid", 62093849, 1_000_000_000, 0))
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] != "check_timetables":
                    continue
                opts = run["options"].split()
                suite = opts[opts.index("--suite") + 1]
                seed = int(opts[opts.index("--seed") + 1])
                cap = int(opts[opts.index("--nodes") + 1])
                steps = int(opts[opts.index("--iterations") + 1]) if "--iterations" in opts else 0
                trial = (suite, seed, cap, steps)
                self.assertIn(trial, expected)
                expected.remove(trial)
                count = {"generated": 30, "prices": 12, "grid": 96}[suite]
                solved = count if suite == "grid" else 0
                raised = 0
                if cap <= 8 or (suite == "prices" and cap <= 16):
                    raised = count
                elif suite == "generated" and cap == 9:
                    raised = 15
                self.check_schedules(
                    directory / (run["table"] + ".tsv"), opts,
                    (count, solved, solved, raised), same_work=cap == 18,
                    walk_bounds=True,
                )
        self.assertFalse(expected)

    def test_cutoffs_at_fixed_and_timed_limits(self):
        directory = TABLES / "cutoffs"
        totals = {k: [0] * 7 for k in ("LP", "pivot", "time")}
        deadlines = {}
        with (directory / "runs.tsv").open() as stream:
            for run in csv.DictReader(stream, delimiter="\t"):
                if run["tool"] != "check_timetables":
                    continue
                name = run["table"]
                table = directory / (name + ".tsv")
                for a, b, cap, pivots in self.schedule_pairs(table, run["options"].split()):
                    tag = (name, a["name"], a["round"])
                    for key in ("objective", "residual"):
                        self.assertEqual(a[key], b[key], (tag, key))
                    self.assertGreaterEqual(b["accepted"], a["accepted"], tag)
                    delta = float(b["bound"]) - float(a["bound"])
                    if pivots is not None:
                        kind = "pivot"
                        self.assertEqual(pivots, 120000)
                        self.assertLessEqual(int(b["iterations"]), int(a["iterations"]), tag)
                        self.assertGreaterEqual(delta, -TOL, tag)
                    elif cap < 1_000_000_000:
                        kind = "LP"
                        for key in ("bound", "status", "nodes"):
                            self.assertEqual(a[key], b[key], (tag, key))
                        self.assertLessEqual(int(b["iterations"]), int(a["iterations"]), tag)
                        self.assertLess(int(b["instructions"]), int(a["instructions"]), tag)
                    else:
                        kind = "time"
                        if abs(delta) > TOL or a["status"] != b["status"]:
                            self.assertEqual(a["status"], "TimeLimit", tag)
                            for row in (a, b):
                                k = (*tag, row["solver"])
                                self.assertNotIn(k, deadlines)
                                deadlines[k] = row["nodes"]
                    counts = totals[kind]
                    counts[0] += 1
                    counts[1] += int(a["accepted"])
                    counts[2] += int(b["accepted"])
                    counts[3] += delta > TOL
                    counts[4] += delta < -TOL
                    counts[5] += int(a["iterations"])
                    counts[6] += int(b["iterations"])

        self.assertEqual(totals, {
            "LP": [378, 172, 172, 0, 0, 29_069_544, 28_470_974],
            "pivot": [126, 55, 57, 10, 0, 10_096_489, 10_054_643],
            "time": [858, 822, 824, 2, 1, 72_171_658, 70_741_068],
        })
        self.assertEqual(len(deadlines), 6)
        with (directory / "replay.tsv").open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            for a, b in zip(rows, rows, strict=True):
                key = (a["table"], a["name"], a["round"], a["stage"])
                self.assertEqual((a["solver"], b["solver"]), ("baseline", "jkopt"))
                self.assertEqual(a["limit"], deadlines.pop(key))
                for k in ("table", "name", "round", "stage", "limit", "nodes",
                          "status", "objective", "bound", "residual"):
                    self.assertEqual(a[k], b[k], (key, k))
                self.assertIn(b["status"], ("Optimal", "NodeLimit"))
                self.assertEqual(b["nodes"], b["limit"])
                self.assertLessEqual(float(b["residual"]), TOL)
                self.assertLess(int(b["iterations"]), int(a["iterations"]))
        self.assertFalse(deadlines)

    def schedule_pairs(self, table, opts):
        suite = opts[opts.index("--suite") + 1]
        seed = int(opts[opts.index("--seed") + 1]) if "--seed" in opts else DEFAULT_SEED
        rounds = int(opts[opts.index("--rounds") + 1])
        cap = int(opts[opts.index("--nodes") + 1])
        pivots = int(opts[opts.index("--iterations") + 1]) if "--iterations" in opts else None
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
                        if pivots is not None:
                            self.assertLessEqual(int(row["iterations"]), pivots)
                        if row["status"] == "IterationLimit":
                            self.assertIsNotNone(pivots)
                            self.assertEqual(int(row["iterations"]), pivots)
                        else:
                            self.assertIn(row["status"], ("Optimal", "TimeLimit", "NodeLimit"))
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
                        pair[label] = row
                    yield pair["baseline"], pair["jkopt"], cap, pivots
            self.assertIsNone(next(rows, None))

    def check_schedules(
        self, table, opts, counts, *, better_points=0, same_work=False,
        screening=False, walk_bounds=False, replays=None, priced=None,
    ):
        trials = before = after = bound_changes = improved = 0
        for a, b, cap, pivots in self.schedule_pairs(table, opts):
            trials += 1
            before += int(a["accepted"])
            after += int(b["accepted"])
            if priced is not None:
                for k in ("objective", "residual", "status", "accepted"):
                    self.assertEqual(a[k], b[k])
                if a["status"] == "TimeLimit":
                    for row in (a, b):
                        key = (table.stem, row["name"], row["round"], row["solver"])
                        self.assertNotIn(key, priced)
                        priced[key] = row
                else:
                    self.assertGreaterEqual(float(b["bound"]) + TOL, float(a["bound"]))
                    for k in ("nodes", "iterations"):
                        self.assertLessEqual(int(b[k]), int(a[k]))
                bound_changes += float(b["bound"]) > float(a["bound"]) + TOL
                continue
            if replays is not None:
                # Under a deadline, the two solvers can stop at different
                # pivots. Count those bounds separately and replay the
                # differing runs at both pivot limits.
                for key in ("objective", "status", "residual"):
                    self.assertEqual(a[key], b[key])
                if a["status"] == "TimeLimit":
                    if a["bound"] != b["bound"]:
                        bound_changes += 1
                        for row in (a, b):
                            key = (table.stem, row["name"], row["solver"], row["iterations"])
                            self.assertNotIn(key, replays)
                            replays[key] = row
                else:
                    for key in ("bound", "nodes", "iterations"):
                        self.assertEqual(a[key], b[key])
                continue
            self.assertGreaterEqual(b["accepted"], a["accepted"])
            if walk_bounds:
                self.assertEqual(a["status"], b["status"])
                self.assertGreaterEqual(
                    float(b["bound"]) + TOL, float(a["bound"])
                )
                self.assertAlmostEqual(
                    float(a["objective"]), float(b["objective"]), delta=TOL
                )
            elif a["objective"] != b["objective"]:
                limit = "NodeLimit" if screening else "TimeLimit"
                self.assertEqual((a["status"], b["status"]), (limit, limit))
                self.assertLess(float(b["objective"]), float(a["objective"]))
                improved += 1
            self.assertGreaterEqual(float(b["bound"]), float(a["bound"]) - 1e-8)
            if same_work:
                self.assertEqual(a["status"], b["status"])
                self.assertEqual(a["bound"], b["bound"])
                if a["status"] != "TimeLimit":
                    for key in ("nodes", "iterations"):
                        self.assertEqual(a[key], b[key])
            if walk_bounds and cap <= 8:
                self.assertEqual((int(a["nodes"]), int(b["nodes"])), (cap, cap))
                if pivots is not None:
                    self.assertLessEqual(int(b["iterations"]), pivots)
            elif pivots is not None:
                self.assertLess(int(b["nodes"]), int(a["nodes"]))
                self.assertLess(int(b["instructions"]), int(a["instructions"]))
            if not walk_bounds and (
                pivots is not None or (not screening and cap < 1_000_000_000)
            ):
                self.assertLessEqual(int(b["iterations"]), int(a["iterations"]))
            if screening or cap < 1_000_000_000:
                bound_changes += float(b["bound"]) > float(a["bound"]) + 1e-8
        self.assertEqual(improved, better_points)
        self.assertEqual((trials, before, after, bound_changes), counts)


if __name__ == "__main__":
    unittest.main()
