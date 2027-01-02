import unittest

from compare_milp_heap import FIELDS, record
from report_miplib import audit
from saved_milp import TABLES, paired_results, saved_runs


class HeapRecord(unittest.TestCase):
    def test_pivot_limit_applies_to_every_status(self):
        heading = "\t".join(FIELDS) + "\n"
        row = "test\tIterationLimit\t\t12\t\t8\t15\t24\t343048\t337920\n"
        self.assertEqual(record(heading + row, "test", 9, 15)["iterations"], "15")
        for cap in (None, 0, 14, 16):
            with self.subTest(cap=cap), self.assertRaises(ValueError):
                record(heading + row, "test", 9, cap)
        for status in ("Optimal", "Infeasible", "NodeLimit", "NumericalError"):
            trial = heading + row.replace("IterationLimit", status)
            record(trial, "test", 8, 15)
            with self.subTest(status=status), self.assertRaises(ValueError):
                record(trial, "test", 8, 14)

    def test_node_cap_and_complete_record(self):
        heading = "\t".join(FIELDS) + "\n"
        row = "test\tNodeLimit\t\t12\t\t8\t15\t24\t343048\t337920\n"
        data = record(heading + row, "test", 8)
        self.assertEqual(data["peak_live_bytes"], "337920")
        self.assertEqual(data["objective"], "")
        record(heading + row.replace("NodeLimit", "Infeasible"), "test", 9)
        failure = row.replace("NodeLimit", "NumericalError")
        failed = record(heading + failure, "test", 9)
        self.assertEqual(failed["status"], "NumericalError")
        self.assertEqual(failed["total_bytes"], "343048")
        with self.assertRaises(ValueError):
            record(heading + failure, "test", 7)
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
        for run, counts in saved_runs(self, "coordinates", "jkopt-heap", 12, (95, 0, 0, 0)):
            name = run["table"]
            with self.subTest(table=name):
                table = TABLES / "coordinates" / f"{name}.tsv"
                self.assertEqual(counts[1:], (0, 0, 0))
                self.check_table(table, run["options"], counts[0])

    def test_saved_transport_heap(self):
        # Both rewritten problems have multiple optimal shipping plans.
        # Pin the two changes in residual even though both are below 1e-14.
        residuals = {
            "transport_scale-sparse-718069": (0.0, 1.7763568394002505e-15),
            "transport_scale-low-718073": (
                7.105427357601002e-15,
                1.1102230246251565e-16,
            ),
        }
        for run, case, a, b in self.saved_pairs(
            "transport", 18, (2064, 15, 78, 199)
        ):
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
        # Both sets of runs include the same intermediate binary.
        # Check its records in order, including all allocation counts.
        from collections import deque

        middle = {}
        for run, case, a, b in self.saved_pairs(
            "copies", 12, (944, 4, 4, 4)
        ):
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
        self.check_controls_and_optima("routes", 17, (956, 0, 0, 0))

    def test_saved_shifts_heap(self):
        self.check_controls_and_optima("shifts", 13, (606, 0, 0, 0))

    def check_controls_and_optima(self, suite, size, totals):
        controls = {"heap-original", "heap-mixed", "heap-copies"}
        for run, case, a, b in self.saved_pairs(suite, size, totals):
            name = run["table"]
            if name in controls:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (name, case["name"], key))
            else:
                self.assertEqual(b["status"], "Optimal", case["name"])
                self.assertEqual(b["objective"], b["bound"])
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))

    def test_saved_groups_heap(self):
        controls = {"heap-original", "heap-mixed", "heap-copies", "heap-check-spread"}
        for run, case, a, b in self.saved_pairs(
            "groups", 31, (515, 25, 28, 3)
        ):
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
        controls = {"heap-mixed", "heap-copies", "heap-check-spread", "heap-check-roots"}
        for run, case, a, b in self.saved_pairs(
            "choices", 43, (721, 49, 66, 31)
        ):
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
        for run, case, a, b in self.saved_pairs(
            "frontiers", 44, (842, 0, 0, 2)
        ):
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
        for run, case, a, b in self.saved_pairs(
            "restored", 29, (868, 0, 0, 0)
        ):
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
        self.check_production("lines", 39, (5931, 0, 5, 6))

    def test_saved_orders_heap(self):
        self.check_production("orders", 92, (6368, 0, 0, 0))

    def check_production(self, suite, size, totals):
        for run, case, a, b in self.saved_pairs(suite, size, totals):
            instance = case["name"]
            if suite == "lines" and instance == "line_units-long-626189":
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

    def test_saved_elimination_heap(self):
        for run, case, a, b in self.saved_pairs(
            "elimination", 23, (2986, 0, 0, 0)
        ):
            name = case["name"]
            if case["manifest"] != "generated" and name != "flugplinf":
                self.assertEqual(a, b, (run["table"], name))
                continue

            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), name)
            if case["status"] == "inf":
                self.assertEqual(b["status"], "Infeasible", name)
                self.assertEqual((b["objective"], b["bound"], b["violation"]), ("", "", ""))
            else:
                self.assertEqual(b["status"], "Optimal", name)
                self.assertEqual(float(b["objective"]), float(case["objective"]), name)
                self.assertEqual(b["bound"], b["objective"], name)
                # Restoring the eliminated columns can round a row activity.
                self.assertLessEqual(abs(float(b["violation"])), 1e-12, name)

    def test_saved_placements_heap(self):
        for run, case, a, b in self.saved_pairs(
            "placements", 61, (4602, 11, 11, 0)
        ):
            tag = (run["table"], case["name"])
            if case["manifest"] == "generated" or case["name"] == "glass4":
                self.assertEqual((b["status"], b["nodes"], b["iterations"]),
                                 ("Optimal", "0", "0"), tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                reference = float(case["objective"])
                for key in ("objective", "bound"):
                    self.assertAlmostEqual(float(b[key]), reference,
                                           delta=1e-8 * max(1.0, abs(reference)), msg=tag)
            else:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (tag, key))
            delta = tuple(int(b[k]) - int(a[k]) for k in FIELDS[7:])
            if max(delta) > 0:
                # The first placement recognizer reserved column state
                # before finding an unsupported choice equation.
                expected = {
                    "pk1": (8, 12608, 0),
                    "neos-3135526-osun": (1, 4608, 0),
                    "markshare2": (1, 1776, 0),
                }
                self.assertEqual(delta, expected.get(case["name"]), tag)

    def test_saved_charges_heap(self):
        from collections import deque

        middle = {}
        for run, case, a, b in self.saved_pairs(
            "charges", 53, (1912, 342, 338, 12)
        ):
            name = run["table"]
            tag = (name, case["name"])
            control = name.startswith("heap-guard-") or name in middle
            if name.startswith("heap-guard-"):
                current = name.replace("heap-guard-", "heap-")
                middle.setdefault(current, deque()).append((run["options"], b))
            elif name in middle:
                self.assertEqual(middle[name].popleft(), (run["options"], a), tag)
            if control:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (tag, key))
                for key in FIELDS[7:]:
                    self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if a["status"] in ("Optimal", "Infeasible"):
                self.assertEqual(b["status"], a["status"], tag)
            if case["manifest"] == "generated" and b["status"] == "Optimal":
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                reference = float(case["objective"])
                for key in ("objective", "bound"):
                    self.assertAlmostEqual(float(b[key]), reference,
                                           delta=1e-8 * max(1.0, abs(reference)), msg=tag)
        self.assertFalse(any(middle.values()))

    def test_saved_loads_heap(self):
        trials = lps = pivots = 0
        for run, case, a, b in self.saved_pairs(
            "loads", 36, (4254, 0, 0, 0)
        ):
            name = run["table"]
            tag = (name, case["name"])
            for key in FIELDS[7:]:
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if case["manifest"] == "generated" or name.startswith("heap-public-"):
                trials += 1
                self.assertEqual(b["status"], "Optimal", tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                self.assertEqual(b["objective"], b["bound"], tag)
                reference = float(case["objective"])
                self.assertAlmostEqual(float(b["objective"]), reference,
                                       delta=1e-8 * max(1.0, abs(reference)), msg=tag)
                lps += int(b["nodes"])
                pivots += int(b["iterations"])
            elif case["name"] in ("bppc4-08", "bppc8-02"):
                self.assertEqual(b["status"], "Optimal", tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"))
            else:
                self.assertEqual(a, b, tag)
        self.assertEqual((trials, lps, pivots), (3808, 1, 584))

    def test_saved_balances_heap(self):
        trials = empty = lps = pivots = 0
        for run, case, a, b in self.saved_pairs(
            "balances", 157, (18266, 0, 0, 0)
        ):
            name = run["table"]
            tag = (name, case["name"])
            for key in FIELDS[7:]:
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if case["manifest"] == "generated" or name.startswith("heap-path-"):
                trials += 1
                lps += int(b["nodes"])
                pivots += int(b["iterations"])
                if case["status"] == "inf":
                    self.assertEqual(b["status"], "Infeasible", tag)
                    self.assertFalse(b["objective"], tag)
                    empty += 1
                    continue
                self.check_optimum(case, b, tag)
            elif name == "heap-transfer-control" or (
                name == "heap-wide-prices" and case["name"] in ("mad", "tr12-30", "supportcase20")
            ):
                self.assertEqual(a["status"], "NodeLimit", tag)
                self.assertEqual(b["status"], "Optimal", tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                if name == "heap-transfer-control":
                    self.assertEqual(b["objective"], "3201", tag)
            else:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (tag, key))
        self.assertEqual((trials, empty, lps, pivots), (17832, 553, 32, 1274))

    def test_saved_purchases_heap(self):
        generated = fresh = coupled = tight = 0
        for run, case, a, b in self.saved_pairs(
            "purchases", 151, (19752, 0, 0, 0)
        ):
            name = run["table"]
            tag = (name, case["name"])
            if case["manifest"] == "generated":
                generated += 1
                fresh += name.startswith("heap-transfer-")
                for key in FIELDS[7:]:
                    self.assertLess(int(b[key]), int(a[key]), (tag, key))
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            elif case["name"] == "qnet1":
                coupled += name.startswith("heap-coupled-")
                tight += name.startswith("heap-limit-")
                for key in FIELDS[5:]:
                    self.assertLess(int(b[key]), int(a[key]), (tag, key))
                if name.startswith("heap-limit-"):
                    self.assertEqual(a["status"], "NodeLimit", tag)
                    self.assertEqual((b["nodes"], b["iterations"]), ("29", "1757"), tag)
                elif name.startswith("heap-coupled-"):
                    self.assertEqual((b["nodes"], b["iterations"]), ("31", "1795"), tag)
            else:
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (tag, key))
                continue

            self.check_optimum(case, b, tag)
        self.assertEqual((generated, fresh, coupled, tight), (19344, 1104, 72, 72))

    def test_saved_horizons_heap(self):
        trials = empty = holdout = public = 0
        failures = []
        for run, case, a, b in self.saved_pairs(
            "horizons", 278, (28798, 0, 0, 0)
        ):
            name = run["table"]
            tag = (name, case["name"])
            for key in FIELDS[7:]:
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if a["status"] == "NumericalError":
                failures.append(tag)
            if case["manifest"] != "generated" and not name.startswith("heap-path-"):
                public += 1
                for key in FIELDS[:7]:
                    self.assertEqual(a[key], b[key], (tag, key))
                continue

            trials += 1
            holdout += name.startswith("heap-post-")
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            if case["status"] == "inf":
                self.assertEqual(b["status"], "Infeasible", tag)
                self.assertFalse(b["objective"], tag)
                empty += 1
            else:
                self.check_optimum(case, b, tag)
        self.assertEqual((trials, empty, holdout, public), (28534, 553, 680, 264))
        self.assertEqual(
            failures,
            [("heap-post-ties-long-mixed-prices", "horizons-long-units-1249057")],
        )

    def test_saved_slacks_heap(self):
        generated = holdout = public = single = 0
        for run, case, a, b in self.saved_pairs(
            "slacks", 75, (10416, 0, 0, 0)
        ):
            tag = (run["table"], case["name"])
            if case["manifest"] != "generated":
                public += 1
                self.assertEqual(a, b, tag)
                continue

            generated += 1
            holdout += run["table"].startswith("heap-holdout-")
            single += b["allocations"] == "1"
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLess(int(b[key]), int(a[key]), (tag, key))
        self.assertEqual(
            (generated, holdout, public, single), (10152, 2376, 264, 6804)
        )

    def test_saved_branches_heap(self):
        preliminary = stopped = generated = holdout = public = single = 0
        for run, case, a, b in self.saved_pairs("branches", 189, (21560, 0, 0, 0)):
            name = run["table"]
            tag = (name, case["name"])
            if case["manifest"] != "generated":
                public += 1
                for key in ("status", "objective", "bound", "violation"):
                    self.assertEqual(a[key], b[key], (tag, key))
                for key in ("nodes", "iterations"):
                    if case["name"] == "neos-3610040-iskar":
                        self.assertGreater(int(a[key]), 0, tag)
                        self.assertEqual(b[key], "0", tag)
                    else:
                        self.assertEqual(a[key], b[key], (tag, key))
                continue

            if name.startswith("heap-pre-"):
                preliminary += 1
                if b["status"] == "NodeLimit":
                    self.assertEqual(b["nodes"], "1", tag)
                    stopped += 1
                    continue
            else:
                generated += 1
                holdout += name.startswith("heap-holdout-")
                single += b["allocations"] == "1"
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
        self.assertEqual((preliminary, stopped), (5408, 520))
        self.assertEqual((generated, holdout, public, single), (15888, 5792, 264, 5474))

    def test_saved_optional_paths_heap(self):
        generated = fresh = recovered = unchanged = 0
        for run, case, a, b in self.saved_pairs("optional", 145, (5048, 0, 0, 0)):
            name = run["table"]
            tag = (name, case["name"])
            if case["manifest"] == "generated":
                generated += 1
                fresh += name.startswith("heap-unseen-")
            elif a["status"] == b["status"]:
                self.assertEqual(a, b, tag)
                unchanged += 1
                continue
            else:
                self.assertEqual(a["status"], "NodeLimit", tag)
                self.assertIn(case["name"], ("berlin_5_8_0", "neos-3627168-kasai"), tag)
                recovered += 1
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
        self.assertEqual((generated, fresh, recovered, unchanged), (4704, 918, 76, 268))

    def test_saved_origins_heap(self):
        generated = recovered = timetables = controls = 0
        covers = solved_before = solved_after = 0
        for run, case, a, b in self.saved_pairs("origins", 44, (1671, 21, 28, 17)):
            table = run["table"]
            tag = (table, case["name"])
            if table.startswith("heap-partition-"):
                covers += 1
                solved_before += a["status"] == "Optimal"
                solved_after += b["status"] == "Optimal"
                for key in ("allocations", "total_bytes", "peak_live_bytes"):
                    self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
                if b["status"] == "NodeLimit":
                    self.assertEqual(a["status"], b["status"], tag)
                    self.assertEqual(b["nodes"], "1", tag)
                    continue
            elif case["manifest"] == "generated":
                generated += 1
                for key in ("allocations", "total_bytes", "peak_live_bytes"):
                    self.assertLess(int(b[key]), int(a[key]), (tag, key))
            elif table.startswith("heap-phase-"):
                timetables += 1
                self.assertEqual((a["status"], b["status"]), ("NodeLimit", "NodeLimit"), tag)
                self.assertEqual(b["nodes"], "1", tag)
                self.assertGreater(float(b["bound"]), float(a["bound"]), tag)
                self.assertAlmostEqual(float(b["objective"]), 764772, places=5, msg=tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                continue
            elif table.startswith("heap-probe-"):
                if a["status"] != b["status"]:
                    self.assertEqual(a["status"], "NodeLimit", tag)
                    recovered += 1
            else:
                controls += 1
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
                continue

            if case["status"] == "inf":
                self.assertEqual(b["status"], "Infeasible", tag)
            else:
                self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
        self.assertEqual((covers, solved_before, solved_after), (95, 41, 73))
        self.assertEqual((generated, recovered, timetables, controls), (1152, 40, 16, 264))

    def test_saved_shipments_heap(self):
        optimal = infeasible = limited = no_lp = 0
        for run, case, a, b in self.saved_pairs("shipments", 31, (4639, 0, 0, 0)):
            tag = (run["table"], case["name"])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if b["nodes"] == "0":
                self.assertEqual(b["iterations"], "0", tag)
                no_lp += 1
            if b["status"] == "NodeLimit":
                self.assertEqual(a["status"], "NodeLimit", tag)
                self.assertEqual(b["nodes"], "1", tag)
                self.assertTrue(run["table"].startswith("heap-h-"), tag)
                limited += 1
            elif case["status"] == "inf":
                self.assertEqual(b["status"], "Infeasible", tag)
                infeasible += 1
            else:
                self.check_optimum(case, b, tag)
                optimal += 1
        self.assertEqual((optimal, infeasible, limited, no_lp), (4052, 532, 55, 4530))

    def test_saved_recourse_heap(self):
        counts = {}
        for run, case, a, b in self.saved_pairs("recourse", 79, (25789, 2026, 2169, 2598)):
            tag = (run["table"], case["name"])
            values = counts.setdefault(run["candidate"], [0, 0, 0])
            if a["status"] == "Optimal":
                self.check_optimum(case, a, tag)
                values[0] += 1
            else:
                self.assertEqual((a["status"], a["nodes"]), ("NodeLimit", "1"), tag)
            if b["status"] == "NodeLimit":
                self.assertEqual((a["status"], b["nodes"]), ("NodeLimit", "1"), tag)
            else:
                self.check_optimum(case, b, tag)
                values[1] += 1
            if b["nodes"] == "0":
                self.assertEqual(b["iterations"], "0", tag)
                values[2] += 1
        self.assertEqual(counts, {
            "bac0b33e": [5843, 7390, 5991],
            "aaab9952": [3758, 7382, 5991],
            "d373b410": [8299, 10255, 7834],
        })

    def test_saved_schedules_heap(self):
        failures = {("heap-new-mixed-origins", "schedule_sample-serial-99178427")}
        restored = {
            "short-0075", "perturbed-0237", "varied-0264", "schedule_sample-serial-99178427",
        }
        for run, case, a, b in self.saved_pairs("schedules", 57, (11230, 0, 0, 0)):
            table = run["table"]
            tag = (table, case["name"])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if tag in failures:
                self.assertEqual((a["status"], b["status"]), ("NumericalError",) * 2)
                failures.remove(tag)
                continue
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            if table.startswith("heap-compact-"):
                for key in ("allocations", "total_bytes"):
                    self.assertLess(int(b[key]), int(a[key]), (tag, key))
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
            if table.startswith("heap-axis-") and a["status"] != "Optimal":
                self.assertIn(case["name"], restored, tag)
                restored.remove(case["name"])
        self.assertFalse(failures)
        self.assertFalse(restored)

    def test_saved_memberships_heap(self):
        recovered = stronger = 0
        for run, case, a, b in self.saved_pairs("memberships", 72, (16931, 0, 0, 0)):
            tag = (run["table"], case["name"])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
            if "--panel sample" in run["options"]:
                for key in ("status", "objective", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
                if b["status"] == "NodeLimit":
                    self.assertEqual(case["name"], "timtab1", tag)
                    self.assertGreater(float(b["bound"]), float(a["bound"]), tag)
                    stronger += 1
                else:
                    self.assertEqual(a["bound"], b["bound"], tag)
                continue
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            if a["status"] != "Optimal":
                self.assertEqual(a["status"], "NodeLimit", tag)
                recovered += 1
        self.assertEqual((recovered, stronger), (220, 21))

    def test_irregular_penalty_heap(self):
        import csv

        for study, names, totals in (
            ("penalties", ("signed", "scattered"), (4500, 15504, 1473342, 1464372)),
            ("penalties", ("new-signed", "new-scattered"), (9000, 45454, 7951125, 3358517)),
            ("buffers", ("signed", "scattered"), (6000, 16331, 3549372, 1261345)),
        ):
            root = TABLES / study / "irregular"
            sums = [0, 0, 0, 0]
            for name in names:
                with (root / f"{name}.tsv").open() as timed, (root / f"heap-{name}.tsv").open() as heap:
                    rows = zip(csv.DictReader(timed, delimiter="\t"),
                               csv.DictReader(heap, delimiter="\t"), strict=True)
                    for left, right in zip(rows, rows, strict=True):
                        for source, probe in (left, right):
                            for key in ("suite", "seed", "order", "node_limit", "build"):
                                self.assertEqual(source[key], probe[key], (name, key))
                        a, b = sorted((left[1], right[1]), key=lambda r: -int(r["build"]))
                        self.assertEqual((a["build"], b["build"]), ("1", "0"))
                        sums[0] += 1
                        for i, key in enumerate(("allocations", "total_bytes", "peak_live_bytes"), 1):
                            self.assertLessEqual(int(b[key]), int(a[key]), (name, b["seed"], key))
                            self.assertGreater(int(b[key]), 0)
                            sums[i] += int(b[key])
            self.assertEqual(tuple(sums), totals)

    def test_saved_penalties_heap(self):
        solved = closed = tighter = 0
        for run, case, a, b in self.saved_pairs("penalties", 102, (5094, 10, 5, 19)):
            tag = (run["table"], case["name"])
            if "--panel penalty-" in run["options"]:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                solved += 1
            elif "--only neos17" in run["options"]:
                self.check_optimum(case, b, tag)
                closed += 1
            elif case["name"] == "neos17":
                self.assertEqual((a["nodes"], b["nodes"]), ("64", "64"), tag)
                self.assertLess(float(b["objective"]), float(a["objective"]), tag)
                self.assertGreater(float(b["bound"]), float(a["bound"]), tag)
                self.assertLess(int(b["iterations"]), int(a["iterations"]), tag)
                tighter += 1
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
            if run["table"].startswith(("heap-repeat-", "heap-final-")):
                for key in ("allocations", "total_bytes", "peak_live_bytes"):
                    self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
        self.assertEqual((solved, closed, tighter), (4224, 54, 9))

    def check_optimum(self, case, row, tag):
        self.assertEqual(row["status"], "Optimal", tag)
        self.assertLessEqual(float(row["violation"]), 1e-8, tag)
        reference = float(case["objective"])
        for key in ("objective", "bound"):
            self.assertAlmostEqual(float(row[key]), reference,
                                   delta=1e-8 * max(1.0, abs(reference)), msg=tag)

    def test_saved_throughput_heap(self):
        self.check_simplex_heap("throughput", 12, (374, 0, 0, 0))

    def test_saved_relaxations_heap(self):
        self.check_simplex_heap("relaxations", 15, (377, 0, 0, 0))

    def test_pivot_recovery_heap(self):
        import csv
        with (TABLES / "reprice" / "compact.tsv").open() as stream:
            limits = {
                (r["name"], r["nodes"])
                for r in csv.DictReader(stream, delimiter="\t") if r["status"] == "TimeLimit"
            }
        self.assertEqual(len(limits), 39)
        changed = set()
        for run, case, a, b in self.saved_pairs("reprice", 48, (433, 1, 1, 1)):
            name = run["table"]
            tag = (name, b["name"], b["nodes"])
            if name.startswith("heap-late-"):
                limits.remove((b["name"], b["nodes"]))
            if a != b:
                self.assertEqual((b["name"], b["nodes"], b["iterations"]),
                                 ("gmu-35-50", "1", "4495"), tag)
                self.check_optimum(case, b, tag)
                changed.add((name, a["status"], a["iterations"]))
        self.assertFalse(limits)
        self.assertEqual(changed, {("heap-previous-mixed", "NodeLimit", "3916"),
                                   ("heap-previous-retry", "Optimal", "8398")})

    def timeout_limits(self, suite, tables):
        import csv

        limits = set()
        for table in tables:
            with (TABLES / suite / f"{table}.tsv").open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    if all(r["status"] == "TimeLimit" for r in pair):
                        limits.update((r["form"], r["order"], r["name"], r["nodes"]) for r in pair)
        return limits

    def replay_limit(self, limits, run, row):
        options = run["options"].split()
        form = options[options.index("--form") + 1] if "--form" in options else "ordered"
        order = options[options.index("--orders") + 1]
        # A failed solve can stop before it spends the recorded budget.
        limit = options[options.index("--nodes") + 1]
        if row["status"] != "NumericalError":
            self.assertEqual(row["nodes"], limit)
        limits.remove((form, order, row["name"], limit))

    def test_fleet_busy(self):
        from collections import Counter

        suite = "fleet-busy"
        limits = self.timeout_limits(suite, ("compact", "timed-new"))
        self.assertEqual(len(limits), 72)
        budgets = Counter()
        new = Counter()
        previous = Counter()
        memory = ("allocations", "total_bytes", "peak_live_bytes")
        costs = Counter()
        early = {
            8: (304, None, 2567433.3515625),
            16: (2855, None, 2584165.01171875),
            24: (6769, 2612710, 2586222.366666666),
            27: (7709, 2612710, 2593328.1),
        }
        for run, case, a, b in self.saved_pairs(suite, 160, (6539, 21, 38, 6)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            panel = run["options"].split("--panel ")[-1].split()[0]
            if panel in ("fleet-busy", "fleet-discounts"):
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                new[panel, a["status"]] += 1
                self.assertLess(int(b["total_bytes"]), int(a["total_bytes"]), tag)
                for key in ("allocations", "peak_live_bytes"):
                    if int(b[key]) > int(a[key]):
                        new[panel, key] += 1
                continue
            if b["name"].startswith("fleet_stock-"):
                for key in a:
                    if key in memory:
                        self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
                        if int(b[key]) < int(a[key]):
                            previous[key] += 1
                    else:
                        self.assertEqual(a[key], b[key], (tag, key))
                continue
            if b["name"] != "neos-4954672-berkel":
                self.assertEqual(a, b, tag)
                continue
            args = run["options"].split()
            cap = int(args[args.index("--nodes") + 1])
            budgets[cap] += 1
            if cap >= 41:
                self.check_optimum(case, a, tag)
                self.assertEqual((a["nodes"], a["iterations"]), ("41", "9000"), tag)
            else:
                self.assertEqual((a["status"], int(a["nodes"])), ("NodeLimit", cap), tag)
            if cap >= 28:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("28", "8767"), tag)
                for key in memory:
                    self.assertLess(int(b[key]), int(a[key]), (tag, key))
            else:
                work, cost, bound = early[cap]
                self.assertEqual((b["status"], int(b["nodes"])), ("NodeLimit", cap), tag)
                self.assertEqual(int(b["iterations"]), work, tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                if cost is None:
                    self.assertEqual(a["objective"], b["objective"], tag)
                    costs[cap, float(b["objective"])] += 1
                else:
                    self.assertAlmostEqual(float(b["objective"]), cost, delta=1e-8, msg=tag)
                self.assertAlmostEqual(float(b["bound"]), bound, delta=1e-8, msg=tag)
                self.assertGreater(float(b["bound"]), float(a["bound"]), tag)
                self.assertLessEqual(float(b["objective"]), float(a["objective"]), tag)
        self.assertFalse(limits)
        expected = {2657414: 2, 2665774: 1, 2670361: 4, 2674920: 4, 2753077: 6, 2757636: 2}
        self.assertEqual(costs, {(cap, k): v for cap in (8, 16) for k, v in expected.items()})
        self.assertEqual(previous, {"allocations": 969, "total_bytes": 969, "peak_live_bytes": 521})
        self.assertEqual(new, {
            ("fleet-busy", "Optimal"): 635, ("fleet-busy", "NodeLimit"): 645,
            ("fleet-discounts", "Optimal"): 184, ("fleet-discounts", "NodeLimit"): 446,
            ("fleet-busy", "allocations"): 2, ("fleet-busy", "peak_live_bytes"): 1,
        })
        self.assertEqual(budgets, {
            **dict.fromkeys((8, 16, 24, 27, 28, 32, 34, 40, 41, 42, 43, 512), 19),
            44: 16, 48: 16, 55: 16, 64: 25, 128: 3,
        })

    def test_fleet_pools(self):
        from collections import Counter

        suite = "fleet-pools"
        limits = self.timeout_limits(suite, ("compact", "timed-new"))
        self.assertEqual(len(limits), 73)
        budgets = Counter()
        pools = Counter()
        smaller = Counter()
        memory = ("allocations", "total_bytes", "peak_live_bytes")
        for run, case, a, b in self.saved_pairs(suite, 136, (4497, 19, 19, 0)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            if "--panel fleet-pools" in run["options"]:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                pools[a["status"]] += 1
                for field in memory:
                    self.assertLess(int(b[field]), int(a[field]), (tag, field))
                continue
            if b["name"].startswith("fleet_horizons-"):
                for key in a:
                    if key in memory:
                        self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
                        if int(b[key]) < int(a[key]):
                            smaller[key] += 1
                    else:
                        self.assertEqual(a[key], b[key], (tag, key))
                continue
            if b["name"] != "neos-4954672-berkel":
                self.assertEqual(a, b, tag)
                continue
            args = run["options"].split()
            cap = int(args[args.index("--nodes") + 1])
            budgets[cap] += 1
            if cap >= 43:
                self.check_optimum(case, a, tag)
                self.assertEqual((a["nodes"], a["iterations"]), ("43", "9036"), tag)
            else:
                self.assertEqual((a["status"], int(a["nodes"])), ("NodeLimit", cap), tag)
            if cap >= 41:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("41", "9000"), tag)
                for field in memory:
                    self.assertLessEqual(int(b[field]), int(a[field]), (tag, field))
            else:
                self.assertEqual((b["status"], b["nodes"], b["iterations"]),
                                 ("NodeLimit", "40", "7942"), tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                self.assertAlmostEqual(float(b["bound"]), 2593328.1, delta=1e-8, msg=tag)
                self.assertAlmostEqual(float(b["objective"]), 2612710, delta=1e-8, msg=tag)
                self.assertEqual(int(b["allocations"]) - int(a["allocations"]), 2, tag)
        self.assertFalse(limits)
        self.assertEqual(pools, {"Optimal": 331, "NodeLimit": 1272})
        self.assertEqual(smaller, {"total_bytes": 60, "peak_live_bytes": 56})
        self.assertEqual(budgets, {40: 19, 41: 19, 42: 19, 43: 19, 44: 16,
                                   48: 16, 55: 16, 64: 25, 128: 3, 512: 19})

    def test_fleet_inventory(self):
        from collections import Counter

        suite = "fleet-inventory"
        limits = self.timeout_limits(suite, ("compact", "timed-new"))
        self.assertEqual(len(limits), 73)
        budgets = Counter()
        repaired = Counter()
        generated = Counter()
        more_iterations = Counter()
        for run, case, a, b in self.saved_pairs(suite, 120, (2856, 0, 0, 0)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            family = b["name"].split("-")[0]
            if int(b["iterations"]) > int(a["iterations"]):
                more_iterations[family] += 1
            if family in ("fleet_stock", "same_day"):
                self.check_optimum(case, b, tag)
                self.assertEqual(b["nodes"], "0", tag)
                if family == "same_day":
                    self.assertEqual(b["iterations"], "0", tag)
                generated[family] += 1
                continue
            if b["name"] != "neos-4954672-berkel":
                self.assertEqual(a, b, tag)
                continue
            args = run["options"].split()
            cap = int(args[args.index("--nodes") + 1])
            budgets[cap] += 1
            if a["status"] == "NumericalError":
                self.assertEqual(a["nodes"], "25", tag)
                repaired[cap] += 1
            elif cap < 59:
                self.assertEqual(a["status"], "NodeLimit", tag)
            else:
                self.check_optimum(case, a, tag)
                self.assertEqual((a["nodes"], a["iterations"]), ("59", "13184"), tag)
            if cap >= 43:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("43", "9036"), tag)
            else:
                self.assertEqual((b["status"], b["nodes"], b["iterations"]),
                                 ("NodeLimit", "42", "7978"), tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                self.assertAlmostEqual(float(b["bound"]), 2593328.1, delta=1e-8, msg=tag)
                self.assertAlmostEqual(float(b["objective"]), 2612710, delta=1e-8, msg=tag)
        self.assertFalse(limits)
        self.assertEqual(generated, {"fleet_stock": 1300, "same_day": 330})
        self.assertEqual(more_iterations, {"neos": 49, "fleet_stock": 61})
        self.assertEqual(budgets, {42: 19, 43: 19, 44: 16, 48: 16, 55: 16, 64: 25, 128: 3, 512: 19})
        self.assertEqual(repaired, {42: 1, 43: 1, 44: 1})
    def test_fleet_tariffs(self):
        from collections import Counter

        suite = "fleet-tariffs"
        limits = self.timeout_limits(suite, ("compact", "timed-new"))
        self.assertEqual(len(limits), 73)
        budgets = Counter()
        repaired = Counter()
        for run, case, a, b in self.saved_pairs(suite, 97, (1359, 0, 0, 0)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            if b["name"] != "neos-4954672-berkel":
                self.assertEqual(a, b, tag)
                continue
            args = run["options"].split()
            cap = int(args[args.index("--nodes") + 1])
            budgets[cap] += 1
            if a["status"] == "NumericalError":
                self.assertEqual(a["nodes"], "25", tag)
                repaired[cap] += 1
            elif cap < 512:
                self.assertEqual(a["status"], "NodeLimit", tag)
            else:
                self.check_optimum(case, a, tag)
                self.assertEqual((a["nodes"], a["iterations"]), ("206", "18697"), tag)
            if cap >= 64:
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("59", "13184"), tag)
            else:
                self.assertEqual((b["status"], b["nodes"]), ("NodeLimit", str(cap)), tag)
                self.assertLessEqual(float(b["violation"]), 1e-8, tag)
                self.assertLess(float(b["bound"]), float(case["objective"]), tag)
                self.assertGreater(float(b["bound"]), float(a["bound"]), tag)
                self.assertLess(float(b["objective"]), float(a["objective"]), tag)
                cost = 2612829 if cap == 48 else 2612710
                self.assertAlmostEqual(float(b["objective"]), cost, delta=1e-8, msg=tag)
        self.assertFalse(limits)
        self.assertEqual(budgets, {48: 16, 55: 16, 64: 25, 128: 3, 512: 19})
        self.assertEqual(repaired, {48: 1, 55: 1, 64: 1})

    def test_decimal_balances(self):
        from check_milp_forms import inputs

        suite = "decimal-balances"
        limits = self.timeout_limits(suite, ("compact", "timed-new"))
        self.assertEqual(len(limits), 72)
        exact = {r["name"]: ref for r, ref in inputs("compact")}
        changes = set()
        failures = []
        for run, case, a, b in self.saved_pairs(suite, 85, (1351, 0, 0, 0)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            if a["status"] != b["status"]:
                self.assertEqual((a["status"], b["status"]), ("NumericalError", "Optimal"), tag)
                self.assertEqual((a["nodes"], a["iterations"]), ("31", "23507"), tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                self.check_optimum(exact[b["name"]], b, tag)
                changes.add(tag)
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
            if b["status"] == "NumericalError":
                failures.append(tag)
            if name in ("heap-decimal", "heap-later"):
                self.check_optimum(exact[b["name"]], b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
        self.assertFalse(limits)
        self.assertEqual(changes, {
            ("heap-combined", "neos-3627168-kasai"),
            ("heap-short-combined", "neos-3627168-kasai"),
        })
        self.assertEqual(failures, [("heap-previous", "neos-4954672-berkel")])

    def test_lot_network(self):
        from collections import Counter
        from check_milp_forms import inputs

        suite = "lot-network"
        limits = self.timeout_limits(suite, ("new", "compact", "timed-new"))
        self.assertEqual(len(limits), 55)
        exact = {r["name"]: ref for r, ref in inputs("compact")}
        errors = Counter()
        changes = Counter()
        for run, case, a, b in self.saved_pairs(suite, 77, (1607, 0, 0, 0)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            if name in ("heap-lots", "heap-lots-combined"):
                self.assertEqual((a["nodes"], b["nodes"], b["iterations"]), ("1", "0", "0"), tag)
                if a["status"] != b["status"]:
                    self.assertEqual(a["status"], "NodeLimit", tag)
                    changes[name] += 1
            else:
                for key in ("status", "objective", "bound", "violation"):
                    self.assertEqual(a[key], b[key], (tag, key))
                if b["name"] == "dell":
                    self.assertEqual((a["nodes"], b["nodes"], b["iterations"]), ("1", "0", "0"), tag)
                else:
                    for key in ("nodes", "iterations"):
                        self.assertEqual(a[key], b[key], (tag, key))
            if b["status"] == "Optimal":
                self.check_optimum(exact.get(b["name"], case), b, tag)
            elif b["status"] == "Infeasible":
                self.assertEqual(case["status"], "inf", tag)
            elif b["status"] == "NumericalError":
                errors[b["name"], b["nodes"], b["iterations"]] += 1
            else:
                self.assertEqual(b["status"], "NodeLimit", tag)
        self.assertFalse(limits)
        self.assertEqual(changes, {"heap-lots": 208, "heap-lots-combined": 138})
        self.assertEqual(errors, {
            ("neos-3627168-kasai", "31", "23507"): 4,
            ("neos-4954672-berkel", "25", "34075"): 1,
        })

    def test_price_shifts(self):
        from collections import Counter
        from check_milp_forms import inputs

        suite = "price-shifts"
        limits = self.timeout_limits(
            suite,
            ("compact", "timed-compact-combined", "timed-held-compact", "timed-unseen-compact"),
        )
        self.assertEqual(len(limits), 86)
        exact = {r["name"]: ref for r, ref in inputs("compact")}
        recovered = Counter()
        increases = Counter()
        errors = set()
        for run, case, a, b in self.saved_pairs(suite, 110, (1935, 201, 200, 49)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
            if (name.startswith("heap-late-")
                    or name in ("heap-sample", "heap-budget", "heap-short", "heap-closed")
                    or case["manifest"] == "generated"):
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (tag, key))
            if case["manifest"] == "generated":
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            if b["status"] == "Optimal":
                self.check_optimum(exact.get(b["name"], case), b, tag)
            elif b["status"] == "Infeasible":
                self.assertEqual(case["status"], "inf", tag)
            elif b["status"] == "NumericalError":
                # The same 64-LP case occurs in the panel and its targeted replay.
                self.assertEqual(a["status"], b["status"], tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("25", "34075"), tag)
                errors.add(tag)
            else:
                self.assertEqual((a["status"], b["status"]), ("NodeLimit", "NodeLimit"), tag)
            if a["status"] != b["status"]:
                self.assertEqual((a["status"], b["status"]), ("NodeLimit", "Optimal"), tag)
                recovered[name] += 1
            self.assertLessEqual(int(b["nodes"]), int(a["nodes"]), tag)
            if int(b["iterations"]) > int(a["iterations"]):
                increases[tag] += 1
        self.assertFalse(limits)
        self.assertEqual(errors, {
            ("heap-unseen-compact", "neos-4954672-berkel"),
            ("heap-delta-panel", "neos-4954672-berkel"),
        })
        self.assertEqual(recovered, {
            "heap-charged": 62,
            "heap-compact-combined": 14,
            "heap-held-compact": 7,
            "heap-unseen-compact": 7,
            "heap-combined": 4,
            "heap-subtotals": 1,
            "heap-delta-leaves": 1,
        })
        self.assertEqual(increases, {
            ("heap-charged", "neos-4954672-berkel"): 5,
            ("heap-delta-leaves", "dell"): 2,
            ("heap-combined", "dell"): 1,
            ("heap-delta-panel", "dell"): 1,
        })

    def test_combined_forms(self):
        from collections import Counter

        limits = self.timeout_limits("combined", ("compact", "timed-compact-combined"))
        self.assertEqual(len(limits), 70)
        recovered = Counter()
        increases = Counter()
        for run, case, a, b in self.saved_pairs("combined", 90, (1256, 73, 72, 9)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
                self.assertEqual(a["peak_live_bytes"], b["peak_live_bytes"], tag)
            if name == "heap-extra-leaves":
                if int(b["iterations"]) > int(a["iterations"]):
                    increases[b["name"]] += 1
                if b["name"] == "dell":
                    self.assertEqual(b["status"], "Infeasible", tag)
                else:
                    self.check_optimum(case, b, tag)
            elif name in ("heap-combined", "heap-compact-combined") and a["status"] != b["status"]:
                self.assertEqual(a["status"], "NodeLimit", tag)
                self.check_optimum(case, b, tag)
                self.assertLessEqual(int(b["nodes"]), int(a["nodes"]), tag)
                recovered[b["name"]] += 1
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], tag)
                if case["manifest"] == "generated":
                    self.assertEqual(a, b, tag)
                    self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                    if case["status"] == "inf":
                        self.assertEqual(b["status"], "Infeasible", tag)
                    else:
                        self.check_optimum(case, b, tag)
        self.assertFalse(limits)
        self.assertEqual(increases, {"qnet1": 2, "dell": 1})
        self.assertEqual(recovered, {"qnet1": 7, "neos-480878": 3, "neos-3627168-kasai": 1})

    def test_independent_budgets_and_private_slacks(self):
        from check_milp_forms import inputs

        limits = self.timeout_limits(
            "directions", ("compact", "timed-compact-units", "timed-compact-mixed-units")
        )
        self.assertEqual(len(limits), 66)
        references = {case["name"]: exact for case, exact in inputs("compact")}
        gained = failed = 0
        for run, case, a, b in self.saved_pairs("directions", 112, (2881, 169, 169, 0)):
            name = run["table"]
            tag = (name, b["name"])
            self.assertLessEqual(int(b["nodes"]), int(a["nodes"]), tag)
            if name.startswith("heap-late-"):
                self.replay_limit(limits, run, b)
                self.assertEqual(a, b, tag)
            elif case["manifest"] == "generated":
                if case["status"] == "inf":
                    self.assertEqual(b["status"], "Infeasible", tag)
                else:
                    self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            elif name.startswith(("heap-budget-mixed-", "heap-fresh-mixed-")):
                self.check_optimum(references[b["name"]], b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                gained += a["status"] == "NodeLimit"
            elif b["name"] == "glass4" and ("slacks" in name or name == "heap-compact-mixed-units"):
                if b["status"] == "NumericalError":
                    self.assertEqual(a["status"], b["status"], tag)
                    failed += 1
                else:
                    self.check_optimum(case, b, tag)
            else:
                self.assertEqual(a, b, tag)
        self.assertFalse(limits)
        self.assertEqual((gained, failed), (28, 2))

    def test_proportional_copies(self):
        import csv

        with (TABLES / "conversions" / "compact.tsv").open() as stream:
            limits = {
                (r["name"], r["nodes"])
                for r in csv.DictReader(stream, delimiter="\t")
                if r["status"] == "TimeLimit"
            }
        self.assertEqual(len(limits), 38)
        missed = set()
        counts = [0, 0]
        for run, case, a, b in self.saved_pairs("conversions", 70, (1631, 4, 2, 44)):
            name = run["table"]
            tag = (name, b["name"])
            self.assertLessEqual(int(b["nodes"]), int(a["nodes"]), tag)
            if name.startswith("heap-late-"):
                limits.remove((b["name"], b["nodes"]))
                self.assertEqual(a, b, tag)
            elif case["manifest"] == "generated":
                if b["status"] == "NodeLimit":
                    missed.add(tag)
                elif case["status"] == "inf":
                    self.assertEqual(b["status"], "Infeasible", tag)
                else:
                    self.check_optimum(case, b, tag)
            elif name.endswith("-units"):
                counts[0] += 1
                self.assertLessEqual(int(b["allocations"]), int(a["allocations"]), tag)
            else:
                counts[1] += 1
                self.assertEqual(a, b, tag)
        self.assertFalse(limits)
        self.assertEqual(counts, [286, 363])
        self.assertEqual(missed, {
            ("heap-purchases-units", f"purchases-uniform-{seed}")
            for seed in (133469583, 133469584, 133469586)
        })

    def test_private_bills(self):
        recovered = 0
        for run, case, a, b in self.saved_pairs("bills", 6, (1568, 0, 0, 0)):
            tag = (run["table"], case["name"])
            self.check_optimum(case, b, tag)
            self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            if a["status"] == "NodeLimit":
                recovered += 1
            else:
                self.assertEqual(a, b, tag)
        self.assertEqual(recovered, 54)

    def test_production_memory(self):
        import csv
        from collections import Counter

        with (TABLES / "production" / "compact.tsv").open() as stream:
            limits = {
                (r["name"], r["nodes"])
                for r in csv.DictReader(stream, delimiter="\t")
                if r["status"] == "TimeLimit" and r["name"] not in ("gmu-35-40", "gmu-35-50")
            }
        self.assertEqual(len(limits), 38)
        counts = Counter()
        for run, case, a, b in self.saved_pairs("production", 62, (1837, 71, 124, 461)):
            name = run["table"]
            tag = (name, b["name"])
            if name.startswith("heap-profiles-"):
                self.check_optimum(case, b, tag)
                self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
                counts["profiles"] += 1
            elif b["name"] in ("gmu-35-40", "gmu-35-50"):
                self.check_optimum(case, b, tag)
                self.assertEqual(b["nodes"], "1", tag)
                counts["priced"] += 1
            elif name.startswith("heap-late-"):
                limits.remove((b["name"], b["nodes"]))
                self.assertEqual(a, b, tag)
            else:
                for k in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[k], b[k], (tag, k))
                counts["controls"] += 1
        self.assertFalse(limits)
        self.assertEqual(counts, {"profiles": 1344, "priced": 98, "controls": 357})

    def test_cutoffs_at_equal_lp_limits(self):
        self.check_replays("cutoffs", 50, 60, 1277, (12, 10257))
        self.check_replays("large-loads", 48, 63, 2067, (260277, 64205))

    def test_sparse_prices_heap(self):
        self.check_replays("pricing", 38, 47, 432, (0, 0))

    def check_replays(self, study, distinct, size, total, savings):
        import csv

        directory = TABLES / study
        with (directory / "compact.tsv").open() as stream:
            limits = {
                (r["name"], r["nodes"])
                for r in csv.DictReader(stream, delimiter="\t") if r["status"] == "TimeLimit"
            }
        self.assertEqual(len(limits), distinct)
        saved = pivots = 0
        for run, case, a, b in self.saved_pairs(study, size, (total, 0, 0, 0)):
            tag = (run["table"], case["name"])
            if study == "pricing":
                self.assertEqual(a, b, tag)
            if run["table"].startswith("heap-jobs-"):
                self.check_optimum(case, a, tag)
                self.check_optimum(case, b, tag)
                if study == "large-loads":
                    self.assertEqual((b["nodes"], b["iterations"]), ("0", "0"), tag)
            else:
                for k in ("status", "objective", "bound", "violation", "nodes"):
                    self.assertEqual(a[k], b[k], (tag, k))
            for k in ("iterations", "allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[k]), int(a[k]), (tag, k))
            if run["table"].startswith("heap-late-"):
                limits.remove((b["name"], b["nodes"]))
                self.assertEqual(a, b)
            saved += int(a["allocations"]) - int(b["allocations"])
            pivots += int(a["iterations"]) - int(b["iterations"])
        self.assertFalse(limits)
        self.assertEqual((saved, pivots), savings)

    def test_saved_buffers_heap(self):
        self.check_simplex_heap("buffers", 14, (373, 0, 0, 0))

    def check_simplex_heap(self, suite, size, totals):
        for run, case, a, b in self.saved_pairs(suite, size, totals):
            name = case["name"]
            if suite in ("throughput", "relaxations") and name == "flugplinf":
                self.assertEqual((b["status"], b["nodes"], b["iterations"]),
                                 ("Infeasible", "0", "0"), run["table"])
            else:
                for key in ("status", "objective", "bound", "violation", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key], (run["table"], name, key))
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (run["table"], name, key))

    def saved_pairs(self, suite, size, totals):
        for run, counts in saved_runs(self, suite, "jkopt-heap", size, totals):
            name = run["table"]
            count, *increases = counts
            changes = [0, 0, 0]
            table = TABLES / suite / f"{name}.tsv"
            for _, case, a, b in paired_results(self, table, run["options"], count):
                yield run, case, a, b
                for i, key in enumerate(("allocations", "total_bytes", "peak_live_bytes")):
                    changes[i] += int(b[key]) > int(a[key])
            self.assertEqual(changes, increases, name)

    def check_table(self, table, options, count):
        for args, case, a, b in paired_results(self, table, options, count):
            if args.nodes == 64:
                for key in ("objective", "bound", "nodes", "iterations"):
                    self.assertEqual(a[key], b[key])
            for key in ("allocations", "total_bytes", "peak_live_bytes"):
                self.assertLessEqual(int(b[key]), int(a[key]), (case["name"], key))
