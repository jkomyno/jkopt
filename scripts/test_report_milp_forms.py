"""Controls for the separately scored MILP trials."""

import argparse
import hashlib
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from check_milp_forms import FIELDS, selection, trials
from report_milp_forms import summary, validate
from saved_milp import check_saved, saved_runs


class TransferTest(unittest.TestCase):
    def test_transfer_split_keeps_name_groups_together(self):
        from check_milp_forms import inputs, transfer_group

        used = {transfer_group(row["name"]) for row, _ in inputs("compact")}
        for panel, size, digest in (
            ("transfer-dev", 134, "defd0e8c012ce241424f837ead15208f5bd380926860e4dc6ceb7a53da0392c4"),
            ("transfer-holdout", 59, "b8bacf236b183d00ae08f0988525a9464251c90ec8de5d665c8cedc186345f38"),
        ):
            _, cases, _ = selection(argparse.ArgumentParser(), ["--panel", panel])
            names = sorted(row["name"] for row, _ in cases)
            self.assertEqual(len(names), size)
            self.assertEqual(hashlib.sha256("\n".join(names).encode()).hexdigest(), digest)
            for row, exact in cases:
                self.assertEqual(row["sha256"], exact["sha256"])
            groups = {transfer_group(name) for name in names}
            if panel == "transfer-holdout":
                self.assertTrue(groups.isdisjoint(used))
            used.update(groups)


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

    def test_general_translations_are_a_subset_of_all_shifts(self):
        for style in ("origins", "positive-origins"):
            for _, _, fields, _ in self.grid:
                fields["form"] = style
            for row in self.rows:
                row.update(form=style, general_shifts="3", translated="3")
            validate(self.rows, self.grid)
            for bad in ({"general_shifts": "4"}, {"translated": "4"}, {"complemented": "1"}):
                with self.assertRaisesRegex(ValueError, "translation count"):
                    validate([dict(self.rows[0], **bad), *self.rows[1:]], self.grid)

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

    def test_generated_replays_reuse_only_scores_and_keep_the_same_inputs(self):
        def read(seed, count, replay):
            args = ["--panel", "stock-bands", "--seed", str(seed), "--count", str(count)]
            return selection(argparse.ArgumentParser(), args, replay=replay)[1]

        original = read(77314, 2, False)
        expected = []
        for record, same in original:
            self.assertIs(record, same)
            self.assertTrue(record["original"].startswith("NAME"))
            expected.append({k: v for k, v in record.items() if k != "original"})
        replayed = read(77314, 2, True)
        self.assertEqual([a for a, _ in replayed], expected)
        replayed[0][0]["objective"] = "changed"
        again = read(77314, 1, True) + read(77315, 1, True)
        self.assertEqual([b for _, b in again], expected)
        self.assertEqual(read(77314, 2, False), original)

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
        for key in ("translated", "copies", "repriced"):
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


class SavedComparisons(unittest.TestCase):
    def test_saved_coordinates(self):
        self.check_saved_suite("coordinates", 20, (2211, 2243, 933, 957))

    def test_saved_transport(self):
        self.check_saved_suite("transport", 41, (4035, 4062, 1735, 1762))

    def test_saved_copies(self):
        self.check_saved_suite("copies", 38, (4695, 4736, 2723, 2750))

    def test_saved_routes(self):
        self.check_saved_suite("routes", 66, (4887, 4930, 2579, 2622))

    def test_saved_shifts(self):
        self.check_saved_suite("shifts", 59, (4280, 4319, 3032, 3071))

    def test_saved_groups(self):
        self.check_saved_suite("groups", 108, (4544, 4685, 2019, 2089))

    def test_saved_choices(self):
        self.check_saved_suite("choices", 117, (3732, 3779, 2885, 2932))

    def test_saved_frontiers(self):
        self.check_saved_suite("frontiers", 108, (4760, 4807, 4093, 4140))

    def test_saved_restored(self):
        self.check_saved_suite("restored", 167, (6873, 6954, 3936, 4017))

    def test_saved_lines(self):
        self.check_saved_suite("lines", 158, (9527, 9604, 6277, 6354))

    def test_saved_orders(self):
        self.check_saved_suite("orders", 236, (12470, 12547, 12242, 12319))

    def test_saved_elimination(self):
        self.check_saved_suite("elimination", 58, (4413, 4490, 2242, 2319))

    def test_saved_throughput(self):
        self.check_saved_suite("throughput", 47, (1721, 1810, 1721, 1810))

    def test_saved_relaxations(self):
        self.check_saved_suite("relaxations", 40, (1551, 1628, 1551, 1628))

    def test_saved_placements(self):
        self.check_saved_suite("placements", 112, (6480, 6565, 2337, 2422))

    def test_saved_charges(self):
        import csv
        from saved_milp import TABLES

        self.check_saved_suite("charges", 84, (4793, 4940, 2875, 3022))
        # The pass count alone cannot detect a missing global bound.
        with (TABLES / "charges/bfpost-align64.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        missing = [row for row in rows if not row["bound"]]
        self.assertEqual(len(missing), 3)
        for row in missing:
            self.assertEqual(row["build"], "baseline")
            self.assertFalse(row["objective"])
        for row in rows:
            self.assertEqual(row["status"], "NodeLimit")
            self.assertEqual(row["nodes"], "64")
            if row["build"] == "jkopt":
                self.assertTrue(0 < float(row["bound"]) <= float(row["reference"]))

    def test_saved_loads(self):
        import csv
        from saved_milp import TABLES

        self.check_saved_suite("loads", 68, (6574, 6710, 5214, 5350))
        # A recovered point at the LP cap still scores zero. Check
        # its price, residual and lower bound in the original problem.
        recovered = trials = 0
        for prefix in ("total", "wide"):
            for table in (TABLES / "loads").glob(f"{prefix}-*.tsv"):
                with table.open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for left, right in zip(rows, rows, strict=True):
                        if left["name"] != "sp98ir":
                            continue
                        trials += 1
                        a, b = sorted((left, right), key=lambda r: r["build"])
                        if a["status"] == "NumericalError":
                            self.assertFalse(a["objective"])
                            recovered += 1
                        self.assertEqual(b["status"], "NodeLimit")
                        self.assertEqual(b["nodes"], b["node_limit"])
                        for key in ("nodes", "iterations", "bound"):
                            self.assertEqual(a[key], b[key])
                        self.assertLessEqual(float(b["residual"]), 1e-8)
                        self.assertLessEqual(float(b["bound"]), float(b["reference"]))
                        self.assertLessEqual(float(b["reference"]), float(b["objective"]))
        self.assertEqual((trials, recovered), (42, 26))

    def test_saved_balances(self):
        self.check_saved_suite("balances", 192, (20972, 21123, 12667, 12818))
        # The conflicting transfer hints used to erase an independent
        # price signal. Check every presentation of the full sample.
        self.check_sample_layouts("balances", 113, 108)

    def test_saved_purchases(self):
        self.check_saved_suite("purchases", 191, (24264, 24491, 9023, 9250))
        self.check_sample_layouts("purchases", 185, 180, faster={"qnet1"})

    def test_saved_horizons(self):
        self.check_saved_suite("horizons", 344, (33750, 33993, 29855, 30098))
        self.check_sample_layouts("horizons", 201, 196)

    def test_saved_slacks(self):
        self.check_saved_suite("slacks", 152, (15736, 15995, 5898, 6157))
        self.check_sample_layouts(
            "slacks", 217, 212, improved={"neos-3610040-iskar": 20, "prod1": 15}
        )

    def test_saved_branches(self):
        self.check_saved_suite("branches", 238, (21656, 21923, 13798, 14065))
        self.check_sample_layouts("branches", 225, 220, faster={"neos-3610040-iskar"})

    def test_saved_optional_paths(self):
        self.check_saved_suite("optional", 722, (30818, 31157, 12820, 13159))
        self.check_sample_layouts(
            "optional",
            297,
            292,
            recovered={
                ("neos-3627168-kasai", "prices", "86936461"),
                ("neos-3627168-kasai", "mixed-prices", "86936461"),
            },
        )

    def test_saved_origins(self):
        self.check_saved_suite("origins", 588, (33149, 33674, 27344, 27791))
        self.check_sample_layouts(
            "origins", 471, 466,
            new_forms=("origins", "positive-origins", "mixed-origins"),
        )

    def test_saved_shipments(self):
        self.check_saved_suite("shipments", 180, (22297, 22822, 12657, 13182))
        self.check_sample_layouts("shipments", 471, 466)

    def test_saved_recourse(self):
        self.check_saved_suite("recourse", 317, (72070, 73120, 72007, 73057))
        self.check_sample_layouts(
            "recourse", 942, 466,
            pivots={
                ("bac0b33e", "neos-480878"): [62436, 59980, 155, 309],
                ("d373b410", "neos-480878"): [59980, 59847, 37, 54],
            },
        )

    def test_saved_schedules(self):
        self.check_saved_suite("schedules", 88, (13332, 13416, 8286, 8370))
        self.check_sample_layouts("schedules", 84, 84)

    def test_saved_memberships(self):
        self.check_saved_suite("memberships", 73, (17991, 18059, 17771, 17839))
        self.check_sample_layouts("memberships", 68, 64, nonincreasing={"timtab1"})

    def test_irregular_penalty_controls(self):
        self.check_irregular("penalties", {
            "early": (24168, 27470, 519),
            "signed": (72105, 0, 3000),
            "scattered": (84861, 0, 1500),
            "new-signed": (107607, 0, 4500),
            "new-scattered": (262092, 1803, 4485),
        })

        self.check_irregular("buffers", {
            "signed": (0, 0, 3000),
            "scattered": (663, 663, 2991),
        })

    def check_irregular(self, study, expected):
        import csv
        from saved_milp import TABLES

        root = TABLES / study / "irregular"
        with (root / "runs.tsv").open() as manifest:
            runs = list(csv.DictReader(manifest, delimiter="\t"))
        measured = {}
        for run in runs:
            name = run["table"]
            self.assertNotIn(name, measured)
            old = new = direct = 0
            start = int(run["seed"])
            with (root / f"{name}.tsv").open() as table:
                rows = csv.DictReader(table, delimiter="\t")
                for seed in range(start, start + int(run["count"])):
                    reference = None
                    for order in run["orders"].split():
                        for position in range(2):
                            tag = (name, seed, order, position)
                            row = next(rows)
                            build = (seed + position) % 2
                            self.assertEqual(row["suite"], run["suite"], tag)
                            self.assertEqual(row["node_limit"], run["nodes"], tag)
                            self.assertEqual((row["seed"], row["order"]), (str(seed), order), tag)
                            self.assertEqual((int(row["position"]), int(row["build"])),
                                             (position + 1, build), tag)
                            self.assertEqual((row["status"], row["accepted"], row["verified"]),
                                             ("Optimal", "1", "1"), tag)
                            self.assertEqual(row["check"], "-", tag)
                            self.assertLessEqual(float(row["residual"]), 1e-8, tag)
                            self.assertLessEqual(float(row["solve_s"]), 1, tag)
                            if reference is None:
                                reference = float(row["highs"])
                            self.assertEqual(float(row["highs"]), reference, tag)
                            for key in ("objective", "bound"):
                                self.assertAlmostEqual(float(row[key]), reference,
                                                       delta=1e-8 * max(1, abs(reference)), msg=tag)
                            if name != "early":
                                for key in ("instructions", "cycles"):
                                    self.assertGreater(int(row[key]), 0, tag)
                            if build:
                                old += int(row["iterations"])
                            else:
                                new += int(row["iterations"])
                                direct += row["nodes"] == "0"
                self.assertIsNone(next(rows, None))
            measured[name] = (old, new, direct)
        self.assertEqual(measured, expected)

    def test_saved_cutoffs(self):
        from saved_milp import TABLES

        self.check_saved_suite("cutoffs", 31, (1895, 1949, 1895, 1949))
        self.check_sample_layouts(
            "cutoffs", 30, 23,
            pivots={("19158f3f", "timtab1"): [5_107_101, 5_004_600, 0, 30]},
        )

        self.check_compact_changes(TABLES / "cutoffs", {1: 6, 0: 12, -1: 9, "cost": 2})

    def test_pivot_recovery(self):
        self.check_saved_suite("reprice", 70, (1565, 1619, 1564, 1618))
        self.check_pricing_pairs("reprice", {
            ("previous-mixed", "NodeLimit", "3916"),
            ("previous-retry", "Optimal", "8398"),
        })

    def test_sparse_prices(self):
        self.check_saved_suite("pricing", 70, (1565, 1619, 1565, 1619))
        self.check_pricing_pairs("pricing", set())

    def check_pricing_pairs(self, study, changes):
        import csv
        from saved_milp import TABLES

        self.check_sample_layouts(study, 30, 23)
        directory = TABLES / study
        seen = set()
        recovered = set()
        with (directory / "runs.tsv").open() as manifest:
            for run in csv.DictReader(manifest, delimiter="\t"):
                name = run["table"]
                if run["tool"] != "jkopt" or name.startswith("sample"):
                    continue
                with (directory / (name + ".tsv")).open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for pair in zip(rows, rows, strict=True):
                        a, b = sorted(pair, key=lambda x: x["build"])
                        tag = (name, b["name"], b["order"])
                        if name.startswith(("previous-", "fresh-")):
                            self.assertEqual((b["accepted"], b["nodes"]), ("1", "1"), tag)
                            self.assertNotIn(tag, seen)
                            seen.add(tag)
                            if a["iterations"] != b["iterations"]:
                                self.assertEqual((b["name"], b["order"], b["iterations"]),
                                                 ("gmu-35-50", "3115630", "4495"))
                                recovered.add((name, a["status"], a["iterations"]))
                                continue
                        if name == "compact" and a["status"] == "TimeLimit":
                            self.assertEqual(b["status"], a["status"], tag)
                            continue
                        for key in ("status", "objective", "bound", "residual", "nodes", "iterations"):
                            self.assertEqual(a[key], b[key], (tag, key))
        self.assertEqual(len(seen), 521)
        self.assertEqual(recovered, changes)

    def test_fleet_busy(self):
        self.check_saved_suite("fleet-busy", 98, (8416, 8556, 7261, 7401))
        self.check_sample_layouts("fleet-busy", 96, 89)

    def test_fleet_pools(self):
        self.check_saved_suite("fleet-pools", 79, (6304, 6438, 5000, 5134))
        self.check_sample_layouts("fleet-pools", 90, 83)

    def test_fleet_inventory(self):
        self.check_saved_suite("fleet-inventory", 64, (4531, 4659, 3003, 3131))
        self.check_sample_layouts("fleet-inventory", 84, 77)

    def test_fleet_tariffs(self):
        self.check_saved_suite("fleet-tariffs", 44, (2759, 2869, 2737, 2847))
        self.check_sample_layouts("fleet-tariffs", 66, 59)

    def test_decimal_balances(self):
        self.check_saved_suite("decimal-balances", 41, (4394, 4578, 4391, 4575))
        self.check_sample_layouts(
            "decimal-balances", 140, 133,
            recovered={("neos-3627168-kasai", "combined", "472176381")},
        )

    def test_lot_network(self):
        self.check_saved_suite("lot-network", 44, (3234, 3336, 2546, 2648))
        self.check_sample_layouts(
            "lot-network", 62, 55, faster=("dell",),
            timeouts={("neos-3627168-kasai", "combined", "472176381")},
        )

    def test_price_shifts(self):
        self.check_saved_suite("price-shifts", 52, (4260, 4457, 4161, 4346))
        self.check_sample_layouts("price-shifts", 113, 106, new_forms=("combined",))

    def test_combined_forms(self):
        self.check_saved_suite("combined", 44, (2797, 2910, 2784, 2897))
        self.check_sample_layouts("combined", 77, 70, new_forms=("combined",))

    def test_independent_budgets_and_private_slacks(self):
        self.check_saved_suite("directions", 111, (4960, 5322, 4513, 4846))
        self.check_sample_layouts("directions", 50, 43)

    def test_proportional_copies(self):
        self.check_saved_suite("conversions", 55, (2896, 3001, 1155, 1209))
        self.check_sample_layouts("conversions", 50, 43, new_forms=("units", "mixed-units"))
        self.check_saved_suite("bills", 6, (1568, 1568, 1514, 1514))

    def test_production_plans(self):
        import csv
        from collections import Counter
        from saved_milp import TABLES

        self.check_saved_suite("production", 83, (2931, 2985, 1367, 1421))
        self.check_sample_layouts("production", 30, 23)
        directory = TABLES / "production"
        counts = Counter()
        new = set()
        with (directory / "runs.tsv").open() as manifest:
            for run in csv.DictReader(manifest, delimiter="\t"):
                name = run["table"]
                if run["tool"] != "jkopt" or name.startswith("sample"):
                    continue
                with (directory / (name + ".tsv")).open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for pair in zip(rows, rows, strict=True):
                        a, b = sorted(pair, key=lambda x: x["build"])
                        tag = (name, b["name"], b["order"])
                        self.assertGreaterEqual(b["audited"], a["audited"], tag)
                        if name.startswith("profiles-"):
                            self.assertEqual((b["accepted"], b["nodes"], b["iterations"]),
                                             ("1", "0", "0"), tag)
                            counts["profiles"] += 1
                        elif name.startswith(("totals-", "early-")):
                            counts["priced"] += 1
                            if b["audited"] == "0":
                                self.assertEqual(tag, ("totals-mixed", "gmu-35-50", "3115630"))
                                self.assertEqual(b["status"], "NodeLimit")
                                counts["missed"] += 1
                            else:
                                self.assertEqual((b["accepted"], b["nodes"]), ("1", "1"), tag)
                        elif name == "compact" and a["audited"] != b["audited"]:
                            self.assertEqual((a["status"], b["status"], b["nodes"]),
                                             ("TimeLimit", "Optimal", "1"), tag)
                            new.add((b["round"], b["name"]))
        self.assertEqual(counts, {"profiles": 1344, "priced": 544, "missed": 1})
        self.assertEqual(new, {(str(i), name) for i in range(1, 4)
                               for name in ("gmu-35-40", "gmu-35-50")})

    def test_large_shift_units(self):
        import csv
        from saved_milp import TABLES

        self.check_saved_suite("large-loads", 36, (2688, 2742, 2687, 2741))
        self.check_sample_layouts(
            "large-loads", 30, 23,
            pivots={("aa26f004", "timtab1"): [5_400_359, 5_295_940, 0, 30]},
        )
        directory = TABLES / "large-loads"
        self.check_compact_changes(directory, {1: 8, 0: 9, -1: 10})
        count = nodes = pivots = 0
        failures = []
        with (directory / "runs.tsv").open() as manifest:
            for run in csv.DictReader(manifest, delimiter="\t"):
                if not run["table"].startswith("jobs-"):
                    continue
                with (directory / (run["table"] + ".tsv")).open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for pair in zip(rows, rows, strict=True):
                        a, b = sorted(pair, key=lambda row: row["build"])
                        if a["status"] != "Optimal":
                            failures.append((a["name"], a["status"]))
                        self.assertEqual((b["accepted"], b["nodes"], b["iterations"]),
                                         ("1", "0", "0"), b["name"])
                        count += 1
                        nodes += int(a["nodes"])
                        pivots += int(a["iterations"])
        self.assertEqual((count, nodes, pivots), (1656, 273, 57943))
        self.assertEqual(failures, [("shift_windows-spanning-6518802", "NumericalError")])

    def check_compact_changes(self, directory, expected):
        import csv
        from collections import Counter

        changes = Counter()
        for name in ("compact", "short", "closed"):
            with (directory / (name + ".tsv")).open() as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                for pair in zip(rows, rows, strict=True):
                    a, b = sorted(pair, key=lambda row: row["build"])
                    tag = (name, b["round"], b["name"], b["order"])
                    self.assertEqual(a["status"], b["status"], tag)
                    if b["status"] == "TimeLimit":
                        self.assertEqual((name, b["sense"]), ("compact", "min"), tag)
                        diff = float(b["bound"]) - float(a["bound"])
                        changes[(diff > 1e-8) - (diff < -1e-8)] += 1
                        if a["objective"] != b["objective"]:
                            self.assertLess(float(b["objective"]), float(a["objective"]), tag)
                            changes["cost"] += 1
                    else:
                        for k in ("objective", "residual", "bound", "nodes"):
                            self.assertEqual(a[k], b[k], (tag, k))
                        self.assertLessEqual(int(b["iterations"]), int(a["iterations"]), tag)
        self.assertEqual(changes, expected)

    def test_saved_buffers(self):
        import csv
        from saved_milp import TABLES

        self.check_saved_suite("buffers", 50, (2182, 2298, 2182, 2298))
        self.check_sample_layouts("buffers", 60, 44)

        for stage, expected in (("first", (15, 10, 20)), ("final", (14, 1, 12))):
            stronger = weaker = tied = 0
            for panel in ("compact", "short", "closed"):
                name = f"{stage}-{panel}"
                with (TABLES / "buffers" / f"{name}.tsv").open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for left, right in zip(rows, rows, strict=True):
                        a, b = sorted((left, right), key=lambda r: r["build"])
                        tag = (name, b["round"], b["name"], b["order"])
                        for key in ("status", "objective", "residual"):
                            self.assertEqual(a[key], b[key], (tag, key))
                        if b["status"] == "TimeLimit":
                            self.assertEqual((panel, b["sense"]), ("compact", "min"), tag)
                            change = float(b["bound"]) - float(a["bound"])
                            stronger += change > 1e-8
                            weaker += change < -1e-8
                            tied += abs(change) <= 1e-8
                        else:
                            for key in ("bound", "nodes", "iterations"):
                                self.assertEqual(a[key], b[key], (tag, key))
            self.assertEqual((stronger, weaker, tied), expected)

    def test_saved_penalties(self):
        self.check_saved_suite("penalties", 166, (18782, 18953, 6546, 6717))
        self.check_sample_layouts(
            "penalties", 95, 86,
            recovered={("timtab1", "signed", "90375012")},
            recovery_work=("8334", "168142"),
        )

    def check_sample_layouts(
        self, suite, repeats, distinct, faster=(), improved=None, recovered=(), new_forms=(),
        pivots=None, nonincreasing=(), recovery_work=("0", "0"), timeouts=(),
    ):
        import csv
        from collections import Counter
        from saved_milp import TABLES

        trials = supplied = 0
        reductions = Counter()
        changes = {}
        missing = set(recovered)
        late = set(timeouts)
        forms = set()
        with (TABLES / suite / "runs.tsv").open() as manifest:
            for run in csv.DictReader(manifest, delimiter="\t"):
                if (run["tool"] != "jkopt" or "--panel sample" not in run["options"]
                        or "--only" in run["options"].split()):
                    continue
                with (TABLES / suite / (run["table"] + ".tsv")).open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    for left, right in zip(rows, rows, strict=True):
                        a, b = sorted((left, right), key=lambda r: r["build"])
                        tag = (run["table"], b["name"], b["order"])
                        layout = (b["name"], b["form"], b["order"])
                        if layout in late:
                            late.remove(layout)
                            for result in (a, b):
                                self.assertEqual(result["status"], "TimeLimit", tag)
                                self.assertEqual((result["accepted"], result["audited"]), ("0", "0"), tag)
                            forms.add((b["form"], b["order"]))
                            trials += 1
                            continue
                        if b["form"] in new_forms:
                            # Independent solution checks cover both coordinate systems.
                            # Moving a clock can change the entire relaxation sequence.
                            if b["status"] == "Optimal":
                                self.assertLessEqual(float(b["residual"]), 1e-8, tag)
                        elif layout in missing:
                            missing.remove(layout)
                            self.assertEqual(
                                (a["status"], b["status"]), ("TimeLimit", "Optimal"), tag
                            )
                            self.assertEqual((b["nodes"], b["iterations"]), recovery_work, tag)
                        elif b["name"] in faster:
                            self.assertEqual(a["audited"], "1", tag)
                            for key in ("nodes", "iterations"):
                                self.assertLess(int(b[key]), int(a[key]), (tag, key))
                        elif b["name"] in nonincreasing:
                            for key in ("status", "objective", "bound", "residual"):
                                self.assertEqual(a[key], b[key], (tag, key))
                            for key in ("nodes", "iterations"):
                                self.assertLessEqual(int(b[key]), int(a[key]), (tag, key))
                        else:
                            for key in ("status", "objective", "bound", "nodes"):
                                self.assertEqual(a[key], b[key], (tag, key))
                            key = (run["candidate"], b["name"])
                            if pivots and key in pivots:
                                counts = changes.setdefault(key, [0, 0, 0, 0])
                                before, after = int(a["iterations"]), int(b["iterations"])
                                counts[0] += before
                                counts[1] += after
                                counts[2] += after > before
                                counts[3] += after < before
                            else:
                                self.assertEqual(a["iterations"], b["iterations"], tag)
                            if a["residual"] != b["residual"]:
                                self.assertLess(float(b["residual"]), float(a["residual"]), tag)
                                reductions[b["name"]] += 1
                        self.assertEqual(b["audited"], "1", tag)
                        self.assertEqual(b["accepted"] == "0", b["name"] == "ic97_potential", tag)
                        forms.add((b["form"], b["order"]))
                        trials += 1
                        supplied += int(b["accepted"])
        self.assertFalse(late)
        missed = sum(name != "ic97_potential" for name, _, _ in timeouts)
        self.assertEqual((trials, supplied), (repeats * 24, repeats * 23 - missed))
        self.assertEqual(len(forms), distinct)
        self.assertEqual(reductions, improved or {})
        self.assertEqual(changes, pivots or {})
        self.assertFalse(missing)

    def test_summary_exactly_matches_the_run_list(self):
        heading = "table\tcandidate_supplied\tcandidate_audited\tbaseline_supplied\tbaseline_audited\n"
        row = "panel\t1\t2\t0\t1\n"
        run = "panel\tjkopt\told\tnew\n"

        with TemporaryDirectory() as root, patch("saved_milp.TABLES", Path(root)):
            directory = Path(root) / "study"
            directory.mkdir()
            entries = directory / "passes.tsv"
            manifest = directory / "runs.tsv"

            def replay(data, runs):
                entries.write_text(heading + data)
                manifest.write_text("table\ttool\tbaseline\tcandidate\n" + runs)
                return list(saved_runs(self, "study", "jkopt", 1, (1, 2, 0, 1)))

            self.assertEqual(replay(row, run)[0][1], (1, 2, 0, 1))
            for data, runs in (
                (row, ""),
                (row, run * 2),
                (row * 2, run),
                (row, run.replace("old", "-")),
                (row.replace("panel", "wrong"), run),
                (row.replace("2", "1"), run),
                (row.replace("\t0", ""), run),
            ):
                with self.subTest(data=data, runs=runs), self.assertRaises(AssertionError):
                    replay(data, runs)

    def check_saved_suite(self, suite, size, totals):
        for run, counts in saved_runs(self, suite, "jkopt", size, totals):
            check_saved(self, f"{suite}/{run['table']}", run["options"], counts)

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
