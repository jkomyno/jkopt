import unittest
from collections import Counter
from unittest.mock import patch

from report_miplib_progress import PANEL_ORDERS, manifest, median_report
from report_solver_pairs import (
    BENCH, ROUNDS, equal_nodes, fixed_nodes, main, mip, node_counts, pairs, panels,
)

REPLAYS = (
    "repair/first",
    "repair/second",
    "repair/third",
    "repair/fourth",
    "repair/fifth",
    "repair/sixth",
    "repair",
)


class Coverage(unittest.TestCase):
    def setUp(self):
        self.workers = ("before", "after")
        self.rows = [
            {"round": str(i), "name": "a", "solver": w, "verified": "False"}
            for i in range(1, ROUNDS + 1)
            for w in self.workers
        ]

    def compare(self, rows):
        return pairs(rows, {"a"}, self.workers, "solver", "verified")

    def test_loss_survives_an_offsetting_gain(self):
        self.rows[0]["verified"] = self.rows[3]["verified"] = "True"
        result = self.compare(reversed(self.rows))
        self.assertEqual(len(result), ROUNDS)
        self.assertEqual(result["a", 1], (True, False))
        self.assertEqual(result["a", 2], (False, True))
        self.assertEqual(result["a", 3], (False, False))
        with patch("report_solver_pairs.panels", return_value=[("test", result)]), patch("builtins.print"):
            self.assertEqual(main(["."]), 0)
            self.assertEqual(main([".", "--fail-on-loss"]), 1)

    def test_require_complete_unambiguous_pairs(self):
        for rows in (
            self.rows[1:],
            self.rows + self.rows[:1],
            self.rows + [dict(self.rows[0], name="b")],
            [dict(self.rows[0], verified="")] + self.rows[1:],
        ):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.compare(rows)

    def test_reject_stale_acceptance_flags(self):
        folder = BENCH / "results/climb"
        read = mip.read
        for table, field in (
            ("cone-final.tsv", "status"),
            ("cone-final.tsv", "seconds"),
            ("cone-final.tsv", "bound_error"),
            ("cone-final.tsv", "dual"),
            ("misocp-final.tsv", "reference_error"),
            ("misocp-final.tsv", "integrality"),
            ("misocp-final.tsv", "seconds"),
        ):
            rows = read(folder / table)
            passed = next(
                r for r in rows
                if r.get("verified", r.get("accepted")) == "True"
                and r.get("column_order", "original") == "original"
            )
            passed[field] = "2"
            with (
                self.subTest(table=table, field=field),
                patch.object(mip, "read", side_effect=lambda p: rows if p.name == table else read(p)),
                self.assertRaisesRegex(ValueError, "inconsistent"),
            ):
                list(panels(folder))

    def test_compare_capped_work_and_early_proofs_separately(self):
        base = BENCH / "results"
        source = mip.read(base / "climb/mip-cumulative.tsv")
        for folder, expected, equal in (("repair/first", 4, 35), ("repair/second", 0, 34)):
            rows = mip.read(base / folder / "mip-nodes.tsv")
            with self.subTest(folder=folder):
                results = fixed_nodes(rows, source)
                self.assertEqual(len(results), 180)
                self.assertEqual(node_counts(results, "bound")["loss"], expected)
                self.assertEqual(len(equal_nodes(results)), equal * ROUNDS)
        self.assertEqual(node_counts(results, "objective"), {"win": 50, "tie": 130})
        self.assertEqual(node_counts(results, "gap"), {"win": 75, "tie": 105})

    def test_missing_point_is_visible_even_when_the_bound_is_usable(self):
        base = BENCH / "results/climb"
        rows = fixed_nodes(mip.read(base / "mip-nodes.tsv"), mip.read(base / "mip-cumulative.tsv"))
        self.assertEqual(node_counts(rows, "bound").total(), 180)
        self.assertEqual(node_counts(rows, "objective")["new"], 1)
        self.assertEqual(node_counts(rows, "gap")["new"], 1)

    def test_reject_incomplete_or_corrupted_node_checks(self):
        base = BENCH / "results"
        source = mip.read(base / "climb/mip-cumulative.tsv")
        rows = mip.read(base / "repair/second/mip-nodes.tsv")
        for change in ({"node_limit": "1"}, {"nodes": "1"}, {"status": "TimeLimit"},
                       {"limit_s": "4"}, {"gap": ".5"}, {"sense": "max"},
                       {"position": "2"}, {"solve_s": "4"}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                fixed_nodes([dict(rows[0], **change), *rows[1:]], source)
        with self.assertRaises(ValueError):
            fixed_nodes(rows[:-1], source)

    def test_node_loss_can_fail_a_recount_even_when_no_strict_pass_was_lost(self):
        base = BENCH / "results"
        source = str(base / "climb/mip-cumulative.tsv")
        for folder in REPLAYS:
            expected = 1 if folder == "repair/first" else 0
            with self.subTest(folder=folder), patch("builtins.print"):
                self.assertEqual(main([str(base / folder), "--node-source", source,
                                       "--fail-on-loss"]), expected)

    def test_strict_passes_survive_each_saved_replay(self):
        previous = set()
        for folder in ("climb", *REPLAYS):
            with self.subTest(folder=folder):
                outcomes = {
                    (family, name, trial): pair
                    for family, rows in panels(BENCH / "results" / folder)
                    for (name, trial), pair in rows.items()
                }
                before = {key for key, (passed, _) in outcomes.items() if passed}
                after = {key for key, (_, passed) in outcomes.items() if passed}
                self.assertEqual((previous | before) - after, set())
                previous = after

    def test_replay_repairs_earlier_cost_and_bound_losses(self):
        def changes(panel, filename, folder):
            rows = mip.read(BENCH / "results" / folder / filename)
            return {
                (r["order"], r["name"], r["metric"]): r["change"]
                for r in median_report(rows, manifest(panel), PANEL_ORDERS[panel], ROUNDS)
            }

        for panel, filename, recovered in (
            ("compact", "mip-cumulative.tsv", {"win": 17}),
            ("orion", "orion-local.tsv", {"win": 4, "tie": 1}),
        ):
            with self.subTest(panel=panel):
                previous_losses = {
                    key
                    for folder in ("climb", *REPLAYS[:-1])
                    for key, result in changes(panel, filename, folder).items()
                    if key[2] != "gap" and result == "loss"
                }
                current = changes(panel, filename, REPLAYS[-1])
                self.assertNotIn("loss", current.values())
                self.assertEqual(Counter(current[k] for k in previous_losses), recovered)
                # Rejected estimates stay visible even when all comparable medians hold.
                missing = {k for k, result in current.items() if result == "baseline-only"}
                expected = {
                    ("original", "neos-3754480-nidda", metric)
                    for metric in ("objective", "bound", "gap")
                }
                self.assertEqual(missing, expected if panel == "compact" else set())

    def test_split_prices_at_every_recorded_timeout(self):
        folder = BENCH / "results/repair/qp"
        records = mip.read(folder / "price-stop-points.tsv")
        limits = {(r["name"], r["cap"], r["build"]): r for r in records}
        self.assertEqual(len(limits), len(records))

        # Both builds in the earlier timing study gave the same residuals
        # at each limit. Use the second build for that comparison.
        stops = set()
        measures = ("kkt_primal", "kkt_dual", "kkt_gap")
        for table in ("split-full.tsv", "price-full.tsv"):
            timed = [r for r in mip.read(folder / table) if r["status"] == "TimeLimit"]
            self.assertEqual(len(timed), 150)
            for row in timed:
                name, cap = row["name"], row["iterations"]
                stops.add((name, cap))
                build = "before" if table == "split-full.tsv" else row["build"]
                replay = limits[name, cap, build]
                for field in (*measures, "objective_error"):
                    self.assertEqual(float(replay[field]), float(row[field]), (name, cap, field))

        self.assertEqual(len(stops), 192)
        self.assertEqual(len(limits), 2 * len(stops))
        improvements = Counter()
        for name, cap in stops:
            with self.subTest(model=name, iterations=cap):
                before, after = (limits[name, cap, side] for side in self.workers)
                for row in (before, after):
                    self.assertEqual(row["status"], "IterationLimit")
                    self.assertEqual(row["iterations"], cap)
                for field in ("x_sha256", "objective", "kkt_primal"):
                    self.assertEqual(after[field], before[field])
                for field in ("kkt_dual", "kkt_gap"):
                    self.assertLessEqual(float(after[field]), float(before[field]))
                old, new = (max(float(row[k]) for k in measures) for row in (before, after))
                if new < old:
                    improvements[name] += 1
        self.assertEqual(improvements, {"qscsd8": 15, "qship12l": 8, "qship12s": 1})

    def test_historical_counts_exclude_extra_schedule_permutations(self):
        counts = Counter()
        for _, trials in panels(BENCH / "results/climb"):
            counts.update(trials.values())
        self.assertEqual(counts, {(True, True): 410, (False, True): 40, (False, False): 350})


if __name__ == "__main__":
    unittest.main()
