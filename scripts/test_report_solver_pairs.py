import unittest
from collections import Counter
from unittest.mock import patch

from report_solver_pairs import BENCH, ROUNDS, main, mip, pairs, panels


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

    def test_historical_counts_exclude_extra_schedule_permutations(self):
        counts = Counter()
        for _, trials in panels(BENCH / "results/climb"):
            counts.update(trials.values())
        self.assertEqual(counts, {(True, True): 410, (False, True): 40, (False, False): 350})


if __name__ == "__main__":
    unittest.main()
