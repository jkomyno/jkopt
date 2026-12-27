import unittest
from collections import Counter
from unittest.mock import patch

from report_solver_pairs import BENCH, ROUNDS, main, pairs, panels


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

    def test_historical_counts_exclude_extra_schedule_permutations(self):
        counts = Counter()
        for _, trials in panels(BENCH / "results/climb"):
            counts.update(trials.values())
        self.assertEqual(counts, {(True, True): 410, (False, True): 40, (False, False): 350})


if __name__ == "__main__":
    unittest.main()
