"""Controls for the separately scored MILP trials."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from check_milp_forms import FIELDS, trials
from report_milp_forms import summary, validate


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

    def test_missing_duplicate_and_swapped_trials(self):
        for bad in (
            self.rows[:-1],
            [self.rows[0], *self.rows],
            self.rows + self.rows[-1:],
            self.rows[::-1],
        ):
            with self.assertRaises(ValueError):
                validate(bad, self.grid)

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


if __name__ == "__main__":
    unittest.main()
