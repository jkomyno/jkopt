"""Regression checks for the resource and solve-time comparisons."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pareto_report as report


class ComparisonTest(unittest.TestCase):
    def test_strict_improvement_and_tradeoffs(self):
        self.assertTrue(report.dominates((1, 2, 3), (2, 2, 3)))
        self.assertFalse(report.dominates((1, 2, 3), (1, 2, 3)))
        self.assertFalse(report.dominates((1, 2, 3), (2, 2, 1)))

    def test_require_every_trial_and_use_coordinate_medians(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(report, "RESULTS", Path(tmp)),
        ):
            path = Path(tmp) / "trial.tsv"
            rows = ["trial\tname\tsolver\taccepted\tsolve_s\twall_s\tpeak_mib"]
            for i, metrics in enumerate([(9, 10, 2), (1, 11, 1), (2, 3, 10)], 1):
                solve, wall, peak = metrics
                rows.extend(
                    [
                        f"{i}\ta\tlocal\t1\t{solve}\t{wall}\t{peak}",
                        f"{i}\ta\tpeer\t1\t3\t10\t2",
                        f"{i}\tb\tlocal\t{int(i != 1)}\t1\t2\t3",
                        f"{i}\tb\tpeer\t1\t2\t3\t4",
                    ]
                )
            path.write_text("\n".join(rows))
            self.assertEqual(
                list(report.compare("trial", "local", 3, resources=True)),
                [("trial", "peer", 2, 1, 2, 1, 1, 0, 0)],
            )
            path.write_text("\n".join(rows).replace("peer\t1\t3", "peer\t1\t1"))
            self.assertEqual(
                list(report.compare("trial", "local", 3, losses=True)),
                [
                    ("trial", "peer", "", "a", "slower", 2.0, 1.0),
                    ("trial", "peer", "", "b", "unverified", "", 2.0),
                ],
            )
            path.write_text("\n".join(rows[:-1]))
            with self.assertRaisesRegex(ValueError, "incomplete trials"):
                list(report.compare("trial", "local", 3))
            path.write_text("\n".join([*rows, rows[-1]]))
            with self.assertRaisesRegex(ValueError, "duplicate trial"):
                list(report.compare("trial", "local", 3))


if __name__ == "__main__":
    unittest.main()
