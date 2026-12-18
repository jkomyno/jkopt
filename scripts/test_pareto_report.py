"""Regression checks for the resource and solve-time comparisons."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pareto_report as report


class ComparisonTest(unittest.TestCase):
    def test_license_exclusion_is_unresolved_even_if_local_passes(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(report, "RESULTS", Path(tmp)):
            (Path(tmp) / "trial.tsv").write_text(
                "name\tsolver\tstatus\tverified\tseconds\n"
                "a\tlocal\tOptimal\tTrue\t1\na\tpeer\tLicenseLimit\tFalse\t0\n"
                "b\tlocal\tTimeLimit\tFalse\t2\nb\tpeer\tLicenseError\tFalse\t0\n"
            )
            gaps = list(report.compare("trial", "local", 1, strict=True))
            self.assertEqual(
                [row[4] for row in gaps], ["license_exclusion", "unverified_and_license_exclusion"]
            )
            self.assertEqual(list(report.compare("trial", "local", 1))[0][-1], 2)

    def test_quality_keeps_each_residual_and_excludes_failed_trials(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(report, "RESULTS", Path(tmp)):
            path = Path(tmp) / "trial.tsv"
            rows = ["name\tsolver\tverified\tseconds\tprimal\tdual\tgap\tcone"]
            for name, cone in (("fast", "0"), ("tradeoff", "1e-8")):
                rows.append(f"{name}\tlocal\tTrue\t1\t0\t0\t0\t{cone}")
                rows.append(f"{name}\tpeer\tTrue\t2\t1e-7\t0\t0\t0")
            rows.append("failed\tlocal\tFalse\tinf\tnan\tnan\tnan\tnan")
            rows.append("failed\tpeer\tTrue\t2\t0\t0\t0\t0")
            path.write_text("\n".join(rows))
            self.assertEqual(list(report.compare("trial", "local", 1))[0][6:9], (2, 0, 0))
            self.assertEqual(
                list(report.compare("trial", "local", 1, quality=True)),
                [("trial", "peer", 3, 2, 3, 2, 1, 0, 1, 0)],
            )
            path.write_text(path.read_text().replace("1e-8", "nan"))
            with self.assertRaisesRegex(ValueError, "invalid measurement"):
                list(report.compare("trial", "local", 1, quality=True))

    def test_strict_improvement_and_tradeoffs(self):
        self.assertTrue(report.dominates((1, 2, 3), (2, 2, 3)))
        self.assertFalse(report.dominates((1, 2, 3), (1, 2, 3)))
        self.assertFalse(report.dominates((1, 2, 3), (2, 2, 1)))

    def test_strict_gate_catches_ties_tradeoffs_and_missing_checks(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(report, "RESULTS", Path(tmp)),
        ):
            path = Path(tmp) / "trial.tsv"
            path.write_text(
                "name\tsolver\taccepted\tsolve_s\twall_s\tpeak_mib\n"
                "a\tlocal\t1\t1\t2\t4\na\tpeer\t1\t2\t3\t3\n"
                "b\tlocal\t0\t1\t2\t3\nb\tpeer\t0\t1\t2\t3\n"
                "c\tlocal\t1\t1\t2\t3\nc\tpeer\t1\t1\t2\t3\n"
                "d\tlocal\t1\t1\t2\t3\nd\tpeer\t0\t1\t2\t3\n"
                "e\tlocal\t1\t1\t2\t3\n"
                "f\tlocal\t1\t1\t2\t3\nf\tpeer\t1\t2\t2\t3\n"
            )
            gaps = report.compare("trial", "local", 1, resources=True, strict=True)
            self.assertEqual(
                [(row[3], row[4]) for row in gaps],
                [
                    ("a", "tradeoff"),
                    ("b", "both_unverified"),
                    ("c", "tied"),
                    ("e", "unpaired"),
                ],
            )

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
                [("trial", "peer", 2, 1, 2, 1, 1, 0, 0, 0)],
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
