"""Regression checks for the resource and solve-time comparisons."""

import csv
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path
from unittest.mock import patch

import pareto_report as report


def records(path):
    with path.open() as source:
        lines = (line for line in source if not line.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t"))


class ComparisonTest(unittest.TestCase):
    def test_audit_covers_every_expected_model_peer_and_round(self):
        # A summary computed only from observed trials cannot detect the
        # disappearance of a whole model or solver from the raw archive.
        lp = ("auto", "highs", "highs-ipm")
        qp = ("jkopt", "piqp", "clarabel", "osqp", "gurobi")
        cone = ("jkopt", "clarabel", "scs", "ecos")
        mip = ("jkopt", "HiGHS-1.16.1", "SCIP-10.0", "Gurobi-14.0.0")
        for suite, models, solvers, rounds in [
            ("netlib-highs-full", "netlib", lp, 3),
            ("generated-highs-full", 244, lp, 4),
            ("generated-fresh-audit", 120, (*lp, "gurobi"), 4),
            ("generated-audit-retest", 4, lp, 8),
            ("netlib-audit-retest", 8, lp, 5),
            ("maros-equality-focus", 12, (*qp, "baseline"), 5),
            ("maros-price-focus", 15, (*qp, "baseline"), 5),
            ("maros-price-full", "maros", ("jkopt", "piqp", "baseline"), 5),
            ("maros-endpoint-focus", 14, (*qp, "baseline"), 5),
            ("maros-endpoint-full", "maros", ("jkopt", "piqp"), 5),
            ("maros-curvature-focus", 13, (*qp, "baseline"), 5),
            ("maros-curvature-full", "maros", ("jkopt", "piqp", "gurobi"), 5),
            ("maros-centering-focus", 20, ("jkopt", "piqp", "gurobi", "baseline"), 5),
            ("maros-centering-full", "maros", ("jkopt", "piqp", "gurobi", "baseline"), 5),
            ("maros-coupling-focus", 11, ("jkopt", "piqp", "gurobi", "baseline"), 7),
            ("maros-storage-full", "maros", ("jkopt", "piqp", "gurobi", "baseline"), 5),
            ("maros-storage-focus", 12, (*qp, "proxqp", "baseline"), 5),
            ("maros-storage-retest", 15, ("jkopt", "piqp", "gurobi", "baseline"), 9),
            ("maros-reservation", 15, ("jkopt", "piqp", "gurobi", "baseline"), 9),
            ("maros-accuracy-repeat", 8, ("jkopt", "piqp", "gurobi", "baseline"), 7),
            ("maros-accuracy", "maros", ("jkopt", "piqp", "gurobi", "baseline"), 3),
            ("maros-accuracy-focus", 24, ("jkopt", "piqp", "gurobi", "baseline"), 9),
            ("netlib-repeat", "netlib", ("auto", "before"), 3),
            ("netlib-steps", "netlib", ("auto", "before"), 3),
            ("maros-margins-repeat", 6, ("jkopt", "piqp", "gurobi", "baseline"), 3),
            ("maros-margins-focus", 18, ("jkopt", "piqp", "gurobi", "baseline"), 9),
            ("maros-margins", "maros", ("jkopt", "piqp", "gurobi", "baseline"), 3),
            ("maros-refinement-focus", 18, ("jkopt", "piqp", "gurobi", "baseline"), 9),
            ("netlib-trials", "netlib", (*lp, "gurobi", "before"), 3),
            ("netlib-green", 1, ("auto", "before"), 7),
            ("maros-refinement", "maros", ("jkopt", "piqp", "gurobi", "baseline"), 3),
            ("maros-sparse-focus", 21, (*qp, "proxqp", "baseline"), 5),
            ("maros-sparse-full", "maros", (*qp, "proxqp", "baseline"), 5),
            ("netlib-adaptive-full", "netlib", (*lp, "gurobi"), 5),
            ("maros-flow-focus", 8, (*qp, "proxqp", "baseline"), 5),
            ("maros-flow-full", "maros", ("jkopt", "piqp"), 5),
            ("maros-adaptive-focus", 25, (*qp, "baseline"), 5),
            ("maros-adaptive-full", "maros", (*qp, "baseline"), 5),
            ("maros-structured-focus", 14, (*qp, "baseline"), 5),
            ("maros-structured-retest", 8, (*qp, "baseline"), 11),
            ("maros-structured-full", "maros", (*qp, "baseline"), 2),
            ("maros-projection-focus", 5, (*qp, "baseline"), 7),
            ("maros-projection-repeat", 5, (*qp, "baseline"), 7),
            ("maros-projection-full", "maros", (*qp, "baseline"), 2),
            ("maros-full", "maros", qp, 2),
            ("maros-audit-retest", 5, qp, 5),
            ("maros-audit-timeouts", 11, qp, 2),
            ("cblib-full", "cblib", cone, 2),
            ("cblib-audit-retest", 5, cone, 5),
            ("cblib-audit-timeouts", 8, cone, 2),
            ("miplib-holdout", "holdout", mip, 1),
            ("miplib-full", "miplib", mip, 1),
            ("miplib-audit-reference", 1, mip, 1),
            ("miplib-audit-retest", 5, mip, 5),
        ]:
            with self.subTest(suite=suite):
                rows = records(report.RESULTS / f"{suite}.tsv")
                cases = {(row.get("manifest"), row["name"]) for row in rows}
                if isinstance(models, str):
                    manifest = records(report.RESULTS.parents[1] / f"{models}.tsv")
                    self.assertEqual(cases, {(None, row["name"]) for row in manifest})
                else:
                    self.assertEqual(len(cases), models)
                limits = ("limit_s", "wall_limit_s") if solvers == mip else ("limit", "tolerance")
                settings = {tuple(float(row[field]) for field in limits) for row in rows}
                self.assertEqual(len(settings), 1)
                observed = Counter(
                    ((row.get("manifest"), row["name"]), row["solver"], int(row.get("round", row.get("trial", 1))))
                    for row in rows
                )
                self.assertEqual(observed, Counter(product(cases, solvers, range(1, rounds + 1))))

    def test_timing_ranges_require_separation_and_complete_verification(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(report, "RESULTS", Path(tmp)):
            rows = ["round\tname\tsolver\tverified\tseconds"]
            for name, local, peer in [
                ("faster", [1, 2], [3, 4]),
                ("slower", [5, 6], [3, 4]),
                ("touch", [2, 3], [3, 4]),
                ("overlap", [2, 5], [3, 4]),
                ("failed", [1, None], [3, 4]),
            ]:
                for solver, samples in [("local", local), ("peer", peer)]:
                    for trial, seconds in enumerate(samples, 1):
                        rows.append(f"{trial}\t{name}\t{solver}\t{seconds is not None}\t{seconds}")
            (Path(tmp) / "trial.tsv").write_text("\n".join(rows))
            self.assertEqual(
                list(report.compare("trial", "local", 2, ranges=True)),
                [("trial", "peer", 5, 4, 5, 4, 1, 1, 2, 0)],
            )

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
