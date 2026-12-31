"""Check the independent Netlib scorer against an LP with a known optimum."""

import csv
import gzip
import hashlib
import io
import math
import tempfile
import unittest
from fractions import Fraction
from importlib.util import find_spec
from pathlib import Path
from random import Random
from types import SimpleNamespace
from unittest.mock import patch

import check_netlib_regressions as regression
from compare_netlib import (
    highs_speedups,
    jointly_accurate,
    load,
    measure,
    permuted_manifest,
    rational_primal,
    residual_medians,
    run_jkopt,
    score,
    solve_gurobi,
    solve_highs,
)
from generated_lps import chains, generate
from verify_rays import margin


class RayTest(unittest.TestCase):
    def test_unbounded_columns_need_an_implied_bound(self):
        # x <= 1, x >= 2. The second row alone separates after x <= 1 is inferred.
        lp = SimpleNamespace(
            num_col_=1, num_row_=2,
            row_lower_=[-math.inf, 2.0], row_upper_=[1.0, math.inf],
            col_lower_=[0.0], col_upper_=[math.inf],
            a_matrix_=SimpleNamespace(start_=[0, 1, 2], index_=[0, 0], value_=[1.0, 1.0]),
        )
        self.assertEqual(margin(lp, [Fraction(-1), Fraction(1)]), (1, 0))
        self.assertEqual(margin(lp, [Fraction(0), Fraction(1)]), (1, 1))
        with self.assertRaises(ValueError):
            margin(lp, [Fraction(0), Fraction(0)])
        lp.row_lower_[1] = 1.0
        with self.assertRaises(ValueError):
            margin(lp, [Fraction(-1), Fraction(1)])


class ComparisonTest(unittest.TestCase):
    # min 3 - x with x <= 2 and x >= 0. The optimum is (x, y) = (2, -1).
    lp = SimpleNamespace(
        num_col_=1, num_row_=1, offset_=3.0, col_cost_=[-1.0],
        row_lower_=[-math.inf], row_upper_=[2.0], col_lower_=[0.0], col_upper_=[math.inf],
        a_matrix_=SimpleNamespace(start_=[0, 1], index_=[0], value_=[1.0]),
    )

    def test_permutation_batches_preserve_records_and_continue_the_previous_order(self):
        data = (
            b"NAME tiny\nROWS\n N cost\n L cap\n G floor\nCOLUMNS\n"
            b" x cost 5 cap 1\n x floor 1\n y cost 3\n z cap 1\nRHS\n b cap 1\nENDATA\n"
        )
        with tempfile.TemporaryDirectory() as tmp, patch("compare_netlib.ROOT", Path(tmp)):
            base = Path(tmp)
            (base / "benchmarks").mkdir()
            source = base / ".cache/benchmarks/netlib/tiny.mps.gz"
            source.parent.mkdir(parents=True)
            source.write_bytes(gzip.compress(data))
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            (base / "benchmarks/netlib.tsv").write_text(
                "name\ttier\trows\tcols\tnnz\tobjective\tsha256\n"
                f"tiny\t0\t2\t3\t3\t0\t{digest}\n"
            )
            with permuted_manifest(base, "tiny", 400, 4).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 4)
            rows = [b" L cap", b" G floor"]
            columns = [b" x cost 5 cap 1\n x floor 1", b" y cost 3", b" z cap 1"]
            for seed, case in enumerate(cases, 400):
                rng = Random(seed)
                rng.shuffle(rows)
                rng.shuffle(columns)
                self.assertEqual(case["name"], f"tiny-{seed}")
                content = (base / f"tiny-{seed}.mps").read_bytes()
                self.assertEqual(content.splitlines()[:3], data.splitlines()[:3])
                self.assertIn(b"\n".join(rows + [b"COLUMNS"] + columns), content)
                self.assertEqual(hashlib.sha256(content).hexdigest(), case["sha256"])
                self.assertEqual(sorted(content.splitlines()), sorted(data.splitlines()))
            source.write_bytes(gzip.compress(b"not the pinned model"))
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                permuted_manifest(base, "tiny", 400, 1)
    options = SimpleNamespace(tolerance=1e-4, time_limit=10.0)

    def check_point(self, x, y, seconds=1.0, status="Optimal"):
        return score(self.lp, {"objective": "1"}, (status, seconds, [x], [y]), self.options)

    def test_exact_row_misses_survive_cancellation_and_projection(self):
        lp = SimpleNamespace(
            row_lower_=[1e16], row_upper_=[1e16],
            col_lower_=[0., 0.], col_upper_=[1., 3.],
            a_matrix_=SimpleNamespace(start_=[0, 2], index_=[0, 1], value_=[1e16, 1.]),
        )
        self.assertEqual(rational_primal(lp, [1., 1.]), 1.)
        # A negative column exactly cancels the other term before clipping.
        lp.row_lower_ = lp.row_upper_ = [0.]
        lp.a_matrix_.value_ = [3., 1.]
        self.assertEqual(rational_primal(lp, [-1., 3.]), math.hypot(1., 3.))

    def test_frozen_builds_use_the_same_auto_arguments(self):
        opts = SimpleNamespace(
            frozen={"before": Path("old"), "auto": Path("new")}, tier=2,
            time_limit=0.25, tolerance=1e-8, generated_seed=1,
            directory=Path("cases"), only=None,
        )
        with patch("compare_netlib.subprocess.run") as run:
            run.return_value.stdout = "name\tstatus\na\tOptimal\n"
            for name in ("before", "auto"):
                self.assertEqual(run_jkopt(Path("points"), opts, name), {"a": "Optimal"})

        old, new = [call.args[0] for call in run.call_args_list]
        self.assertEqual((old[0], new[0]), ("old", "new"))
        self.assertEqual(old[1:], new[1:])
        self.assertEqual(old[old.index("--method") + 1], "auto")

    def test_focused_pairs_reverse_model_and_build_order(self):
        with (
            patch("sys.argv", ["compare", "old", "new", "--only", "maros", "ganges"]),
            patch("sys.stdout", new_callable=io.StringIO),
            patch.object(regression, "trial", return_value=[]) as trial,
        ):
            regression.main()
        forward = [(p, n) for n in ("maros", "ganges") for p in ("old", "new")]
        self.assertEqual(
            [(str(p), batch[0]["name"]) for (p, batch, _), _kw in trial.call_args_list],
            forward + forward[::-1],
        )

    def test_explicit_simplex_reaches_both_frozen_builds(self):
        argv = ["compare", "old", "new", "--only", "maros", "--method", "simplex"]
        with (
            patch("sys.argv", argv),
            patch("sys.stdout", new_callable=io.StringIO) as output,
            patch("check_netlib_regressions.subprocess.run") as run,
            patch("compare_netlib.load", return_value=(None, None)),
            patch("compare_netlib.read_point", return_value=()),
            patch("compare_netlib.score", return_value=self.check_point(2, -1)),
        ):
            run.return_value.stdout = "name\tstatus\titerations\nmaros\tOptimal\t12\n"
            regression.main()
        calls = [call.args[0] for call in run.call_args_list]
        self.assertEqual([cmd[0].name for cmd in calls], ["old", "new", "new", "old"])
        for cmd in calls:
            self.assertEqual(cmd[cmd.index("--method") + 1], "simplex")
        rows = csv.DictReader(output.getvalue().splitlines(), delimiter="\t")
        self.assertEqual([r["solver"] for r in rows], ["before", "simplex", "simplex", "before"])

    def test_per_model_counters_require_two_process_measurements(self):
        argv = ["compare", "old", "new", "--counters", "--only", "maros", "ganges"]
        with (
            patch("sys.argv", argv),
            patch("sys.platform", "darwin"),
            patch("sys.stdout", new_callable=io.StringIO) as output,
            patch("check_netlib_regressions.subprocess.run") as run,
            patch("compare_netlib.load", return_value=(None, None)),
            patch("compare_netlib.read_point", return_value=()),
            patch("compare_netlib.score", return_value=self.check_point(2, -1)),
        ):
            run.return_value.stdout = (
                "name\tstatus\titerations\nmaros\tOptimal\t12\nganges\tOptimal\t18\n"
            )
            run.return_value.stderr = "456 instructions retired\n123 cycles elapsed\n"
            regression.main()
            rows = list(csv.DictReader(output.getvalue().splitlines(), delimiter="\t"))
            self.assertEqual(len(rows), 8)
            self.assertEqual(len(run.call_args_list), len(rows))
            for record, call in zip(rows, run.call_args_list, strict=True):
                command = call.args[0]
                self.assertEqual(command[:2], ["/usr/bin/time", "-l"])
                self.assertEqual(command[-2:], ["--only", record["name"]])
                self.assertEqual((record["instructions"], record["cycles"]), ("456", "123"))
            run.return_value.stderr = "123 cycles elapsed\n"
            with self.assertRaisesRegex(ValueError, "counters"):
                regression.main()

    def test_regression_gate_rejects_lost_case_despite_offsetting_gain(self):
        good = self.check_point(2, -1)
        miss = good._replace(objective_error=1e-6)
        before = [("a", 1, good), ("b", 1, miss)]
        after = [("a", 1, good), ("b", 1, good)]
        with (
            patch("sys.argv", ["compare", "old", "new"]),
            patch("sys.stdout", new_callable=io.StringIO),
            patch.object(regression, "trial", side_effect=[
                before, after, [("a", 1, miss), ("b", 1, good)], before,
            ]),
            self.assertRaisesRegex(SystemExit, "Lost verified models.*'a'"),
        ):
            regression.main()

    def test_small_row_and_projection_survive_large_unrelated_bound(self):
        lp = SimpleNamespace(
            num_col_=2, num_row_=2, offset_=0.0, col_cost_=[0.0, 1.0],
            row_lower_=[1.0, -math.inf], row_upper_=[1.0, 1e12],
            col_lower_=[0.0, 0.0], col_upper_=[math.inf, math.inf],
            a_matrix_=SimpleNamespace(start_=[0, 2, 3], index_=[0, 1, 1],
                                      value_=[-1e9, 1.0, 1.0]),
        )
        for x in ([0.0, 0.0], [-1e-9, 0.0]):
            self.assertEqual(measure(lp, x, [0.0, 0.0])[0], 0.5)

    def test_quadratic_gap_counts_opposing_price_terms(self):
        lp = SimpleNamespace(
            num_col_=2, num_row_=1, offset_=0.0, col_cost_=[-1.0, 0.0],
            row_lower_=[-math.inf], row_upper_=[0.0],
            col_lower_=[0.0, 0.0], col_upper_=[math.inf, math.inf],
            a_matrix_=SimpleNamespace(start_=[0, 2], index_=[0, 1], value_=[1.0, -1.0]),
        )
        self.assertEqual(measure(lp, [0.25, 0.5], [-0.5], [0.0, 0.5])[2], 0.2)

    def test_recomputes_objective_with_offset_and_signed_duals(self):
        result = self.check_point(2, -1)
        self.assertEqual(result[2:], (0, 0, 0, 1, 0, True))

    def test_median_worst_residual_requires_every_round_to_pass(self):
        exact = self.check_point(2, -1)
        samples = {"verified": [exact, exact._replace(dual=2e-6), exact._replace(gap=1e-5)],
                   "late": [exact, self.check_point(2, -1, 11)]}
        self.assertEqual(residual_medians(samples), {"verified": 2e-6})

    def test_common_set_excludes_any_late_or_inaccurate_round(self):
        exact = self.check_point(2, -1)
        a = {k: [exact, exact] for k in ("valid", "late", "inaccurate")}
        b = dict(a, late=[self.check_point(2, -1, 11), exact],
                 inaccurate=[exact, exact._replace(objective_error=0.01)])
        self.assertEqual(jointly_accurate({"a": a, "b": b}, 1e-4), ["valid"])

    def test_speedup_uses_fastest_passing_median_and_excludes_unpaired_cases(self):
        def runs(*times):
            return [self.check_point(2, -1, t) for t in times]

        auto = {k: runs(0.05, 0.25, 0.1) for k in ("a", "b", "c", "d")}
        auto["d"][0] = auto["d"][0]._replace(objective_error=0.01)
        defaults = {k: runs(4, 3, 1) for k in auto}
        ipm = {k: runs(2, 2, 3) for k in auto}
        ipm["b"][0] = ipm["b"][0]._replace(objective_error=0.01)
        defaults["c"] = runs(1, 2, 11)
        ipm["c"] = runs(1, 2)
        samples = {"auto": auto, "highs-default": defaults, "highs-ipm": ipm, "simplex": auto}
        self.assertEqual(highs_speedups(samples, 1e-4), {"a": 20., "b": 30.})

    def test_mixed_scale_pairs_have_the_same_known_optimum(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=0, mixed_only=True).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 4)
            self.check_scale_pairs(directory, cases)

    def test_only_alternate_blocks_close_cycles(self):
        for cycles in (False, True):
            _, _, columns = chains(128, Random(42), cycles)
            for i in range(15, 128, 16):
                expected = [i, i - 15] if cycles and i // 16 % 2 else [i]
                self.assertEqual([row for row, _ in columns[i][1]], expected)

    def test_chains_and_cycles_keep_optima_under_scaling(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=2, chains_only=True).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 12)
            for case in cases:
                n = int(case["rows"])
                ends = n // (16 if case["name"].startswith("chain-") else 32)
                self.assertEqual(int(case["nnz"]), 2 * n - ends)
            self.check_scale_pairs(directory, cases)

    def test_cascade_starts_from_one_fixed_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=2, cascade_only=True).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 6)
            for case in cases:
                _, lp = load(case, directory)
                self.assertEqual([u for u in lp.col_upper_ if math.isfinite(u)], [0.])
            self.check_scale_pairs(directory, cases)

    def test_small_mixed_scale_pairs_cover_both_sizes(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=1, small_mixed_only=True).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 8)
            self.assertEqual({row["rows"] for row in cases}, {"128", "192"})
            self.check_scale_pairs(directory, cases)

    def test_narrow_scale_pairs_have_the_same_known_optimum(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=1, narrow_only=True).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 4)
            self.check_scale_pairs(directory, cases)

    def test_large_narrow_scale_pairs_have_the_same_known_optimum(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=0, narrow_sizes=(1024, 1536, 4096)).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual([row["rows"] for row in cases], ["1024", "1024"])
            self.check_scale_pairs(directory, cases)

    def test_generated_scale_pairs_have_the_same_known_optimum(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=42, tier=0).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            self.assertEqual(len(cases), 6)
            self.check_scale_pairs(directory, cases)

    def check_scale_pairs(self, directory, cases):
        for original, scaled in zip(cases[::2], cases[1::2], strict=True):
            self.assertEqual(original["objective"], scaled["objective"])
            for case in (original, scaled):
                solver, lp = load(case, directory)
                point = solve_highs(solver, self.options, "highs-default")
                result = score(lp, case, point, self.options)
                self.assertTrue(result.verified)
                self.assertLess(result.objective_error, 1e-8)
    @unittest.skipUnless(find_spec("gurobipy"), "requires a local Gurobi installation")
    def test_only_gurobi_size_limits_are_excluded(self):
        import gurobipy as gp

        limit = gp.GurobiError(gp.GRB.Error.SIZE_LIMIT_EXCEEDED, "model too large")
        with patch.object(gp.Model, "optimize", side_effect=limit):
            row = score(self.lp, {"objective": "1"}, solve_gurobi(self.lp, self.options), self.options)
        self.assertEqual(row.status, "LicenseLimit")
        self.assertFalse(row.verified)
        self.assertTrue(math.isinf(row.primal))
        error = gp.GurobiError(gp.GRB.Error.INVALID_ARGUMENT, "invalid argument")
        with patch.object(gp.Model, "optimize", side_effect=error), self.assertRaises(gp.GurobiError):
            solve_gurobi(self.lp, self.options)

    @unittest.skipUnless(find_spec("gurobipy"), "requires a local Gurobi installation")
    def test_gurobi_prices_are_replayed_in_original_mps_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            with generate(directory, seed=18, tier=0).open() as manifest:
                cases = list(csv.DictReader(manifest, delimiter="\t"))
            options = SimpleNamespace(directory=directory, time_limit=10., tolerance=1e-8)
            for case in cases:
                _, lp = load(case, directory)
                result = score(lp, case, solve_gurobi(lp, options), options)
                self.assertTrue(result.verified, case["name"])
                self.assertLess(result.objective_error, options.tolerance)

    @unittest.skipUnless(find_spec("gurobipy"), "requires a local Gurobi installation")
    def test_gurobi_uses_the_scored_rows_with_ranges_free_rows_and_offset(self):
        lp = SimpleNamespace(
            num_col_=1, num_row_=2, col_cost_=[-1.], offset_=5.,
            col_lower_=[-math.inf], col_upper_=[math.inf],
            row_lower_=[1., -math.inf], row_upper_=[3., math.inf],
            a_matrix_=SimpleNamespace(start_=[0, 1, 2], index_=[0, 0], value_=[1., 2.]),
        )
        result = score(lp, {"objective": "2"}, solve_gurobi(lp, self.options), self.options)
        self.assertTrue(result.verified)
        self.assertEqual(result.objective, 2.)

    def test_an_optimal_status_cannot_hide_an_invalid_or_late_point(self):
        for args in [(3, -1), (2, 1), (1, -1), (math.nan, -1), (2, math.inf),
                     (2, -1, 10.01), (2, -1, 0.1, "TimeLimit")]:
            with self.subTest(args=args):
                self.assertFalse(self.check_point(*args).verified)


if __name__ == "__main__":
    unittest.main()
