# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check MIPLIB result audits and the paired runs on a tiny model."""

import csv
import gzip
import hashlib
import importlib.util
import io
import itertools
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import check_chain_schedule
import check_flow
import compare_logic
import compare_miplib
import compare_miplib_root
import report_miplib
import select_holdout
from compare_miplib import HIGHS, audit, compare, maximizes, slack, solve, unpack

# min -x with 2x <= 5 and integer x in [0, 4]. The optimum is -2.
MODEL = b"""NAME tiny
ROWS
 N cost
 L cap
COLUMNS
 M1 'MARKER' 'INTORG'
 x cost -1 cap 2
 M2 'MARKER' 'INTEND'
RHS
 RHS cap 5
BOUNDS
 UP BND x 4
ENDATA
"""


def reference(status="opt", objective="10"):
    return {"status": status, "objective": objective}


def result(status="Optimal", objective=None, bound=None):
    values = {"status": status, "objective": objective, "bound": bound}
    return {k: v for k, v in values.items() if v is not None}


class OracleTest(unittest.TestCase):
    def test_signed_clauses_match_all_assignments(self):
        for seed in range(20):
            clauses, costs = compare_logic.instance(9, seed)
            expected = min(
                sum(c * x for c, x in zip(costs, bits))
                for bits in itertools.product((0, 1), repeat=len(costs))
                if all(
                    any(bits[j] == sign for j, sign in row.items()) for row in clauses
                )
            )
            self.assertEqual(compare_logic.minimum(clauses, costs), expected)

    def test_switched_knapsack_matches_exhaustive_resource_allocations(self):
        # Groups 0 and 1 use opposite states of the same switch. In group
        # 0 two flows compete for three units. One unit of the first flow
        # uses two units of resource, so half flows can be optimal.
        groups = [
            check_flow.Group(0, 1, 3),
            check_flow.Group(0, 0, 2),
            check_flow.Group(1, 1, 4),
        ]
        flows = [
            check_flow.Flow(0, 2, 2, 4),
            check_flow.Flow(0, 1, 1, 6),
            check_flow.Flow(1, 1, 3, 5),
            check_flow.Flow(2, 3, 1, 3),
        ]
        costs = [2, -1]
        ranges = [range(f.weight * f.upper + 1) for f in flows]
        for capacity in range(1, 8):
            expected = min(
                2 * z - w - 4 * a - 6 * b - 5 * c - 3 * d
                for z, w in itertools.product((0, 1), repeat=2)
                for a, b, c, d in itertools.product(*ranges)
                if a + b <= 3 * z
                and c <= 2 * (1 - z)
                and d <= 4 * w
                and a + b + c + d <= capacity
            )
            self.assertEqual(
                check_flow.minimum(costs, groups, flows, capacity), expected
            )


class AuditTest(unittest.TestCase):
    def test_gap_target_is_independent_of_reference_and_bound_checks(self):
        for cost in (0, 1, -2, 1e8):
            for sign in (-1, 1):
                scale = sign * max(1, abs(cost))
                row = reference(objective=str(cost))
                near = result("Optimal", cost, cost - 5e-7 * scale)
                self.assertTrue(audit(row, near, sign))
                self.assertEqual(audit(row, near, sign, gap=1e-6), "")
                for bad in (cost - 1.01e-6 * scale, cost + 5e-7 * scale, None):
                    self.assertTrue(audit(row, result("Optimal", cost, bad), sign, gap=1e-6))
        disputed = result("Optimal", 1745.1241823460352, 1745.1241823460266)
        self.assertIn("excludes", audit(reference(objective="1745.123813"), disputed, gap=1e-6))

    def test_highs_gap_options(self):
        with tempfile.TemporaryDirectory() as tmp:
            model = Path(tmp) / "tiny.mps"
            model.write_bytes(MODEL)
            for args, gap in (({}, 1e-8), ({"gap": 1e-6}, 1e-6)):
                solver = compare_miplib.highspy.Highs()
                with patch.object(compare_miplib.highspy, "Highs", return_value=solver):
                    self.assertEqual(compare_miplib.highs_worker(str(model), 1, **args), 0)
                for key in ("mip_rel_gap", "mip_abs_gap"):
                    self.assertEqual(solver.getOptionValue(key)[1], gap)
                self.assertEqual(solver.getOptionValue("mip_feasibility_tolerance")[1], 1e-8)

    def test_accepts_consistent_claims(self):
        for row, run, sign in [
            (reference(), result("Optimal", "10", "10"), 1),
            (reference(), result("TimeLimit", "12", "9"), 1),
            (reference(), result("TimeLimit"), 1),
            (reference(), result("WallLimit"), 1),
            (reference(), result("TimeLimit", "8", "11"), -1),
            (reference("best"), result("Optimal", "9", "9"), 1),
            (reference("best", ""), result("Optimal", "9", "9"), 1),
            (reference("inf", ""), result("Infeasible"), 1),
            (reference("unkn", ""), result("Infeasible"), 1),
        ]:
            with self.subTest(row=row, run=run):
                self.assertEqual(audit(row, run, sign), "")

    def test_rejects_false_claims(self):
        for row, run, sign in [
            (reference(), result("Optimal", "11", "11"), 1),
            (reference(), result("Optimal", "10", "9"), 1),
            (reference(), result("Optimal", "10"), 1),
            (reference(), result("Optimal"), 1),
            (reference(), result("TimeLimit", "9", "8"), 1),
            (reference(), result("TimeLimit", None, "10.1"), 1),
            (reference(), result("TimeLimit", "12", "13"), 1),
            (reference(), result("TimeLimit", "nan", "9"), 1),
            (reference(), result("TimeLimit", "11", "12"), -1),
            (reference(), result("Infeasible"), 1),
            (reference("best"), result("Optimal", "11", "11"), 1),
            (reference("best"), result("TimeLimit", None, "11"), 1),
            (reference("inf", ""), result("TimeLimit", "1", "0"), 1),
        ]:
            with self.subTest(row=row, run=run):
                self.assertNotEqual(audit(row, run, sign), "")

    def test_slack_respects_printed_digits_but_keeps_integers_tight(self):
        self.assertAlmostEqual(slack("924"), 924e-8, places=12)
        self.assertEqual(slack("0.0"), 1e-8)
        self.assertAlmostEqual(slack("12.345"), 5e-4)
        self.assertAlmostEqual(slack("1.23e5"), 500)


class ReportTest(unittest.TestCase):
    def test_chain_checker_matches_the_model_and_archive_in_a_multirow_overlay(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "panel.tsv"
            overlay = path.parent / "exact" / path.name
            overlay.parent.mkdir()
            digest = hashlib.sha256(b"chain").hexdigest()
            header = "name\tstatus\tobjective\tsha256\tdevelopment\n"
            first = "other\topt\t7\tabc\t0\n"
            chain = f"supportcase26\topt\t5\t{digest}\t0\n"
            path.write_text(header + chain + first)
            overlay.write_text(header + first + chain.replace("\t5\t", "\t6\t"))
            self.assertEqual(check_chain_schedule.reference_for(b"chain", path), 6)
            with self.assertRaises(ValueError):
                check_chain_schedule.reference_for(b"another archive", path)

    def test_exact_references_are_optional_and_archive_specific(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "panel.tsv"
            overlay = path.parent / "exact" / path.name
            overlay.parent.mkdir()
            header = "name\tstatus\tobjective\tsha256\tdevelopment\n"
            path.write_text(header + "a\topt\t1.99\tabc\t0\nb\topt\t1\tdef\t1\n")
            row = "a\topt\t2\tabc\t0\n"
            overlay.write_text(header + row)
            self.assertEqual(report_miplib.reference_rows(path)[0]["objective"], "1.99")
            rows = report_miplib.reference_rows(path, exact=True)
            self.assertEqual([r["objective"] for r in rows], ["2", "1"])
            for invalid in [row + row, row.replace("abc", "def"), row.replace("2", "nan")]:
                overlay.write_text(header + invalid)
                with self.assertRaises(ValueError):
                    report_miplib.reference_rows(path, exact=True)

    def test_speedups_require_joint_proofs_and_positive_times(self):
        rows = []
        for name, seconds, accepted in [
            ("slow", "2", "1"),
            ("fast", "0.01", "1"),
            ("unproved", "0.001", "0"),
            ("zero", "0", "1"),
        ]:
            common = {"name": name, "check": "", "sense": "min", "wall_s": "3"}
            rows.extend(
                [
                    dict(common, solver="jkopt", solve_s=seconds, accepted=accepted),
                    dict(common, solver=HIGHS, solve_s="1", accepted="1"),
                ]
            )
        self.assertEqual(
            report_miplib.paired_speedups(reversed(rows)),
            {HIGHS: {"pairs": 2, "faster": 1, "at_least_100x": 1, "median": 50.25}},
        )
        self.assertEqual(
            report_miplib.paired_speedups(rows, "wall_s")[HIGHS]["pairs"], 3
        )
        rows[1]["accepted"] = "0"
        self.assertEqual(report_miplib.paired_speedups(rows)[HIGHS]["pairs"], 1)

    def test_restore_reuses_verified_inputs_and_rejects_bad_downloads(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "frozen.tsv"
            archive = root / "frozen/tiny.mps.gz"
            data = gzip.compress(MODEL)
            digest = hashlib.sha256(data).hexdigest()
            manifest.write_text(f"name\tsha256\ntiny\t{digest}\n")
            with (
                patch.object(select_holdout, "CACHE", root / "holdout"),
                patch(
                    "urllib.request.urlopen",
                    side_effect=[io.BytesIO(data), io.BytesIO(b"bad")],
                ) as download,
            ):
                select_holdout.restore(manifest)
                select_holdout.restore(manifest)
                self.assertEqual(download.call_count, 1)
                self.assertEqual(archive.read_bytes(), data)
                archive.write_bytes(b"stale")
                with self.assertRaisesRegex(ValueError, "SHA-256"):
                    select_holdout.restore(manifest)
                self.assertEqual(archive.read_bytes(), b"stale")

    def test_shared_coverage_counts_timeouts_and_excludes_failed_audits_per_pair(self):
        rows = []
        for name in ("ok", "unsupported", "flagged"):
            row = {
                "name": name,
                "status": "Optimal",
                "check": "",
                "accepted": "1",
                "objective": "0",
            }
            rows.append(dict(row, solver="jkopt"))
            rows.append(dict(row, solver="third"))
            rows.append(
                dict(row, solver=HIGHS, status="TimeLimit", accepted="0", objective="")
            )
        rows[5]["status"] = "InputError"
        rows[8]["check"] = "invalid bound"
        coverage = report_miplib.shared_coverage(reversed(rows))
        self.assertEqual(coverage["third"]["models"], 3)
        self.assertEqual(
            coverage[HIGHS],
            {
                "models": 1,
                "jkopt proofs": 1,
                "jkopt points": 1,
                HIGHS + " proofs": 0,
                HIGHS + " points": 0,
            },
        )

    def test_paired_costs_require_two_valid_points_and_respect_sense(self):
        rows = []
        for name, sense, value in [
            ("a", "max", 2),
            ("b", "min", 2),
            ("c", "min", 1.000000001),
            ("d", "min", 0),
        ]:
            row = {
                "name": name,
                "sense": sense,
                "check": "",
                "objective": "1",
                "solver": HIGHS,
            }
            rows.extend([row, dict(row, objective=str(value), solver="jkopt")])
        rows[-1]["check"] = "invalid"
        rows.append(dict(rows[0], solver="SCIP", objective="2"))
        expected = {
            f"jkopt vs {HIGHS}": {"jkopt": 1, HIGHS: 1, "tie": 1},
            "jkopt vs SCIP": {"tie": 1},
        }
        self.assertEqual(report_miplib.paired_costs(rows), expected)
        self.assertEqual(report_miplib.paired_costs(reversed(rows)), expected)

    def test_bounds_without_incumbents_and_gaps_use_distinct_pairs(self):
        rows = []
        for name, sense, bound, gap in [
            ("a", "min", "2", ""),
            ("b", "max", "0", "0.3"),
            ("c", "max", "2", "0.1"),
            ("d", "min", "-inf", ""),
            ("e", "min", "", ""),
            ("f", "min", "4", "0.5"),
        ]:
            row = {
                "name": name,
                "solver": "jkopt",
                "sense": sense,
                "bound": bound,
                "gap": gap,
                "check": "",
            }
            rows.extend([row, dict(row, solver=HIGHS, bound="1", gap="0.2")])
        rows[-2]["check"] = "invalid"
        pair = f"jkopt vs {HIGHS}"
        self.assertEqual(
            report_miplib.paired_wins(rows, "bound"), {pair: {"jkopt": 2, HIGHS: 1}}
        )
        self.assertEqual(
            report_miplib.paired_wins(rows, "gap"), {pair: {"jkopt": 1, HIGHS: 1}}
        )
        stats = report_miplib.summarize(
            [dict(r, accepted="0", limit_s="1", peak_mib="") for r in rows[::2]]
        )
        self.assertEqual(stats["bounds"], 3)
        self.assertEqual(stats["gap_samples"], 2)
        self.assertAlmostEqual(stats["median_gap"], 0.2)
        with self.assertRaisesRegex(ValueError, "sense"):
            report_miplib.paired_wins([rows[0], dict(rows[1], sense="max")], "bound")

    def test_gap_medians_use_shared_models_and_charge_missing_results(self):
        rows = []
        for name, ours, theirs in [
            ("a", "0.01", "0.02"),
            ("b", "0.5", ""),
            ("c", "inf", "0.7"),
            ("d", "0.1", "0.3"),
        ]:
            row = {"name": name, "reference_status": "opt", "check": ""}
            rows.extend([dict(row, solver="jkopt", gap=ours),
                         dict(row, solver=HIGHS, gap=theirs)])
        rows[-1]["check"] = "bound excludes the reference"
        rows.extend(dict(r, name="e", reference_status="inf") for r in rows[:2])
        report = report_miplib.gap_coverage(rows)
        self.assertEqual(report["jkopt"], {
            "optima": 4, "finite": 3, "median": 0.1, "common": 1,
            "median_common": 0.01, "median_missing_last": 0.3,
        })
        self.assertEqual(report[HIGHS]["median_common"], 0.02)
        self.assertEqual(report[HIGHS]["median_missing_last"], float("inf"))
        self.assertEqual(report_miplib.gap_coverage(rows[-2:])[HIGHS]["median"], "-")

    def test_requires_one_pair_and_penalizes_missing_proofs(self):
        manifest = [
            {"name": "a", "development": "1", "status": "best", "objective": "3"}
        ]
        row = {
            "name": "a",
            "development": "1",
            "reference_status": "best",
            "reference": "3",
            "status": "TimeLimit",
            "accepted": "0",
            "limit_s": "5",
            "wall_limit_s": "6",
            "check": "",
            "objective": "",
            "peak_mib": "",
            "solve_s": "0.01",
        }
        pair = [dict(row, solver=s) for s in ["jkopt", HIGHS]]
        self.assertEqual(set(report_miplib.validate(pair, manifest)), {HIGHS, "jkopt"})
        self.assertEqual(report_miplib.summarize(pair)["shifted_s"], "5.000000")
        with self.assertRaises(ValueError):
            report_miplib.validate(pair + pair[:1], manifest)
        pair[0].update(first_incumbent_s="0.02", objective="4")
        with self.assertRaises(ValueError):
            report_miplib.validate(pair, manifest)
        pair[0]["first_incumbent_s"] = "0.005"
        report_miplib.validate(pair, manifest)
        self.assertEqual(report_miplib.summarize(pair)["median_first_s"], 0.005)
        pair[0]["accepted"] = "1"
        with self.assertRaises(ValueError):
            report_miplib.validate(pair, manifest)


class RunTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        packed = gzip.compress(MODEL)
        (self.tmp / "tiny.mps.gz").write_bytes(packed)
        self.row = {
            "name": "tiny",
            "status": "opt",
            "objective": "-2",
            "sha256": hashlib.sha256(packed).hexdigest(),
            "development": "1",
        }
        cache = patch.object(compare_miplib, "CACHE", self.tmp)
        cache.start()
        self.addCleanup(cache.stop)

    def stub(self, body):
        path = self.tmp / "stub"
        path.write_text(f"#!/bin/sh\n{body}\n")
        path.chmod(0o755)
        return path

    def run_pair(self, binary, index=0, cap=1 << 20, **changes):
        rows = list(compare(self.row | changes, index, binary, 5.0, 30.0, cap))
        return rows, {row["solver"]: row for row in rows}

    def test_matched_nodes_apply_to_both_local_builds_only(self):
        stub = self.stub(
            "previous=''\nfor flag; do\n"
            " if [ \"$previous\" = --node-limit ]; then echo \"nodes $flag\"; fi\n"
            " previous=$flag\ndone\n"
            "echo 'status NodeLimit'\necho 'time 0.1 s'"
        )
        args = (self.row, 0, stub, 1, 31, 1 << 20)
        pair = list(compare(*args, baseline=stub, node_limit=73))
        self.assertEqual([int(r["nodes"]) for r in pair], [73, 73])
        for kwargs in ({"node_limit": 73}, {"baseline": stub, "node_limit": 0}):
            with self.assertRaises(ValueError):
                list(compare(*args, **kwargs))

    def test_unpack_checks_the_archive_and_the_cap(self):
        target = self.tmp / "a.mps"
        self.assertTrue(unpack(self.row, target, len(MODEL)))
        self.assertEqual(target.read_bytes(), MODEL)
        self.assertFalse(unpack(self.row, self.tmp / "b.mps", len(MODEL) - 1))
        with self.assertRaises(ValueError):
            unpack(self.row | {"sha256": "0"}, self.tmp / "c.mps", len(MODEL))

    def test_reads_the_objective_sense(self):
        path = self.tmp / "sense.mps"
        for text, expected in [
            ("NAME a\nROWS\n N max\nCOLUMNS\n", False),
            ("NAME a\nOBJSENSE\n    MAX\nROWS\n", True),
            ("NAME a\nOBJSENSE MAXIMIZE\nROWS\n", True),
            ("NAME a\nOBJSENSE\n* MAX\n  MIN\nROWS\n", False),
        ]:
            path.write_text(text)
            with self.subTest(text=text):
                self.assertEqual(maximizes(path), expected)

    def test_checker_keeps_large_and_small_coefficients_in_original_units(self):
        from check_milp import verify

        source = self.tmp / "scale.mps"
        point = self.tmp / "point.tsv"
        for coefficient, limit, valid, invalid in [
            ("1e17", "1e17", 1, 2),
            # (2^27 + 1)^2 exceeds the exactly representable side by one.
            ("134217729", "18014398777917440", 134217728, 134217729),
            ("1e-10", "1", 10**10, 2 * 10**10),
        ]:
            with self.subTest(coefficient=coefficient):
                source.write_text(
                    "NAME scale\nROWS\n N obj\n L capacity\nCOLUMNS\n"
                    f" x obj 1 capacity {coefficient}\nRHS\n rhs capacity {limit}\nENDATA\n"
                )
                for exact in (False, True):
                    point.write_text(f"x\t{valid}\n")
                    verify(source, point, valid, exact=exact)
                    with self.assertRaises(ValueError):
                        verify(source, point, valid + 100, exact=exact)
                    point.write_text(f"x\t{invalid}\n")
                    with self.assertRaisesRegex(ValueError, "violation"):
                        verify(source, point, invalid, exact=exact)

    def test_pairs_alternate_and_exports_are_checked(self):
        # The solution path is the last argument.
        report = (
            "for last; do :; done\n"
            "printf 'x\\t%s\\n' > \"$last\"\n"
            "echo 'status Optimal'\necho 'objective -2'\n"
            "echo 'first_incumbent_s 0.02'\necho 'best bound -2'\necho 'time 0.1 s'"
        )
        rows, runs = self.run_pair(self.stub(report.replace("%s", "2")))
        self.assertEqual([row["solver"] for row in rows], ["jkopt", HIGHS])
        self.assertEqual(runs["jkopt"]["first_incumbent_s"], "0.02")
        self.assertEqual(runs[HIGHS]["first_incumbent_s"], "")
        for run in rows:
            self.assertEqual(run["sense"], "min")
            self.assertEqual((run["accepted"], run["check"]), (1, ""), run)
            self.assertEqual(float(run["objective"]), -2)
        rows, runs = self.run_pair(self.stub(report.replace("%s", "3")), index=1)
        self.assertEqual([row["solver"] for row in rows], [HIGHS, "jkopt"])
        self.assertEqual(runs["jkopt"]["accepted"], 0)
        self.assertIn("solution check failed", runs["jkopt"]["check"])
        self.assertEqual(runs[HIGHS]["accepted"], 1)

    def test_exact_export_reports_the_measured_violation(self):
        data = b"".join(
            line for line in MODEL.splitlines(keepends=True) if b"MARKER" not in line
        ).replace(b"RHS cap 5", b"RHS cap 4.9999999999")
        packed = gzip.compress(data)
        (self.tmp / "tiny.mps.gz").write_bytes(packed)
        row = self.row | {"sha256": hashlib.sha256(packed).hexdigest(), "objective": "-2.5"}
        stub = self.stub(
            "for last; do :; done\nprintf 'x\\t2.5\\n' > \"$last\"\n"
            "echo 'status Optimal'\necho 'objective -2.5'\necho 'best bound -2.5'\n"
            "echo 'violation 0'\necho 'time 0.1 s'"
        )
        [result] = compare(row, 0, stub, 1, 10, 1024, others=[], exact_points=True)
        self.assertEqual(result["accepted"], 1)
        self.assertEqual(float(result["point_violation"]), 5 - 4.9999999999)

    def test_jkopt_only_still_checks_the_export(self):
        binary = self.stub(
            "echo 'status Optimal'\necho 'objective -2'\necho 'best bound -2'\necho 'time 0.1 s'\n"
            "echo 'gap_10pct_s 0.05'\necho 'gap_1pct_s 0.07'"
        )
        cache = self.tmp / ".cache" / "benchmarks" / "tiny"
        cache.mkdir(parents=True)
        (self.tmp / "tiny.mps.gz").rename(cache / "tiny.mps.gz")
        manifest = self.tmp / "tiny.tsv"
        with manifest.open("w") as out:
            writer = csv.DictWriter(out, self.row, delimiter="\t")
            writer.writeheader()
            writer.writerow(self.row)
        args = [
            "compare_miplib",
            str(binary),
            "--manifest",
            str(manifest),
            "--jkopt-only",
            "--exact-points",
            "--search-stats",
            "--gap", "1e-6",
        ]
        with (
            patch("sys.argv", args),
            patch("sys.stdout", new_callable=io.StringIO) as output,
            patch.object(compare_miplib, "ROOT", self.tmp),
        ):
            compare_miplib.main()
        rows = list(csv.DictReader(io.StringIO(output.getvalue()), delimiter="\t"))
        self.assertEqual([row["solver"] for row in rows], ["jkopt"])
        self.assertEqual(float(rows[0]["target_gap"]), 1e-6)
        self.assertEqual(rows[0]["root_bound"], "")
        self.assertEqual(rows[0]["gap_10pct_s"], "0.05")
        self.assertEqual(rows[0]["gap_1pct_s"], "0.07")
        self.assertEqual(rows[0]["gap_0_1pct_s"], "")
        self.assertEqual(rows[0]["gap_0_01pct_s"], "")
        self.assertEqual(rows[0]["point_violation"], "")
        self.assertEqual(rows[0]["check"], "solution file is missing")
        self.assertEqual(rows[0]["accepted"], "0")

    def test_multi_round_baseline_statistics_and_independent_reports(self):
        stub = self.stub(
            "previous=''\nfor flag; do\n"
            " if [ \"$previous\" = --solution ]; then printf 'x\\t2\\n' > \"$flag\"; fi\n"
            " if [ \"$flag\" = --search-stats ]; then echo 'gap_10pct_s 0.05'; fi\n"
            " previous=$flag\ndone\n"
            "echo 'status Optimal'\necho 'objective -2'\necho 'best bound -2'\necho 'time 0.1 s'"
        )
        cache = self.tmp / ".cache" / "benchmarks" / "pair"
        cache.mkdir(parents=True)
        (self.tmp / "tiny.mps.gz").rename(cache / "tiny.mps.gz")
        manifest = self.tmp / "pair.tsv"
        with manifest.open("w") as out:
            writer = csv.DictWriter(out, self.row, delimiter="\t")
            writer.writeheader()
            writer.writerow(self.row)
        argv = [
            "compare_miplib", str(stub), "--manifest", str(manifest),
            "--baseline", str(stub), "--baseline-stats", "--rounds", "2", "--exact-points",
        ]
        with (
            patch("sys.argv", argv),
            patch("sys.stdout", new_callable=io.StringIO) as output,
            patch.object(compare_miplib, "ROOT", self.tmp),
        ):
            compare_miplib.main()
        sweep = self.tmp / "results.tsv"
        sweep.write_text(output.getvalue())
        rows = list(csv.DictReader(io.StringIO(output.getvalue()), delimiter="\t"))
        self.assertEqual(
            [(r["round"], r["solver"]) for r in rows],
            [("1", "jkopt"), ("1", "baseline"), ("2", "baseline"), ("2", "jkopt")],
        )
        for r in rows:
            self.assertEqual((r["accepted"], r["point_violation"], r["gap_10pct_s"]),
                             ("1", "0", "0.05"))
        report = ["report_miplib", str(sweep), "--manifest", str(manifest)]
        for extra in ([], ["--round", "3"]):
            with (
                patch("sys.argv", report + extra),
                patch("sys.stderr", new_callable=io.StringIO),
                self.assertRaises(SystemExit),
            ):
                report_miplib.main()
        with (
            patch("sys.argv", [*report, "--round", "2"]),
            patch("sys.stdout", new_callable=io.StringIO) as summary,
        ):
            report_miplib.main()
        self.assertIn("all baseline", summary.getvalue())

    def test_reference_disagreement_does_not_skip_the_point_check(self):
        binary = self.stub(
            "echo 'status Optimal'\necho 'objective -2'\necho 'best bound -2'\necho 'time 0.1 s'"
        )
        row, = compare(dict(self.row, objective="-3"), 0, binary, 5., 30., 1 << 20, others=[])
        self.assertIn("bound excludes the reference", row["check"])
        self.assertIn("solution file is missing", row["check"])
        self.assertEqual(row["accepted"], 0)

    def test_baseline_and_peers_share_the_same_run(self):
        binary = self.stub("exit 2")
        manifest = self.tmp / "tiny.tsv"
        with manifest.open("w") as out:
            writer = csv.DictWriter(out, self.row, delimiter="\t")
            writer.writeheader()
            writer.writerow(self.row)
        args = ["compare_miplib", str(binary), "--manifest", str(manifest),
                "--baseline", str(binary), "--solvers", "highs"]
        with (
            patch("sys.argv", args),
            patch("sys.stdout", new_callable=io.StringIO) as output,
            patch.object(compare_miplib, "unpack", return_value=False),
        ):
            compare_miplib.main()
        rows = list(csv.DictReader(io.StringIO(output.getvalue()), delimiter="\t"))
        self.assertEqual([r["solver"] for r in rows], ["jkopt", "baseline", HIGHS])
        self.assertTrue(all(r["status"] == "TooLarge" for r in rows))

    def test_peer_exports_are_independently_verified(self):
        binary = self.stub("exit 2")
        peers = [HIGHS]
        for module, peer in [("gurobipy", "Gurobi-test"), ("pyscipopt", "SCIP-test")]:
            if importlib.util.find_spec(module):
                peers.append(peer)
        for peer in peers:
            with self.subTest(peer=peer):
                _, row = compare(self.row, 0, binary, 1, 10, 1 << 20, others=[peer])
                if row["status"] == "LicenseError":
                    self.skipTest("no local Gurobi license")
                self.assertEqual(row["accepted"], 1, row)
                self.assertEqual(float(row["objective"]), -2)
                with patch.object(compare_miplib, "check_point", return_value=("bad point", "")):
                    _, row = compare(self.row, 0, binary, 1, 10, 1 << 20, others=[peer])
                self.assertEqual(row["accepted"], 0)
                self.assertEqual(row["check"], "bad point")

    def test_baseline_cannot_reuse_the_other_build_export(self):
        report = "echo 'status Optimal'\necho 'objective -2'\necho 'best bound -2'\necho 'time 0.1 s'"
        baseline = self.stub(report).rename(self.tmp / "baseline")
        binary = self.stub(
            'for last; do :; done\nprintf "x\\t2\\n" > "$last"\n' + report
        )
        for index in (0, 1):
            rows = list(
                compare(self.row, index, binary, 5, 30, 1 << 20, baseline=baseline)
            )
            self.assertEqual(rows[index]["solver"], "jkopt")
            self.assertEqual(rows[index]["accepted"], 1)
            self.assertEqual(rows[1 - index]["solver"], "baseline")
            self.assertEqual(rows[1 - index]["check"], "solution file is missing")

    def test_failures_stay_as_rows(self):
        stub = self.stub("echo 'jkopt: unsupported section SOS' >&2\nexit 2")
        _, runs = self.run_pair(stub)
        self.assertEqual(runs["jkopt"]["status"], "Unsupported")
        self.assertIn("SOS", runs["jkopt"]["detail"])
        self.assertEqual(runs[HIGHS]["status"], "Optimal")
        for changes, status in [
            ({"cap": 10}, "TooLarge"),
            ({"sha256": "0"}, "InputError"),
            ({"name": "absent"}, "InputError"),
        ]:
            with self.subTest(changes=changes):
                rows, _ = self.run_pair(stub, **changes)
                self.assertEqual([row["status"] for row in rows], [status] * 2)
                self.assertEqual([row["accepted"] for row in rows], [0, 0])
        run = solve([self.stub("exec sleep 10")], Path("tiny.mps"), 0.2)
        self.assertEqual(run["status"], "WallLimit")

    def test_row_permutation_preserves_objective_and_column_records(self):
        src = self.tmp / "original.mps"
        dst = self.tmp / "permuted.mps"
        data = MODEL.replace(b" L cap", b" G floor\n* comment\n L cap")
        src.write_bytes(data)
        compare_miplib_root.reorder_rows(src, dst, "reverse")
        self.assertEqual(
            dst.read_bytes(), MODEL.replace(b" L cap", b" L cap\n* comment\n G floor")
        )
        compare_miplib_root.reorder_rows(src, dst, "1")
        self.assertEqual(src.read_bytes(), data)
        self.assertEqual(
            sorted(src.read_bytes().splitlines()), sorted(dst.read_bytes().splitlines())
        )

    def test_column_permutation_moves_whole_columns_within_marker_blocks(self):
        src = self.tmp / "original.mps"
        dst = self.tmp / "permuted.mps"
        data = MODEL.replace(b" x cost -1 cap 2", b" x cost -1\n x cap 2\n y cost 3")
        data = data.replace(b"RHS\n", b" z cost 8\n* comment\n w cost 9\nRHS\n")
        src.write_bytes(data)
        compare_miplib.reorder_columns(src, dst, "reverse")
        expected = data.replace(b" x cost -1\n x cap 2\n y cost 3", b" y cost 3\n x cost -1\n x cap 2")
        expected = expected.replace(b" z cost 8\n* comment\n w cost 9", b" w cost 9\n* comment\n z cost 8")
        self.assertEqual(dst.read_bytes(), expected)
        compare_miplib.reorder_columns(src, dst, "415")
        self.assertEqual(sorted(dst.read_bytes().splitlines()), sorted(data.splitlines()))
        src.write_bytes(data.replace(b" w cost 9", b" x cost 9"))
        with self.assertRaisesRegex(ValueError, "noncontiguous"):
            compare_miplib.reorder_columns(src, dst, "reverse")

    def test_permuted_exports_are_checked_on_the_original_file(self):
        stub = self.stub(
            "for last; do :; done\nprintf 'x\\t2\\n' > \"$last\"\n"
            "echo 'status Optimal'\necho 'objective -2'\necho 'best bound -2'\necho 'time 0.1 s'"
        )
        with patch.object(compare_miplib, "check_point", wraps=compare_miplib.check_point) as check:
            [run] = compare(
                self.row, 0, stub, 1, 10, 1024, others=[],
                row_order="reverse", column_order="915", exact_points=True,
            )
        self.assertEqual(check.call_args.args[0].name, "tiny.mps")
        self.assertEqual((run["row_order"], run["column_order"]), ("reverse", "915"))
        self.assertEqual((run["accepted"], run["point_violation"]), (1, "0"))

    def test_root_comparison_checks_points_and_bounds_even_at_the_limit(self):
        report = (
            "for last; do :; done\n"
            "printf 'x\\t2\\n' > \"$last\"\n"
            "echo 'status IterationLimit'\necho 'objective -2'\n"
            "echo 'best bound -3'\necho 'time 0.01 s'\nexit 1"
        )
        binary = self.stub(report)
        runs = list(compare_miplib_root.compare(self.row, binary, binary))
        self.assertEqual([r[1] for r in runs], ["before", "after"])
        close = self.stub(
            'case "$*" in *"--tolerance 1e-06 "*) ;; *) exit 2;; esac\n'
            + report.replace("IterationLimit", "Optimal").replace("bound -3", "bound -2.000001")
        )
        matched = list(compare_miplib_root.compare(self.row, close, close, gap=1e-6))
        self.assertEqual([r[-1] for r in matched], [1e-6, 1e-6])
        checked = self.stub(
            'case "$*" in *"--time-limit 2 --node-limit 8 --iteration-limit 10"*) ;; *) exit 2;; esac\n'
            + report
        )
        repeated = list(
            compare_miplib_root.compare(
                self.row, checked, checked, nodes=8, iterations=10, seconds=2, repeat=2
            )
        )
        self.assertEqual(
            [(r[1], r[-1]) for r in repeated],
            [("before", 1), ("after", 1), ("after", 2), ("before", 2)],
        )
        for bad in (report.replace("bound -3", "bound 0"), report.replace("t2", "t3")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                list(compare_miplib_root.compare(self.row, self.stub(bad), binary))


if __name__ == "__main__":
    unittest.main()
