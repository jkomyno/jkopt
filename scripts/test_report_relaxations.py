"""Recount the independent LP and QP checks alongside the MILP comparisons."""

import csv
import unittest
from pathlib import Path


BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
RESULTS = BENCH / "results/milp"


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def references(manifest):
    return {r["name"]: float(r["objective"]) for r in rows(BENCH / f"{manifest}.tsv")}


class RelaxationControls(unittest.TestCase):
    def test_both_builds_match_on_every_model(self):
        for study, series, method, rounds in (
            ("throughput", "auto", "auto", 2),
            ("throughput", "simplex", "simplex", 2),
            ("throughput", "confirm-auto", "auto", 4),
            ("throughput", "confirm-simplex", "simplex", 4),
            ("throughput", "maros", "maros", 2),
            ("relaxations", "final-auto", "auto", 4),
            ("relaxations", "final-simplex", "simplex", 4),
            ("relaxations", "maros", "maros", 2),
            ("buffers", "initial-auto", "auto", 4),
            ("buffers", "initial-simplex", "simplex", 4),
            ("buffers", "final-auto", "auto", 4),
            ("buffers", "final-simplex", "simplex", 4),
            ("cutoffs", "final-auto", "auto", 4),
            ("reprice", "final-auto", "auto", 4),
            ("cutoffs", "final-simplex", "simplex", 4),
            ("reprice", "final-simplex", "simplex", 4),
            ("cutoffs", "maros", "maros", 2),
            ("reprice", "maros", "maros", 2),
            ("buffers", "maros", "maros", 2),
            ("pricing", "initial-simplex", "simplex", 4),
            ("pricing", "initial-auto", "auto", 4),
            ("pricing", "trim-maros", "maros", 2),
            ("pricing", "final-simplex", "simplex", 4),
            ("pricing", "final-auto", "auto", 4),
            ("pricing", "maros", "maros", 2),
        ):
            with self.subTest(study=study, series=series):
                records = rows(RESULTS / study / "controls" / f"{series}.tsv")
                counters = series.startswith(("initial-", "final-"))
                self.check_answers(method, rounds, records, counters)

    def check_answers(self, method, rounds, records, counters):
        qp = method == "maros"
        tol = 1e-6 if qp else 1e-8
        before, after = ("baseline", "jkopt") if qp else ("before", method)
        cases = references("maros" if qp else "netlib")
        self.assertEqual(len(cases), 138 if qp else 91)
        scores = {before: {}, after: {}}
        outside = set()

        for r in records:
            key = (int(r.pop("round")), r.pop("name"))
            group = scores[r.pop("solver")]
            self.assertNotIn(key, group)
            self.assertTrue(0 <= float(r.pop("seconds")) <= 10)
            if counters:
                for field in ("instructions", "cycles"):
                    self.assertGreater(int(r.pop(field)), 0, (key, field))
            self.assertEqual((r["status"], r["verified"]), ("Optimal", "True"))
            for field in ("primal", "dual", "gap"):
                self.assertTrue(0 <= float(r[field]) <= tol, (key, field))
            ref = cases[key[1]]
            error = abs(float(r["objective"]) - ref) / max(1, abs(ref))
            self.assertEqual(error, float(r["objective_error"]))
            if error > tol:
                outside.add(key)
            group[key] = r

        self.assertEqual(scores[before], scores[after])
        expected = range(1, rounds + 1)
        self.assertEqual(set(scores[before]), {(k, n) for k in expected for n in cases})
        misses = {"hs118", "hues-mod", "huestis", "liswet8", "powell20", "qscsd8"}
        self.assertEqual(outside, {(k, n) for k in expected for n in misses} if qp else set())

    def test_netlib_heap_unchanged_across_grouping_thresholds(self):
        self.check_same_heap("cutoffs")

    def test_netlib_heap_unchanged_with_pivot_recovery(self):
        self.check_same_heap("reprice")

    def test_netlib_heap_unchanged_with_sparse_prices(self):
        self.check_same_heap("pricing")

    def check_same_heap(self, study):
        path = RESULTS / study / "controls"
        first = rows(path / "heap-before.tsv")
        self.assertEqual(len(first), 91)
        self.assertEqual({row["name"] for row in first}, set(references("netlib")))
        self.assertEqual(first, rows(path / "heap-after.tsv"))

    def test_simplex_heap_saves_space_on_each_matched_solve(self):
        self.check_simplex_heap("relaxations", 91)
        self.check_simplex_heap("buffers", 83)

    def check_simplex_heap(self, study, fewer_allocations):
        path = RESULTS / study / "controls"
        reduced = 0
        cases = references("netlib")
        seen = set()
        for a, b in zip(rows(path / "heap-before.tsv"), rows(path / "heap-after.tsv"), strict=True):
            name = a["name"]
            self.assertNotIn(name, seen)
            seen.add(name)
            self.assertEqual(a["status"], "Optimal")
            ref = cases[name]
            self.assertLessEqual(abs(float(a["objective"]) - ref), 1e-8 * max(1, abs(ref)))
            for key in ("primal", "dual", "gap"):
                self.assertTrue(0 <= float(a[key]) <= 1e-8, (name, key))
            before, after = int(a.pop("allocations")), int(b.pop("allocations"))
            self.assertTrue(0 < after <= before, (study, name))
            reduced += after < before
            for key in ("total_bytes", "peak_live_bytes"):
                self.assertTrue(0 < int(b.pop(key)) < int(a.pop(key)), (study, name, key))
            self.assertEqual(a, b)
        self.assertEqual(seen, set(cases))
        self.assertEqual(reduced, fewer_allocations)
