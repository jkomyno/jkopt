"""Recount the independent LP and QP checks from the branch LP comparison."""

import csv
import unittest
from pathlib import Path


BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
RESULTS = BENCH / "results/milp/throughput/controls"


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class RelaxationControls(unittest.TestCase):
    def test_both_builds_match_on_every_model(self):
        for series, method, rounds in (
            ("auto", "auto", 2),
            ("simplex", "simplex", 2),
            ("confirm-auto", "auto", 4),
            ("confirm-simplex", "simplex", 4),
            ("maros", "maros", 2),
        ):
            with self.subTest(series=series):
                qp = method == "maros"
                manifest = "maros" if qp else "netlib"
                tol = 1e-6 if qp else 1e-8
                before, after = ("baseline", "jkopt") if qp else ("before", method)
                cases = {r["name"]: float(r["objective"]) for r in rows(BENCH / f"{manifest}.tsv")}
                self.assertEqual(len(cases), 138 if qp else 91)
                scores = {before: {}, after: {}}
                outside = set()

                for r in rows(RESULTS / f"{series}.tsv"):
                    key = (int(r.pop("round")), r.pop("name"))
                    group = scores[r.pop("solver")]
                    self.assertNotIn(key, group)
                    self.assertTrue(0 <= float(r.pop("seconds")) <= 10)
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
