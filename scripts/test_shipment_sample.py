# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Independent checks for capacitated paths and their reference sample."""

import argparse
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_shipment_sample import replay
from check_milp_forms import generated, inputs, prepare, selection
from check_shipment_sample import DATA, instance, references
from check_shipments import CROSSINGS, SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


class Shipments(KnownOptimum):
    def test_constructed_bounds_match_independent_mips(self):
        for suite, seed in zip(
            SUITES + CROSSINGS,
            [6500143, 6500162, 6500143, 6500159, 6500161, 6500151, 6500158],
            strict=True,
        ):
            with self.subTest(suite=suite):
                case = generate(seed, suite)
                self.assert_highs_optimum(mps(case), optimum(case))
                self.assert_highs_optimum(mps(case, "reverse"), optimum(case))

    def test_fee_can_be_worth_more_than_direct_delivery(self):
        # Three vehicles cost a single extra transfer. A fourth can
        # save just one rate. Equality permits either choice.
        case = generate(6500151, "transfer")._replace(fees=[6, 3, 7, 9], rate=1)
        self.assertEqual(optimum(case), 22)
        self.assertEqual(optimum(case._replace(rate=9)), 70)
        self.assertEqual(optimum(case._replace(rate=20)), 125)

    def test_fractional_overflow_and_full_detour(self):
        case = generate(6500143, "overflow")
        case = case._replace(
            capacity=16,
            orders=[(0, 1, 6), (0, 2, 20)],
            fees=[10, 18],
            rate=4,
            cost=Fraction(11, 5),
        )
        self.assertEqual(optimum(case), Fraction(184, 5))
        case = generate(6500161, "overflow")._replace(
            count=4,
            capacity=16,
            orders=[(0, 1, 5), (0, 2, 7), (0, 3, 20)],
            arcs=((0, 1), (0, 2), (0, 3), (1, 3), (2, 3)),
            fees=[10, 8, 7],
            rate=4,
            cost=Fraction(16, 5),
        )
        self.assertEqual(optimum(case), 31)
        self.assert_highs_optimum(mps(case), 31)
        self.assertEqual(optimum(case._replace(fees=[1, 1, 1])), Fraction(79, 5))

    def test_reference_methods_and_random_inputs(self):
        cases = {r["name"]: r for r in references()}
        self.assertEqual(
            Counter(r["status"] for r in cases.values()), {"opt": 1797, "inf": 267}
        )
        seen = set()
        for row in cases.values():
            key = (row["method"], row["status"])
            if key not in seen:
                model, text = instance(row)
                self.assertIsNone(model.cost)
                self.assertTrue(text)
                with self.assertRaises(ValueError):
                    optimum(model)
                seen.add(key)
        self.assertEqual(len(seen), 10)
        for name, value in [
            ("harder-renew-39829394", 81),
            ("harder-renew-39829422", 64),
            ("densewide-canal-339928474", Fraction(60645, 1520)),
            ("densewide-canal-339928497", Fraction(1427, 25)),
        ]:
            self.assertAlmostEqual(float(cases[name]["objective"]), float(value))
            instance(cases[name])

    def test_reference_and_input_tampering(self):
        first = next(references())
        with self.assertRaisesRegex(ValueError, "changed shipment input"):
            instance(dict(first, sha256="0" * 64))
        header, row = DATA.read_text().splitlines()[:2]
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "bad.tsv"
            for bad in [
                row + "\n" + row,
                row.replace(first["name"], "bad-chain-99"),
                row.replace(first["method"], "unknown"),
                row.replace(first["sha256"], "x" * 64),
                row.replace(first["objective"], "nan"),
                row.replace(
                    "\t" + first["bound"] + "\t" + first["method"],
                    "\t0\t" + first["method"],
                ),
                row.replace("\topt\t", "\tinf\t"),
            ]:
                source.write_text(f"{header}\n{bad}\n")
                with self.subTest(bad=bad), self.assertRaises(ValueError):
                    list(references(source))

    def test_fresh_and_pinned_panels(self):
        for panel, num in [
            ("shipments", len(SUITES)),
            ("shipment-crossings", len(CROSSINGS)),
        ]:
            self.assertEqual(len(list(generated(81721, 1, panel))), num)
        cases = inputs("shipment-sample")
        first = cases[0][0]
        self.assertNotIn("original", first)
        with TemporaryDirectory() as tmp:
            original, variant, _ = prepare(first, Path(tmp), "mixed-origins", 314159)
            self.assertEqual(original.read_text(), instance(first)[1])
            self.assertNotEqual(variant.read_text(), original.read_text())
        for check in [False, True]:
            _, selected, _ = selection(
                argparse.ArgumentParser(),
                ["--panel", "shipment-sample", "--only", first["name"]],
                replay=check,
            )
            self.assertEqual(selected, cases[:1])

    def test_reference_replay_matches_both_formulations(self):
        row = next(references())
        for method in ["routes", "ordered", "mps"]:
            result = replay(dict(row, method=method), 5)
            self.assertTrue(result[-1], result)


if __name__ == "__main__":
    unittest.main()
