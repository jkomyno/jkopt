# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import argparse
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import check_milp_forms as forms
import check_recourse_sample as sample
from check_recourse import Routes, generate, mps
from compare_known_milp import highs_objective


class RecourseChecks(unittest.TestCase):
    def test_numeric_reference_preserves_fractional_flows(self):
        # The cheap route can take 1.5 units. Its setup and the cost of
        # supplying the remaining half together cost 2.5.
        model = Routes(
            {"d": ("E", 2), "cap": ("L", 0)},
            {
                "u": {"d": 1, "cap": 2},
                "v": {"d": 1, "obj": 3},
                "s": {"obj": 1, "cap": -3},
            },
            {"s": None},
            1,
            0,
            0,
        )
        self.assertAlmostEqual(highs_objective(mps(model)), 2.5)

    def test_changing_order_preserves_the_reference(self):
        for suite in ("mixed", "split"):
            for seed in range(9, 12):
                model = generate(seed, suite)
                self.assertEqual(model, generate(seed, suite))
                original = highs_objective(mps(model))
                for order in ("reverse", 683522):
                    self.assertAlmostEqual(highs_objective(mps(model, order)), original)

    def test_pinned_inputs_and_new_families(self):
        first = {}
        names = set()
        panels = {"sample": 3200, "holdout": 640, "stress": 480, "validation": 800}
        self.assertEqual(list(panels), list(sample.GROUPS))
        self.assertEqual(tuple(f"recourse-{k}" for k in panels), forms.RECOURSE)
        for panel, size in panels.items():
            records = list(sample.references(panel))
            self.assertEqual(len(records), size)
            for record in records:
                name = record["name"]
                self.assertNotIn(name, names)
                names.add(name)
                suite, seed = name.rsplit("-", 1)
                first.setdefault(suite, record)
                self.assertEqual(sample.instance(record), mps(sample.vary(suite, int(seed))))
        self.assertEqual(
            set(first), set(sample.BASIC + sample.VARIANTS + sample.EXTRA + sample.STRESS)
        )
        for suite, record in first.items():
            with self.subTest(suite=suite):
                value = highs_objective(sample.instance(record))
                self.assertAlmostEqual(value, float(record["objective"]), places=7)
        with self.assertRaisesRegex(ValueError, "changed recourse input"):
            sample.instance(dict(first["triple"], sha256="0" * 64))

    def test_recurring_costs_use_the_original_coordinates(self):
        for panel, name in (
            ("sample", "triple-2526098"),
            ("stress", "tiered-87394396"),
            ("stress", "discount-87394225"),
            ("stress", "partial-87394465"),
        ):
            with self.subTest(name=name):
                self.check_cost_transfer(panel, name)

    def check_cost_transfer(self, panel, name):
        args, cases, orders = forms.selection(
            argparse.ArgumentParser(),
            [
                "--panel", f"recourse-{panel}", "--only", name,
                "--form", "mixed-prices", "--orders", "97352",
            ],
        )
        self.assertEqual(len(cases), 1)
        case, reference = cases[0]
        self.assertEqual(case["name"], name)
        expected = float(reference["objective"])
        if name == "triple-2526098":
            self.assertAlmostEqual(expected, 122)
        with TemporaryDirectory() as tmp:
            original, variant, _ = forms.prepare(case, Path(tmp), args.form, orders[0])
            self.assertNotEqual(original.read_text(), variant.read_text())
            for path in (original, variant):
                self.assertAlmostEqual(highs_objective(path.read_text()), expected)

    def test_reference_order_and_length_are_checked(self):
        with TemporaryDirectory() as tmp:
            data = Path(tmp) / "changed.tsv"
            lines = sample.DATA.read_text().splitlines()
            for invalid in (
                lines[0:1] + [lines[2], lines[1]] + lines[3:],
                lines[:-1],
                lines + [lines[-1]],
            ):
                data.write_text("\n".join(invalid) + "\n")
                with self.assertRaises(ValueError):
                    list(sample.references("sample", data))


if __name__ == "__main__":
    unittest.main()
