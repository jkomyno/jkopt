# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Assignment calibration and accounting controls without hardware dependencies."""

from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from compare_assignment_sessions import batches, choose, record


def training():
    return {(n, 32, 4, name): [time] * 5 for n in (128, 512)
            for name, time in (("cpu", .1), ("metal", .05))}


class Calibration(unittest.TestCase):
    def test_require_matched_work_and_no_extrapolation(self):
        for size, levels, count in ((64, 32, 4), (708, 32, 4), (192, 65536, 4), (192, 32, 1)):
            self.assertEqual(choose(training(), size, levels, count), "cpu")
        self.assertEqual(choose(training(), 192, 32, 4), "metal")
        self.assertEqual(choose(training(), 192, 32, 4, "cpu"), "cpu")
        self.assertEqual(choose({}, 192, 32, 4, "metal"), "metal")

    def test_misses_noise_and_outliers(self):
        for timings in ([.01] * 4, [.01] * 4 + [None], [.091] * 5, [.01] * 2 + [.2] * 3):
            data = training()
            data[128, 32, 4, "metal"] = timings
            self.assertEqual(choose(data, 192, 32, 4), "cpu")

    def test_require_the_farther_neighbor_to_agree(self):
        data = training()
        data[128, 32, 4, "metal"] = [.12] * 5
        self.assertEqual(choose(data, 448, 32, 4), "cpu")
        self.assertEqual(choose(data, 512, 32, 4), "metal")
        data = training()
        data[512, 32, 4, "metal"][-1] = None
        self.assertEqual(choose(data, 160, 32, 4), "cpu")
        self.assertEqual(choose(data, 160, 32, 4, "metal"), "metal")

    def test_total_includes_audit_and_rejects_mismatches(self):
        row = dict(size="8", mode="session", round="0", device="cpu:1", precision="f64",
                   status="Optimal", checked="true", violation="0", objective_error="0",
                   microseconds="1000", audited_microseconds="2000")
        self.assertEqual(record(row, 8, 0, "cpu"), .002)
        with self.assertRaises(ValueError):
            record(row, 8, 1, "cpu")
        for field, invalid in (("objective_error", "1e-8"), ("violation", "nan"),
                               ("audited_microseconds", "3000001"), ("checked", "false")):
            self.assertIsNone(record({**row, field: invalid}, 8, 0, "cpu"))
        metal = dict(row, total_s=".005", gap="0.00001")
        self.assertEqual(record(metal, 8, 0, "metal"), .005)
        self.assertIsNone(record(dict(metal, gap="0.0002"), 8, 0, "metal"))

    def test_freeze_choices_before_new_prices(self):
        options = SimpleNamespace(cpu="cpu", metal="metal", train=[4, 8], test=[5, 6],
                                  levels=[32], lengths=[1, 4], seed=0, device="auto", rounds=5)

        def fake_measure(binary, device, file, size, pairs):
            self.assertEqual(binary, device)
            self.assertEqual(len(file.read_text().splitlines()), pairs)
            if device == "metal":
                if size in options.test:
                    return [None] * pairs, .4, "Rejected"
                return [.15, .01, .01, .01], .6, "Checked"
            return [.1] * pairs, .5, "Checked"

        with tempfile.TemporaryDirectory() as work, patch(
                "compare_assignment_sessions.measure", side_effect=fake_measure):
            rows = list(batches(options, Path(work) / "prices"))
        seeds = {row["seed"] for row in rows}
        self.assertEqual(len(seeds), 20)
        held = [row for row in rows if row["phase"] == "test"]
        self.assertEqual(len(held), 40)
        for row in held:
            self.assertEqual(row["choice"], "cpu" if row["count"] == 1 else "metal")
            self.assertEqual(row["process_choice"], "" if row["count"] == 1 else "cpu")
            if row["device"] == "metal":
                self.assertEqual(row["checked"], 0)
                self.assertIsNone(row["seconds"])

    def test_explicit_device_does_not_run_calibration(self):
        options = SimpleNamespace(cpu=None, metal="metal", train=[8], test=[5],
                                  levels=[32], lengths=[2], seed=0, device="metal", rounds=1)
        with tempfile.TemporaryDirectory() as work, patch(
                "compare_assignment_sessions.measure",
                return_value=([.04, .03], .12, "Checked")) as runner:
            row, = batches(options, Path(work) / "prices")
        runner.assert_called_once()
        self.assertEqual(row["choice"], "metal")
        self.assertEqual(row["process_choice"], "metal")


if __name__ == "__main__":
    unittest.main()
