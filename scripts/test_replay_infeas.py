# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Controls for the LP certificate and timing audit."""

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import replay_infeas

MODEL = """NAME          EXAMPLE
ROWS
 N  OBJ
 E  BALANCE
COLUMNS
    X         BALANCE   1
    Y         BALANCE   1e-12
    Z         OBJ       -1
RHS
    RHS1      BALANCE   0.5
ENDATA
"""

WITNESS = "q\t0\t2\nx\t0\t1\nd\t2\t1\n"


class Replay(unittest.TestCase):
    def trial(self, elapsed=100, witness=WITNESS, reference="dual", marker=True, model_text=MODEL):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            model = directory / "test.mps"
            model.write_text(model_text)
            case = {
                "name": "example",
                "subset": reference,
                "n_vars": 3,
                "n_cons": 1,
                "nnz": 2,
            }
            (directory / "marker").write_text("unbounded")

            def worker(cmd, **kwargs):
                if marker:
                    cmd[-2].write_text("unbounded")
                cmd[-1].write_text(witness)
                output = f"1\t{elapsed}\tUnbounded\t1\t0\t0\t0\thsd\n"
                return subprocess.CompletedProcess(cmd, 0, stdout=output)

            with patch.object(replay_infeas.subprocess, "run", side_effect=worker):
                return replay_infeas.trial(Path("trace"), case, model, directory, 1, 0)

    def test_denominator_and_dropped_coefficient(self):
        row = self.trial()
        self.assertEqual(row["error"], "-")
        self.assertTrue(row["accepted"])
        self.assertEqual(row["margin"], "1")
        self.assertEqual(row["fraction_replay"], "unbounded")
        for extra in ["x\t1\t1\n", "d\t1\t1\n"]:
            row = self.trial(witness=WITNESS + extra)
            self.assertIn("bound violation", row["error"])
            self.assertFalse(row["accepted"])

    def test_large_finite_bounds_block_an_improving_direction(self):
        for bound in ["1e19", "1e20", "1e21", "1.7976931348623157e308"]:
            with self.subTest(bound=bound):
                model = MODEL.replace("ENDATA", f"BOUNDS\n UP BND Z {bound}\nENDATA")
                row = self.trial(model_text=model)
                self.assertIn("bound violation", row["error"])
                self.assertFalse(row["accepted"])

    def test_late_and_disagreeing_proofs_remain_visible(self):
        for row in [self.trial(elapsed=1_000_000_001), self.trial(reference="primal")]:
            self.assertEqual(row["error"], "-")
            self.assertEqual(row["rust_replay"], row["fraction_replay"])
            self.assertFalse(row["accepted"])

    def test_stale_marker_does_not_count(self):
        row = self.trial(marker=False)
        self.assertIn("missing proof marker", row["error"])
        self.assertFalse(row["accepted"])
        self.assertNotIn("rust_replay", row)


if __name__ == "__main__":
    unittest.main()
