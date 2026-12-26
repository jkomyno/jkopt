# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Controls for the LP certificate and timing audit."""

import csv
import gzip
import hashlib
import io
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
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
    def test_hash_covers_the_original_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            for suffix, key, data in (
                (".mps", "mps_sha256", MODEL.encode()),
                (".mps.gz", "sha256", gzip.compress(MODEL.encode())),
            ):
                case = {"name": "a", key: hashlib.sha256(data).hexdigest()}
                source = path / ("a" + suffix)
                source.write_bytes(data)
                self.assertEqual(replay_infeas.archive(path, case), MODEL.encode())
                source.write_bytes(data + b"\n")
                with self.assertRaisesRegex(ValueError, "archive hash mismatch"):
                    replay_infeas.archive(path, case)

    def test_paired_orders_and_distinct_witnesses(self):
        def proof(binary, case, mps, directory, seconds, build, **kwargs):
            self.assertEqual(case["subset"], "primal")
            self.assertEqual(case["n_vars"], case["cols"])
            (directory / "witness").write_text(binary.name)
            return {"rust_replay": "infeasible", "build": build, "error": "-"}

        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "points"
            args = [
                "replay",
                "old",
                "new",
                "--netlib",
                "--only",
                "klein1",
                "--rounds",
                "2",
                "--witnesses",
                str(dest),
                "--seconds",
                "3",
                "30",
            ]
            out = io.StringIO()
            with (
                patch.object(sys, "argv", args),
                patch.object(replay_infeas, "archive", return_value=b""),
                patch.object(replay_infeas, "trial", side_effect=proof),
                redirect_stdout(out),
                redirect_stderr(io.StringIO()),
            ):
                self.assertEqual(replay_infeas.main(), 0)
            rows = list(csv.DictReader(out.getvalue().splitlines(), delimiter="\t"))
            self.assertEqual([r["build"] for r in rows], ["0", "1", "1", "0"])
            self.assertEqual([r["position"] for r in rows], ["1", "2", "1", "2"])
            self.assertEqual(len(list(dest.iterdir())), 4)
            self.assertEqual((dest / "klein1-0-2.tsv").read_text(), "old")

    def trial(
        self,
        elapsed=100,
        witness=WITNESS,
        reference="dual",
        marker=True,
        model_text=MODEL,
    ):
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
