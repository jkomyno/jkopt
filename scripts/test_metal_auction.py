"""Check the Metal assignment binary on exact small optima and bad inputs."""

import csv
from io import StringIO
from itertools import permutations, product
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


def record(size, levels, costs):
    optimum = min(
        sum(costs[i * size + j] for i, j in enumerate(order))
        for order in permutations(range(size))
    )
    return f"{levels} {optimum} " + " ".join(map(str, costs))


binary = None
if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: test_metal_auction.py BINARY")
    binary = Path(sys.argv.pop(1)).resolve(strict=True)


@unittest.skipUnless(binary, "pass the compiled Metal auction executable")
class Auction(unittest.TestCase):
    def run_batch(self, size, lines, cold=False):
        with tempfile.TemporaryDirectory() as root:
            data = Path(root) / "costs"
            data.write_text("\n".join(lines) + "\n")
            command = [
                str(binary), "--updates", "--size", str(size), "--pairs", str(len(lines)),
                "--cost-file", str(data),
            ]
            if not cold:
                command.append("--session-only")
            process = subprocess.run(command, capture_output=True, text=True, timeout=60)
            rows = list(csv.DictReader(StringIO(process.stdout), delimiter="\t"))
            return process.returncode, rows

    def check_batch(self, size, lines, cold=False):
        code, rows = self.run_batch(size, lines, cold)
        self.assertEqual(code, 0, [r for r in rows if r["checked"] != "true"])
        modes = ["cold", "session"] if cold else ["session"]
        self.assertCountEqual(
            [(int(row["round"]), row["mode"]) for row in rows],
            list(product(range(len(lines)), modes)),
        )
        for row in rows:
            levels, optimum, _ = lines[int(row["round"])].split(" ", 2)
            self.assertEqual(row["checked"], "true")
            self.assertEqual(row["status"], "Optimal")
            self.assertEqual(float(row["objective"]), int(optimum) / int(levels))
            self.assertEqual(float(row["gap"]), 0)
            self.assertLess(int(row["rounds"]), 8192)

    def test_tied_prices(self):
        lines = [
            record(2, levels, values)
            for levels in (32, 65536)
            for values in product([1, 2, levels], repeat=4)
        ]
        self.check_batch(2, lines)

    def test_changed_cost_scale_and_one_tick_differences(self):
        rng = random.Random(301726)
        for size in (3, 5, 7):
            lines = []
            for levels in (32, 65536) * 4:
                costs = [rng.choice([1, 2, levels - 1, levels]) for _ in range(size**2)]
                lines.append(record(size, levels, costs))
            self.check_batch(size, lines, cold=True)

    def test_simd_and_increment_boundaries(self):
        for size in (31, 32, 33, 511, 512, 513, 768):
            lines = []
            for levels in (32, 65536):
                # Each row has a unique minimum in a distinct column.
                costs = ["2"] * size**2
                for i in range(size):
                    costs[i * size + size - 1 - i] = "1"
                lines.append(f"{levels} {size} " + " ".join(costs))
            self.check_batch(size, lines)

    def test_wrong_optimum(self):
        code, rows = self.run_batch(2, ["32 3 1 32 32 1"])
        self.assertEqual(code, 1)
        self.assertEqual(rows[0]["status"], "Rejected")
        self.assertEqual(float(rows[0]["objective_error"]), 1 / 32)

    def test_invalid_input(self):
        for line in ("31 2 1 1 1 1", "32 2 1 1 1", "32 2 1 1 1 1 1", "32 2 1 1 1 0",
                     "32 2 1 1 1 33", "65536 2 1 1 1 -1", "65536 2 1 1 1 1.5"):
            with self.subTest(line=line):
                code, rows = self.run_batch(2, [line])
                self.assertEqual(code, 2)
                self.assertEqual(rows, [])


if __name__ == "__main__":
    unittest.main()
