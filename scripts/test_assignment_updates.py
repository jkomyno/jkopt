# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Small independent checks for changing assignment objectives."""

import io
import itertools
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

import assignment_updates


class Updates(unittest.TestCase):
    def generate(self, levels):
        args = [
            "assignment_updates", "--size", "5", "--seed", "765417",
            "--pairs", "4", "--levels", str(levels),
        ]
        output = io.StringIO()
        with patch("sys.argv", args), redirect_stdout(output):
            assignment_updates.main()
        return output.getvalue().splitlines()

    def test_integer_references_match_all_permutations(self):
        for levels in (32, 65536):
            lines = self.generate(levels)
            self.assertEqual(lines, self.generate(levels))
            self.assertEqual(len(set(lines)), 4)
            for line in lines:
                scale, expected, *costs = map(int, line.split())
                self.assertEqual(scale, levels)
                self.assertEqual(len(costs), 25)
                self.assertTrue(all(1 <= v <= scale for v in costs))
                best = min(
                    sum(costs[5 * i + j] for i, j in enumerate(order))
                    for order in itertools.permutations(range(5))
                )
                self.assertEqual(expected, best)


if __name__ == "__main__":
    unittest.main()
