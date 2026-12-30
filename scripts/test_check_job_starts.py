# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from itertools import permutations

from check_job_starts import SUITES, generate, mps, optimum
from test_compare_known_milp import KnownOptimum


def cost(case, sequence):
    time, result = 0, 0
    for j in sequence:
        start = max(case.release[j], time)
        time = start + case.length[j]
        result += start + max(0, start - case.due[j])
    return result


class JobStarts(KnownOptimum):
    def test_explicit_permutations_and_two_cost_encodings(self):
        for seed in range(7035, 7039):
            case = generate(seed, "shared")
            prices = (cost(case, p) for p in permutations(range(len(case.length))))
            self.assertEqual(optimum(case), min(prices))
            if len(case.length) <= 6:
                for style in SUITES:
                    for total in (False, True):
                        other = case._replace(style=style, aggregate=total)
                        self.assert_highs_optimum(mps(other, 713922), optimum(case))


if __name__ == "__main__":
    unittest.main()
