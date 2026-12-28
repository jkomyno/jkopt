# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest

from prove_periods import Arc, audit, prove


class PeriodProof(unittest.TestCase):
    def setUp(self):
        # The two leaves lie zero to two steps from the root, but
        # must have distinct phases. Either leaf may be the cheaper one.
        self.arcs = [Arc(0, 1, 0, 2, 3), Arc(0, 2, 0, 2, 4), Arc(1, 2, 1, 4, 5)]
        self.args = (self.arcs, 5, [-2, 1, 1], [-2, 1, 1, 5, 5, 0])

    def test_both_intervals_must_prove_the_cutoff(self):
        self.assertEqual(prove(1, *self.args), (3, 2, 0))
        with self.assertRaisesRegex(ValueError, "unclosed"):
            prove(2, *self.args)

    def test_wrong_sign_or_insufficient_bound_is_rejected(self):
        lo, hi = [0, 0, 1], [2, 2, 2]
        audit([2, 0, 1], self.arcs, lo, hi, [-2, 1, 1], 1)
        for y, target in [([2, 0, -1], 1), ([2, 0, 1], 2), ([0, 0, 0], 0)]:
            with self.assertRaisesRegex(ValueError, "invalid integer"):
                audit(y, self.arcs, lo, hi, [-2, 1, 1], target)


if __name__ == "__main__":
    unittest.main()
