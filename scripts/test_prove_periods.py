# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import io
import unittest
from unittest.mock import patch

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

    def test_saved_tree_replays_without_an_optimizer(self):
        record = io.StringIO()
        counts = prove(1, *self.args, record=record)
        proof = record.getvalue()
        with patch("prove_periods.h.Highs", side_effect=AssertionError):
            self.assertEqual(prove(1, *self.args, replay=io.StringIO(proof)), counts)
            with self.assertRaisesRegex(ValueError, "invalid integer"):
                prove(2, *self.args, replay=io.StringIO(proof))

    def test_both_children_and_the_input_gap_are_required(self):
        good = ["S 2 -1", "B 1:2 2:-1", "B 0:2 1:0 2:1"]
        self.assertEqual(prove(1, *self.args, replay=good), (3, 2, 0))
        for bad in (
            [],
            good[:-1],
            [*good, "B"],
            ["S -1 -1", *good[1:]],
            ["S 3 -1", *good[1:]],
            ["S 2 0", *good[1:]],
            ["S 2 -1 0", *good[1:]],
            ["", *good],
            ["unknown"],
            [good[0], "R 1:2 2:-1", good[2]],
            [good[0], "B 1:2 2:1", good[2]],
            [*good[:2], "B 0:2 2:1"],
            [*good[:2], "B 0:2 0:2 1:0 2:1"],
            [*good[:2], "B 0:2 1:0 2:1 3:0"],
            [*good[:2], "B -1:2 1:0 2:1"],
            [*good[:2], "B 0:2 1:0 2:1.0"],
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                prove(1, *self.args, replay=bad)

    def test_multiplier_shape_and_integrality_are_required(self):
        for rows in ([2, 0], [2, 0, 1, 0], [2, 0, 1.25]):
            with self.assertRaises(ValueError):
                audit(rows, self.arcs, [0, 0, 1], [2, 2, 2], [-2, 1, 1], 1)

    def test_wrong_sign_or_insufficient_bound_is_rejected(self):
        lo, hi = [0, 0, 1], [2, 2, 2]
        audit([2, 0, 1], self.arcs, lo, hi, [-2, 1, 1], 1)
        for y, target in [([2, 0, -1], 1), ([2, 0, 1], 2), ([0, 0, 0], 0)]:
            with self.assertRaisesRegex(ValueError, "invalid integer"):
                audit(y, self.arcs, lo, hi, [-2, 1, 1], target)


if __name__ == "__main__":
    unittest.main()
