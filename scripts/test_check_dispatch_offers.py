import io
import unittest

from check_dispatch_offers import replay

TRACE = """shares 2 2 2 0
charge 0 1 2 0 -5e-324
charge 3 2 7 3 0
root 1 1 10 100
curve 2 4 3
knot 6 16
knot 4 11
knot 0 0
unit 0 13 2
capacity 1
capacity 3
"""


class OfferChecks(unittest.TestCase):
    def test_exact_capacity_match_includes_the_knot(self):
        counts = replay(io.StringIO(TRACE))
        self.assertEqual(counts["margin"], 0)
        self.assertEqual(counts["tightened"], 1)
        self.assertEqual(counts["baseline"], 2)
        self.assertEqual(counts["unpriced"], 2)
        self.assertEqual(counts["queries"], 2)

    def test_rejects_a_one_ulp_excess(self):
        trace = TRACE.replace("2 7 3", "2 7.000000000000001 3")
        with self.assertRaisesRegex(ValueError, "exceeds"):
            replay(io.StringIO(trace))

    def test_free_capacity_is_not_charged_even_with_spare_cost(self):
        for invalid in ("charge 4 2 7 3 1", "charge 4 1 3 3 0"):
            trace = TRACE.replace("charge 3 2 7 3 0", invalid)
            with self.assertRaisesRegex(ValueError, "baseline or unpriced"):
                replay(io.StringIO(trace))

    def test_ceiling_must_hold_for_every_offer(self):
        for old, new in (
            ("unit 0 13", "unit 0 13.000000000000002"),
            ("capacity 3", "capacity 5"),
        ):
            with self.assertRaisesRegex(ValueError, "overstated"):
                replay(io.StringIO(TRACE.replace(old, new)))

    def test_capacity_floors_include_the_shifted_demand(self):
        # The second offer leaves demand 2. Capacity 4 costs 11,
        # so the conditional lower bound is 10 + 11 - 2*2 = 17.
        trace = (
            TRACE.replace("root 1", "conditional 1")
            .replace("capacity 1", "offer 13 1")
            .replace("capacity 3", "offer 17 3")
        )
        self.assertEqual(replay(io.StringIO(trace))["conditional"], 2)
        with self.assertRaisesRegex(ValueError, "at this capacity"):
            replay(io.StringIO(trace.replace("17 3", "17.000000000000004 3")))
        with self.assertRaisesRegex(ValueError, "offer"):
            replay(io.StringIO(trace.replace("17 3", "3")))

    def test_only_the_target_is_needed_when_capacity_is_insufficient(self):
        trace = (
            TRACE.replace("root 1", "conditional 1")
            .replace("capacity 1", "offer 13 3")
            .replace("capacity 3", "offer 150 0")
        )
        self.assertEqual(replay(io.StringIO(trace))["queries"], 2)
        with self.assertRaisesRegex(ValueError, "at this capacity"):
            replay(io.StringIO(trace.replace("150 0", "150 3")))

    def test_rejects_incomplete_or_unordered_records(self):
        for trace in (
            TRACE.replace("knot 4 11", "knot 6 11"),
            TRACE.replace("knot 4 11", "knot 4 16"),
            TRACE.replace("capacity 3\n", ""),
            TRACE.replace("unit 0", "unit 1"),
            TRACE.replace("shares 2", "shares 3"),
            "",
        ):
            with self.assertRaises(ValueError):
                replay(io.StringIO(trace))


if __name__ == "__main__":
    unittest.main()
