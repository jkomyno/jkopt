"""Controls for the exact capacity and price checks."""

import unittest
from io import StringIO

from check_dispatch_arcs import check_arcs

# Each hour costs 3 at minimum. Subtract a premium of 1 in the first
# period only. The second period still needs physical capacity.
TRACE = """arc 0 2 0 2 1 1 1 1 0 0 3 2 1 0 5 2 0
slot 0 0 0 0
slot 0 1 0 0
peak 0 1 1
peak 1 0 2
"""


class ArcTests(unittest.TestCase):
    def test_exact_margin(self):
        (row,) = check_arcs(StringIO(TRACE))
        self.assertEqual(row["capacities"], 2)
        self.assertEqual(row["unpriced"], 1)
        self.assertEqual(row["margin"], 0)

    def test_invalid_claims(self):
        for old, new in (
            ("5 2 0", "5.000000000000001 2 0"),
            ("peak 1 0 2", "peak 1 0 1.99"),
            ("peak 0 1", "peak 0 -1"),
            ("peak 1", "peak 0"),
            ("slot 0 1", "slot 0 .99"),
            ("slot 0 1 0 0", "slot 0 1 0 1"),
            ("peak 1 0 2", ""),
            ("arc ", ""),
        ):
            with self.subTest(old=old), self.assertRaises(ValueError):
                check_arcs(StringIO(TRACE.replace(old, new, 1)))


if __name__ == "__main__":
    unittest.main()
