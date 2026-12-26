"""Negative controls for the fixed-schedule price audit."""

from io import StringIO
import unittest

from check_dispatch_prices import audit

# One unit supplies one load at minimum, with fixed cost three and startup two.
TRACE = """checked 5 6 8 1 1
price 1 1
run 0 0 1 1 1 3 1 2 1 1 2 2 0
hour 0 1 0
"""


class PriceChecks(unittest.TestCase):
    def test_exact_cost_and_startup(self):
        row, = audit(StringIO(TRACE))
        self.assertEqual((row["margin"], row["min_run_margin"]), (0., 0.))

    def test_invalid_claims(self):
        for old, new in (("5", "5.000000000000001"), ("2 2 0", "2 2.001 0"),
                         ("hour 0 1 0", "hour 0 1 1"), ("hour 0 1 0", ""),
                         ("checked", "unchecked"), ("0 0 1", "0 0 2")):
            with self.subTest(old=old), self.assertRaises(ValueError):
                audit(StringIO(TRACE.replace(old, new, 1)))


if __name__ == "__main__":
    unittest.main()
