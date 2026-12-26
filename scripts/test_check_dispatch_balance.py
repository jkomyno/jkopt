import io
import unittest

from check_dispatch_balance import replay

# A generator at fixed output one earns one per unit of price.
# The best cost at price one is two and changes by minus the shift.
UNIT = "unit 1 4 1 3 4 16 2 3 2 1 -1 -0.5 -0.25 0.25 0.5 1"
HOUR = "t 0 0 0 1 0 0 1 2 1 0.5 0.25 -0.25 -0.5 -1"
TRACE = f"{UNIT}\nrun 0 1 0 2\n{HOUR}\n"


class BalanceTests(unittest.TestCase):
    def test_six_offsets_and_zero_share_the_same_base(self):
        row = replay(io.StringIO(TRACE))
        self.assertEqual(row["masks"], 1)
        self.assertEqual(row["shifted"], 6)
        self.assertEqual(row["min_price_margin"], 0)
        self.assertEqual(row["min_run_margin"], 0)

    def test_rejects_an_overstated_shift_or_interval(self):
        for row in (
            TRACE.replace("-1\n", "-0.9999999999999999\n"),
            TRACE.replace("run 0 1 0 2", "run 0 1 0 2.0000000000000004"),
            TRACE.replace("1 2 1 0.5", "1 2.0000000000000004 1 0.5"),
        ):
            with self.subTest(row=row), self.assertRaises(ValueError):
                replay(io.StringIO(row))

    def test_check_interior_minimum_in_addition_to_endpoints(self):
        # At price three the cost at either endpoint is about zero.
        # Producing halfway through the range costs about minus two.
        interior = "t 0 0 4 3 0 0 3 -2.01 -10 -10 -10 -10 -10 -10"
        trace = f"{UNIT}\nrun 0 1 0 -3\n{interior}\n"
        self.assertGreater(replay(io.StringIO(trace))["min_price_margin"], 0)
        with self.assertRaisesRegex(ValueError, "hourly minimum"):
            replay(io.StringIO(trace.replace("-2.01", "-1.99")))

    def test_ramp_and_startup_charged_once(self):
        # Two hours at prices 2 and 0, with multiplier 1 between them.
        # The base costs are 1 and 3. Deduct a rise of two rounded up.
        unit = UNIT.replace("unit 1", "unit 3").replace("3 2 1 -1", "3 2 0 -1")
        first = HOUR.replace("1 0 0 1 2", "1 0 1 2 1")
        second = HOUR.replace("t 0", "t 1").replace("1 0 0 1 2", "1 1 0 0 3")
        trace = f"{unit}\nrun 0 2 1 3.99\n{first}\n{second}\n"
        row = replay(io.StringIO(trace))
        self.assertEqual(row["ramped"], 1)
        self.assertEqual(row["periods"], 2)
        for edited in (
            trace.replace("3.99", "4"),
            trace.replace("run 0 2 1", "run 0 2 0"),
            trace.replace("1 1 0 0 3", "1 0 0 1 2"),
        ):
            with self.subTest(trace=edited), self.assertRaises(ValueError):
                replay(io.StringIO(edited))

    def test_invalid_or_incomplete_traces_fail_closed(self):
        for text in (
            "",
            UNIT,
            HOUR,
            TRACE + UNIT,
            TRACE[:-6],
            TRACE.replace("unit 1", "unit 3"),
            TRACE.replace("run 0 1", "run 0 65"),
            TRACE.replace("unit 1", "unit -1"),
            TRACE.replace("t 0", "t 2"),
            TRACE.replace("1 0 0 1 2", "1 0 0 0 2"),
            TRACE.replace("1 0 0 1 2", "1 0 0.5 1.5 1.5"),
        ):
            with self.subTest(trace=text), self.assertRaises(ValueError):
                replay(io.StringIO(text))


if __name__ == "__main__":
    unittest.main()
