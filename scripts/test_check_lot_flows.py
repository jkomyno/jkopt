# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from check_lot_flows import Plan, generate, mps, optimum
from generate_lots import STORAGE, Period, periods
from generate_lots import optimum as lot_cost


class LotTest(unittest.TestCase):
    def test_existing_lot_panel(self):
        for n in (4, 8, 16, 32, 64, 128):
            stages = periods(n)
            plan = Plan(tuple(stages), (STORAGE,) * n, False, False, False)
            self.assertEqual(optimum(plan), lot_cost(stages))

    def test_carry_meets_later_demand_at_one_setup(self):
        stages = (Period(0, 8, 23, 3, 2), Period(6, 0, 9, 0, 1))
        plan = Plan(stages, (6, 0), True, True, False)
        self.assertEqual(optimum(plan), 23 + 6 * (3 + 2))
        with self.assertRaisesRegex(ValueError, "no feasible"):
            optimum(plan._replace(storage=(5, 0)))

    def test_order_changes_do_not_change_rows(self):
        for suite in ("wide", "cumulative", "combined"):
            case = generate(619201, suite)
            lines = [mps(case, k) for k in (None, "reverse", 942311)]
            self.assertEqual(len(set(lines)), 3)
            for text in lines:
                self.assertEqual(
                    sorted(text.splitlines()), sorted(lines[0].splitlines())
                )

    def test_combinations_match_highs(self):
        import highspy

        with TemporaryDirectory() as work:
            for i, order in enumerate((None, "reverse", 942311)):
                for suite in ("narrow", "wide", "cumulative", "combined"):
                    with self.subTest(suite=suite, order=order):
                        case = generate(619200 + i, suite)
                        f = Path(work) / "plan.mps"
                        f.write_text(mps(case, order))
                        h = highspy.Highs()
                        h.setOptionValue("output_flag", False)
                        h.setOptionValue("threads", 1)
                        h.setOptionValue("mip_rel_gap", 0.0)
                        self.assertEqual(h.readModel(str(f)), highspy.HighsStatus.kOk)
                        h.run()
                        self.assertEqual(
                            h.getModelStatus(), highspy.HighsModelStatus.kOptimal
                        )
                        self.assertAlmostEqual(
                            h.getObjectiveValue(), optimum(case), places=6
                        )


if __name__ == "__main__":
    unittest.main()
