# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from check_transport import Case, generate, mps, optimum


class Transport(unittest.TestCase):
    def test_fixed_cost_charged_once_and_forbidden_lane_respected(self):
        prices = {(i, j): (1 if i == j else 5, 2) for i in range(2) for j in range(2)}
        case = Case((3, 3), (3, 3), prices, False)
        self.assertEqual(optimum(case), 14)
        self.assertEqual(optimum(case._replace(blocked=True)), 22)
        with self.assertRaises(ValueError):
            optimum(case._replace(supply=(2, 3)))

    def test_enumeration_matches_highs_in_each_order(self):
        import highspy

        with TemporaryDirectory() as work:
            path = Path(work) / "transport.mps"
            for suite in ("setup", "freight", "blocked"):
                for seed in (1764, 1769):
                    case = generate(seed, suite)
                    expected = optimum(case)
                    original = mps(case)
                    for order in ("original", "reverse", 73181):
                        text = mps(case, order)
                        self.assertEqual(sorted(original.splitlines()), sorted(text.splitlines()))
                        path.write_text(text)
                        h = highspy.Highs()
                        h.silent()
                        h.setOptionValue("threads", 1)
                        h.setOptionValue("mip_rel_gap", 0.0)
                        self.assertEqual(h.readModel(str(path)), highspy.HighsStatus.kOk)
                        h.run()
                        self.assertEqual(h.getModelStatus(), highspy.HighsModelStatus.kOptimal)
                        self.assertAlmostEqual(h.getObjectiveValue(), expected, places=7)


if __name__ == "__main__":
    unittest.main()
