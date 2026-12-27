# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from check_ordered_assignments import generate, mps, optimum


class OrderedAssignments(unittest.TestCase):
    def test_equal_orders_allow_a_cheaper_disconnected_pair(self):
        for seed in range(5):
            case = generate(seed, "split")
            whole = optimum(case._replace(split=False))
            self.assertLess(optimum(case), whole)

    def test_input_orders_and_enumeration_agree_with_highs(self):
        import highspy

        with TemporaryDirectory() as work:
            for suite in ("dense", "sparse", "split"):
                case = generate(31276, suite)
                expected = optimum(case)
                original = mps(case)
                for order in ("original", "reverse", 83196):
                    text = mps(case, order)
                    self.assertEqual(sorted(original.splitlines()), sorted(text.splitlines()))
                    path = Path(work) / "sequence.mps"
                    path.write_text(text)
                    h = highspy.Highs()
                    h.setOptionValue("output_flag", False)
                    h.setOptionValue("threads", 1)
                    h.setOptionValue("mip_rel_gap", 0.0)
                    self.assertEqual(h.readModel(str(path)), highspy.HighsStatus.kOk)
                    h.run()
                    self.assertEqual(h.getModelStatus(), highspy.HighsModelStatus.kOptimal)
                    self.assertAlmostEqual(h.getObjectiveValue(), expected, places=7)


if __name__ == "__main__":
    unittest.main()
