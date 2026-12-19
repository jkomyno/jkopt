"""Negative controls for every saved proof, using the pinned benchmark cache."""

import json
import unittest

from grid_certificate import PROOFS, check


class GridTest(unittest.TestCase):
    def test_witnesses(self):
        with PROOFS.open() as stream:
            for proof in map(json.loads, stream):
                with self.subTest(model=proof["name"]):
                    check(proof)
                    with self.assertRaisesRegex(ValueError, "integer data"):
                        check(dict(proof, dx=0))
                    if proof["dx"] > 1:
                        with self.assertRaisesRegex(ValueError, "insufficient divisor"):
                            check(dict(proof, weights=[]))
                    # An equivalent scaled-up primal is still optimal, but
                    # its unreduced denominator cannot be minimal.
                    with self.assertRaisesRegex(ValueError, "insufficient divisor"):
                        check(dict(proof, x=[2*v for v in proof["x"]],
                                   dx=2*proof["dx"], modulus=2*proof["modulus"],
                                   weights=[[i, 2*w] for i, w in proof["weights"]]))


if __name__ == "__main__":
    unittest.main()
