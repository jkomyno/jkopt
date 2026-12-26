import tempfile
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random

from prove_proportions import counts, covers, read, vectors, verify_point


class LoadSplits(unittest.TestCase):
    def test_exact_covers_against_assignments(self):
        for seed in range(60):
            rng = Random(seed)
            m = 2 + seed % 3
            jobs = 3 + seed % 4
            weights = [[rng.randrange(7) for _ in range(jobs)] for _ in range(m)]
            caps = [rng.randrange(1, jobs + 1) for _ in range(m)]
            parts = [rng.randrange(1, 5) for _ in range(m)]
            limit = rng.randint(0, 40)
            expected = []
            for placement in product(range(m), repeat=jobs):
                if any(placement.count(i) > c for i, c in enumerate(caps)):
                    continue
                loads = [sum(w for j, w in enumerate(row) if placement[j] == i)
                         for i, row in enumerate(weights)]
                loss = sum(abs(v * sum(parts) - p * sum(loads))
                           for v, p in zip(loads, parts, strict=True))
                if loss <= limit:
                    expected.append(tuple(sum(1 << j for j, v in enumerate(placement) if v == i)
                                          for i in range(m)))
            tasks = vectors(weights, caps, parts, limit)
            with self.subTest(seed=seed):
                self.assertCountEqual(covers(weights, caps, tasks), expected)

    def test_zero_weight_does_not_remove_larger_subsets(self):
        self.assertEqual(counts([0, 2, 0], 2), {0: 0b111, 2: 0b110})
        self.assertEqual(counts([0, 0], 0), {0: 1})
        self.assertCountEqual(covers([[0, 0], [0, 0]], [1, 1], [(0, 0)]),
                              [(1, 2), (2, 1)])

    def test_relaxed_vector_reuses_a_job(self):
        weights = [[2, 1], [2, 3]]
        tasks = list(vectors(weights, [1, 1], [1, 1], 0))
        self.assertEqual(tasks, [(2, 2)])
        self.assertEqual(list(covers(weights, [1, 1], tasks)), [])

    def test_wrong_archive(self):
        with self.assertRaisesRegex(ValueError, "unexpected mad"):
            read(b"NAME mad\n")

    def test_reject_different_assignment_or_cost(self):
        with tempfile.TemporaryDirectory() as tmp:
            point = Path(tmp) / "point.tsv"
            residuals = [Q(1, 2), Q(-1, 4), *[Q(0)] * 8]
            values = {1: 1, 211: .5, 202: .25}

            def check():
                point.write_text("".join(f"X{j}\t{values.get(j, 0)}\n" for j in range(1, 221)))
                return verify_point(point, {1}, residuals)

            self.assertEqual(check(), 0)
            values[1] = .999999999
            with self.assertRaisesRegex(ValueError, "switches"):
                check()
            values[1] = 1
            values[211] += .2
            with self.assertRaisesRegex(ValueError, "deviations"):
                check()
            values[201] = .2
            with self.assertRaisesRegex(ValueError, "deviations"):
                check()


if __name__ == "__main__":
    unittest.main()
