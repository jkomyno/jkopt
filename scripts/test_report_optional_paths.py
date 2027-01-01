"""Independent controls for optional paths and multi-day reservations."""

import unittest
from itertools import permutations
from random import Random

import check_optional_paths as paths
from check_milp_forms import GENERATED, generated


def by_permutations(windows, durations, locations):
    """Enumerate every prefix of every possible single-day order."""
    possible = {0}
    for order in permutations(range(len(windows))):
        previous = None
        end = mask = 0
        for i in order:
            if previous is not None:
                distance = locations[i] - locations[previous]
                end += 2 * distance if distance >= 0 else -distance
            lower, upper = windows[i]
            if end > upper:
                break
            end = max(lower, end) + durations[i]
            previous = i
            mask |= 1 << i
            possible.add(mask)
    return possible


class OptionalPaths(unittest.TestCase):
    def test_completion_times_match_every_order(self):
        rng = Random(93871)
        for _ in range(24):
            starts = [rng.randrange(6) for _ in range(6)]
            windows = [(a, a + rng.randrange(9)) for a in starts]
            durations = [rng.randint(1, 4) for _ in starts]
            locations = [rng.randrange(4) for _ in starts]
            self.assertEqual(
                paths.feasible_starts(windows, durations),
                by_permutations(windows, durations, [0] * len(starts)),
            )
            self.assertEqual(
                paths.with_travel(windows, durations, locations),
                by_permutations(windows, durations, locations),
            )

    def test_each_day_can_choose_a_different_order(self):
        case = paths.generate(49107, "rotations")._replace(
            costs=(5, -4),
            windows=[(0, 0), (3, 3), (3, 3), (0, 0)],
            durations=[[3, 2], [1, 3]],
        )
        self.assertEqual(paths.optimum(case), -4)
        later = case._replace(durations=[[3, 2], [1, 4]])
        self.assertEqual(paths.optimum(later), 0)

    def test_two_incompatible_directions_share_one_gate(self):
        # The third selection uses the same switch as the first.
        forward, reverse = (0, 1, 1), (1, 0, 1)
        case = paths.generate(52, "shared")._replace(
            costs=(-4, 8, -5),
            windows=[(0, 1), (0, 1)],
            shifts=[0, 0],
            groups=[(1, (forward,)), (2, (reverse,)), (4, (forward,))],
        )
        self.assertEqual(paths.networks(case), {0, 1, 2, 4, 5})
        self.assertEqual(paths.optimum(case), -1)
        self.assertEqual(paths.mps(case).count(" BV bnd a"), 2)

    def test_variants_keep_their_original_optima(self):
        for suite in paths.NETWORKS + paths.RESERVATIONS:
            case = paths.generate(29194, suite)
            smaller = paths.generate(29194, f"fractional-{suite}")
            self.assertEqual(paths.optimum(case), paths.optimum(smaller))
            if suite in paths.NETWORKS:
                relative = paths.generate(29194, f"relative-{suite}")
                self.assertEqual(paths.optimum(case), paths.optimum(relative))
                self.assertIn("origin", paths.mps(relative))
            else:
                dense = paths.generate(59014, f"dense-{suite}")
                shifted = paths.generate(59014, f"shifted-{suite}")
                self.assertEqual(paths.optimum(dense), paths.optimum(shifted))
                self.assertNotEqual(paths.mps(dense), paths.mps(shifted))

    def test_reflection_changes_one_side_of_each_crossing_pair(self):
        def terms(case):
            columns = paths.mps(case).split("COLUMNS\n")[1].split("RHS\n")[0]
            return {(j, row): float(v) for j, row, v in
                    (line.split() for line in columns.splitlines())}

        for suite in paths.REFLECTED:
            case = paths.generate(15293, suite)
            flipped = paths.generate(15293, f"reflected-{suite}")
            self.assertEqual(paths.optimum(case), paths.optimum(flipped))
            self.assertTrue(0 < flipped.reflected < (1 << len(case.windows)) - 1)
            expected = terms(case)
            for j, row in expected:
                if j.startswith("t") and flipped.reflected >> int(j[1:]) & 1:
                    expected[j, row] *= -1
            self.assertEqual(terms(flipped), expected)

    def test_registered_panels_have_distinct_replay_names(self):
        names = set()
        for panel, suites in paths.PANELS.items():
            self.assertIn(panel, GENERATED)
            cases = list(generated(65307, 1, panel))
            self.assertEqual(len(cases), len(suites))
            for case, audit in cases:
                self.assertNotIn(case["name"], names)
                names.add(case["name"])
                self.assertEqual(case, audit)
                self.assertEqual(case["status"], "opt")
                self.assertTrue(case["original"].endswith("ENDATA\n"))
        with self.assertRaises(ValueError):
            paths.generate(65307, "unknown")
