"""Check the heap trace accounting without requiring macOS."""

import unittest

from netlib_heap import node_limit_iterations, summarize


class HeapTest(unittest.TestCase):
    def test_fixed_work_requires_requested_node_limit(self):
        report = "status  NodeLimit\nnodes  2\niterations  31\n"
        self.assertEqual(node_limit_iterations(report, 2), 31)
        for bad in (
            report.replace("NodeLimit", "Optimal"),
            report.replace("nodes  2", "nodes  1"),
            report.split("iterations")[0],
        ):
            with self.assertRaises(ValueError):
                node_limit_iterations(bad, 2)

    def test_early_optimality_is_opt_in_and_still_requires_complete_counts(self):
        report = "status  Optimal\nnodes  0\niterations  0\n"
        self.assertEqual(node_limit_iterations(report, 2, allow_optimal=True), 0)
        for bad in (report.replace("Optimal", "TimeLimit"), report.replace("nodes  0", "nodes  3"),
                    report.split("iterations")[0], report.replace("nodes  0", "")):
            with self.assertRaises(ValueError):
                node_limit_iterations(bad, 2, allow_optimal=True)

    def test_counts_only_solve_allocations_and_tracks_reused_addresses(self):
        events = [
            "ALLOC 0x10-0x1f [size=16]: parse",
            "ALLOC 0x20-0x27 [size=8]: 6Solver5solve",
            "FREE  0x10: 6Solver5solve",
            "ALLOC 0x10-0x13 [size=4]: 6Solver5solve",
            "FREE  0x20: free",
            "ALLOC 0x20-0x21 [size=2]: 6Solver5solve",
            "FREE  0x20: free",
            "FREE  0x10: exit",
        ]
        self.assertEqual(summarize(events), (3, 14, 12))

    def test_numeric_scope_excludes_symbolic_storage(self):
        events = [
            "ALLOC 0x10-0x1f [size=16]: 6Solver5solve symbolic",
            "ALLOC 0x20-0x27 [size=8]: 6Solver5solve refactor matmul",
            "FREE 0x20: free",
            "FREE 0x10: free",
        ]
        self.assertEqual(summarize(events, "refactor"), (1, 8, 8))
        self.assertEqual(summarize(events), (2, 24, 24))

    def test_rejects_missing_stacks_and_incomplete_histories(self):
        allocation = "ALLOC 0x20-0x27 [size=8]: 6Solver5solve"
        for events in ([], [allocation], [allocation, allocation, "FREE 0x20: free"]):
            with self.assertRaises(ValueError):
                summarize(events)


if __name__ == "__main__":
    unittest.main()
