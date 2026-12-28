"""Check the heap trace accounting without requiring macOS."""

import unittest

from netlib_heap import MissingFrame, check_sample, node_limit_iterations, summarize


class HeapTest(unittest.TestCase):
    def test_parser_using_a_shared_solver_allocator_is_out_of_scope(self):
        events = [
            "ALLOC 0x10-0x1f [size=16]: 5jkopt3mps5parse | 4pdlp4milp6routes5Route8grow_one",
            "ALLOC 0x20-0x27 [size=8]: 5jkopt3mps10parse_with | 4pdlp4milp4bins",
            "ALLOC 0x40-0x43 [size=4]: 5jkopt3mpsNtB2_8MpsModel10solve_milp | 4pdlp4milp6search",
            "FREE 0x10: free",
            "FREE 0x20: free",
            "FREE 0x40: free",
        ]
        self.assertEqual(summarize(events, "pdlp"), (1, 4, 4))

    def test_empty_scope_needs_visible_numeric_work_on_the_same_solve(self):
        symbol = "_RN...5schur6blocksNtB2_6Blocks8refactor"
        row = "dfl001\t10\t15\t123\tOptimal\t38"
        check_sample(symbol, row, "dfl001", 38)
        for bad in (row.replace("38", "35"), row.replace("Optimal", "TimeLimit"),
                    row.replace("dfl001", "afiro"), row + "\n" + row, ""):
            with self.assertRaises(ValueError):
                check_sample(symbol, bad, "dfl001", 38)
        with self.assertRaises(MissingFrame):
            check_sample("6Solver5solve other_refactor", row, "dfl001", 38)

    def test_truncated_trace_is_never_an_empty_scope(self):
        with self.assertRaises(MissingFrame):
            summarize([], "refactor")
        with self.assertRaises(ValueError) as error:
            summarize(["ALLOC 0x10-0x1f [size=16]: refactor"], "refactor")
        self.assertNotIsInstance(error.exception, MissingFrame)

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
