import unittest

from compare_milp_heap import FIELDS, record


class HeapRecord(unittest.TestCase):
    def test_node_cap_and_complete_record(self):
        heading = "\t".join(FIELDS) + "\n"
        row = "test\tNodeLimit\t\t12\t\t8\t15\t24\t343048\t337920\n"
        data = record(heading + row, "test", 8)
        self.assertEqual(data["peak_live_bytes"], "337920")
        self.assertEqual(data["objective"], "")
        record(heading + row.replace("NodeLimit", "Infeasible"), "test", 9)
        for malformed in (
            "",
            row[:-3] + "\t",
            row + row,
            row.replace("343048", "12"),
            row.replace("337920", "-1"),
            row.replace("test", "other"),
            row.replace("NodeLimit", "TimeLimit"),
            row.replace("\t8\t", "\t9\t"),
            row.replace("\t8\t", "\t7\t"),
        ):
            with self.subTest(line=malformed), self.assertRaises(ValueError):
                record(heading + malformed, "test", 8)
