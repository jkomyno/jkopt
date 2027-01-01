"""Replay archived solver runs against per-table counts fixed in each study."""

import argparse
import csv
import io
from contextlib import redirect_stdout
from itertools import zip_longest
from pathlib import Path

from check_milp_forms import selection, trials
from compare_milp_heap import DEFAULT_NODES, FIELDS, validate
from report_milp_forms import main

TABLES = Path(__file__).resolve().parents[1] / "benchmarks/results/milp"
SUMMARY = {
    "jkopt": (
        "passes.tsv",
        ["candidate_supplied", "candidate_audited", "baseline_supplied", "baseline_audited"],
    ),
    "jkopt-heap": (
        "allocations.tsv",
        ["pairs", "more_requests", "more_bytes", "higher_peak"],
    ),
}


def saved_runs(test, suite, tool, size, totals):
    """Match every row in the summary to exactly one recorded invocation."""
    directory = TABLES / suite
    filename, fields = SUMMARY[tool]
    expected = {}
    with (directory / filename).open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        test.assertEqual(next(rows), ["table", *fields])
        for name, *counts in rows:
            test.assertNotIn(name, expected)
            test.assertEqual(len(counts), len(fields), name)
            if tool == "jkopt" and counts[2:] == ["-", "-"]:
                counts = counts[:2]
            expected[name] = tuple(map(int, counts))

    # A missing baseline contributes no passes to the combined totals.
    test.assertEqual(len(expected), size, suite)
    columns = zip_longest(*expected.values(), fillvalue=0)
    test.assertEqual(tuple(map(sum, columns)), totals, suite)

    with (directory / "runs.tsv").open() as stream:
        for run in csv.DictReader(stream, delimiter="\t"):
            if run["tool"] == tool:
                name = run["table"]
                test.assertIn(name, expected)
                counts = expected.pop(name)
                test.assertEqual(len(counts) == 2, run["baseline"] == "-", name)
                yield run, counts
    test.assertFalse(expected)


def check_saved(test, name, options, counts):
    with test.subTest(name=name), redirect_stdout(io.StringIO()) as output:
        mode = "--single" if len(counts) == 2 else "--fail-on-loss"
        test.assertEqual(main([str(TABLES / f"{name}.tsv"), mode, *options.split()]), 0)
        scores = tuple(
            int(fields[1])
            for line in output.getvalue().splitlines()
            if len(fields := line.split()) == 2 and fields[0] in ("accepted", "audited")
        )
        test.assertEqual(scores, counts)


def paired_results(test, table, options, count):
    args, cases, orders = selection(
        argparse.ArgumentParser(), options.split(), default_nodes=DEFAULT_NODES, replay=True
    )
    with table.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        test.assertEqual(
            reader.fieldnames,
            ["round", "form", "order", "node_limit", "build", *FIELDS],
        )
        test.assertEqual(count, len(cases) * args.rounds * len(orders))
        for case, _, fields, pair in trials(args, cases, orders, paired=True):
            values = {}
            for label in pair:
                row = next(reader)
                test.assertEqual(row["build"], label)
                test.assertNotIn(None, row)
                for key in ["name", "round", "form", "order", "node_limit"]:
                    test.assertEqual(row[key], str(fields[key]))
                data = {k: row[k] for k in FIELDS}
                values[label] = validate(data, case["name"], args.nodes)
            a, b = values["baseline"], values["jkopt"]
            yield args, case, a, b
        test.assertIsNone(next(reader, None))
