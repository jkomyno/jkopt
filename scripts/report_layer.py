"""Summarize paired layer passes relative to the CPU f64 reference."""

import csv
import math
import sys
from collections import defaultdict
from statistics import median

from report_traces import delta_pct


def comparisons(trials):
    groups = defaultdict(lambda: defaultdict(dict))
    for row in trials:
        shape = int(row["rows"]), int(row["batch"])
        method = row["device"], row["precision"]
        samples = groups[shape][method]
        index = int(row["round"])
        ms, error = float(row["ms"]), float(row["max_abs_error"])
        if index in samples or not (0 < ms < math.inf and 0 <= error < 1e-6):
            raise ValueError(f"duplicate or failed sample for {shape} {method} round {index}")
        samples[index] = ms, error

    def summary(samples):
        if samples.keys() != set(range(8)):
            raise ValueError("expected warmup plus seven complete paired rounds")
        times, errors = zip(*(samples[i] for i in range(1, 8)), strict=True)
        return min(times), median(times), max(times), median(errors)

    if not groups:
        raise ValueError("missing paired measurements")
    for (rows, batch), methods in groups.items():
        cpu = summary(methods.pop(("cpu", "f64"), {}))
        if not methods:
            raise ValueError("no device to compare with CPU")
        for (device, precision), samples in methods.items():
            run = summary(samples)
            yield (
                rows, batch, device, precision, "jkopt-cpu-f64",
                delta_pct(run[1], cpu[1]), delta_pct(run[3], cpu[3]),
                *run[:3], *cpu[:3], run[3], cpu[3],
            )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        "rows batch device precision peer time_delta_pct error_delta_pct min_ms median_ms "
        "max_ms peer_min_ms peer_median_ms peer_max_ms median_error peer_median_error".split()
    )
    writer.writerows(comparisons(csv.DictReader(sys.stdin, delimiter="\t")))
