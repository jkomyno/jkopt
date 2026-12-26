"""Audit one instrumented assignment run and total host-side buffer requests."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import sys


def summarize(events, answers):
    """Match events to checked cold and reused WGPU calls, in order."""
    totals = {"cold": Counter(), "session": Counter()}
    answers = iter(answers)
    active = None
    size = None
    drops = 0
    for line in events:
        if not line.startswith("EV "):
            continue
        _, event, value, *fields = line.split()
        amount = int(value)
        if amount < 0:
            raise ValueError("negative count")
        if event == "drop":
            if active is not None or amount != 1:
                raise ValueError("unexpected drop")
            drops += 1
        elif event == "begin":
            if active is not None or size not in (None, amount):
                raise ValueError("overlapping solves or different sizes")
            size = amount
            index, mode = fields
            if mode not in totals or int(index) != totals[mode]["calls"]:
                raise ValueError("unexpected round or mode")
            active = totals[mode]
            active["calls"] += 1
            engines = active["engine"]
        elif active is None or fields:
            raise ValueError("malformed event or missing begin")
        elif event == "end":
            row = next(answers, None)
            if (not row or int(row["size"]) != size or row["mode"] != mode
                    or row["round"] != index or row["device"] != "wgpu"
                    or row["status"] != "Optimal" or row["checked"] != "true"
                    or int(row["iterations"]) != amount):
                raise ValueError("solve has no matching checked result")
            if active["engine"] - engines != int(mode == "cold" or index == "0"):
                raise ValueError("unexpected engine creation")
            active["iterations"] += amount
            active = None
        elif event in ("engine", "upload", "reserve", "recenter", "write", "read"):
            active[event] += 1
            active[event + "_bytes"] += amount
        else:
            raise ValueError(f"unknown event {event}")
    pairs = totals["cold"]["calls"]
    if (active is not None or next(answers, None) is not None or not pairs
            or totals["session"]["calls"] != pairs or drops != pairs + 1):
        raise ValueError("incomplete trace, answers or engine lifetime")
    return [dict(size=size, mode=mode, calls=pairs, engines=c["engine"],
                 uploads=c["upload"], matrix_bytes=c["upload_bytes"],
                 buffers=c["reserve"], reserved_bytes=c["reserve_bytes"],
                 recenters=c["recenter"], writes=c["write"], write_bytes=c["write_bytes"],
                 reads=c["read"], read_bytes=c["read_bytes"], iterations=c["iterations"])
            for mode, c in totals.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("events", type=Path, help="instrumented stderr")
    parser.add_argument("answers", type=Path, help="assignment TSV from stdout")
    args = parser.parse_args()
    with args.events.open() as trace, args.answers.open() as answers:
        rows = summarize(trace, csv.DictReader(answers, delimiter="\t"))
    writer = csv.DictWriter(sys.stdout, rows[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
