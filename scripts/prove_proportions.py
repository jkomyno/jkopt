"""Prove the mad assignment optimum from the pinned MPS without using a solver."""

import argparse
import csv
import gzip
import hashlib
import sys
from fractions import Fraction as Q
from functools import cache
from pathlib import Path

MODEL = Path(__file__).resolve().parents[1] / ".cache/benchmarks/miplib/mad.mps.gz"
DIGEST = "0109c5aefd23dbe6d46dd84ab4ad451eab329904249b7acaa38e9a0c94a6bc7a"
PARTS = (10, 12, 14, 5, 13, 10, 7, 14, 4, 11)
JOBS = 20
BINS = len(PARTS)
SWITCHES = JOBS * BINS
SCALE = sum(PARTS) * 100
LIMIT = 268


def counts(row, cap):
    """Bit k denotes some k jobs that together give the keyed load."""
    result = {0: 1}
    for weight in row:
        for q, allowed in list(result.items()):
            more = (allowed << 1) & ((2 << cap) - 1)
            if more:
                result[q + weight] = result.get(q + weight, 0) | more
    return result


def vectors(weights, capacities, parts, limit):
    """Enumerate bin loads, allowing the same job in several bins for now."""
    d = sum(parts)
    jobs = len(weights[0])
    tables = [counts(row, cap) for row, cap in zip(weights, capacities, strict=True)]

    def extend(options, remaining, budget, possible):
        if not options:
            if remaining == 0 and possible >> jobs & 1:
                yield ()
            return
        for load, loss, allowed in options[0]:
            if loss > budget or load > remaining:
                continue
            sizes = 0
            while allowed:
                bit = allowed & -allowed
                sizes |= possible << (bit.bit_length() - 1)
                allowed -= bit
            for tail in extend(options[1:], remaining - load, budget - loss, sizes):
                yield (load, *tail)

    # Positive and negative deviations have equal totals. Each single
    # deviation is bounded by half the cost of the whole assignment.
    lo = sum(map(min, zip(*weights, strict=True)))
    hi = sum(map(max, zip(*weights, strict=True)))
    for total in range(lo, hi + 1):
        options = []
        for p, table in zip(parts, tables, strict=True):
            target = total * p
            start = max(0, -((limit // 2 - target) // d))
            end = (target + limit // 2) // d
            options.append([(v, abs(v * d - target), table[v])
                            for v in range(start, end + 1) if v in table])
            if not options[-1]:
                break
        else:
            yield from extend(options, total, limit, 1)


def covers(weights, capacities, tasks):
    """For each requested vector, choose disjoint subsets covering every job."""
    jobs = len(weights[0])
    full = (1 << jobs) - 1

    @cache
    def patterns(i, q):
        def choose(start, count, left, mask):
            if not left:
                yield mask
            if count:
                for j in range(start, jobs):
                    w = weights[i][j]
                    if w <= left:
                        yield from choose(j + 1, count - 1, left - w, mask | (1 << j))

        return tuple(choose(0, capacities[i], q, 0))

    def assign(order, taken, masks):
        if not order:
            if taken == full:
                yield tuple(masks)
            return
        i, choices = order[0]
        for mask in choices:
            if mask & taken == 0:
                masks[i] = mask
                yield from assign(order[1:], taken | mask, masks)

    for vector in tasks:
        order = [(i, patterns(i, q)) for i, q in enumerate(vector)]
        order.sort(key=lambda t: len(t[1]))
        yield from assign(order, 0, [0] * len(vector))


def read(raw):
    """Read the fixed sparse layout only after checking the exact archive."""
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("unexpected mad input")
    rows = {i: {} for i in range(1, 54)}
    rhs = {}
    section = None
    for line in gzip.decompress(raw).decode().splitlines():
        if line and not line[0].isspace():
            section = line.split()[0]
        elif section == "COLUMNS" and "MARKER" not in line:
            col, row, value = line.split()
            rows[int(row[1:])][int(col[1:])] = value
        elif section == "RHS":
            _, row, value = line.split()
            rhs[int(row[1:])] = Q(value)
    # F1..F20 partition the placements and F21..F30 cap the bins.
    partitions = {tuple(sorted(rows[j + 1])) for j in range(JOBS)}
    if partitions != {tuple(range(j + 1, SWITCHES + 1, JOBS)) for j in range(JOBS)}:
        raise ValueError("wrong job partition")
    for j in range(1, JOBS + 1):
        if rhs[j] != 1 or any(Q(v) != 1 for v in rows[j].values()):
            raise ValueError("wrong job equation")
    capacity = []
    weights = []
    for i in range(BINS):
        start = 1 + i * JOBS
        expect = {c: 1 for c in range(start, start + JOBS)}
        if {c: Q(v) for c, v in rows[21 + i].items()} != expect:
            raise ValueError("wrong capacity row")
        capacity.append(int(rhs[21 + i]))
        weights.append([round(100 * Q(rows[41].get(j, "0"))) for j in expect])
    # F31..F41 are nonnegative sums with a zero lower bound.
    if any(Q(v) < 0 for i in range(31, 42) for v in rows[i].values()):
        raise ValueError("unexpected negative load")
    if set(rhs) != set(range(1, 31)) or {k: Q(v) for k, v in rows[52].items()} != {
        j: 1 for j in range(SWITCHES + 1, SWITCHES + 2 * BINS + 1)
    }:
        raise ValueError("unexpected right hand side or cost")
    return rows, weights, capacity


def evaluate(rows, weights, chosen, number):
    """Bound all coefficient errors and minimize the slacks for the selected bits."""
    error = [Q(0)] * SWITCHES
    residuals = []
    for i, part in enumerate(PARTS):
        row = rows[42 + i]
        slacks = {c: number(v) for c, v in row.items() if c > SWITCHES}
        if slacks != {201 + i: 1, 211 + i: -1}:
            raise ValueError("wrong pair of deviations")
        value = Q(0)
        for col in range(SWITCHES):
            k, job = divmod(col, JOBS)
            unit = Q(weights[k][job] * (part - sum(PARTS) * (i == k)), SCALE)
            original = number(row.get(col + 1, "0"))
            error[col] += abs(unit - original)
            if col + 1 in chosen:
                value += original
        residuals.append(value)
    # The change of an absolute value cannot exceed the change of its
    # argument. At most one placement per job contributes to the sum.
    discrepancy = sum(max(error[j::JOBS]) for j in range(JOBS))
    return residuals, discrepancy


def verify_point(path, chosen, residuals):
    values = {}
    for line in path.read_text().splitlines():
        name, value = line.split()
        if name in values:
            raise ValueError("duplicate solution column")
        values[name] = Q(float(value))
    if set(values) != {f"X{j}" for j in range(1, 221)}:
        raise ValueError("missing solution column")
    if any(values[f"X{j}"] != int(j in chosen) for j in range(1, 201)):
        raise ValueError("switches differ from unique optimum")
    plus = [values[f"X{201 + i}"] for i in range(BINS)]
    minus = [values[f"X{211 + i}"] for i in range(BINS)]
    if min(*plus, *minus) < 0:
        raise ValueError("negative slack")
    error = max(abs(r + a - b) for r, a, b in zip(residuals, plus, minus, strict=True))
    excess = abs(sum(plus) + sum(minus) - sum(map(abs, residuals)))
    if max(error, excess) > Q(1, 10**8):
        raise ValueError("wrong deviations")
    return error


def prove(raw, point=None):
    rows, weights, capacities = read(raw)
    tasks = list(vectors(weights, capacities, PARTS, LIMIT))
    solutions = list(covers(weights, capacities, tasks))
    if len(solutions) != 1:
        raise ValueError("expected exactly one cover within the claimed cost")
    chosen = {1 + i * JOBS + j for i, mask in enumerate(solutions[0])
              for j in range(JOBS) if mask >> j & 1}
    for mode, number in (("decimal", Q), ("binary64", lambda s: Q(float(s)))):
        residuals, error = evaluate(rows, weights, chosen, number)
        optimum = sum(map(abs, residuals))
        other = Q(LIMIT + 1, SCALE) - error
        if optimum >= other:
            raise ValueError("rounding prevents separation from all other placements")
        violation = "-"
        if mode == "binary64" and point is not None:
            violation = verify_point(point, chosen, residuals)
        yield (mode, len(set(map(sum, tasks))), len(tasks), len(solutions),
               ",".join(map(str, sorted(chosen))), str(optimum), float(optimum),
               str(error), str(other), str(violation))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", type=Path, help="check an exported jkopt solution")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["input", "totals", "vectors", "covers", "columns", "exact", "objective",
                     "error_bound", "other_lower", "point_violation"])
    writer.writerows(prove(MODEL.read_bytes(), args.point))


if __name__ == "__main__":
    main()
