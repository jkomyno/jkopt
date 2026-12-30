# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check neos-3046615-murg by subset dynamic programming and reordered solves."""

import argparse
from itertools import pairwise
from pathlib import Path


def minimum(release, due, length):
    """For each subset retain every nondominated (finish, cost) pair."""
    n = len(length)
    states = [[] for _ in range(1 << n)]
    states[0].append((0, 0))
    for mask, frontier in enumerate(states):
        remaining = (len(states) - 1) ^ mask
        while remaining:
            bit = remaining & -remaining
            remaining -= bit
            j = bit.bit_length() - 1
            dest = states[mask | bit]
            for time, cost in frontier:
                start = max(time, release[j])
                end = start + length[j]
                value = cost + start + max(0, start - due[j])
                if any(t <= end and c <= value for t, c in dest):
                    continue
                dest[:] = [(t, c) for t, c in dest if t < end or c < value]
                dest.append((end, value))
    return min(c for _, c in states[-1])


def lower_bound(path):
    """Verify the pinned MPS layout and price its scheduling relaxation."""
    import highspy

    model = highspy.Highs()
    model.silent()
    if model.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError("cannot read schedule")
    model.ensureRowwise()
    p = model.getLp()
    a = p.a_matrix_
    idx, vals, starts = a.index_, a.value_, a.start_
    rows = [dict(zip(idx[i:k], vals[i:k], strict=True)) for i, k in pairwise(starts)]
    if (
        p.sense_ != highspy.ObjSense.kMinimize
        or p.offset_ != 0
        or list(p.col_cost_) != [0] * 16 + [1, 1] + [0] * 256
        or rows[496] != {17: -1, **dict.fromkeys(range(258, 274), 1)}
        or rows[497] != {16: -1, **dict.fromkeys(range(16), 1)}
    ):
        raise ValueError("unexpected cost totals")

    def integer(x):
        if x != int(x):
            raise ValueError("noninteger parameter")
        return int(x)

    release = [integer(x) for x in p.col_lower_[258:]]
    due = [integer(x) for x in p.row_upper_[480:496]]
    length = [None] * 16
    for j in range(16):
        if (
            rows[480 + j] != {j: -1, 258 + j: 1}
            or p.col_lower_[j] != 0
            or release[j] < 0
        ):
            raise ValueError("unexpected release or tardiness constraint")
        for k in range(16):
            if j == k:
                continue
            pos = 15 * j + k - int(k > j)
            rev = 15 * k + j - int(j > k)
            z = 18 + pos
            if (
                p.col_lower_[z] != 0
                or p.col_upper_[z] != 1
                or p.integrality_[z] != highspy.HighsVarType.kInteger
                or rows[pos] != {z: 1, 18 + rev: 1}
                or p.row_lower_[pos] != 1
                or p.row_upper_[pos] != 1
                or rows[240 + pos] != {z: 10000, 258 + j: 1, 258 + k: -1}
            ):
                raise ValueError("unexpected pair ordering")
            duration = integer(p.row_lower_[240 + pos])
            if duration <= 0 or length[k] not in (None, duration):
                raise ValueError("inconsistent duration")
            length[k] = duration
    return minimum(release, due, length) - sum(map(integer, p.row_upper_[496:498]))


if __name__ == "__main__":
    from check_activation import check_orders

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    check_orders(parser.parse_args().binary, "neos-3046615-murg", lower_bound)
