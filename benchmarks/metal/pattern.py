# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1"]
# ///
"""Print the column count followed by each row's nonzero column indices."""

import argparse
import itertools

import highspy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mps")
    args = parser.parse_args()
    model = highspy.Highs()
    model.silent()
    if model.readModel(args.mps) != highspy.HighsStatus.kOk:
        raise ValueError(f"could not cleanly read {args.mps}")
    model.ensureRowwise()
    lp = model.getLp()
    matrix = lp.a_matrix_
    indices, starts = matrix.index_, matrix.start_
    print(lp.num_col_)
    for begin, end in itertools.pairwise(starts):
        print(*indices[begin:end])


if __name__ == "__main__":
    main()
