# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0", "gurobipy==14.0.0"]
# ///
"""Compare one-thread solve times for 256 independent six-variable MILP blocks.

Requires a local Gurobi license. Exclude parsing, writing and point checks
from the reported solver times. Rotate order every round.
"""

import argparse
import csv
import io
import math
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from pathlib import Path

from check_independent_blocks import block, optimum, verify, write_model
from compare_miplib import gurobi_worker, highs_worker, scip_worker


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    blocks = [block("milp", i) for i in range(256)]
    reference = math.fsum(optimum("milp", data) for data in blocks)
    solvers = [("jkopt", None), ("Gurobi", gurobi_worker),
               ("HiGHS", highs_worker), ("SCIP", scip_worker)]
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "solver", "time", "objective", "violation", "error"])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "milp.mps"
        write_model(path, "milp", blocks)
        for i in range(8):
            for name, run in solvers:
                point = Path(tmp) / f"{name}-{i}.tsv"
                if run is None:
                    raw = subprocess.check_output(
                        [args.binary.resolve(), "solve", path, "--threads", "1",
                         "--method", "milp", "--time-limit", "1", "--tolerance", "1e-8",
                         "--solution", point], text=True, timeout=10,
                    )
                else:
                    output = io.StringIO()
                    with redirect_stdout(output):
                        run(str(path), 1., str(point))
                    raw = output.getvalue()
                fields = dict(line.split(maxsplit=1) for line in raw.splitlines()
                              if len(line.split()) >= 2)
                if fields.get("status") != "Optimal":
                    raise ValueError(f"{name} failed in round {i + 1}\n{raw}")
                miss, error = verify(point, blocks, "milp", reference, float(fields["objective"]))
                if max(miss, error) > 1e-8:
                    raise ValueError(f"{name} point failed in round {i + 1}")
                writer.writerow([i + 1, name, float(fields["time"].split()[0]),
                                 fields["objective"], miss, error])
            solvers = solvers[1:] + solvers[:1]


if __name__ == "__main__":
    main()
