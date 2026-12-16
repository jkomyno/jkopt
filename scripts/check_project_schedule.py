"""Check the multimode proof and its limits against a release CLI and cached MIPLIB input."""

import argparse
import gzip
import hashlib
import subprocess
import tempfile
from pathlib import Path


def run(cli, path, model, iterations):
    path.write_text(model)
    result = subprocess.run(
        [
            cli,
            "solve",
            path,
            "--method",
            "milp",
            "--node-limit",
            "1",
            "--iteration-limit",
            str(iterations),
            "--time-limit",
            "5",
            "--tolerance",
            "1e-8",
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.returncode in (0, 1), result.stderr
    fields = dict(
        line.split(maxsplit=1)
        for line in result.stdout.replace("best bound", "bound").splitlines()
        if line.strip()
    )
    print(
        fields["status"],
        fields.get("objective"),
        fields.get("bound"),
        fields["nodes"],
        fields["iterations"],
    )
    assert int(fields["nodes"]) <= 1
    assert int(fields["iterations"]) <= iterations
    assert float(fields.get("bound", "-inf")) <= 34
    return fields


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    name = "mrcpspj30-53-3i"
    data = (root / f".cache/benchmarks/holdout/{name}.mps.gz").read_bytes()
    manifest = (root / "benchmarks/holdout.tsv").read_text().splitlines()
    digest = next(row.split()[3] for row in manifest if row.startswith(name + "\t"))
    assert hashlib.sha256(data).hexdigest() == digest
    model = gzip.decompress(data).decode()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / f"{name}.mps"
        full = run(args.cli, path, model, 2000)
        assert full["status"] == "Optimal" and float(full["bound"]) == 34
        assert int(full["nodes"]) == 1 and int(full["iterations"]) > 1
        limited = run(args.cli, path, model, 1)
        assert limited["status"] in ("IterationLimit", "NodeLimit")
        assert int(limited["nodes"]) == int(limited["iterations"]) == 1
        for fields in (full, limited):
            assert float(fields["objective"]) == 34 and float(fields["violation"]) == 0
            assert (
                0
                < float(fields["first_incumbent_s"])
                < float(fields["time"].split()[0])
            )

        capacity = next(
            line
            for line in model.splitlines()
            if line.split() == ["rhs", "p_lin_740", "17"]
        )
        for relaxed in (
            model.replace(capacity, capacity[:-2] + "18"),
            model.replace(
                "\nBOUNDS\n",
                "\n    rhs                  p_ind_814                                  1\nBOUNDS\n",
            ),
        ):
            assert relaxed != model
            assert run(args.cli, path, relaxed, 2000)["status"] in (
                "NodeLimit",
                "IterationLimit",
            )


if __name__ == "__main__":
    main()
