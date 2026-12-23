"""Differential checks against a jkopt 0.1.3 CLI built with direct,threads."""

import argparse
import csv
import math
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "examples/demo.mps"
BINARY = """NAME binary
ROWS
 N cost
 L cap
COLUMNS
 x cost -1 cap 2
 y cap 1
RHS
 rhs cap 1
BOUNDS
 BV b x
 UP b y 1
ENDATA
"""
LP = """NAME lp
ROWS
 N cost
 L cap
COLUMNS
 x cost -1 cap 1
RHS
 rhs cap 1
ENDATA
"""
QP = "NAME q\nROWS\n N c\nCOLUMNS\n x c -2\nQUADOBJ\n x x 2\nENDATA\n"
INFEASIBLE = LP.replace("rhs cap 1", "rhs cap -1")
UNBOUNDED = LP.replace("L cap", "G cap")


def run(exe, path, args, timeout=3):
    p = subprocess.run(
        [exe, "solve", path, *args.split()], timeout=timeout, capture_output=True, text=True
    )
    fields = dict(line.split(None, 1) for line in p.stdout.splitlines() if len(line.split()) >= 2)
    if p.returncode not in (0, 1, 2):
        raise ValueError(f"{exe} exited with {p.returncode}")
    return p.returncode, fields.get("status"), fields, p.stdout


def examples(tmp):
    paths = {}
    for name, body in (("lp", LP), ("binary", BINARY), ("qp", QP),
                       ("infeasible", INFEASIBLE), ("unbounded", UNBOUNDED)):
        path = tmp / name
        path.write_text(body)
        paths[name] = path
    for method in ("simplex", "auto", "hsd", "pdhg", "direct"):
        yield DEMO, f"--relax --method {method} --tolerance 1e-8", "Optimal", -14.8
    for method in ("pdhg", "direct", "auto"):
        yield paths["qp"], f"--method {method} --tolerance 1e-8", "Optimal", -1.0
    for flags in ("--grid 2x2", "--threads 2", "--precision f32", "--check-every 1"):
        yield DEMO, f"--relax --tolerance 1e-7 {flags}", "Optimal", -14.8
    for flags in ("", "--method milp --relax", "--relax --node-limit 1", "--relax --search-stats"):
        yield paths["binary"], flags, None, None
    yield paths["binary"], "--relax --method simplex", "Optimal", -0.5
    yield paths["binary"], "--method milp", "Optimal", 0.0
    yield paths["binary"], "--method milp --node-limit 1", "NodeLimit", None
    yield DEMO, "--method milp --search-stats", "Optimal", -14.0
    yield DEMO, "--method milp --threads 2", "Optimal", -14.0
    yield DEMO, "--method milp --tolerance 1", None, None
    yield paths["lp"], "--iteration-limit 0", "IterationLimit", 0.0
    yield paths["lp"], "--time-limit 0", "TimeLimit", None
    third = tmp / "third.mps"
    third.write_text("NAME third\nROWS\n N c\n E a\nCOLUMNS\n x a 3\n y c -1\nRHS\n rhs a 1\nBOUNDS\n UP b x 1\nENDATA\n")
    yield third, "--method hsd --iteration-limit 4096", "Unbounded", None
    for case in ("infeasible", "unbounded"):
        for method in ("simplex", "hsd"):
            yield paths[case], f"--method {method} --iteration-limit 10000", case.title(), None


def public():
    # Report every failure, including timeouts and missing downloads.
    for suite, ext, method, cases in (
        ("netlib", "mps", "simplex",
         "fit1d afiro kb2 sc50a sc50b adlittle blend scsd1 recipe share2b sc105 share1b stocfor1 scagr7 25fv47 80bau3b"),
        ("maros", "qps", "pdhg", "hs21 hs35 hs76 qafiro qpcblend qsc205 qscagr7 qscfxm1"),
    ):
        with (ROOT / "benchmarks" / f"{suite}.tsv").open() as f:
            objectives = {r["name"]: float(r["objective"]) for r in csv.DictReader(f, delimiter="\t")}
        for name in cases.split():
            path = ROOT / ".cache/benchmarks" / suite / f"{name}.{ext}"
            args = f"--method {method} --iteration-limit 100000 --tolerance 1e-6"
            yield path, args, "Optimal", objectives[name]


def check(exe, path, args, status, objective, timeout=3):
    try:
        result = run(exe, path, args, timeout)
    except subprocess.TimeoutExpired:
        return "timeout"
    return check_output(path, args, status, objective, *result)


def check_output(path, args, status, objective, code, actual, fields, report):
    expected_code = 2 if status is None else int(status != "Optimal")
    if (code, actual) != (expected_code, status):
        return f"exit {code} {actual}"
    if objective is not None:
        cost = float(fields.get("objective", "nan"))
        if not math.isclose(cost, objective, rel_tol=1e-5, abs_tol=1e-5):
            return f"objective {cost}"
    if status in ("Unbounded", "Infeasible") and "certificate" not in fields:
        return "missing certificate"
    if path.name == "third.mps" and "denominator: 3," not in fields["certificate"]:
        return "missing rational anchor"
    if "--iteration-limit 0" in args:
        if "dual 5.00000000e-1, gap 0.00000000e0" not in report or "dual estimate  0.0000000000e0" not in report:
            return "wrong initial point diagnostics"
    if "--search-stats" in args and status and not {"tree_lps", "mir_rounds", "root_bound"} <= fields.keys():
        return "missing search statistics"
    return "pass"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("--public", action="store_true", help="also check downloaded Netlib and Maros cases")
    opts = parser.parse_args()
    binaries = (opts.rust.resolve(), ROOT / "blood/jkopt")
    failures = 0
    with tempfile.TemporaryDirectory() as d:
        groups = [("CLI", examples(Path(d)))]
        if opts.public:
            groups.append(("Netlib and Maros", public()))
        for name, cases in groups:
            passed = [0, 0]
            count = 0
            for case in cases:
                count += 1
                results = [check(exe, *case) for exe in binaries]
                for i, result in enumerate(results):
                    passed[i] += result == "pass"
                if results != ["pass", "pass"]:
                    print(case[0].name, case[1], *results, sep=" | ")
                    failures += 1
            print(f"{name} Rust {passed[0]}/{count} Blood {passed[1]}/{count}")
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
