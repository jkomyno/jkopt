"""Run actual jkopt solves and replay kernel checks. No network or external solver."""

import argparse
import csv
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as F
from pathlib import Path

from arithmetic import row_answers
from certificate import (
    HERE,
    Problem,
    Witness,
    Word,
    check,
    emit,
    emit_nearby,
    emit_row_error,
    number,
)
from rays import infeasible, unbounded
from recover import reconstruct, recover

sys.path.insert(0, str(HERE.parent / "scripts"))
from check_small_lp import instance, mps

# These integers and their MPS representations are exact in binary64.
LP = """NAME lp
ROWS
 N cost
COLUMNS
 x cost 1
BOUNDS
 LO b x 1
ENDATA
"""
QP = """NAME qp
ROWS
 N cost
COLUMNS
 x cost -2
QUADOBJ
 x x 4
ENDATA
"""
COUPLED = """NAME coupled
ROWS
 N cost
COLUMNS
 x cost -4
 y cost -6
QUADOBJ
 x x 4 y 2
 y y 4
ENDATA
"""
MILP = """NAME branch
ROWS
 N cost
 L cap
COLUMNS
 x cost -1 cap 2
 y cost -1 cap 2
 z cost -1
RHS
 rhs cap 3
BOUNDS
 BV b x
 BV b y
 UP b z 0.5
ENDATA
"""
EPS = F(1, 10**8)

# Each row records an optimum and nonzero multipliers, followed by the archived
# simplex point and reported objective. Keep these after the live solver improves.
EXCEPTIONS = {
    16037: (
        (10, 1),
        ((0, 4), (7, 6442450953)),
        (10.000000000000002, 1.000000715255723),
        -98.0000057220458,
    ),
    20985: (
        (8, 5),
        ((0, F(322122547, 484442112)), (4, F(838861, 80740352))),
        (8, 4.999999955296521),
        -24.000000357627833,
    ),
    21254: (
        (10, 4),
        ((0, F(49151, 268369920)), (1, F(201326591, 201277440))),
        (9.999999791383743, 4),
        91.99999874830246,
    ),
    26752: (
        (F(10737418231, 1073741824), F(887, 128)),
        ((1, F(150994937, 8388608)), (4, F(75497465, 1073741824))),
        None,
        None,
    ),
}


def solve(binary, text, precision, columns, method="pdhg"):
    with tempfile.TemporaryDirectory() as folder:
        model = Path(folder) / "original.qps"
        output = Path(folder) / "point.tsv"
        model.write_text(text)
        run = subprocess.run(
            [
                binary,
                "solve",
                model,
                "--method",
                method,
                "--precision",
                precision,
                "--solution",
                output,
                "--tolerance",
                "1e-8",
                "--iteration-limit",
                "100000" if method == "pdhg" else "4096",
            ],
            text=True,
            capture_output=True,
            timeout=10,
            check=True,
        )
        fields = dict(line.split(maxsplit=1) for line in run.stdout.splitlines())
        rows = [line.split("\t") for line in output.read_text().splitlines()]
        if fields["status"] != "Optimal" or [r[0] for r in rows] != columns:
            raise ValueError("missing optimal claim or unexpected point columns")
        return tuple(Word.double(float(v)) for _, v in rows), Word.double(
            float(fields["objective"])
        )


def cone_answers(binary):
    """Load the one-column affine cone example directly from the Rust API."""
    run = subprocess.run(
        [binary.parent / "examples" / "lean_cone"],
        text=True,
        capture_output=True,
        timeout=10,
        check=True,
    )
    for precision, line in zip(("f32", "f64"), run.stdout.splitlines(), strict=True):
        label, *words = line.split()
        if label != precision or len(words) != 10:
            raise ValueError("unexpected affine cone result")
        c, offset, x, report, *block = (Word("f64", int(w, 16)) for w in words)
        cone = tuple(((a,), b) for a, b in zip(block[::2], block[1::2], strict=True))
        problem = Problem((c,), (), offset=offset, cones=(cone,))
        witness = recover(problem, (x,), EPS)
        yield "Cone" + precision, emit(problem, witness, report)


def ray_words(line, label, size):
    status, *words = line.split()
    if status != label or len(words) != size:
        raise ValueError(f"unexpected {label} certificate")
    return tuple(Word("f64", int(w, 16)) for w in words)


def qp_ray(line):
    c, d, a, b, rhs, *hessian, x, y, dx, dy = ray_words(line, "QpUnbounded", 13)
    rows = (((a, b), rhs), ((-a.exact(), -b.exact()), -rhs.exact()))
    # Rust stores the full symmetric Q. The Lean objective sums monomials.
    quadratic = tuple((i // 2, i % 2, q.exact() / 2) for i, q in enumerate(hessian))
    return unbounded(Problem((c, d), rows, quadratic), (x, y), (dx, dy))


def socp_ray(line):
    *block, t, u, s, v = ray_words(line, "SocpInfeasible", 12)
    rows = tuple(((a,), b) for a, b in zip(block[::2], block[1::2], strict=True))
    problem = Problem((0,), (), cones=(rows[:2], rows[2:]))
    return infeasible(problem, (), dual_cones=((t, u), (s, v)))


def ray_answers(binary):
    run = subprocess.run(
        [binary.parent / "examples" / "lean_rays"],
        text=True,
        capture_output=True,
        timeout=10,
        check=True,
    )
    *simplex, qp, socp = run.stdout.splitlines()
    for (label, size), line in zip(
        (("Infeasible", 6), ("Unbounded", 9)), simplex, strict=True
    ):
        c, d, a, b, rhs, *witness = ray_words(line, label, size)
        problem = Problem((c, d), (((a, b), rhs), ((-1, 0), 0), ((0, -1), 0)))
        if label == "Infeasible":
            # Supply the implied prices of both nonnegativity bounds.
            # Lean must still verify the signs and full cancellation.
            (y,) = witness
            prices = (y, y.exact() * a.exact(), y.exact() * b.exact())
            yield label, infeasible(problem, prices)
        else:
            yield label, unbounded(problem, witness[:2], witness[2:])
    yield "QpUnbounded", qp_ray(qp)
    yield "SocpInfeasible", socp_ray(socp)


def mixed_integer_answer(binary):
    point, report = solve(binary, MILP, "f64", ["x", "y", "z"], "milp")
    rows = (
        ((2, 2, 0), 3),
        ((1, 0, 0), 1),
        ((0, 1, 0), 1),
        ((0, 0, 1), F(1, 2)),
        ((-1, 0, 0), 0),
        ((0, -1, 0), 0),
        ((0, 0, -1), 0),
    )
    problem = Problem((-1, -1, -1), rows, integers=(0, 1))
    return emit(problem, recover(problem, point), report)


def audit_cases():
    """Preserve the baseline failures, including answers above the true cost."""
    seen = set()
    for label, count, misses in (("exceptions", 37, 18), ("holdout", 8, 2)):
        path = HERE.parent / f"benchmarks/results/lean-lp-{label}.tsv"
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        if (
            len(rows) != count
            or sum(r["old_status"] == "Optimal" for r in rows) != misses
        ):
            raise ValueError(f"unexpected archived LP counts in {label}")
        for r in rows:
            seed = int(r["seed"])
            if seed in seen or r["old_status"] not in ("Optimal", "NumericalError"):
                raise ValueError(f"invalid archived LP {seed}")
            seen.add(seed)
            report = (
                Word.double(float(r["old_objective"]))
                if r["old_status"] == "Optimal"
                else None
            )
            yield seed, report
    yield 157, None  # The symmetric PDHG gap hid an objective miss.
    yield 76570, None  # The previously rounded zero objective was within tolerance.
    # Check the worst cost and row errors found when auditing the coordinates,
    # including a bounded column whose improving reduced cost was skipped.
    for seed in (
        329673,
        361201,
        493904,
        571892,
        777889,
        801767,
        813828,
        1011010,
        1404917,
    ):
        yield seed, None


def game_proof(lines):
    """Check all four payoffs, both policies and both security bounds exactly."""
    values = [number(F(float(line))) for line in lines]
    if len(values) != 10:
        raise ValueError("expected ten game witness values")
    expected = ["1", "0", "0", "1"] + ["1/2"] * 6
    identities = " ∧ ".join(
        f"({word} : ℝ) = {target}" for word, target in zip(values, expected)
    )
    return f"theorem result : {identities} := by norm_num\n"


def replay(binary, save, strict):
    source = (HERE / "Formats.lean").read_text()
    source += "\n" + (HERE / "Games.lean").read_text().removeprefix("import Jkopt\n")
    names = [
        "flightMinimax",
        "flightWitness",
        "chordClearance",
        "hjiResponseBound",
        "hjiGridEscape",
        "tagBound",
        "safeSuffix",
        "mixedBounds",
        "gameSecurity",
        "corridorValue",
        "Jkopt.certify",
        "Jkopt.errorBound",
        "Jkopt.transfer",
        "Jkopt.productError",
        "Jkopt.reductionError",
        "Jkopt.rowDecision",
        "Jkopt.weightedError",
        "Jkopt.relaxRow",
        "Jkopt.transferWeighted",
        "smallCoefficient",
        "smallCoefficientGap",
        "compressedRowLoss",
        "Jkopt.coneNonneg",
        "Jkopt.splitBound",
        "Jkopt.impossible",
        "Jkopt.unboundedRay",
        "Jkopt.widenHalf",
        "Jkopt.widenToDouble",
        "Jkopt.widenSingle",
        "Jkopt.widenBfloat",
        "compressionGap",
        "halfBoundary",
        "bfloatBoundary",
        "singleBoundary",
        "doubleBoundary",
        "narrowingLoss",
    ]
    certified = []

    def add(name, code, extra=None):
        nonlocal source
        source += f"\nnamespace {name}\n{code}\nend {name}\n"
        names.append(name + ".result")
        if extra:
            names.append(name + "." + extra)

    start = time.perf_counter()
    game = subprocess.run(
        [binary.parent / "examples" / "escape", "--witness"],
        text=True,
        capture_output=True,
        timeout=10,
        check=True,
    )
    add("Corridors", game_proof(game.stdout.splitlines()))
    certified.append("Corridors")
    for precision in ("f32", "f64"):
        for label, text, p, columns in [
            ("LP", LP, Problem((1,), (((-1,), -1),)), ["x"]),
            ("QP", QP, Problem((-2,), (((-1,), 0),), ((0, 0, 2),)), ["x"]),
            (
                "Coupled",
                COUPLED,
                Problem(
                    (-4, -6),
                    (((-1, 0), 0), ((0, -1), 0)),
                    ((0, 0, 2), (0, 1, 2), (1, 1, 2)),
                ),
                ["x", "y"],
            ),
        ]:
            point, report = solve(binary, text, precision, columns)
            name = label + precision
            add(name, emit(p, recover(p, point, EPS), report), "report")
            certified.append(name)

    for seed, (opt, prices, bad, objective) in EXCEPTIONS.items():
        cost, rows = instance(seed)
        model = mps(cost, rows)
        rows += [(-1, 0, 0), (0, -1, 0), (1, 0, 10), (0, 1, 10)]
        p = Problem(cost, tuple(((a, b), rhs) for a, b, rhs in rows))
        lower = sum(a * b for a, b in zip(cost, opt))
        tol = EPS * max(1, abs(lower))
        if bad is not None:
            archived = tuple(map(Word.double, bad)), Word.double(objective), tol
            add(
                f"Seed{seed}",
                emit(p, Witness(opt, lower, 0, prices), refute=archived),
                "rejected",
            )

        # Share proof text only for identical words on the same model.
        seen = set()
        methods = (
            ("simplex", "auto", "pdhg") if bad is not None else ("simplex", "auto")
        )
        for method in methods:
            point, report = solve(binary, model, "f64", ["x", "y"], method)
            name = f"Live{seed}{method}"
            if (point, report) not in seen:
                w = recover(p, point, 0 if strict else tol)
                if w.lower != lower:
                    raise ValueError("unexpected scaled LP optimum")
                add(name, emit(p, w, report), "report")
                seen.add((point, report))
            certified.append(name)
    # Additional misses and numerical stops found by the million-case audit.
    # Require the original words when the optimum is representable. For
    # rounded vertices, prove proximity for the actual point and both costs.
    rounded = (
        96590,
        281699,
        299942,
        362334,
        447374,
        447790,
        571892,
        700847,
        754204,
        777889,
        854045,
        1011010,
        1598868,
        1621835,
    )
    for seed, old_report in audit_cases():
        cost, rows = instance(seed)
        model = mps(cost, rows)
        point, report = solve(binary, model, "f64", ["x", "y"], "simplex")
        rows += [(-1, 0, 0), (0, -1, 0), (1, 0, 10), (0, 1, 10)]
        p = Problem(cost, tuple(((a, b), rhs) for a, b, rhs in rows))
        name = f"Audit{seed}"
        if seed in rounded:
            optimum = reconstruct(p, point)
            code = emit_nearby(p, optimum, point, report, F(1, 10**12))
            # Include the four box bounds in both residuals. Python proposes
            # the maximum, Lean checks it and every scaled inequality.
            x, y = (v.exact() for v in point)
            miss = max(0, max(a * x + b * y - rhs for a, b, rhs in rows))
            code += emit_row_error(p, miss, F(1, 2**53))
            names.append(name + ".rowError")
            print(
                f"Seed {seed} proposed maximum row violation {miss} ({float(miss):.6g})"
            )
            extra = "nearby"
        else:
            code = emit(p, recover(p, point), report)
            extra = "report"
            certified.append(name)
        if old_report is not None:
            # State the scaled test directly against the proven optimal
            # cost. Do not trust the reference value or error in the TSV.
            code += f"""
theorem missed : max 1 |cost point| / 10^8 < |{number(old_report)} - cost point| := by
  norm_num [cost, point, scalar, abs_eq_max_neg, max_def]
"""
            names.append(name + ".missed")
        add(name, code, extra)
        if seed in (157, 103985, 795810):
            seen = {(point, report)}
            for precision in ("f32", "f64"):
                answer = solve(binary, model, precision, ["x", "y"])
                label = f"Audit{seed}pdhg{precision}"
                if answer not in seen:
                    candidate, cost_word = answer
                    add(label, emit(p, recover(p, candidate), cost_word), "report")
                    seen.add(answer)
                certified.append(label)

    for name, proof in cone_answers(binary):
        add(name, proof, "report")
        certified.append(name)
    for name, proof in ray_answers(binary):
        add(name, proof)
        certified.append(name)
    add("MixedInteger", mixed_integer_answer(binary), "report")
    certified.append("MixedInteger")
    for name, proof in row_answers(binary):
        add(name, proof, "values")
    solve_end = time.perf_counter()

    # A rank-one QP with a cross term, an active constraint and mixed storage.
    # (x+y)^2 - 3(x+y) = -2 + (1-x-y) + (x+y-1)^2.
    half = Word("f32", 0x3F000000)
    mixed = Problem(
        (-3, -3), (((half, half), half),), ((0, 0, 1), (0, 1, 2), (1, 1, 1))
    )
    witness = recover(mixed, (Word("f16", 0x3800), Word("bf16", 0x3F00)))
    add("Mixed", emit(mixed, witness))
    if save:
        with save.open("x") as file:
            file.write(source)
    check(source, names)
    end = time.perf_counter()
    print("Checked ten CPU row traces in binary32 and binary64.")
    print(f"Proved proximity to exact optima on rounded vertices {rounded}")
    print(f"Certified live solves: {', '.join(certified)}")
    print(
        "Certified mixed-storage QP. Refuted 3 archived points and 20 further objective claims."
    )
    print(
        f"Solver runs and emission {solve_end - start:.3f}s, Lean replay and audit {end - solve_end:.3f}s"
    )
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument(
        "--save", type=Path, help="keep generated Lean source for inspection"
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="require exact feasibility and zero gap on all four scaled LPs",
    )
    args = parser.parse_args()
    try:
        sys.exit(replay(args.binary.resolve(), args.save, args.strict))
    except (RuntimeError, ValueError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"Unverified: {exc}")
