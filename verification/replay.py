"""Run actual jkopt solves and replay kernel checks. No network or external solver."""

import argparse
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as F
from pathlib import Path

from certificate import HERE, Leaf, Problem, Split, Witness, Word, check, emit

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
        # This independent rational dual vector cancels the two tail offsets.
        dual = (1, F(-3, 5), F(-4, 5))
        witness = Witness((x,), 3, EPS, dual_cones=(dual,))
        yield "Cone" + precision, emit(problem, witness, report)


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
    # This independent tree uses the original rows and two path slacks.
    # The two bounds use x ≤ 0 or y ≤ 0. If both are ≥ 1 the capacity
    # slack plus twice each branch slack equals -1.
    tree = Split(
        0,
        0,
        Leaf(((7, 1), (2, 1), (3, 1))),
        Split(
            1,
            0,
            Leaf(((8, 1), (1, 1), (3, 1))),
            Leaf(((0, 1), (7, 2), (8, 2)), contradiction=True),
        ),
    )
    return emit(problem, Witness(point, F(-3, 2), 0, tree=tree), report)


def replay(binary, save, strict):
    source = (HERE / "Formats.lean").read_text()
    names = [
        "Jkopt.certify",
        "Jkopt.errorBound",
        "Jkopt.transfer",
        "Jkopt.coneNonneg",
        "Jkopt.splitBound",
        "Jkopt.impossible",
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
    for precision in ("f32", "f64"):
        for label, text, p, lower, prices, squares in [
            ("LP", LP, Problem((1,), (((-1,), -1),)), 1, ((0, 1),), ()),
            (
                "QP",
                QP,
                Problem((-2,), (((-1,), 0),), ((0, 0, 2),)),
                F(-1, 2),
                (),
                ((2, (1,), F(-1, 2)),),
            ),
        ]:
            point, report = solve(binary, text, precision, ["x"])
            name = label + precision
            add(
                name,
                emit(p, Witness(point, lower, EPS, prices, squares), report),
                "report",
            )
            certified.append(name)

        point, report = solve(binary, COUPLED, precision, ["x", "y"])
        coupled = Problem(
            (-4, -6), (((-1, 0), 0), ((0, -1), 0)), ((0, 0, 2), (0, 1, 2), (1, 1, 2))
        )
        squares = ((1, (1, 1), F(-5, 3)), (1, (1, 0), F(-1, 3)), (1, (0, 1), F(-4, 3)))
        name = "Coupled" + precision
        add(
            name,
            emit(coupled, Witness(point, F(-14, 3), EPS, (), squares), report),
            "report",
        )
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
                w = Witness(point, lower, 0 if strict else tol, prices)
                add(name, emit(p, w, report), "report")
                seen.add((point, report))
            certified.append(name)
    for name, proof in cone_answers(binary):
        add(name, proof, "report")
        certified.append(name)
    add("MixedInteger", mixed_integer_answer(binary), "report")
    certified.append("MixedInteger")
    solve_end = time.perf_counter()

    # A rank-one QP with a cross term, an active constraint and mixed storage.
    # (x+y)^2 - 3(x+y) = -2 + (1-x-y) + (x+y-1)^2.
    half = Word("f32", 0x3F000000)
    mixed = Problem(
        (-3, -3), (((half, half), half),), ((0, 0, 1), (0, 1, 2), (1, 1, 1))
    )
    witness = Witness(
        (Word("f16", 0x3800), Word("bf16", 0x3F00)),
        -2,
        0,
        ((0, 2),),
        ((1, (1, 1), -1),),
    )
    add("Mixed", emit(mixed, witness))
    if save:
        with save.open("x") as file:
            file.write(source)
    check(source, names)
    end = time.perf_counter()
    print(f"Certified live solves: {', '.join(certified)}")
    print(
        "Certified mixed-storage QP and four LP optima. Refuted all three archived claims."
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
