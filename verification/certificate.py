"""Emit closed Lean proofs for small minimization problems. No solver status is trusted."""

import math
import re
import struct
import subprocess
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Word:
    """A packed, unsigned interchange word, independent of iteration precision."""

    fmt: str
    bits: int

    @classmethod
    def double(cls, x):
        return cls("f64", int.from_bytes(struct.pack(">d", x), "big"))

    def exact(self):
        code = {"f16": "e", "bf16": "f", "f32": "f", "f64": "d"}[self.fmt]
        if type(self.bits) is not int:
            raise ValueError("expected integer bits")
        raw = self.bits.to_bytes(
            2 if self.fmt == "bf16" else struct.calcsize(code), "big"
        )
        if self.fmt == "bf16":
            raw += bytes(2)
        value = struct.unpack(">" + code, raw)[0]
        if not math.isfinite(value):
            raise ValueError("nonfinite scalar")
        return Fraction(value)

    def lean(self):
        # Python proposes the rational. Lean independently checks it against the bits.
        q = number(self.exact())
        return f"(scalar .{self.fmt} {self.bits:#x} {q} (by decide +kernel))"


def number(value):
    if isinstance(value, Word):
        return value.lean()
    if type(value) not in (int, Fraction):
        raise ValueError("use exact integers, fractions or tagged words")
    return f"({value})"


@dataclass(frozen=True)
class Problem:
    # min offset + c'x + sum(weight * x[i] * x[j]), subject to a'x <= b.
    linear: tuple
    rows: tuple
    quadratic: tuple = ()
    offset: object = 0
    # Each Lorentz block is an ordered tuple of (a, b) for a'x + b, head first.
    cones: tuple = ()
    integers: tuple = ()


@dataclass(frozen=True)
class Witness:
    point: tuple
    lower: object
    epsilon: object
    # (index, multiplier) for each priced row. Omitted rows have price zero.
    prices: tuple = ()
    # (weight, coefficients, constant) for weight * (a'x + constant)^2.
    squares: tuple = ()
    # One dual Lorentz vector per block, including its head.
    dual_cones: tuple = ()
    tree: "Split | Leaf | None" = None


def index(i, size):
    if type(i) is not int or not 0 <= i < size:
        raise ValueError("invalid index")
    return i


@dataclass(frozen=True)
class Leaf:
    """Price the original rows, then ancestor slacks in root-to-leaf order."""

    prices: tuple
    contradiction: bool = False
    margin: object = 0


@dataclass(frozen=True)
class Split:
    """Cover an integer column by x ≤ k and x ≥ k+1."""

    column: int
    k: int
    left: "Split | Leaf"
    right: "Split | Leaf"


def weighted_sum(terms):
    surplus, positive = "0", "le_refl 0"
    for weight, term, proof in terms:
        surplus = f"({number(weight)} * {term} + {surplus})"
        positive = (
            f"add_nonneg (mul_nonneg (by norm_num [scalar]) {proof}) ({positive})"
        )
    return surplus, positive


def hypothesis(i):
    return "h" + ".2" * i + ".1"


def branch_proof(problem, witness, slack):
    """Emit an exhaustive proof for the supplied original MILP and incumbent."""
    if problem.quadratic or problem.cones or witness.squares or witness.prices:
        raise ValueError("MILP proofs require linear rows and leaf prices")
    integers = {}
    primal = ["?_"] * len(slack)
    for j in problem.integers:
        index(j, len(problem.linear))
        if j in integers:
            raise ValueError("duplicate integer column")
        integers[j] = hypothesis(len(slack) + len(integers))
        value = witness.point[j]
        z = int(value.exact() if isinstance(value, Word) else value)
        primal.append(f"⟨({z} : ℤ), by norm_num [point, scalar]⟩")
    primal.append("trivial")
    lines = ["  refine ⟨?_, ?_, ?_⟩", "  · refine ⟨" + ", ".join(primal) + "⟩"]
    if slack:
        lines.append("    all_goals norm_num [point, scalar]")
    lines.append("  · intro x h")

    def visit(node, path, indent):
        if isinstance(node, Split):
            j = index(node.column, len(problem.linear))
            if j not in integers or type(node.k) is not int:
                raise ValueError("a split requires an integer column and threshold")
            lines.append(f"{indent}apply splitBound ({node.k}) {integers[j]}")
            threshold = f"(({node.k} : ℤ) : ℝ)"
            for child, side in [
                (node.left, f"({threshold} - x {j})"),
                (node.right, f"(x {j} - ({threshold} + 1))"),
            ]:
                label = f"side{len(path)}"
                lines.append(f"{indent}· intro {label}")
                visit(child, [*path, (side, label)], indent + "  ")
            return
        if not isinstance(node, Leaf):
            raise TypeError("missing proof child")
        terms = []
        for i, price in node.prices:
            index(i, len(slack) + len(path))
            term, proof = (
                (slack[i], hypothesis(i)) if i < len(slack) else path[i - len(slack)]
            )
            terms.append((price, term, proof))
        if node.margin != 0:
            terms.append((node.margin, "1", "zero_le_one"))
        surplus, positive = weighted_sum(terms)
        lines.append(f"{indent}have pos : 0 ≤ {surplus} := {positive}")
        if node.contradiction:
            lines.append(f"{indent}exact (impossible (by ring1) pos).elim")
        else:
            lines.append(
                f"{indent}have id : cost x = {number(witness.lower)} + {surplus} := by"
            )
            lines.append(f"{indent}  dsimp only [cost, scalar]")
            lines.append(f"{indent}  ring1")
            lines.append(f"{indent}rw [id]")
            lines.append(f"{indent}exact le_add_of_nonneg_right pos")

    visit(witness.tree, [], "    ")
    lines.append("  · norm_num [cost, point, scalar]")
    return "\n".join(lines)


def linear_form(a, n):
    if len(a) != n:
        raise ValueError("invalid row dimension")
    return "(" + " + ".join(f"{number(v)} * x {i}" for i, v in enumerate(a)) + ")"


def linear_slacks(rows, n):
    return [f"({number(b)} - {linear_form(a, n)})" for a, b in rows]


def objective(problem):
    n = len(problem.linear)
    cost = f"{number(problem.offset)} + {linear_form(problem.linear, n)}"
    for i, j, weight in problem.quadratic:
        cost += f" + {number(weight)} * x {index(i, n)} * x {index(j, n)}"
    return cost


def cone_terms(problem, dual_cones):
    """Pair affine cone blocks with their duals after all linear rows."""

    def tail(entries):
        body = "".join(f"if i = {i} then {e} else " for i, e in enumerate(entries))
        return f"(fun i => {body}0)"

    n = len(problem.linear)
    pairs = zip(problem.cones, dual_cones, strict=True)
    for i, (block, dual) in enumerate(pairs, start=len(problem.rows)):
        if len(block) < 2 or len(dual) != len(block):
            raise ValueError("invalid Lorentz dimension")
        t, *v = (f"({linear_form(a, n)} + {number(b)})" for a, b in block)
        s, *w = map(number, dual)
        primal = f"{len(v)} {t} {tail(v)}"
        dual_proof = "(by norm_num [Lorentz, scalar, Finset.sum_range_succ])"
        yield (
            f"Lorentz {primal}",
            f"pairing {primal} {s} {tail(w)}",
            f"(coneNonneg {hypothesis(i)} {dual_proof})",
        )


def emit(problem, witness, reported=None, *, refute=None):
    """Prove the requested bound, optionally also refuting a historical claim."""
    n = len(problem.linear)
    if not n or len(witness.point) != n:
        raise ValueError("invalid point dimension")

    cost = objective(problem)
    slack = linear_slacks(problem.rows, n)
    conditions = [f"0 ≤ {term}" for term in slack]
    terms = []
    for i, price in witness.prices:
        term = slack[index(i, len(slack))]
        terms.append((price, term, hypothesis(i)))
    for weight, a, b in witness.squares:
        terms.append(
            (weight, f"({linear_form(a, n)} + {number(b)})^2", "(sq_nonneg _)")
        )
    surplus, positive = weighted_sum(terms)
    for condition, term, proof in cone_terms(problem, witness.dual_cones):
        conditions.append(condition)
        surplus = f"({term} + {surplus})"
        positive = f"add_nonneg {proof} ({positive})"
    if bool(problem.integers) != (witness.tree is not None):
        raise ValueError("integer constraints require a complete proof tree")
    conditions.extend(f"Integral (x {index(j, n)})" for j in problem.integers)
    constraints = " ∧ ".join([*conditions, "True"])
    identity = (
        "conv_rhs => norm_num [pairing, scalar, Finset.sum_range_succ]\n    dsimp only [cost, scalar]\n    ring1"
        if problem.cones
        else "dsimp only [cost, scalar]\n    ring1"
    )

    def point(values):
        if len(values) != n:
            raise ValueError("invalid point dimension")
        return (
            "".join(f"if i = {i} then {number(v)} else " for i, v in enumerate(values))
            + "0"
        )

    lo, eps = number(witness.lower), number(witness.epsilon)
    code = f"""
def feasible ({"x" if conditions else "_x"} : ℕ → ℝ) : Prop := {constraints}
noncomputable def cost (x : ℕ → ℝ) : ℝ := {cost}
noncomputable def point (i : ℕ) : ℝ := {point(witness.point)}
theorem result : Certified feasible cost point {lo} {eps} := by
"""
    if problem.integers:
        code += branch_proof(problem, witness, slack) + "\n"
    else:
        code += f"""  apply certify (fun x => {surplus})
  · norm_num [feasible, point, scalar, Lorentz, Finset.sum_range_succ]
  · intro x
    {identity}
  · intro x h
    exact {positive}
  · norm_num [cost, point, scalar]
"""
    if reported is not None:
        value = number(reported)
        code += f"""
theorem report : cost point - {eps} ≤ {value} ∧ {value} ≤ {lo} + {eps} := by
  norm_num [cost, point, scalar]
"""
    if refute is not None:
        values, old_objective, tolerance = refute
        code += f"""
noncomputable def badPoint (i : ℕ) : ℝ := {point(values)}
theorem rejected : ¬ feasible badPoint ∧
    ∀ x, feasible x → {number(old_objective)} + {number(tolerance)} < cost x := by
  constructor
  · norm_num [feasible, badPoint, scalar, Lorentz, Finset.sum_range_succ]
  · intro x hx
    exact lt_of_lt_of_le (by norm_num [scalar]) (result.2.1 x hx)
"""
    return code


def emit_nearby(problem, optimum, observed, reported, tolerance):
    """Check proximity to an exact optimum without calling the output feasible."""
    if optimum.epsilon != 0 or len(observed) != len(problem.linear):
        raise ValueError("need an exact optimum and all observed coordinates")
    upper = number(tolerance)
    values = "".join(
        f"if i = {i} then {number(v)} else " for i, v in enumerate(observed)
    )
    differences = [f"(observed {i} - point {i})" for i in range(len(observed))]
    differences += [
        "(cost observed - cost point)",
        f"({number(reported)} - cost point)",
    ]
    bounds = " ∧ ".join(f"(-{upper} ≤ {d} ∧ {d} ≤ {upper})" for d in differences)
    return (
        emit(problem, optimum)
        + f"""
noncomputable def observed (i : ℕ) : ℝ := {values}0
theorem nearby : {bounds} := by
  norm_num [cost, point, observed, scalar]
"""
    )


def emit_row_error(problem, maximum, tolerance):
    """Prove the worst upper-row violation and every scaled test for observed."""
    if problem.cones or problem.integers:
        raise ValueError("expected only linear inequalities")
    worst = "0"
    inequalities = []
    for a, b in problem.rows:
        if len(a) != len(problem.linear):
            raise ValueError("invalid row dimension")
        terms = [f"({number(v)} * observed {i})" for i, v in enumerate(a)]
        miss = f"({' + '.join(terms)} - {number(b)})"
        worst = f"max {miss} ({worst})"
        scale = " + ".join(["1", f"|{number(b)}|", *(f"|{t}|" for t in terms)])
        inequalities.append(f"{miss} ≤ {number(tolerance)} * ({scale})")
    claim = "feasible observed" if maximum == 0 else "¬ feasible observed"
    checks = " ∧ ".join([f"{worst} = {number(maximum)}", claim, *inequalities])
    return f"""
theorem rowError : {checks} := by
  norm_num [feasible, observed, scalar, abs_eq_max_neg, max_def]
"""


def check(source, names, timeout=90):
    """Require a clean kernel run and one axiom audit for every requested theorem."""
    source += "\n" + "\n".join(f"#print axioms {name}" for name in names)
    run = subprocess.run(
        ["lake", "env", "lean", "-j1", "-M4096", "--stdin"],
        cwd=HERE,
        input=source,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    if run.returncode:
        raise RuntimeError((run.stdout + run.stderr)[:3000])
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    audits = dict(re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", run.stdout))
    for name in names:
        if name not in audits or not set(audits[name].split(", ")) <= allowed:
            raise ValueError(
                f"missing or untrusted axiom audit for {name}: {audits.get(name)}"
            )


def verify(problem, witness, reported=None):
    """Return audited proof text or raise an error. Never infer a result from a timeout."""
    source = "import Jkopt\nopen Jkopt\n" + emit(problem, witness, reported)
    names = ["Jkopt.certify", "Jkopt.errorBound", "result"]
    if reported is not None:
        names.append("report")
    if problem.cones:
        names.append("Jkopt.coneNonneg")
    if problem.integers:
        names.extend(["Jkopt.splitBound", "Jkopt.impossible"])
    check(source, names)
    return source
