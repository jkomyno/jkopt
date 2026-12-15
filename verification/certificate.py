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

    def lean(self):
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
        # Python proposes the rational. Lean independently checks it against the bits.
        q = number(Fraction(value))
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


def emit(problem, witness, reported=None, *, refute=None):
    """Prove the requested bound, optionally also refuting a historical claim."""
    n = len(problem.linear)
    if not n or len(witness.point) != n:
        raise ValueError("invalid point dimension")

    def index(i, size):
        if type(i) is not int or not 0 <= i < size:
            raise ValueError("invalid index")
        return i

    def dot(a):
        if len(a) != n:
            raise ValueError("invalid row dimension")
        return "(" + " + ".join(f"{number(v)} * x {i}" for i, v in enumerate(a)) + ")"

    cost = f"{number(problem.offset)} + {dot(problem.linear)}"
    for i, j, weight in problem.quadratic:
        cost += f" + {number(weight)} * x {index(i, n)} * x {index(j, n)}"
    slack = [f"({number(b)} - {dot(a)})" for a, b in problem.rows]
    conditions = [f"0 ≤ {term}" for term in slack]
    terms = []
    for i, price in witness.prices:
        term = slack[index(i, len(slack))]
        terms.append((price, term, "h" + ".2" * i + ".1"))
    for weight, a, b in witness.squares:
        terms.append((weight, f"({dot(a)} + {number(b)})^2", "(sq_nonneg _)"))
    surplus, positive = "0", "le_refl 0"
    for weight, term, proof in terms:
        surplus = f"({number(weight)} * {term} + {surplus})"
        positive = (
            f"add_nonneg (mul_nonneg (by norm_num [scalar]) {proof}) ({positive})"
        )

    def tail(entries):
        body = "".join(f"if i = {i} then {e} else " for i, e in enumerate(entries))
        return f"(fun i => {body}0)"

    for block, dual in zip(problem.cones, witness.dual_cones, strict=True):
        if len(block) < 2 or len(dual) != len(block):
            raise ValueError("invalid Lorentz dimension")
        t, *v = (f"({dot(a)} + {number(b)})" for a, b in block)
        s, *w = map(number, dual)
        primal = f"{len(v)} {t} {tail(v)}"
        proof = "h" + ".2" * len(conditions) + ".1"
        conditions.append(f"Lorentz {primal}")
        surplus = f"(pairing {primal} {s} {tail(w)} + {surplus})"
        dual_proof = "(by norm_num [Lorentz, scalar, Finset.sum_range_succ])"
        positive = f"add_nonneg (coneNonneg {proof} {dual_proof}) ({positive})"
    constraints = " ∧ ".join([*conditions, "True"])
    identity = (
        "norm_num [cost, pairing, scalar, Finset.sum_range_succ]\n    all_goals ring1"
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
def feasible (x : ℕ → ℝ) : Prop := {constraints}
def cost (x : ℕ → ℝ) : ℝ := {cost}
def point (i : ℕ) : ℝ := {point(witness.point)}
theorem result : Certified feasible cost point {lo} {eps} := by
  apply certify (fun x => {surplus})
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
        values, objective, tolerance = refute
        code += f"""
def badPoint (i : ℕ) : ℝ := {point(values)}
theorem rejected : ¬ feasible badPoint ∧
    ∀ x, feasible x → {number(objective)} + {number(tolerance)} < cost x := by
  constructor
  · norm_num [feasible, badPoint, scalar, Lorentz, Finset.sum_range_succ]
  · intro x hx
    exact lt_of_lt_of_le (by norm_num [scalar]) (result.2.1 x hx)
"""
    return code


def check(source, names, timeout=90):
    """Require a clean kernel run and one axiom audit for every requested theorem."""
    source += "\n" + "\n".join(f"#print axioms {name}" for name in names)
    run = subprocess.run(
        ["lake", "env", "lean", "-j1", "-M2048", "--stdin"],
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
    check(source, names)
    return source
