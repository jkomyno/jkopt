# Lean certificates for small LPs and convex QPs

Run `mise run check-lean` from the repository root. The first run needs
network access to install Lean 4.36.0, Lake packages and the relevant mathlib
cache. Subsequent proof checks can use the installed tools and local artifacts.
The task builds the release CLI, exercises rejection controls and checks one
batch of proofs. This adds no dependency or work to a normal Rust solve.

## What a pass means

For the supplied minimization problem, Lean checks that the exported point
satisfies every represented constraint **exactly**. It proves a lower bound
`L` for every feasible real point and an attained upper bound `U = f(point)`
with `U − L ≤ ε`. If supplied, the reported objective must also be between
`U − ε` and `L + ε`. Here ε is absolute in objective units. This is separate
from the solver's numerical stopping criterion.

The [proof](Jkopt.lean) checks a polynomial identity over the reals,

```text
f(x) − L = Σ priceᵢ (bᵢ − aᵢᵀx) + Σ weightⱼ (rⱼᵀx + dⱼ)²
```

with nonnegative prices and weights. Linear objectives need no squares.
Squares permit cross terms and singular Hessians. Include bounds as rows and
equalities as two rows. Missing evidence, failed identities, timeouts and
unexpected axioms leave the claim unverified. Rejecting a witness alone
does not establish that the solver was wrong.

## Inspect a replay

After building, with the pinned Lean and Lake on PATH, run

```sh
python3 -B verification/replay.py target/release/jkopt --save /tmp/jkopt-replay.lean
(cd verification && lake env lean /tmp/jkopt-replay.lean)
python3 -B verification/replay.py target/release/jkopt --strict
```

Choose a fresh filename. The Python replay additionally audits theorem
dependencies, allowing only `propext`, `Classical.choice` and `Quot.sound`.
Lean checks the concrete result in each case. The per-batch subprocess has
a 90-second deadline and uses a single Lean worker with a 2048 MB Lean memory
limit. The input is trusted local code. This is not a sandbox for arbitrary Lean.

* The live examples run one LP and two QPs (including a cross term) through
  the CPU CLI with both `f32` and `f64` iteration. Exported points use `f64`.
  Each certificate requires a gap at most 1e-8.
* For [seeds 16037, 20985 and 21254](../benchmarks/conflict-cuts.md#open-lp-accuracy-failures),
  Lean proves exact optima −98, −24 and 92. It separately proves the
  archived points are infeasible and each reported objective plus
  `1e-8 × max(1, |optimum|)` is below every feasible objective.
  Normal CI accepts a bit-identical reproduction as a **known failure**
  and prints it. A changed answer must earn a certificate. Strict mode
  exits nonzero for any surviving known failure.
* A separate rank-one QP exercises mixed scalar storage. The
  [controls](test_certificate.py) include a broken Python decoder, an
  omitted cross term, a negative multiplier and an untrusted axiom.

On the local Apple Silicon machine with cached builds, one run at
`995797c` took 0.053 s for nine CLI processes and their proof generation,
then 5.127 s for the combined replay and axiom audit including the format
and mixed-storage checks. This is an offline check. These timings exclude the
build and the separate negative tests. The solver has no in-process Lean path.

## Supply a witness

In `verification/`, after `mise run check-lean`, this proves that 1/2 minimizes
`2x² − 2x` on `x ≥ 0`. Run the example with Python 3.11 or later.

```python
from fractions import Fraction as F
from certificate import Problem, Witness, Word, verify

problem = Problem(linear=(-2,), rows=(((-1,), 0),), quadratic=((0, 0, 2),))
witness = Witness(
    point=(Word.double(0.5),),
    lower=F(-1, 2),
    epsilon=0,
    squares=((2, (1,), F(-1, 2)),),
)
proof = verify(problem, witness, reported=F(-1, 2))
print(proof)
```

`quadratic` stores polynomial terms `(i, j, coefficient)` once per monomial.
For a symmetric QPS Hessian in ½xᵀQx, use Qᵢᵢ/2 on the diagonal and Qᵢⱼ once
for i < j. `prices` contains zero-based row indices and multipliers.
Inputs accept integers, fractions and tagged words. Use `Word("f32", 0x3f800000)`
for a stored single-precision 1. A bare Python float is rejected. Use
`Word.double` for the exact value stored after conversion to binary64.

## Precision and trust

The [decoder](Jkopt.lean) models binary16, bfloat16, binary32 and binary64.
Python suggests a rational for each word. Lean checks it against the sign,
exponent and fraction bits. Nonfinite and oversized encodings are rejected.
Signed zeros have the same real value. Binary16 and bfloat16 are supported
by the proof input format only. The [Rust iteration types](../src/scalar.rs)
remain binary32 and binary64.

`widenSingle` proves exact representability in binary64 for every finite
binary32 word, including subnormals. `widenBfloat` proves that appending
16 zero bits to bfloat16 preserves its decoding in binary32. The
[format checks](Formats.lean) include a rounding counterexample where
compression changes an optimality gap from zero to one. `transfer` requires
a relaxation containing all original feasible points, original feasibility
of the candidate and explicit one-sided objective error bounds.

The trusted input boundary includes the Python model translation, QPS
fixtures, CLI text round-trip and correspondence of the emitted statement
to the intended problem. Inspect the generated statement when changing
any of them. The proofs cover the represented model. They do not verify
Rust implementations, device casts, intermediate floating-point arithmetic,
convergence, SOCP or MILP. Witnesses are supplied by the caller. Large sparse
proof generation and automatic witness extraction remain future work.

For arithmetic inside kernels, [FloatSpec](https://github.com/Beneficial-AI-Foundation/FloatSpec/blob/158263e983ec3925e02b10f5b312498bf414e0f1/README.md)
is a candidate for modeling rounding and operation errors. The current
proofs need exact decoding and real arithmetic only. They use the pinned
mathlib directly.
