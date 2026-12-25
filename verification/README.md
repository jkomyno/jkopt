# Lean certificates for small LPs, convex QPs, SOCPs and MILPs

Run `mise run check-lean` from the repository root. The first run needs
network access to install Lean 4.36.0, Lake packages and the relevant mathlib
cache. Subsequent proof checks can use the installed tools and local artifacts.
The task builds the release CLI and four examples, exercises controls and checks one
batch of proofs. This adds no dependency or work to a normal Rust solve.

## What a pass means

For a direct optimality certificate, Lean checks that the exported point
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
equalities as two rows.

For affine second-order cone blocks, the identity also includes each block's
inner product with its dual vector. Lean checks nonnegative heads and squared
norm bounds on both sides. `coneNonneg` proves the inner product is nonnegative
by Cauchy–Schwarz for any finite tail dimension.

For a linear mixed-integer problem, the point must meet all integrality
constraints exactly. Each split covers **both** sides of an integer threshold
and requires an integer column. A leaf supplies either a lower bound from
priced slacks plus a nonnegative margin, or a contradiction equating a sum
of nonnegative terms to −1. Branch slacks follow model slacks in path order.
The resulting tree can differ from the one used during the solve.

Missing evidence, failed identities, timeouts and
unexpected axioms leave the claim unverified. Rejecting a witness alone
does not establish that the solver was wrong.

## Flight and team games

[Games.lean](Games.lean) proves the one-step [flight](../docs/flight.md)
minimax optimum and a sufficient condition for clearance along a chord.
It also proves that reaching safety stops scoring, distinct scoring is
bounded by one per runner, and pure response bounds extend to mixtures.
For any finite payoff matrix and normalized strategies, `gameSecurity` places
the expected score between the two pure response bounds.
The two-corridor game has value one half with uniform play on both sides.

The replay invokes the Rust [escape example](../examples/escape.rs) with
`--witness`. Lean checks all four payoff entries, four probabilities and two
bounds as exact values. Negative controls mutate the witness. These checks
cover the example and the stated mathematical properties. General board
enumeration, floating-point optimization and language bindings rely on tests.

For the [planar feedback grid](../jkopt-flight/feedback.md),
`hjiResponseBound` discounts a sampled lower bound by a supplied error for
each possible reply. `hjiGridEscape` proves that points strictly outside
the disc have positive value given valid cell bounds and a bound on
relative travel. The controls omit a required response error and let
the value reach zero at a cell edge. Both must fail. Establishing these
hypotheses for floating-point grid values remains outside the proof.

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
a 90-second deadline and uses a single Lean worker with a 4096 MB Lean memory
limit. The input is trusted local code. This is not a sandbox for arbitrary Lean.

The standard replay runs 86 CPU solves. The claims depend on the returned status and point.

| Live outputs | Check |
| --- | --- |
| 6 LP and convex QP examples | Exact feasibility and absolute gap at most 1e-8 in both iteration precisions. One QP has a cross term. |
| 11 runs of four scaled LPs | Exact feasibility and zero gap with `--strict`, which CI uses. Simplex and automatic selection cover all four. PDHG covers the three archived false optima. |
| 42 further simplex solves | Exact feasibility, objective and zero gap on the exported binary64 words. |
| 6 PDHG solves | Seeds 157, 103985 and 795810 in f32 and f64. Exact feasibility and zero gap on the exported words. Identical answers on the same model share a proof. |
| 14 rounded LP vertices | A separate rational optimum, each coordinate of the exported point, its cost and the reported objective are checked. Each difference from the exact optimum must be within 1e-12. Lean also checks the maximum violation and whether the exported point is feasible. |
| 2 [affine cone solves](../examples/lean_cone.rs) | Minimize t with (t + 2, 3, 4) in the Lorentz cone. Both precisions pass at 1e-8 with the recovered dual (1, −3/5, −4/5). |
| 2 [simplex witnesses](../examples/lean_rays.rs) | A signed Farkas certificate proves infeasibility. A feasible base point and a direction with negative slope prove unboundedness below. |
| 2 [PDHG witnesses](../examples/lean_rays.rs) | A coupled QP has an improving ray. A pair of Lorentz vectors excludes every feasible point of an SOCP. |
| 1 MILP | A two-split proof gives −3/2 for two binaries and a continuous variable. The root relaxation is −2. |

For each rounded vertex, `rowError` proves the largest positive excess
over all five upper rows and four box bounds. It checks each inequality
`a·x − b ≤ 2⁻⁵³ (1 + |b| + Σ |aᵢ xᵢ|)` using the actual exported words.
Seeds 447790, 777889 and 1598868 are exactly feasible among the fourteen.
The other eleven violate at least one row. The largest excess is 1 / 262144 on seed
571892, about 3.815e-6 in original units. A relative tolerance
does not guarantee a given absolute error.

The [ray checks](rays.py) use the binary64 witnesses from Rust. For
infeasibility, Lean negates nonpositive upper-row prices and adds the
inner products of affine cone blocks with their dual vectors. It proves
that the sum is a negative constant. The SOCP has two blocks, (1, x − 2)
and (1, x + 2). The prices must cancel the free variable exactly.

For unboundedness, Lean checks every row along the entire half-line and
proves that the objective falls below any proposed lower bound. The QP
minimizes (x − y)² / 2 − x − y subject to x = y. Lean checks the full
quadratic identity along the ray. A numerical witness with a small
violation may fail these exact checks.

Lean also refutes the three [archived simplex answers](../benchmarks/conflict-cuts.md#open-lp-accuracy-failures)
and proves the four exact optima. It checks all 20 further historical
objective misses against the proven cost of an optimizer. A synthetic rank-one QP exercises mixed
storage. [Controls](test_certificate.py) include a broken decoder, a missing
cross term, negative prices, infeasible cone and integer points, invalid
splits, wrong coordinates and reports, exhausted search and an untrusted axiom.

See the [LP audit](../benchmarks/lean-certificates.md) for the broader numerical
comparison. The repeated numerical checks do not run Lean on each case.

## Recover or supply a witness

After `mise run check-lean`, run this in `verification/` with Python 3.11 or
later. It proves that 1/2 minimizes `2x² − 2x` on `x ≥ 0`.

```python
from fractions import Fraction as F
from certificate import Problem, Word, verify
from recover import recover

problem = Problem(linear=(-2,), rows=(((-1,), 0),), quadratic=((0, 0, 2),))
point = (Word.double(0.5),)
witness = recover(problem, point)
proof = verify(problem, witness, reported=F(-1, 2))
print(proof)
```

[Recovery](recover.py) proposes rational witnesses by solving active sets,
factoring the convex quadratic into squares and branching on fractional
integer columns. Its default limit is 4,096 systems across all nodes, with
at most 8 columns, 32 rows including cone blocks, 64 cone coordinates,
64 quadratic terms and 16 splits per path. A failed search leaves the claim
open. Integer search requires linear constraints and costs.

For a cone block with tail v at the exported point, recovery uses a dual
vector (s, −v) with s at least the norm of v. Rational norms are exact.
For an irrational norm the search rounds s **up** using integer square
roots, then prices the resulting linear inequality. At zero it tries the
unit head. Lean checks the final dual vector and the original cone. A
single supporting inequality may give too weak a bound. Callers can
supply a `Witness` directly when a different dual is available.

`recover` preserves every input word. For a rounded LP or QP, `reconstruct`
instead returns a proposed exact optimizer. Use `emit_nearby` and audit both
`result` and `nearby` as in [replay.py](replay.py) to check proximity.
The Python proposals alone provide no certification.

`quadratic` stores polynomial terms `(i, j, coefficient)` once per monomial.
For a symmetric QPS Hessian in ½xᵀQx, use Qᵢᵢ/2 on the diagonal and Qᵢⱼ once
for i < j. `prices` contains zero-based row indices and multipliers.
Inputs accept integers, fractions and tagged words. Use `Word("f32", 0x3f800000)`
for a stored single-precision 1. A bare Python float is rejected. Use
`Word.double` for the exact value stored after conversion to binary64.

## Sparse row arithmetic

The [Rust example](../examples/lean_rows.rs) evaluates individual products
and prefixes of five rows with `Csr::cast`, `Real::from_f64` and
`Csr::row_dot` in both iteration precisions. It exports the original and
stored input words and the output words. Each prefix is a separate row.
The [replay](arithmetic.py) uses these observations to check local errors
against fixed budgets. It also proves the exact row result and the actual
last prefix. Each listed loss consumes the entire row budget. All other
stages must have zero error.

| Original calculation | Exact | Observed f32 | Observed f64 | Loss |
| --- | ---: | ---: | ---: | --- |
| 16777217 − 16777216 | 1 | 0 | 1 | Input conversion |
| −(1 + 2⁻²³)(1 − 2⁻²³) + 1 | 2⁻⁴⁶ | 0 | 2⁻⁴⁶ | Product |
| 2²⁴ + 1 − 2²⁴ | 1 | 0 | 1 | Accumulation |
| 2⁵³ + 1 − 2⁵³ | 1 | 0 | 0 | Accumulation in both precisions |
| 2⁻¹⁵⁰ × 1 | 2⁻¹⁵⁰ | 0 | 2⁻¹⁵⁰ | Input conversion to zero |

`productError` separates the change in the exact product due to input
conversion from the rounding of the stored product. `reductionError`
adds two child error bounds and the local addition error. It applies to
any binary reduction tree with evidence for its own operations. The CPU
evidence covers the stated left-to-right order.

For a row with observed activity z, verified absolute error bound e and
upper limit b, `rowDecision` proves two implications.

* If z + e ≤ b, the original row holds.
* If b < z − e, the original row is violated.

Otherwise the bound alone leaves the decision open. For example, the
fourth row has z = 0 and e = 1 even in f64. With b = 0, the exact result
1 violates the constraint. The replay checks these observations offline.
It cannot establish the behavior of every input, compiler or device.

## Precision and trust

The [decoder](Jkopt.lean) models binary16, bfloat16, binary32 and binary64.
Python suggests a rational for each word. Lean checks it against the sign,
exponent and fraction bits. Nonfinite and oversized encodings are rejected.
Signed zeros have the same real value. Binary16 and bfloat16 are supported
by the proof input format only. The [Rust iteration types](../src/scalar.rs)
remain binary32 and binary64.

`widenHalf` and `widenSingle` prove exact representability from binary16
to binary32 and binary32 to binary64, including subnormals. `widenBfloat`
proves that appending 16 zero bits to bfloat16 preserves its decoding in
binary32. `widenToDouble` combines these results for every finite supported
word. This says an equal real value exists in binary64. It does not test
hardware handling of subnormals or the sign of zero. The
[format checks](Formats.lean) include a rounding counterexample where
compression changes an optimality gap from zero to one. `transfer` requires
a relaxation containing all original feasible points, original feasibility
of the candidate and explicit one-sided objective error bounds.

For a sparse sum of terms `cᵢ φᵢ(x)`, `weightedError` proves an absolute bound
`D = Σ |cᵢ − storedᵢ| Rᵢ` given `|φᵢ(x)| ≤ Rᵢ`. For a linear term use a bound
on the coordinate. For a quadratic term use a bound on the product.
`relaxRow` shows that adding D to the right side of a compressed upper
inequality retains every original feasible point within those bounds.
`transferWeighted` deducts D from the certified lower bound and accounts
for the actual signed cost change at the candidate. The original point
must still pass the original constraints.

The checked example loses a binary32 coefficient of −2⁻²⁶ when stored as
binary16 negative zero. On the unit interval the resulting objective loss
is exactly 2⁻²⁶. Used as a constraint, the same conversion rejects a feasible
point unless the right side is relaxed. The example checks both words and
the resulting error. It assumes no particular device rounding behavior.

The trusted input boundary includes the Python model translation, QPS
fixtures, CLI text round-trip and correspondence of the emitted statement
to the intended problem. Inspect the generated statement when changing
any of them. The proofs cover the represented model and the supplied arithmetic
observations. Rust implementations, device casts, unobserved operations,
convergence and internal search decisions remain outside the proofs. The cone and ray examples export
coefficients and answer bits from Rust. Their shapes and variable bounds
are part of the fixtures. The other examples state their original models
separately from the CLI input. Large sparse proof generation remains open.

For arithmetic inside kernels, [FloatSpec](https://github.com/Beneficial-AI-Foundation/FloatSpec/blob/158263e983ec3925e02b10f5b312498bf414e0f1/README.md)
is a candidate for modeling rounding and operation errors. The current
proofs need exact decoding and real arithmetic only. They use the pinned
mathlib directly.
