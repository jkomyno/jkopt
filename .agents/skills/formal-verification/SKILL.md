---
name: formal-verification
description: Replay jkopt's Lean LP, convex QP, SOCP and MILP proofs when changing numerical precision, objective conventions, stopping tests, exported answers, certificate witnesses or their translation.
---

# Verify jkopt results

Run `mise run check-lean` at the repository root. It builds the release CLI
and Rust examples, checks the controls and audits the CPU replay. Lean and
mathlib are pinned to 4.36.0. Run `mise run check` for the Rust suite.
See the [guide](../../../verification/README.md) for prerequisites and examples.

## Read the result

* Direct optimality certificates prove exact feasibility and an absolute
  objective error bound on the represented model. For the 14 rounded
  cases `nearby` bounds coordinate and objective errors relative to an
  exact optimizer. Separately, `rowError` proves the maximum violation,
  checks the scaled bound and classifies the original words as feasible
  or infeasible. Read both statements before reporting accuracy.
* A Farkas proof excludes every feasible point. An unbounded ray must
  start feasible, stay feasible and beat every possible lower bound.
* A failed search, missing evidence, timeout, failed axiom audit or Lean
  error leaves a result unverified. Check the model translation and claim
  before classifying a failure as a solver bug.
* CI runs `python3 -B verification/replay.py target/release/jkopt --strict`.
  It requires exact optima on seeds 16037, 20985, 21254 and 26752, checks
  the historical refutations and replays the [37 further exceptions](../../../benchmarks/results/lean-lp-exceptions.tsv)
  and [eight second-sample cases](../../../benchmarks/results/lean-lp-holdout.tsv).
  See the [two-million-case audit](../../../benchmarks/lean-certificates.md)
  for numerical sweeps. Use `--point` to check the exported coordinates.
  Count unresolved rows as well as wrong objectives.

## Check changes

* Add `--save /tmp/jkopt-review.lean` with a fresh path. Inspect the original
  MPS/QPS or Rust model, column order, bounds, Hessian convention, cone
  offsets, integer columns, point, reported value and proof statement. Run
  `(cd verification && lake env lean -DwarningAsError=true /tmp/jkopt-review.lean)`.
  The Python replay additionally audits dependencies of named theorems.
* Run `python3 -B verification/test_certificate.py Controls.test_mutated_decoder`
  for a scratch mutation that decodes 2.0 as 1.0. The certificate must fail
  at the bit proof. Add a rejection test for each new guarantee and rerun
  the positive replay. Never relax tolerances or allow extra axioms to
  clear a failure.

## Coverage and drift

Last checked against `d9516d6e72a0c541a717c5424b8b79e08267c294`. Inspect subsequent changes with

```sh
git diff d9516d6 -- src/main.rs src/mps.rs src/scalar.rs src/pdlp examples/lean_*.rs examples/audit_simplex.rs scripts/check_small_lp.py benchmarks/results/lean-lp-exceptions.tsv benchmarks/results/lean-lp-holdout.tsv verification
```

| Code or model | Evidence and limits |
| --- | --- |
| `src/scalar.rs` Real::to_f64 and Precision | `Jkopt.widenToDouble` covers every finite supported storage value. `weightedError`, `relaxRow` and `transferWeighted` require explicit feature bounds. `Formats.lean` checks boundary words and compression loss. Rust casts, GPU arithmetic and device rounding remain outside the proof. |
| `src/pdlp/simplex.rs` hidden_violation, refactor, correct, solve_after and `src/pdlp/mod.rs` Solver::check_scaled_lp and needs_objective_polish | Cold and warm Rust tests exercise basis repair, PDHG refinement and budget limits. The replay checks exported answers. `parse_qps`, `save_point` and the Python translation are trusted or tested. |
| `src/sparse.rs` Csr::cast and row_dot, `examples/lean_rows.rs`, `verification/arithmetic.py` | Ten CPU rows check input conversion at the product level, multiplication and prefix addition. `productError`, `reductionError` and `rowDecision` require evidence for each operation. A different reduction order needs its own evidence. |
| `src/pdlp/certificate.rs`, `examples/lean_rays.rs`, `verification/rays.py` | One signed Farkas combination and one feasible improving half-line use real Rust witnesses. `Jkopt.unboundedRay` proves unboundedness below. |
| `examples/lean_cone.rs`, `verification/recover.py` | Active sets, quadratic squares, Lorentz vectors and integer splits are untrusted proposals. `Jkopt.coneNonneg` checks the pairing. `splitBound` and `impossible` cover the independent MILP proof tree. Solver pruning remains outside the proof. |
| `verification/certificate.py` emit, emit_nearby, emit_row_error, verify, check | `Jkopt.certify` and `errorBound` apply to feasible real points of the emitted problem. Check the exact statement and its axiom audit before claiming coverage. |

After a covered change, inspect the diff and regenerated statements, rerun
the controls and positive replay, and update both commit references once
the mapping still holds. Use pstack's `maintain-formal-verification-skill`
for a wider review after drift.
