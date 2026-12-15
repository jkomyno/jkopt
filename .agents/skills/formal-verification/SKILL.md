---
name: formal-verification
description: Replay jkopt's Lean LP and convex QP proofs when changing precision, objective conventions, stopping tests, CLI point exports, certificate witnesses or their translation.
---

# Verify jkopt results

Run `mise run check-lean` at the repository root. It builds the release binary
and replays the real CPU CLI, format proofs, axiom audits and rejection tests.
Lean and mathlib are pinned to 4.36.0. See [the example and scope](../../../verification/README.md).
Use `mise run check` for the Rust suite.

## Read the result

A certificate proves exact feasibility and an absolute bound on objective
error for the represented model. Missing evidence, a timeout, a failed
audit or any Lean error leaves a result unverified. Inspect the input
translation before classifying a failure as a solver bug.

* Run `python3 -B verification/replay.py target/release/jkopt --strict`
  to fail on any live false optimum. The normal replay also reports known
  findings and checks that Lean still refutes the archived answers.
* The open simplex seeds are 16037, 20985 and 21254. For 16037 the returned
  x exceeds 10 by one binary64 step. At the bound the first row requires
  y ≤ 1. The other two points violate rows inside the variable bounds.
  Keep these in [PROBLEMS.md](../../../PROBLEMS.md) until corrected.
* To inspect a proof add `--save /tmp/jkopt-review.lean` with a fresh path.
  Compare the original MPS/QPS, column order, bounds, Hessian convention,
  point and objective to the emitted statement. Run
  `(cd verification && lake env lean /tmp/jkopt-review.lean)` for direct
  kernel feedback. The Python replay also checks the axiom list.
* Run `python3 -B verification/test_certificate.py Controls.test_mutated_decoder`
  for a scratch mutation. It makes Python decode 2.0 as 1.0. The real
  certificate path must reject it at the bit proof. Add a failing control
  for each new guarantee and replay the positive case after restoring it.
  Never relax tolerances or allow extra axioms to clear a failure.

## Coverage and drift

Last checked against `458207ff872167b5f297911ddc55a284d3130a8f`.
From that commit, inspect changes with
`git diff 458207f -- src/main.rs src/mps.rs src/scalar.rs src/pdlp scripts/check_small_lp.py verification`.

| Code or model | Evidence and limits |
| --- | --- |
| `src/scalar.rs` Real::to_f64 and Precision | `verification/Jkopt.lean` proves binary32 representability and bfloat16 padding. `Formats.lean` checks boundary words and compression loss. Device arithmetic and Rust casts are outside the proof. |
| `src/mps.rs` parse_qps, `src/main.rs` save_point, `src/pdlp/mod.rs` Solver::solve, `src/pdlp/kkt.rs` evaluate | `verification/replay.py` exercises six CPU solves plus the three simplex regressions from `scripts/check_small_lp.py`. The proofs concern exported answers. The parser, numerical algorithms and translations remain trusted or tested. |
| `verification/certificate.py` emit, verify, check | `Jkopt.certify` and `Jkopt.errorBound` cover all feasible real points of the emitted LP or QP. `Jkopt.transfer` needs explicit containment and error hypotheses. The mixed-format witness is synthetic. No cone or integer certificates are covered. |

After a covered change, inspect the diff and regenerated statements, rerun
the controls and positive replay, and update the coverage record and both
commit references only once the mapping still holds. Use pstack's
`maintain-formal-verification-skill` for a wider review after drift.
