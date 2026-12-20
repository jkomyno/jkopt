# Label continuous dual objective estimates accurately

P1 · Correctness · S · Low risk · No dependencies · Base `4882d6a` plus local solver changes, 2026-12-20

## Why and current state

At `src/main.rs:206-212` the condition
`problem.quadratic().is_some() || solution.certificate.is_some()`
selects “dual estimate”. Ordinary stopped LPs print “dual bound”.
`src/pdlp/mod.rs:351-355` requires dual feasibility to claim a bound.
`src/pdlp/kkt.rs:307-316` may omit an infinite endpoint while charging
the multiplier to the residual. A finite number can therefore be inconclusive.

## Scope and Git

Only `src/main.rs` and `tests/milp_cli.rs`. Keep precision, numerical
results, exit codes, MILP bounds and proof output intact. Follow the
existing process test and Rust formatting. No commit or publication.

## Steps and tests

1. Run `rg -n 'dual bound|dual estimate' src tests scripts bench`.
   Check for consumers of the exact prefix. Add a process regression using
   `Command::new(env!("CARGO_BIN_EXE_jkopt"))` as in `tests/milp_cli.rs:10`.
   Minimize −x with x ≥ 0 and x ≤ 1 imposed as a row. Force PDHG at zero
   iterations. Confirm a positive dual residual and a finite estimate.
   Run `mise exec -- cargo test --locked --test milp_cli`. Expect the new
   assertion against the misleading label to fail before the change.
2. Use “dual estimate” consistently for continuous results. Keep the
   discrete “best bound” output at `src/main.rs:161`. Repeat the test.
   Require success on stopped and optimal LP, QP and existing MILP cases.
3. Run `mise run check && mise run check-lean`. Both must pass.
   Confirm no numerical differences in existing CLI assertions.

## Done and stop conditions

- [ ] `rg '"dual bound"' src/main.rs` has no matches.
- [ ] New regression and existing tests pass. Update `plans/README.md`.

Stop if the fixture does not establish a dual violation or a structured
consumer depends on that exact label. Document any compatibility decision.
Reserve future certified labels for explicit proof-bearing evidence.

## Reproduction on the current release build

```sh
printf 'NAME LP\nROWS\n N cost\n L cap\nCOLUMNS\n x cost -1 cap 1\nRHS\n rhs cap 1\nENDATA\n' | target/release/jkopt solve /dev/stdin --method pdhg --iteration-limit 0
```

Observed IterationLimit, dual residual 0.5, gap 0 and “dual bound” 0.
The feasible optimum is −1. Preserve this distinction in regression tests.
