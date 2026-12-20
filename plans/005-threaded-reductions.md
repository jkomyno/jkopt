# Measure and remove discarded threaded reductions

P2 · Performance · S · Low risk · No dependencies · Base `4882d6a` plus local solver changes, 2026-12-20

## Context

`src/pdlp/engine.rs:417-431,450-461` collects block sums into two fresh
vectors per threaded CPU update. `if self.record` at lines 212 and 268
already skips computing movements on all but the last step of a batch.
`self.step(steps, false)` at line 494 still collects both sets of zeros.
A 100-step batch can discard 198 such collections. This is a source count.
The impact on runtime needs measurement.

## Scope and Git

Only `src/pdlp/engine.rs`, the existing solver tests in `tests/solver.rs`
and a measurement report at `benchmarks/threaded-reductions.md`. Follow
the indexed parallel chunking at line 418. Do not change numeric precision,
block order, step sizes, stopping logic, default dependencies or GPU paths.
Keep the checkout and unrelated changes. No commit or publication.

## Steps and tests

1. Run `mise exec -- cargo test --locked --features threads threads_take_the_same_steps_as_one_thread`.
   Expect a passing 53 by 71 case across 2, 3, 8 and 200 workers. Extend
   that test in `src/pdlp/engine.rs:717` to cover batches of 1, 6 and 100 plus
   empty dimensions. Preserve its candidate equality and movement tolerances.
   Collect release timings and allocation profiles before any refactor.
2. Run every primal and dual update but skip result collection when its
   movement will be discarded. Keep recorded additions in block order.
   Reuse session storage only if the profile warrants it. Repeat the command
   from step 1 and run `mise exec -- cargo test --locked --features threads --test solver`.
   Require identical candidate vectors and unchanged iteration counts at
   fixed thread count, with both f32 and f64 exercised.
3. Alternate old and new binaries on the same sparse LPs for at least 10
   paired trials with 1, 2 and 4 workers. Record input hashes, thread count,
   elapsed median and p95, residuals, iterations and allocation profile.
   Run `mise run check` and `git diff --check`. Expect zero exits.

## Done and stop conditions

- [ ] The unrecorded path collects no result vectors and the above tests pass.
- [ ] Record measurements, including slowdowns, and update `plans/README.md`.

Stop on altered reduction order, regression beyond baseline noise or a
required public interface change. Keep measurements separate from hook
experiments. An observer must never assume skipped movements were measured.
