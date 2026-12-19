Archived from an untracked scratch note, `gains/notes` (2026-12-19).

## What changed after tracing

Four changes keep the same solver interfaces, arithmetic precision and stopping
rules. The [before and after trials](../../../../benchmarks/results/traces/changes/focus.tsv) use the
same trace worker with different library builds. The [new profiles](../../../../benchmarks/results/traces/changes/profiles/cases.tsv)
are separate runs. Use the profiles to locate remaining costs and the paired
trials for elapsed times.

**MILP presolve.** [Binary fixing](../../../../src/pdlp/milp/reduce.rs) checks both
directions of each switch. A move to an endpoint is safe when it can only
improve or preserve the objective and cannot tighten any finite row side.
The existing compressor requires exactly representable substitutions.
On `neos-3048764-nadi` this removes enough work to solve at the root.

**MILP feasibility.** [Group exchanges](../../../../src/pdlp/milp/jump/choices.rs)
keep exactly one option per group. Scoring projects out private continuous
loads, then checks the recovered assignment against the original rows with
zero tolerance. A failed search falls back to the existing repair and
branching code. The [assignment replay](../../../../benchmarks/results/traces/changes/assignments.tsv)
uses one 250 ms solve per solver and input. Each seed produces four instances
with slack from 3 to 6. Odd seeds include signed resource demands.

| Seeds | Before | After | HiGHS |
| --- | ---: | ---: | ---: |
| 0–23, development | 67/96 | 96/96 | 89/96 |
| 100–123, fresh at first evaluation | 69/96 | 95/96 | 91/96 |

All 191 successes finished before the first LP. The remaining case, seed 119
with slack 3, timed out on all three workers. The check requires exact
integrality, a recomputed feasible point and a closed objective gap.

**LP.** [Dual simplex](../../../../src/pdlp/simplex.rs) compares eight entries of a
dense pivot row at once. Visiting the qualifying bits in ascending order
keeps the previous ratio test and tie order. The sparse path uses the
existing sorted indices. Larger index lists, block maxima and alternative
pricing policies failed to improve both large target LPs.

**SOCP.** The [cone step](../../../../src/pdlp/conic.rs) keeps the three values of a
small Lorentz cone in a fixed array through projection and recentering.
The same norm calculation handles extreme magnitudes. Other cone sizes
keep the general loop.

**QP.** Reusing pivot reciprocals during sparse factorization did not
improve the seven-run median on `qbeaconf`. The shipped QP code is unchanged.
Refactorization still accounted for 42% of `dual3` samples and sparse
factorization for 33% on `qbeaconf`.

### Coverage and method

The [250 ms screen](../../../../benchmarks/results/traces/changes/screen.tsv) covers 91 Netlib LPs,
104 MILPs from holdout, unseen and transfer, and 36 structured controls.
Both builds reached 146 common checked optima with identical reported
objectives, bounds and available residuals. The only status change was
`nadi`. The new build reported 147 checked optima, 80 timeouts and four
infeasible models. This screen does not certify infeasibility. The screen
and generated assignment checks overlapped Rust verification. Use them
for coverage. Solver order alternates across inputs and rounds.

The focused run uses five trials per model, one second per solver on a
10-core M1 Pro. Model loading, startup and validation are outside the timed
region. Each fresh solve includes setup, unsuccessful attempts and fallback.
Warm QP controls reuse the previous solution. Tolerances are 1e-8 for LP
and MILP and 1e-6 for QP and SOCP. HiGHS uses one thread with automatic
method selection. SOCP uses Clarabel. Compare elapsed times only where
both results pass the independent checks.

Build the [trace worker](#reproduce) at `3e7cebc` for the baseline and
again with the solver changes. Save each executable before rebuilding.
The replay expects the HiGHS worker under `.cache/trace/bin`.

```sh
for group in focus assignments screen; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" > "$group.tsv"
done
```
