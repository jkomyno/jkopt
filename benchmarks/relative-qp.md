# QP time and error compared with HiGHS

The 100× goal requires **both** time and error deltas at or below −99%
on the same problem. In the first five-round comparison, jkopt met that
goal on 15 of 79 QPs against HiGHS 1.16.1. The previous jkopt build met
it on 11. Two more crossed the time threshold on a repeat of the diagonal
suite. No model improved by 100× on both measures against the previous
jkopt build.

The median changes against HiGHS across the 79 problems were **−92.90%
time and −98.34% error** in the first comparison. All 79 time medians
were lower, 78 error medians were lower and one tied. The sample combines
25 diagonal and 36 dense generated portfolios, 16 Maros QPs and two warm
MPC steps. These results apply to the selected CPU cases.

## How to read the deltas

Each percentage is `100 × (jkopt / peer − 1)`. Negative values favor
jkopt. For continuous models the error is the largest of the independently
recomputed scaled primal residual, dual residual and gap on each solve.
Each comparison uses the ratio of the two medians. Group summaries take
the median of the per-model deltas. A lower maximum can still hide an
increase on one axis. The tables include all three axis deltas.

A dash means the percentage is undefined or unavailable. For example,
if HiGHS has zero dual error there is no percentage for that axis, even
if jkopt also has zero. A failed check, objective disagreement or time
overrun in any round disqualifies the pair from the summary. Raw trials
retain statuses and checks. For MILP the general trace reporter compares
absolute objective-to-bound distance divided by the greater of one and
the absolute objective. Feasibility and integrality are separate gates.

## What changed

**Diagonal budget QPs.** With a single weighted equality and finite variable
bounds, the [solver](../src/pdlp/auto/equality.rs) searches for one price.
At each price the variables can be solved independently and clipped to
their bounds. A Newton step uses the free variables. Bisection handles
flat intervals and steps outside the bracket. The full original KKT test
still decides acceptance. The trial shares the existing fallback budget.

The [first run](results/traces/relative/budgets-first.tsv) and the
[repeat with an exact gap check](results/traces/relative/budgets.tsv)
use the same 25 generated problems. Each size has five seeds, 100–104.
Development used seeds 0 and 1. The first run met both targets on three
of five 256-variable problems and all ten larger ones. The repeat met
both targets on all fifteen. Cases 256-101 and 256-102 were near the time
threshold. Every checked objective and floating-point residual matched
across the two runs.

| Variables | First Δ time vs HiGHS | Repeat Δ time vs HiGHS | Δ error vs HiGHS | Repeat Δ time vs previous | Δ error vs previous |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | −92.78% | −92.50% | −99.970% | −63.06% | −99.996% |
| 96 | −97.06% | −97.10% | −99.968% | −77.06% | −99.999% |
| 256 | −99.17% | −99.21% | −99.932% | −44.83% | +100.00% |
| 512 | −99.71% | −99.72% | −99.826% | −45.77% | +90.49% |
| 1,024 | −99.94% | −99.94% | −99.899% | −47.17% | +176.06% |

At the larger sizes, floating-point summation in the checker matters.
The [second check](../scripts/trace_cases.py) treats the generated
binary64 coefficients and exported coordinates as exact fractions
and recomputes the scaled complementarity gap, including the equality
and every box. Only the final ratio is converted back to a float.
All 25 rational gaps decreased against both peers. On the 512-variable
group the median rational gap delta was −99.988% against HiGHS and
−77.63% against the previous jkopt build, alongside the time deltas
above. This check covers the gap alone. It does not replace the primary
three-axis metric or prove exact optimality.

**Dense margin and projection QPs.** The [margin reduction](../src/pdlp/auto/margin.rs)
passes the lower triangle directly to Cholesky and rechecks the affected
row when rounding the margin inward. The [projection](../src/pdlp/direct/projection.rs)
skips redundant nonnegative rows during the active-set search. With one
active equality on a tall model it can spend one iteration correcting
the original equations with the existing QR factors. All rows remain
in the final check.

| Model | Δ time vs HiGHS | Δ error vs HiGHS | Δ time vs previous | Δ error vs previous |
| --- | ---: | ---: | ---: | ---: |
| primal1 | −98.06% | −95.54% | −26.24% | −71.13% |
| primal2 | −99.18% | −99.978% | −31.67% | −65.28% |
| primal3 | −99.52% | −98.79% | −22.68% | −96.07% |
| primal4 | −99.93% | −99.981% | −16.00% | −97.68% |
| dualc1 | −91.56% | −100% | −33.35% | −100% |
| dualc2 | −91.23% | 0% | −19.93% | −99.999996% |
| dualc5 | −92.37% | −73.31% | −9.13% | −67.01% |
| dualc8 | −94.03% | −70.51% | −4.97% | −99.999986% |

A −100% error delta means the floating-point checker measured zero.
The [full comparison](results/traces/relative/projection.tsv) includes
timing ranges. Against the previous build, the ranges overlap for
`primal1`, `dualc2`, `dualc5`, and `dualc8`. The unchanged dense
`dual1` control had a +27.38% time delta and 0% error delta, also with
overlapping times. Against HiGHS its deltas were −86.45% and −97.56%.
The [36 dense portfolios](results/traces/relative/portfolios.tsv)
showed −87.91% time and −97.07% error against HiGHS, and +1.28% time
and 0% error against the previous build. All 36 time ranges overlapped
between builds.

[Before](results/traces/relative/profiles-before/cases.tsv) and
[after](results/traces/relative/profiles-final/cases.tsv) profiles show
where work moved. Validating a temporary sparse Hessian used 15.5% of
samples on `primal2` and is no longer needed. On `dualc1` projection
fell from 59.7% to 21.8% of samples. KKT evaluation now accounts for
49.7% of the [average diagonal profile](results/traces/relative/profiles-final/families.tsv).

## Coverage and reproduction

Both builds passed the same 213 of 229 models in the [250 ms screen](results/traces/relative/continuous-screen.tsv).
The same seven LPs and nine QPs timed out. Among checked models only
the eight named in the second table changed iterations or answers.
In the [ten-round controls](results/traces/relative/recheck.tsv),
`greenbeb` had −4.17% time and 0% error against the previous build.
The time ranges overlap, so the prior slowdown remains unresolved.

Use the [trace setup](tracing.md#reproduce) to build the CPU workers with
`direct` at `ead8f6c` and `dfc3665`. Save their paths as `before` and
`after`. The run used one solver thread on an M1 Pro. Setup and fallback
were timed. Loading, checking and startup were outside the timer. The
harness reverses order across rounds and inputs. Each timed QP had one
second and a tolerance of 1e-8 for generated controls or 1e-6 for Maros
and warm steps. The generated cases also require agreement with the
planted objective. All 1,185 first-run solver trials passed.

Run from the revision containing this report. The current budget
command includes the rational check. The initial data predates that
additional check. Sampling runs were separate and overlapped other
verification work. Use the five-round comparisons for timing.

```sh
for group in budgets projection portfolios recheck continuous-screen; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" \
    --summary "$group.tsv" > "$group-trials.tsv"
done
# Run with each worker installed at .cache/trace/bin/jkopt and a fresh output directory.
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite budgets --limit 1.5 --window .15
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite maros warm --limit 1.5 --window .15 \
  --name primal1 primal2 primal3 primal4 primalc1 primalc2 primalc5 primalc8 \
  dual1 dual2 dual3 dual4 dualc1 dualc2 dualc5 dualc8 lipmwalk1 lipmwalk6
mise exec -- python3 scripts/report_traces.py "$raw" "$out"
```
