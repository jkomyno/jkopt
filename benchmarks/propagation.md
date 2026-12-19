# Forced zeros in wide LPs

The [follow-up on smaller bases and row corrections](lp-balances.md)
repeats these comparisons and checks six additional orderings.

Two Netlib LPs that [previously lagged HiGHS](nested-socp.md#lp-experiments)
now have lower median solve time and lower worst checked error. With HiGHS
1.16.1 in automatic mode, `woodw` measured **−35.33% time and −38.84% error**
and `greenbeb` measured **−37.38% time and −88.49% error**. Only `woodw`
had completely separated timing ranges. Neither reached −99% on both axes.

## What changed

For nonnegative variables, a row such as `2x + 3y ≤ 0` forces both
variables to zero. Removing them can expose another such row. The
[LP selector](../src/pdlp/auto.rs) now considers these cascades on large,
wide, mostly equality-constrained LPs with sparse costs. This path requires
a substantial population of forcing rows and either nonnegative variables
without upper bounds or at least one free variable. Models like `greenbea`
retain their previous boxed start.

The [reduction](../src/pdlp/auto/reduce.rs) can substitute a singleton
column in a long total without introducing new matrix entries elsewhere.
On models with free variables it instead limits substitution to short
rows to keep the reduced costs sparse. In development traces this removed
3,050 fixed variables and 161 pivots on `woodw`, and 1,278 fixed variables
and 563 pivots on `greenbeb`. The latter still took 6,539 reported iterations
against 6,770 previously. Most of the gain there came from making the
basis smaller. On `woodw` the iteration count fell from 1,419 to 773.

A correction scored with ordinary sums alone could lower the reported
error while increasing the violation computed with exact products. The
[correction](../src/pdlp/auto/reduce/polish.rs) now tests both ordinary
and compensated sums in the original coordinates. It checks every affected
row before moving a variable, including inequalities that were satisfied.
It retains a point only when the combined squared violation and the worst
original KKT error both decrease. Up to three sweeps share the trial's
iteration and time limits. Automatic fallback and the final acceptance
test still use the original problem.

## Measurements

One CPU thread on an Apple M1 Pro. Each comparison uses five fresh rounds
with a one-second limit per solver, reversing solve order between rounds.
The clock covers construction of the LP solver, presolve, solution,
recovery, correction and any fallback. Parsing, exporting the point and
independent checks run outside that clock. Both jkopt workers use
`Solver::new_lp` with the `direct` feature. The old worker comes from
`b50687f` (same solver source as `a715010`), the new one from `e12679d`.

All deltas use 100 × (jkopt median / peer median − 1). Negative values
favor jkopt. Error is the maximum of scaled primal infeasibility, dual
infeasibility and relative gap per trial, then the median across trials.
The supplemental **primal norm** uses exact rational products, sums
and endpoint differences on the binary64 inputs. For each row the
[checker](../scripts/compare_netlib.py) takes the larger violation before
and after clipping the variables to bounds. It includes the variable
violations and rounds the distances for an unscaled Euclidean norm.
This independent check covers primal feasibility only.

Each percentage requires five successful pairs that pass the 1e-8
residual and objective checks, and a nonzero reference. The raw files
retain all attempts. The original `woodw` dual residual was **+13.67%**
against automatic HiGHS even though its primal error fell. On `greenbeb`
the dual residual fell **17.53%**. The aggregate wins do not extend to
every component.

| Model | HiGHS method | Old time Δ | Old error Δ | New time Δ | New error Δ | New primal norm Δ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `woodw` | Auto | +31.21% | +65.95% | −35.33% | −38.84% | −65.72% |
| `greenbeb` | Auto | +14.85% | −83.82% | −37.38% | −88.49% | −93.81% |
| `woodw` | IPM | −34.65% | −65.06% | −68.91% | −87.12% | −66.06% |
| `greenbeb` | IPM | +163.07% | −76.26% | +22.64% | −83.12% | −92.70% |

[Automatic results](results/traces/propagation/lp-recheck.tsv) and
[IPM results](results/traces/propagation/lp-ipm.tsv) include ranges and
the direct comparison between builds. In the automatic run, relative to
the previous jkopt build, `woodw` improved by **−50.71% time and −63.15%
error**, and `greenbeb` by **−45.47% time and −28.88% error**. Their primal
norms fell by 25.21% and 49.33% respectively. Both builds passed `greenbea`.
The HiGHS primal residual exceeded 1e-8 with both methods, so neither
comparison qualifies for percentages.

## Sensitivity to ordering

Three deterministic shuffles per model change row and column order.
I checked the transformed matrices, bounds and objectives by name.
These are sensitivity tests on the same two LPs. They provide no
independent sample of new applications. The original five rounds
are [recorded separately](results/traces/propagation/reordered.tsv)
from a [second five-round run](results/traces/propagation/repeat.tsv).
All deltas here use HiGHS automatic mode.

| Input | First time Δ | First error Δ | Repeat time Δ | Repeat error Δ |
| --- | ---: | ---: | ---: | ---: |
| `woodw-0` | −39.23% | −85.09% | −36.83% | −85.09% |
| `woodw-1` | −35.04% | −64.54% | −38.21% | −64.54% |
| `woodw-2` | −40.34% | −33.80% | −39.82% | −33.80% |
| `greenbeb-0` | +32.12% | −82.48% | — | — |
| `greenbeb-1` | — | — | −14.40% | −95.03% |
| `greenbeb-2` | +5.64% | −65.20% | — | — |

On `woodw-1` the primal norm improved 40.61% against HiGHS but rose
4.34% against the previous jkopt build in both runs. The two jkopt
builds each timed out once on `greenbeb-1` in the first run and once
on `greenbeb-0` in the repeat. HiGHS timed out once on `greenbeb-2`
in the repeat. The original `greenbeb` speed advantage is sensitive
to order. The reduced solve has half the time limit. If it runs out,
a fresh solve of the original model must fit in the remaining time.

## Profiling and controls

The [before](results/traces/propagation/profile-before/cases.tsv),
[after](results/traces/propagation/profile/cases.tsv) and
[HiGHS IPM](results/traces/propagation/profile-ipm/cases.tsv)
profiles are separate diagnostic runs. Some overlapped compilation.
Use their sampled functions for attribution and the five-round runs for
timing. On `woodw`, original-row recomputation now takes 28.6% of jkopt
samples. HiGHS spends 12.4% pricing by row. On `greenbeb`, basis solves
take 24.4% of jkopt samples. HiGHS spends 12.2% in the upper triangular
solve and 11.0% pricing by column. Reusing the unchanged prefix of long
sums and reducing sparse solve work are the next experiments.

The [single-round screen](results/traces/propagation/continuous-screen.tsv)
covered 91 Netlib LPs and 138 Maros QPs at 250 ms each. Both builds
returned the same 213 checked optima and 16 timeouts, including timeouts
on both green models. Four worst errors changed and all four fell.
I reran the other three changed models against automatic HiGHS at one
second for five rounds, with the same independent checks as above.

| Control | Time Δ | Error Δ | Primal norm Δ |
| --- | ---: | ---: | ---: |
| `boeing1` | −64.00% | −40.13% | −58.99% |
| `finnis` | −48.45% | −41.49% | −15.23% |
| `fit2p` | −83.46% | −98.92% | −24.11% |

In the [control replay](results/traces/propagation/lp-controls.tsv),
the simplex refinement for energy-scaled models also helped `boeing1`
and `finnis`. Against the previous build they measured −0.61% time and
−89.23% error, and +0.09% time and −99.80% error respectively. Both
timing ranges overlapped across builds. The `finnis` dual residual
remained 65.64% larger than HiGHS's. The error change on `fit2p` did
not repeat at one second (−2.03% time and 0.00% error change against
the previous build). Its [profile](results/traces/propagation/profile-controls/cases.tsv)
shows the direct factorization path. The short screen alone cannot
attribute this difference to a solver change.

## Reproduction

Build the [trace workers](tracing.md#reproduce) for the revisions above.
Use the comparison scripts from this report’s revision. Each profile directory
contains the worker digests and sampling configuration.

```sh
for group in lp-recheck lp-ipm reordered continuous-screen lp-controls; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" \
    --summary "$group.tsv" > "$group-trials.tsv"
done
# Repeat the reordered group independently and save as repeat.tsv and repeat-trials.tsv.
# Install each worker as .cache/trace/bin/jkopt and use fresh output directories.
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite netlib reordered \
  --limit 1.5 --window .15 --name greenbea greenbeb woodw greenbeb-{0,1,2} woodw-{0,1,2}
mise exec -- python3 scripts/report_traces.py "$raw" "$out"
# Repeat with the new worker and --suite ipm for the interior-point comparison.
# Use --suite netlib --name boeing1 finnis fit2p for the controls.
```
