# Checked LP, QP and SOCP experiments

The [follow-up on nested SOCP losses](nested-socp.md) includes the
curvature fix, fresh analytic controls and a new LP recheck.

The clearest improvements came from avoiding an iterative solve that the
model structure made unnecessary. On `chainsing-1000-2` the new SOCP
constructor took seven steps and measured **−98.97% time and −99.999980%
error against Clarabel**. On the 24 newly generated coupled QPs the median
of per-model deltas was **−65.26% time and −97.83% error against HiGHS**.
The two hard simplex cases still took longer than HiGHS.

## What changed

* **SOCP.** `Solver::new_socp` can eliminate linked square epigraphs,
  take projected diagonal Newton steps and recover duals in reverse order.
  A second reduction turns sums of affine squares into an equality KKT
  system. It reuses one regularized factor and corrects against the
  original equations. Both proposals face the original conic KKT check.
  Rejection charges the elapsed time and iterations before PDHG takes
  over. This covers two structures. General SOCPs still use PDHG.
* **QP.** Sparse, coupled models with many equalities can start Newton
  iterations directly. The predictor estimates centering. Only the
  corrector uses a residual solve with the existing numeric factor on
  selected models. A capped polish retains the best checked answer.
  A separate attempt at fixing the active face hurt `qbeaconf` and was
  discarded.
* **LP.** Two masks per eight columns track which directions can move.
  The dual ratio test reads fewer reduced costs and keeps column order.
  Exchanges and flips update the masks. Packed triangular factors and
  wider update loops showed inconsistent gains and were dropped.
* **API.** The trace worker uses `Solver::new_lp`, `Solver::new_qp` and
  `Solver::new_socp` for known families. The existing `solve_milp` entry
  enforces integer columns. The C interface uses the new SOCP route for
  automatic conic solves. The explicit first-order method stays available.
  The constructor checks use the stored Hessian and cone metadata.
  No speedup is attributed to the API change alone.

## Five-round comparisons

The old and new columns compare each build with **the same external
solver** on each row. Each percentage is 100 × (jkopt median / peer median
− 1). Negative values favor jkopt. Error is the maximum of scaled primal
residual, dual residual and gap, recomputed on the original problem for
each solve, then aggregated by median. A comparison requires five checked
pairs within budget and objective agreement at the requested tolerance.
A dash indicates a rejected comparison or an undefined percentage.

### HiGHS 1.16.1

| Model | Old time Δ | Old error Δ | New time Δ | New error Δ |
| --- | ---: | ---: | ---: | ---: |
| `stair` | −27.97% | −99.17% | −27.37% | −99.17% |
| `woodw` | +62.98% | +65.95% | +41.69% | +65.95% |
| `stocfor2` | −13.14% | −47.83% | −9.93% | −47.83% |
| `greenbeb` | +41.27% | −83.82% | +32.84% | −83.82% |
| `cvxqp1_s` | −28.18% | +2,295,142.03% | −62.43% | −95.26% |
| `cvxqp2_s` | −62.34% | +125,829.66% | −62.35% | +125,829.66% |
| `cvxqp3_s` | +4.71% | +273,400,014.21% | −47.91% | −88.78% |
| `dual3` | −91.59% | −88.61% | −92.26% | −88.61% |
| `qbeaconf` | +25.21% | +149,301.51% | −2.45% | −99.98% |
| `qsc205` | −35.60% | +4,106,845.35% | −53.51% | −99.999422% |
| `assignment-0` | −94.94% | — | −94.96% | — |
| `assignment-1` | −91.93% | — | −92.43% | — |
| `assignment-2` | −93.68% | — | −94.18% | — |
| `assignment-3` | −94.46% | — | −94.60% | — |

All four integer controls had zero bound gap on both sides, so their
error percentages are undefined. On `cvxqp2_s` the unchanged solver error
was 3.31e-11 against 2.63e-14. On `qbeaconf` timing ranges overlap, and
the smaller maximum error hides a **+178.28%** primal residual delta.
The [full table](results/traces/families/families.tsv) gives each component
and timing range. The [individual trials](results/traces/families/families-trials.tsv)
include iterations and solver order.

For the [coupled controls](results/traces/families/coupled.tsv) we froze
the solver policy before drawing the extra cases. We planted optima and
multipliers with active box bounds on cyclic, strictly convex QPs with
40, 96, 176 or 224 variables and one equality per two variables or three
per four. Seeds 840–842 give 24 instances. All
[360 solver results](results/traces/families/coupled-trials.tsv) passed.
The prior build had −34.59% time and +68,374,756.07% error against HiGHS.
The new build was better on both measures on 23 of 24. The exception
`coupled-96-48-841` measured −64.03% time and +2.52% error.

### Clarabel 0.11.1

Both runs use the same test for objective agreement as for the requested
solve tolerance. The second run tightens that tolerance by a factor of ten
for both solvers. It also tightens the agreement test.

| Model | Time Δ at 1e-6 | Error Δ at 1e-6 | Time Δ at 1e-7 | Error Δ at 1e-7 |
| --- | ---: | ---: | ---: | ---: |
| `chainsing-1000-1` | −97.87% | −99.999998% | −97.93% | −99.999998% |
| `chainsing-1000-2` | −98.97% | −99.999980% | — | — |
| `chainsing-1000-3` | −98.89% | −99.999993% | −98.91% | −99.999625% |
| `chainsing-10000-1` | −97.91% | −99.999826% | −97.86% | −99.999826% |
| `chainsing-10000-2` | — | — | — | — |
| `chainsing-10000-3` | −98.98% | −99.98% | — | — |
| `sambal` | — | — | −80.90% | −99.999846% |

All dashes above are objective mismatches despite passing residual checks.
A separate [untimed reference check](results/traces/families/cone-reference.tsv)
asked Clarabel for 1e-8 and 1e-10 with a ten-second limit. At 1e-8 it
verified all seven and agreed with every jkopt objective to within 6.25e-8
relative to the larger of one and the reference magnitude. At 1e-10 it
verified three and returned `AlmostSolved` on four. These diagnostics
leave the timed comparisons unchanged.

The [smaller models](results/traces/families/families.tsv) and
[larger controls](results/traces/families/large-cones.tsv) have separate
budgets. See the [small](results/traces/families/cones-tight.tsv)
and [large](results/traces/families/large-cones-tight.tsv) tighter runs.
The 100× goal requires both deltas at or below −99% on the same case.
No comparison with an external solver reached both thresholds. At 1e-6,
three models reached both against the previous jkopt build.

| Model | Time Δ vs previous jkopt | Error Δ vs previous jkopt |
| --- | ---: | ---: |
| `chainsing-1000-2` | −99.63% | −99.999996% |
| `chainsing-1000-3` | −99.36% | −99.999999% |
| `chainsing-10000-3` | −99.53% | −99.999119% |

The latter has a +10,956.38% dual residual delta against Clarabel
at 1e-6, even though its maximum error was smaller. These comparisons
do not establish improvement in every component.

## What the profiles show

[Before](results/traces/families/profiles-before/cases.tsv) and
[after](results/traces/families/profiles-final/cases.tsv) samples cover
all 45 models. On `woodw`, the share in the dual step fell from 30.1% to
14.2%. Pricing now accounts for 17.6%. On `greenbeb`, forward basis solves
still account for 17.8%. On `cvxqp3_s` the largest share moved from the
linear solve to the Newton step. The new `chainsing` path spends 44.6%
on the reduction and 25.5% on checking optimality, averaged over the six
models. The earlier cone step alone accounted for 57.0%.

The [Clarabel replay](results/traces/families/clarabel.txt) reports nested
phase timers separately. For example, on `chainsing-1000-1` updating and
solving KKT systems together accounted for 83.4% of interior iteration
time. These are shares within each solver. Profiles ran separately from
the five timing rounds and could overlap verification.

## Short deadlines

In the [250 ms screen](results/traces/families/continuous-screen.tsv)
both builds verified the same 213 of 229 Netlib LPs and Maros QPs.
Only four passing models changed maximum error. Against the previous
build, `cvxqp1_s`, `cvxqp3_s`, `qbeaconf` and `qsc205` all improved on
that metric. This single-pass screen checks for regressions. Use the
five-round tables for speed comparisons.

The earlier build had 16 timeouts. The candidate had 15 timeouts and
one numerical stop on `greenbea`. The latter reached its final basis as
time ran out and skipped refinement. With a one-second limit
[both builds passed](results/traces/families/lp-recheck.tsv) all five
times. HiGHS returned an optimal status but exceeded the checked primal
threshold in every round, so this row has no percentage comparison with
HiGHS. The recheck confirmed the LP losses on `greenbeb` (+34.35% time,
−83.82% error) and `woodw` (+43.48% time, +65.95% error).

In `21cac7e`, an expired budget that prevents simplex from refining a
finite point now returns a time limit and retains the basis. A deterministic
test uses a row with coefficient 49 whose activity rounds just below 1.
The test failed before this change and passes with it. Nonfinite points
still trigger numerical failure. [Separate profiles](results/traces/families/profiles-deadline/cases.tsv)
cover all three LPs after the fix.

The [post-fix screen](results/traces/families/deadline/continuous-screen.tsv)
verified the same 213 models. Both builds reported time limits on the
other 16, including `greenbea`. In the [one-second retest](results/traces/families/deadline/lp-recheck.tsv)
both jkopt builds again passed all five rounds on each LP. HiGHS failed
the `greenbea` primal check again. Against HiGHS, `greenbeb` measured
+33.62% time and −83.82% error, and `woodw` measured +48.80% time and
+65.95% error. Against the prior jkopt build these were −7.32% and
−11.33% time respectively with 0% error change on both.

For the GPU experiment see [paired H100 layer results](README.md#h100-paired-layer-runs).
The layer comparison measures complete forward and adjoint passes against
a CPU reference with planted answers.

## Reproduction

Use the [trace setup](tracing.md#reproduce) to build `direct` workers at
`7827c0e` and `6266025`. The timing runs used an Apple M1 Pro and one
solver thread. Construction, accepted and failed attempts, verification
inside the solver and fallback count toward time. Parsing, process startup,
export and independent checking are outside the timer. The order reverses
between rounds. The main budget is one second, or three seconds for the
larger cones. LP and integer controls use 1e-8, QPs use 1e-6.
Run the scripts from the revision containing this report. For the
post-fix screen and LP recheck, replace the second worker with the
one at `21cac7e` and use separate output paths.

```sh
for group in families coupled cones-tight large-cones large-cones-tight continuous-screen lp-recheck; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" \
    --summary "$group.tsv" > "$group-trials.tsv"
done
# Install each build as .cache/trace/bin/jkopt and use fresh output directories.
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite coupled --limit 1.5 --window .15
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite netlib maros cblib controls \
  --limit 1.5 --window .15 --name greenbeb woodw stocfor2 stair cvxqp1_s cvxqp2_s \
  cvxqp3_s dual3 qsc205 qbeaconf sambal chainsing-1000-{1,2,3} \
  chainsing-10000-{1,2,3} assignment-{0,1,2,3}
mise exec -- python3 scripts/report_traces.py "$raw" "$out"
mise exec -- uv run scripts/trace_solvers.py "$timers" --suite cblib --limit 3 \
  --window .15 --clarabel-timers --name sambal chainsing-1000-{1,2,3} \
  chainsing-10000-{1,2,3} > clarabel.txt
```
