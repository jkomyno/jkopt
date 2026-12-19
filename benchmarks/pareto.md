# Where jkopt wins and where it trails

These CPU comparisons measure two separate outcomes. How many models pass
the independent checks within budget? Where both solvers pass every trial,
which has the lower median solve time? A lead on either aggregate can hide
losses on individual problems. Run `python3 scripts/pareto_report.py` to
recompute the paired counts from the [trial records](results/pareto/).

The [cross-solver audit](cross-solver-audit.md) extends the comparison to
both HiGHS modes, quadratic and conic solvers and the full MIPLIB list.
In that audit's five-second retest, HiGHS IPM beat jkopt on time and
all three residuals on `dfl001`.
The earlier PIQP lead on `ksip` reversed in the projection runs below.

## Next three priorities

1. **Improve QP accuracy and time together.** PIQP still won
   28 of 121 shared timings in the [signed bound sweep](#signed-bound-elimination).
   Close the remaining gaps on `qship04l` and `qship04s`, monitoring
   cancellation when recovering active bound prices.
2. **Reduce LP factorization cost.** On [dfl001](#dfl001-factorization)
   the next experiment needs to reduce numerical factor work or Newton
   steps. Track intermittent misses on `maros-r7` and `pilot87` in
   [repeat runs](#netlib-regression-checks). On `greenbeb`, target pivot
   time. HiGHS IPM took 177 ms against 616 ms for jkopt in the
   [one-second sweep](#netlib-trials).
3. **Strengthen MILP bounds.** The [pricing change](#integer-pricing)
   recovered the missing infeasibility result. Monitor `neos-1445743`,
   which came within 1.1 seconds of timing out. Compare root and final
   bounds on the 18 outstanding losses after the [integer cost
   improvement](#mandatory-integer-costs). Keep the separate
   [reference dispute](milp-23.md#why-the-official-audit-fails) out of
   the win count until it is resolved.

## Signed bound elimination

The [reduced Newton system](../docs/architecture.md#eliminate-a-signed-identity-block-in-sparse-qp-trials)
factors the coupled Hessian and general constraints, eliminating one
signed bound per variable. This avoids ordering and factoring the bound
rows. The solver recovers their multipliers for each right-hand side.
The earlier [bound experiment](#development-runs) had mixed results,
so this version targets the sparse curvature regime already used for
delayed refinement. We limited the trial to 512–4,096 variables,
the lower cutoff for sparse polishing and the upper cutoff used for
other small QP trial heuristics. These limits are empirical.

The [25-round development comparison](results/pareto/maros-condensed-focus.tsv)
used a half-second budget and 1e-6 absolute tolerance. The timing ranges
of the two jkopt builds were disjoint on each target. The sum of the
three medians fell from 15.277 to 12.790 ms. Median times include setup
and solve, excluding parsing and process startup.

| Model | Factor dimension | Prior ms | New ms | PIQP 0.8.2 ms | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| qship04l | 4,638 → 2,520 | 5.757 | 4.955 | 4.949 | 1.16× |
| qship04s | 3,318 → 1,860 | 4.279 | 3.597 | 3.485 | 1.19× |
| qscrs8 | 2,828 → 1,659 | 5.241 | 4.238 | 4.429 | 1.24× |

The duality gap fell slightly on both ship models. On `qscrs8` it
rose from 1.64483e-9 to 1.64559e-9. All three dual residuals rose.
The largest increase was on `qscrs8`, from 4.96e-17 to 6.55e-14.
Its primal residual rose from 1.01e-15 to 1.10e-14. We kept the
previous centering and step-length parameters after trying alternatives
on these development cases. These cases informed the selection rule.

In the [11-round comparison at 1e-8](results/pareto/maros-condensed-strict.tsv),
both jkopt builds and PIQP passed every trial. jkopt won all three medians
against PIQP, but each timing range overlapped PIQP's. On `qship04s`
the margin was just 3 microseconds.

| Model | Prior ms | New ms | PIQP ms |
| --- | ---: | ---: | ---: |
| qship04l | 6.277 | 5.300 | 5.416 |
| qship04s | 4.382 | 3.700 | 3.703 |
| qscrs8 | 5.638 | 4.424 | 4.869 |

In the [five-round sweep](results/pareto/maros-condensed.tsv) at 1e-6,
both jkopt builds verified 130 of 138 cases every round. The
[export audit](results/maros-condensed-points.tsv) found identical
iteration counts on those 130 and matching solution digests on 127.
Only the three targets changed. Both builds timed out on the same eight
cases. The median duality gap stayed at 8.64e-10. The new build
improved 69 median times and lost 61, a 1.002× median speedup.
Three gains and one loss had disjoint ranges.

On 121 cases shared with PIQP 0.8.2, jkopt went from 92 to 93
timing wins. PIQP retained a lower median gap, 8.01e-11 against
8.30e-10. Counting time and all three residuals together, jkopt
dominated on 34 models, PIQP on 15 and neither on 72.

A [21-round repeat](results/pareto/maros-condensed-repeat.tsv)
covered four cases with disjoint losses in the first three rounds.
`stadat3` recovered. `cvxqp2_m`, `hs76` and `qptest` remained slower
with overlapping ranges. None meet the bound elimination criteria.
On `hs76` median time rose from 14.08 to 15.62 µs and on `qptest`
from 12.00 to 13.79 µs. A trial that shortened the active-set scans
and inlined the small dense elimination failed to recover the prior
timings. We discarded it.

### Reproduce the signed bound comparison

Use the [build helper](#reproduce-the-three-solver-comparisons)
to save the direct-feature Maros benchmark at `f8faa16` in
`$d/base`. Run at `6f785c5`. The trials used saved release binaries
and the same comparison script. Only formatting, comments and tests
changed between the candidate build and commit. A focused Rust test
ran briefly during round two of the full sweep. Use the
[export procedure](#reproduce-the-scaling-runs) for the digest audit.

```sh
set -- qship04l qship04s qscrs8
uv run --python 3.14.6 scripts/compare_maros.py --rounds 25 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only "$@"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp
uv run --python 3.14.6 scripts/compare_maros.py --rounds 11 --tolerance 1e-8 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only "$@"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 21 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only qptest cvxqp2_m stadat3 hs76
```

## Storage for repeated sparse factorizations

The [sparse factorization](../src/pdlp/direct/interior/sparse.rs)
now caches diagonal locations and uses the row offsets as write
cursors during setup. It borrows the Newton direction for scratch
before the predictor copies in the right-hand side. This removes
two vector allocations for a nonempty plan. For dimension `d` and
`f` stored factor values, the [plan](../docs/architecture.md#repeated-sparse-newton-factorizations)
retains `2f − d` doubles' worth of storage, down from `2f + 1` on
64-bit targets. The savings below count vector elements alone.
They exclude allocator overhead and make no claim about process
peak memory. The ordering, pivot policy and arithmetic are unchanged
for systems using the plan in both builds.

| Model | Dimension | Factor values | Retained bytes saved |
| --- | ---: | ---: | ---: |
| qship04l | 4,638 | 17,486 | 37,112 |
| qship04s | 3,318 | 12,138 | 26,552 |
| qscrs8 | 2,828 | 11,437 | 22,632 |

The [17-round development run](results/pareto/maros-ldlt-focus.tsv)
overlapped with validation. Eight of ten medians improved but the median
prior/new ratio was only 1.002× and all ranges overlapped. A separate
experiment that skipped scratch updates for a prefix of each factor
row gave 1.003× in 13 rounds, also with all ranges overlapping.
We dropped the extra branch and retained the simpler storage change.

After validation, the [five-round comparison](results/pareto/maros-ldlt.tsv)
verified the same 130 of 138 cases in both builds at 1e-6 and 0.5 seconds.
Median residuals and objective errors matched for each case. The new
build improved 85 medians and lost 45. The median prior/new ratio was
1.004× and the sum of medians fell from 1.662 to 1.653 seconds. Just
one gain (`primalc5`) and one loss (`stadat1`) had disjoint ranges. On 121 shared
cases, the previous build beat PIQP 0.8.2 on 90 timings and the new
build on 91. PIQP retained a lower median gap, 8.01e-11 against 8.30e-10.

The [25-round repeat](results/pareto/maros-ldlt-repeat.tsv) included
five slower cases with disjoint ranges in the first three sweep rounds, the largest
relative loss after five rounds (`yao`) and the three target QPs.
Three medians improved and six worsened. All nine ranges overlapped.
The new build was 0.4–1.0% slower on the three targets. These timings
do not establish a consistent speedup.

During validation the [first export check](results/maros-ldlt-points.tsv)
matched iterations and solution digests on 129 cases. Only the baseline
timed out on `cont-101`. A [second check](results/maros-ldlt-points-repeat.tsv)
after the sweep matched all 130 solved cases. Both checks ran all 138
problems. Both builds timed out on the remaining eight in both checks.

### Reproduce the factor storage runs

Use the [build helper](#reproduce-the-three-solver-comparisons)
to save the direct-feature Maros benchmark at `30489e2` in
`$d/base`. Run at `3488006`. The trials used saved release binaries
and the same comparison script, with downstream changes limited to
whitespace, tests and documentation. Run the [export comparison](#reproduce-the-scaling-runs)
with both binaries to check solution digests separately.

```sh
set -- qship04l qship04s qscrs8 qsierra qscsd1 qsctap3 qscfxm1 qgrow7 qrecipe qstandat
uv run --python 3.14.6 scripts/compare_maros.py --rounds 17 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only "$@"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp
uv run --python 3.14.6 scripts/compare_maros.py --rounds 25 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only hs35mod stadat2 qstandat laser stadat1 qship04l qship04s qscrs8 yao
```

## Sparse Hessian rows and single-variable constraints

The [Newton solver](../src/pdlp/direct/interior.rs) now records nonempty
Hessian rows when the number of stored coefficients is below half the
variable count. It reuses that list for the gradient and iterative
refinement. Only 14 variables occur in the quadratic objective of each
`qship` model, and 33 in `qscrs8`. A shared routine computes each
constraint's activity and contribution to the dual residual, handling
single-variable rows directly. The factorization and stopping tests
are unchanged.

Two ordering experiments were discarded. Lowering the AMD density
parameter from 10 to 1 increased factor storage on `qship04l` from
17,486 to 31,848 values. Ordering trailing single-variable rows before
the remaining system improved all ten development medians in seven
rounds, but raised the duality gap on `qgrow7` from 2.4e-10 to 8.4e-9.
That experiment changed floating-point elimination order. The retained
single-variable optimization only changes how the solver reads a row
during matrix-vector products.

The [15-round development run](results/pareto/maros-rows-focus.tsv)
improved seven of ten medians. The median prior/new time ratio was
1.014× and all ten timing ranges overlapped. Both builds beat PIQP
on four timings. These runs shared the machine with validation jobs.

In the [five-round sweep](results/pareto/maros-rows.tsv) at 1e-6 and
0.5 seconds, both builds verified the same 129 of 138 cases every
round. All four quality measures matched on those cases. The new
build improved 89 medians, lost 39 and tied one. The median per-model
speedup was 1.011×. The sum of medians fell from 1.367 to 1.361 seconds.
Only three gains and no losses had disjoint timing ranges. Both builds
beat PIQP 0.8.2 on 88 of 120 shared timings each. Against the new
build PIQP won the other 32. PIQP retained the lower
median gap, 7.96e-11 against 8.64e-10.

In round one, both builds exceeded the budget on `cont-101`. Both
passed it in the remaining four rounds. In the [first export
check](results/maros-rows-points.tsv) the candidate timed out there
and the baseline solved it. Iterations and solution digests matched
on all 129 cases that both solved.

After validation finished, a [21-round repeat](results/pareto/maros-rows-repeat.tsv)
covered the ten development cases plus five with timing spikes or
budget concerns during the sweep. Both builds passed `cont-101` in
every repeat. The candidate improved 14 of 15 medians, with a median
speedup of 1.015×. Only `dtoc3` was slower, by less than a microsecond.
All ranges overlapped. A [second export check](results/maros-rows-points-repeat.tsv)
ran both builds on all 138 cases again and matched iteration counts
and solution digests on all 130 solved cases.
Neither repeat replaces the original trials. The table shows medians
from the 21-round repeat.

| Model | Prior ms | New ms | PIQP ms |
| --- | ---: | ---: | ---: |
| qship04l | 5.886 | 5.780 | 4.926 |
| qship04s | 4.374 | 4.247 | 3.488 |
| qscrs8 | 5.367 | 5.214 | 4.380 |

### Reproduce the sparse row runs

Use the [build helper](#reproduce-the-three-solver-comparisons)
to save the direct-feature Maros benchmark at `6a3ba2b` in
`$d/base`. Run the following at `ec47ec7`. The trials used saved
release binaries with the same comparison script. The only source
changes after building were whitespace, debug assertions and tests.
Use the [same export procedure](#reproduce-the-scaling-runs) for the
separate digest checks.

```sh
set -- qship04l qship04s qscrs8 qsierra qscsd1 qsctap3 qscfxm1 qgrow7 qrecipe qstandat
uv run --python 3.14.6 scripts/compare_maros.py --rounds 15 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only "$@"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp
uv run --python 3.14.6 scripts/compare_maros.py --rounds 21 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only "$@" cont-101 dtoc3 primal1 qship08l liswet8
```

## Scaling and sparse row access

In the [five-round sweep](results/pareto/maros-scaling.tsv) both
jkopt builds verified the same 130 of 138 problems in every round.
The independent checks found identical residuals and objective errors.
Median time fell on 115 models. The median per-model speedup was
1.037× and the sum of medians fell from 1.708 to 1.673 seconds.
The timing ranges were disjoint in 43 gains and zero losses.

A [nine-round retest](results/pareto/maros-scaling-repeat.tsv) of the
15 slower cases left three slower medians, `aug3d`, `genhs28` and
`liswet2`. All 15 ranges overlapped. These selected repeats are
reported separately and do not replace the original observations.

PIQP 0.8.2 verified 121 cases in every round of the full sweep.
On those cases jkopt went from 80 to 86 timing wins, but PIQP had
a lower median duality gap, 8.01e-11 against 8.30e-10. Counting
time and all three residuals together, jkopt dominated on 34 cases,
PIQP on 18 and neither on 69.

On four QPs, two-second samples of repeated cold solves attributed
12–23% of main-thread samples to the two triangular kernels. On
`qship04l`, AMD ordering alone accounted for 287 of 1,602 samples.
These profiles exclude parsing and are separate from the timing runs.
A replacement triangular solve that cached reciprocal pivots slowed
eight of ten medians in nine rounds. A shortcut for a single predecessor
in the numeric update had overlapping timing ranges on all ten.
Neither change shipped.

The retained [scaling pass](../src/pdlp/scaling.rs) measures column
ranges while updating rows, then measures row ranges while updating
columns. The twelve possible geometric passes share three buffers.
The row and column multiplications still happen separately and in
the original order. Ruiz and final scaling reuse the magnitude
vectors for factors. The second change inlines sparse row access
in the Newton loops.

In [13 rounds on ten development cases](results/pareto/maros-scaling-focus.tsv),
the median of prior/new time ratios was 1.084. All ten medians fell,
four with nonoverlapping ranges. Their sum fell from 56.38 to 52.53 ms.
Against PIQP 0.8.2, jkopt won four of ten medians. All three columns
below use this same run against `ddc242a`. Times include
setup and solve, excluding parsing and process launch.

| Model | Prior ms | New ms | PIQP ms |
| --- | ---: | ---: | ---: |
| qship04l | 6.535 | 6.005 | 5.031 |
| qship04s | 4.868 | 4.482 | 3.462 |
| qscrs8 | 5.880 | 5.489 | 4.475 |
| qsierra | 13.137 | 12.305 | 12.688 |

In a separate [13-round comparison](results/pareto/maros-scaling-inline.tsv)
against scaling alone, inlining improved eight medians, with a median
speedup of 1.014×. All ten timing ranges overlapped, so the isolated
benefit is uncertain. We kept the attribute because it leaves a single
implementation of row access. The predecessor shortcut added a branch
and a second path through the numeric update.

A separate [export comparison](results/maros-scaling-points.tsv)
ran the full manifest once each at `ddc242a` and `2e71aec`. Both
reported optimal on the same 130 models verified in the sweep.
For each of those models the iteration count and SHA-256 digest of all
named primal and dual values matched. For each file from `--points`
we excluded only the first line, which records elapsed time. The
eight time-limited models can stop at different iterates. This check
compares exported values and does not establish exact optimality.

In a Netlib check, the release CLIs from `c1f0fd0` and `2e71aec`
returned the same iteration
counts and identical solution files for `afiro`, `degen3`, `ganges`,
`maros`, `greenbeb`, `pilot87` and `maros-r7`. Neither exported a
solution on `dfl001` with the initial three-second allowance. Both
returned identical files after 31 steps on a separate 12-second run.
The checks used `--method auto --threads 1 --tolerance 1e-6`.

### Reproduce the scaling runs

Use the [build helper](#reproduce-the-three-solver-comparisons)
to save the direct-feature Maros benchmark from `ddc242a` in
`$d/base` and `b59f5fe` in `$d/scaling`. Run at `2e71aec`. The
measurements used saved release binaries with the same comparison
script, rotating order within each round. The runs shared the machine
with Rust validation. The script sets one thread and defaults to
an absolute tolerance of 1e-6. Time limits are checked between solver steps.

```sh
set -- qship04l qship04s qscrs8 qsierra qscsd1 qsctap3 qscfxm1 qgrow7 qrecipe qstandat
for build in base scaling; do
    uv run --python 3.14.6 scripts/compare_maros.py --rounds 13 --time-limit .5 --baseline "$d/$build/maros" --solvers jkopt piqp --only "$@"
done
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp
uv run --python 3.14.6 scripts/compare_maros.py --rounds 9 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only aug3d aug3dc cont-050 cvxqp2_m dual1 dualc2 genhs28 hues-mod huestis liswet2 liswet3 liswet5 liswet8 q25fv47 stcqp1
```

For the export check run each Maros binary with
`--method auto --max-nnz 1000000000 --time-limit .5 --tolerance 1e-6 --points "$empty_directory"`
using a fresh directory per build. Hash each file with
`tail -n +2 "$file" | shasum -a 256`.

## Small active sets and sparse refinement

The [small active-set trial](../src/pdlp/auto/tiny.rs) handles up to
eight variables and eight rows. It solves the KKT system on the stack
before paying for a sparse factorization. The [sparse Newton
change](../docs/architecture.md) delays early refinements when little
of the objective has curvature. It can use one more final step to
improve an acceptable point, keeping the better result. Both paths
use the original acceptance checks and share the solve budget.

### Full suite

The [five-round sweep](results/pareto/maros-active.tsv) compared
the two jkopt builds at tolerance `1e-6` and 0.5 s per solve on
one thread, alternating order. Both verified the same 130 of 138
models in every round. On those 130, taking medians over rounds
and then over models, the gap fell from 3.52e-9 to 8.64e-10
(4.07× smaller). Seventeen gaps fell, 112 were unchanged, and
`qship04l` rose by 9.0e-16. The number at or below 1e-8 rose
from 71 to 79. Median primal residual fell from 7.69e-14 to
4.48e-14 and dual residual from 5.22e-15 to 2.28e-16.
Median relative reference objective error fell from 1.51e-8 to
1.17e-8. It increased on four cases, most visibly `hs268` and
`s268` from 5.67e-7 to 5.73e-7.

The median per-model speedup was 1.003×. The new build had 71
faster and 59 slower medians, with 19 wins and one loss on
nonoverlapping ranges. A [15-round repeat](results/pareto/maros-active-repeat.tsv)
on that loss, `qscsd1`, still had a slower median (1.813 vs 1.795 ms)
but the ranges overlapped. These runs shared the machine with Rust
validation. A previous sweep stopped during round two under storage
pressure and contributes no samples to these counts.

### Focused comparison

The [eleven-round comparison](results/pareto/maros-active-focus.tsv)
covers twelve small models and four larger development cases.
Both jkopt builds verified all 16 in every
round. The median of the per-model speedups was 2.94×. The sum of
the 16 median times fell from 34.87 to 30.56 ms, a 12.4% reduction.
All medians improved. Only the ranges on `hs21` overlapped.
PIQP 0.8.2 verified 15 cases, missing `tame`. It won all four larger
timings and lost all eleven shared small timings.

| Model | Prior µs | New µs | PIQP µs | Prior gap | New gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| hs21 | 68.50 | 14.12 | 47.00 | 9.80e-7 | 0 |
| hs268 | 67.67 | 14.25 | 61.63 | 8.02e-7 | 1.39e-11 |
| qscrs8 | 6458 | 5802 | 4365 | 5.35e-7 | 1.64e-9 |
| qship04l | 7980 | 6506 | 5058 | 2.78962e-10 | 2.78963e-10 |
| qship04s | 5638 | 4826 | 3568 | 7.95e-8 | 2.21e-14 |
| qsierra | 14230 | 13263 | 12516 | 7.27e-9 | 7.27e-9 |

Times include setup and solve, excluding the launcher and parsing.
The first `hs21` sample took 957 µs on the prior build and 105 µs
on the new one. Both remain in the archive and median calculations.

At [tolerance 1e-8](results/pareto/maros-active-strict.tsv), both
builds again verified all 16 cases in five rounds. The new build
improved all 16 median times with 14 nonoverlapping wins. The
median per-model speedup was 2.98×. Median gap fell from 7.10e-12
to 1.00e-15, but median reference objective error rose slightly
from 4.888e-9 to 4.893e-9.

The [small chain check](results/qp-chains-small.tsv) uses the same
[known optima](#generated-chains) with 2, 4, 6 and 8 variables.
Both CLIs reported optimal on all 24 cases at both tolerances.
Median iterations fell from 64 to 4. Across both tolerances, the
largest absolute constraint violation fell from 2.89e-6 to 1.32e-15
and maximum relative objective error from 6.83e-7 to 5.55e-17. These are accuracy and iteration measurements.

### Reproduce the active-set comparison

Save the [Maros benchmark](#reproduce-the-three-solver-comparisons)
with `direct` at `73c09bd` as `$d/base/maros`. Save the release CLI
with `direct` at `73c09bd` and `c1f0fd0` under `$d/base` and `$d/after`.
Run the benchmark at `c1f0fd0` using the current scripts.
The original baseline executable used the same solver code from
`9434a7b`. Subsequent changes before `73c09bd` were tests and reporting.

```sh
uv run --python 3.14.6 scripts/compare_maros.py --rounds 11 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only hs21 hs35 hs35mod hs51 hs52 hs53 hs76 qptest tame zecevic2 hs268 s268 qship04l qship04s qscrs8 qsierra
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --tolerance 1e-8 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only hs21 hs35 hs35mod hs51 hs52 hs53 hs76 qptest tame zecevic2 hs268 s268 qship04l qship04s qscrs8 qsierra
uv run --python 3.14.6 scripts/compare_maros.py --rounds 15 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp --only qscsd1
# Use the current script with the same two release CLI builds.
python3 scripts/check_qp_chains.py --small "$d/base/jkopt" "$d/after/jkopt"
```

## QP accuracy

In `5fdbc6a` and `9434a7b`, a [predictor-corrector step](../docs/architecture.md)
can move closer to the boundary when the affine and corrected
directions both predict at least a 99% reduction in complementarity.
This reuses the current Newton factor. A separate change lets slow
ADMM runs on compact QPs try Newton at 64 iterations instead of 128.
The acceptance test, iteration cap and time allowance are unchanged.

In development, relaxing centering on small complementarity alone
increased `qrecipe` from 11 to 604 iterations. Switching every warmup
to 16 iterations also hurt several problems that ADMM solved quickly.
The retained rules check predicted progress and current residuals.
The Maros cases informed these choices. Both comparisons below use
one thread, release builds with `direct`, a 0.5 s limit and absolute
tolerance `1e-6` with the [existing timing conventions](#maros-refinement).
The baseline has the QP code from `06fa249`. The trials rotate solver
order on a busy shared host.

The [three-round sweep](results/pareto/maros-accuracy.tsv) started
at a one-minute load average of 28.07. Each entry below compares
only models verified in all three rounds by both solvers. Joint wins
require weak improvement in time, primal residual, dual residual and
gap, with at least one strict improvement.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 130 / 130 | 130 | 78 / 52 | 22 / 6 | 71 / 49 |
| PIQP 0.8.2 | 130 / 121 | 121 | 78 / 43 | 74 / 35 | 26 / 25 |
| Gurobi 14 | 130 / 30 | 30 | 30 / 0 | 30 / 0 | 8 / 0 |

Gurobi excluded 102 models under its license and missed six others.
Both jkopt builds timed out on the same eight cases. The earlier
[margin comparison](#qp-starting-margins) used a different shared
set, so its counts cannot measure this change.

For each shared case, take the median over rounds, then the median
over cases. The median of the 130 new-to-prior time ratios was
0.995. Compared with the prior build, median gap fell from
1.75e-8 to 3.52e-9. Only 15 models changed gap, with 13 improvements
and two regressions. On `qsctap3` it fell from 7.43e-7 to 1.26e-10.
On `primalc2` it rose from 1.74e-10 to 1.84e-10, and on `hs21` it
rose from 1.54e-7 to 9.80e-7. The latter saved one iteration but
increased relative reference error to 1.9e-6. Reference objective
error is tracked separately from the acceptance test.

Median primal residual fell from 1.73e-13 to 7.69e-14 and median
dual residual from 7.48e-15 to 5.22e-15. Three primal and four dual
residuals increased. On the 121 shared PIQP cases, jkopt's median gap
was 3.97e-9 against PIQP's 8.01e-11. PIQP returned a smaller gap
on 76 cases. On the same 121 cases, the median of the per-model
jkopt/PIQP time ratios improved from 0.820 to 0.774, while the
number of faster medians fell from 80 to 78. At a tighter gap
threshold of 1e-8, 66 jkopt results met the threshold, up from 58.
PIQP had 100. These counts use the same runs at tolerance 1e-6.

A [seven-round repeat](results/pareto/maros-accuracy-repeat.tsv)
included the six disjoint slowdowns, `liswet12` and `qsctap2`.
Seven medians were slower, including the original six. Timing ranges
overlapped on all eight models. The largest absolute slowdown was `liswet12`
at 92.62 ms versus 90.85 ms. Only `qsctap2` improved its median,
from 8.88 ms to 8.74 ms.

In a separate [iteration check](results/qp-iterations.tsv), 15 of
128 cases took fewer iterations and none took more. We selected
first-round verified jkopt cases below 190 ms from the
[previous sweep](results/pareto/maros-margins.tsv) and ran each
build once per model. The six cases saving 64 iterations were
`dual1`, `dual3`, `hs118`, `qbandm`, `qisrael` and `values`.
This counts ADMM and Newton iterations together. They have different
costs, so compare timings separately.

### Nine-round comparison

On [24 development cases](results/pareto/maros-accuracy-focus.tsv),
the new build improved 16 median times, with four nonoverlapping
wins and no nonoverlapping losses against the prior build. PIQP
won 16 of 24 medians. Gurobi verified eight and excluded 16.
The one-minute load average started at 33.40 and Rust tests
overlapped the run. Times below are medians and ranges in milliseconds.

| Model | Previous | jkopt | PIQP |
| --- | ---: | ---: | ---: |
| dual1 | 2.242 (2.151–2.913) | 1.822 (1.769–2.044) | 1.343 (1.312–1.399) |
| dual3 | 4.368 (4.247–4.486) | 3.728 (3.643–11.653) | 2.615 (2.537–2.922) |
| hs118 | 0.218 (0.211–0.306) | 0.194 (0.186–0.199) | 0.099 (0.096–0.122) |
| values | 2.487 (2.400–3.639) | 2.153 (2.080–2.714) | 1.145 (1.067–1.373) |
| qbandm | 6.110 (5.951–6.684) | 5.327 (5.169–5.513) | 3.425 (3.288–3.555) |
| qisrael | 4.370 (4.188–4.828) | 3.839 (3.805–4.136) | 2.726 (2.673–2.837) |
| qsctap3 | 11.391 (11.107–12.540) | 11.516 (11.221–11.850) | 12.363 (12.162–12.678) |
| qscsd8 | 7.557 (7.408–8.469) | 7.586 (7.410–7.784) | 6.273 (6.091–7.694) |

### Generated chains

The [independent objective check](../scripts/check_qp_chains.py)
uses 24 new strictly convex QPs. Variables lie in [0, 2] with one
fixed sum. The Hessian combines a positive diagonal with an optional
path Laplacian. The prescribed solution has gradient +1 at zero,
−1 at two and zero elsewhere, so every feasible direction has
nonnegative directional derivative. The positive diagonal makes
the minimizer unique. The script evaluates objective error from the
quadratic expansion around that solution and measures the maximum
absolute violation of the bounds and sum. The signed error column
uses the recomputed objective minus the known optimum, divided by
the larger of one and the absolute optimum. The gap comes from jkopt.

In the [paired check](results/qp-chains.tsv) both builds reported
optimal on all 24 cases at both tolerances. Maximum violation was
6.89e-11. At `1e-6`, two objective errors fell, including the coupled
512-variable unit-scale case from 2.85e-7 to 1.49e-12 at six steps.
Both builds had relative objective error 1.054e-6 at scale 10,000
on that size despite a passing gap of 9.55e-7. The solver tolerance
does not directly bound this reference error. At `1e-8`, three errors
fell and one rose from 1.46e-9 to 7.16e-9 with two fewer iterations.
All were below 1e-8. These checks measure accuracy only.

### Reproduce the accuracy runs

Use the [build helper](#reproduce-the-three-solver-comparisons)
to save the prior benchmark in `$d/base` at `06fa249` and the prior
CLI in `$d/previous` at `d8e0df7`. These revisions share the same
direct QP code. Save `9434a7b` in `$d/after`
and run the comparisons at that revision with the current scripts.
For iteration counts use the two saved `maros` binaries with
`--method auto --time-limit .5 --tolerance 1e-6 --max-nnz 1000000000 --only NAME`.

```sh
python3 scripts/check_qp_chains.py "$d/previous/jkopt" "$d/after/jkopt"
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 9 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only cvxqp1_s dual1 dual3 hs118 hs21 primalc1 primalc2 primalc5 primalc8 qafiro qbandm qbore3d qisrael qscsd1 qscsd8 qsctap1 qsctap2 qsctap3 qship04l qstandat values qrecipe liswet12 qgrow7
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 3 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 7 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only cont-101 cvxqp3_s liswet7 qscorpio stadat1 stadat2 liswet12 qsctap2
```

## QP starting margins

In `8cac723`, the solver combines step limits with the slack direction
calculation and scans contiguous sparse factor entries together. It also
[adjusts the starting margins](../docs/architecture.md) for a subset of
QPs. The [three-round sweep](results/pareto/maros-margins.tsv) measures
the combined change against the previous direct build from `c737068`.
The [earlier run](#maros-refinement) describes the one-thread setup,
0.5 s budget, absolute tolerance of `1e-6` and scoring rules. Compilation
overlapped the sweep. The models guided development.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 128 / 128 | 128 | 85 / 43 | 22 / 0 | 82 / 43 |
| PIQP 0.8.2 | 128 / 120 | 120 | 81 / 39 | 72 / 32 | 24 / 25 |
| Gurobi 14 | 128 / 30 | 30 | 30 / 0 | 30 / 0 | 7 / 0 |

Gurobi excluded 102 cases under its license and missed six more.
Both jkopt builds missed the same ten cases, including `cont-101` and `cont-200` which passed
in the earlier candidate run. Among shared passes only the three
`qsctap` cases changed median objectives or residuals. All three
increased at least one residual. The gap on `qsctap3` rose from
1.79e-7 to 7.43e-7 while Newton steps fell from 15 to 12.

The [nine-round comparison](results/pareto/maros-margins-focus.tsv)
ran separately on the same 18 cases as the earlier retest. Both builds
verified all 18. The new one improved 14 medians, with no disjoint
slowdowns. Here are the median milliseconds and ranges for four cases.

| Model | Previous | jkopt | PIQP |
| --- | ---: | ---: | ---: |
| qsctap1 | 2.101 (2.079–2.439) | 2.038 (2.006–4.589) | 1.811 (1.779–3.276) |
| qsctap2 | 9.817 (9.595–16.131) | 8.910 (8.833–10.593) | 9.024 (8.952–42.853) |
| qsctap3 | 15.093 (14.377–17.176) | 11.740 (11.503–14.005) | 12.714 (12.475–18.074) |
| qscsd8 | 8.065 (7.843–9.913) | 7.692 (7.575–10.974) | 6.516 (6.349–7.819) |

In a [separate three-round repeat](results/pareto/maros-margins-repeat.tsv),
both jkopt builds passed all six cases. Build `06fa249` took a median
352 ms on `cont-101` and 112 ms on `cont-200`. PIQP led on `qsctap3`
by 0.35 ms with overlapping ranges, reversing the earlier order.
It still trailed on `qsctap2`. These repeats do not replace misses in
the full sweep. All three comparisons shared the host with other work.

### dfl001 factorization

In a development profile, numerical refactorization accounted for
581 of 757 CPU samples. Sorting reduced rows by increasing length
or last column left the Newton count at 32 and took medians of
2.276 and 2.195 seconds versus 2.110 seconds for the default.
A separate three-pair test of more aggressive supernode merging
increased stored factor entries from 2,232,992 to 2,482,899 and
took 2.223 seconds versus 2.198. Neither experiment improved the
[one-second result](#netlib-trials). No LP tuning was retained.

### Netlib regression checks

The QP changes also touch shared Newton routines. Two three-round
comparisons with `c737068` used the `06fa249` solver logic at `1e-8`
and one second per LP. The [first run](results/pareto/netlib-steps.tsv)
overlapped compilation. The candidate passed 89 of 91 and the previous
build passed 90. Both missed `dfl001` and the candidate also timed out
once on `maros-r7`. Of 89 shared passes, 47 medians improved and 42
slowed, with two disjoint wins and four disjoint losses.

The [repeat](results/pareto/netlib-repeat.tsv) started after the Rust
checks ended. Both builds missed `dfl001` and timed out at least once
on `pilot87`. The previous build alone missed `maros-r7`, giving the
candidate 89 passes versus 88. Of those 88, it won 61 medians and
lost 27, with three disjoint wins and no disjoint losses. Neither run
changed median objectives or residuals on shared passes. The host
remained busy. The timing reversals and intermittent misses leave the
one-second coverage uncertain.

### Integer pricing

In `06fa249`, eligible general integer trees keep the original
costs through stalls and update dual steepest-edge weights even on
primal pivots. Later root cut rounds count a stable prefix of row
sides. These are [search heuristics](../docs/architecture.md).
The [paired replay](results/pricing-proof.tsv) compared this change
against `e582018` on all 24 accepted cases from the
[ten-second project run](holdout.md#project-replay), alternating order.
Both builds returned the same 21 optima and two infeasible statuses.
On `neos-2626858-aoos`, the baseline timed out after 40,434 nodes.
The candidate matched the historical count of 23,157 nodes in
7.23 seconds. Acceptance of an infeasible status here checks agreement
with the reference and the time budget. It does not independently
replay a branch-and-bound certificate.

The candidate won 13 of the 23 shared solve times and 11 process
wall times. There was one trial per solver per model. The other
36 project cases were outside this comparison.

A [second paired replay](results/pricing-final.tsv) used `d8e0df7`,
which shares the pricing decision with the cut separator and avoids
rounding rows with integral projections. It again accepted 24 versus
23 with all 21 comparable objectives and bounds tied. The candidate
finished `aoos` in 5.83 seconds at 23,157 nodes. The same baseline timed
out at 45,652 nodes. The candidate won 16 of 23 shared solve times
and 14 process wall times. Compilation overlapped this replay.
On `neos-1445743` the candidate took 8.91 seconds against 5.62.
A [separate repeat](results/pricing-headroom.tsv) on that case
returned the same optimum in 5.50 seconds against 5.41. The baseline
ran first in both pairs. These runs support the coverage gain more
strongly than a timing claim.

### Reproduce the pricing and margin comparisons

Use the [build helper](#reproduce-the-three-solver-comparisons) below to save the previous
`c737068` benchmarks in `$d/base`, the `e582018` CLI in `$d/previous`
and the `d8e0df7` CLI in `$d/after`. The first MILP run used
`06fa249` instead. For the QP runs check out `8cac723` for the
first two and `06fa249` for the last.

```sh
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 3 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 9 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only qsctap1 qsctap2 qsctap3 qscsd8 qgrow7 qgrow15 qgrow22 qrecipe powell20 qadlittl cvxqp3_s qscfxm1 lotschd qbore3d qship04s s268 qsierra primalc8
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 3 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only cont-101 cont-200 qsctap1 qsctap2 qsctap3 qscsd8
# For the two LP checks save the 06fa249 Netlib benchmark under $d/lp.
uv run scripts/compare_netlib.py --tier 2 --rounds 3 --time-limit 1 --tolerance 1e-8 --before-binary "$d/base/netlib" --auto-binary "$d/lp/netlib" --solvers auto before
uv run scripts/compare_miplib.py "$d/after/jkopt" --baseline "$d/previous/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names $(awk -F '\t' '$5=="jkopt" && $10=="1"{print $1}' benchmarks/results/project-holdout-10s.tsv)
```

## Sparse refinement, LP trials and integer costs

The candidate is `c737068` and the baseline is `131ca4f`. Both use
release builds with `direct` on a shared ten-core Apple Silicon host.
The three-round QP and LP runs alternate or rotate solver order and
use one thread. They started at one-minute load averages of 36.40
and 14.91 respectively. Lean checks overlapped both runs and the
second QP round overlapped a release build. All of these models were
available for development. The comparisons measure the combined changes.

### Maros refinement

In `ccd231a`, sparse QP trials with moderate Hessian entry counts
delay checking the unshifted Newton directions. The pilot showed that
early checks often produced no correction. Delaying all the way to
the square root of machine epsilon hurt `qrecipe` and `powell20`
in exploratory runs. The selected rule uses mean complementarity
below `1e-6` on [eligible trials](../docs/architecture.md).
Acceptance still uses the original problem.

The [full QP sweep](results/pareto/maros-refinement.tsv) used 0.5 s
and `1e-6`. The timer includes solver setup, including PIQP setup and
Gurobi model construction after environment startup. The table counts
strict median wins among models that both solvers verified every round.
Disjoint wins require all candidate times to beat all peer times.
Joint wins require weak improvement on time, primal and dual residuals
and gap, with at least one strict improvement.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 130 / 129 | 129 | 68 / 61 | 16 / 4 | 52 / 59 |
| PIQP 0.8.2 | 130 / 121 | 121 | 74 / 47 | 66 / 34 | 25 / 30 |
| Gurobi 14 | 130 / 30 | 30 | 30 / 0 | 30 / 0 | 7 / 0 |

The same eight cases as in the [earlier run](#full-comparison-at-584e196)
timed out. The baseline also exceeded the budget once on `cont-101`
at 543 ms. Gurobi had 102 license exclusions and six other misses.
Among the 129 cases both builds verified, 22 changed median objective
or residuals. Of those, 20 were faster and 17 increased at least one
residual. On `qscsd8` the primal residual increased from 2.50e-14 to
5.19e-14. The table shows medians and ranges in milliseconds.

| Model | Previous | jkopt | PIQP |
| --- | ---: | ---: | ---: |
| qsctap1 | 2.445 (2.388–2.462) | 2.060 (2.034–2.205) | 1.819 (1.738–1.904) |
| qsctap2 | 11.419 (11.001–11.637) | 9.549 (9.370–9.942) | 9.004 (8.808–9.079) |
| qsctap3 | 17.497 (17.275–18.078) | 14.454 (14.383–14.709) | 12.378 (12.318–12.966) |
| qscsd8 | 9.043 (8.998–9.319) | 8.005 (7.773–8.058) | 6.402 (6.249–6.453) |
| qgrow7 | 3.432 (3.386–3.476) | 3.429 (3.413–4.670) | 3.727 (3.699–3.850) |
| qgrow15 | 7.705 (7.424–7.738) | 7.312 (6.974–9.528) | 8.588 (8.195–9.930) |
| qgrow22 | 14.957 (14.661–15.802) | 13.352 (13.134–13.443) | 15.444 (13.798–16.159) |

The [nine-round retest](results/pareto/maros-refinement-focus.tsv)
included the four disjoint regressions from the full sweep and both
slower cases with changed scores. The candidate improved 15 of 18
medians. All four original timing losses now had overlapping ranges.
The medians on `lotschd` and `qrecipe` remained higher by 3 and 9
microseconds. The other loss was `cvxqp3_s`, up 37 microseconds.
Median times on the three `qsctap` cases and `qscsd8` fell 11–16%,
with overlapping ranges. PIQP remained faster on all four. On
`qgrow22`, jkopt took 13.106 ms against PIQP's 14.806 ms, also with
overlapping ranges. The retest ended at a one-minute load average
of 35.10. Small differences are inconclusive.

### Netlib trials

In `c737068`, selected wide LPs get a larger fraction of the existing
deadline for Newton steps. More sparse mixed LPs can eliminate variables
while preserving bounds as rows. Some large bases with free columns
also reuse simplex pricing weights during the auxiliary solve.

The [91-model sweep](results/pareto/netlib-trials.tsv) used one second,
`1e-8` residual and relative objective error checks and three rounds.
jkopt times solver construction and solve. HiGHS times `run` and
Gurobi times `optimize` after model construction. Gurobi excluded 27
cases under its license and missed the checks on two more.
Joint comparisons include time and all three
residuals. The objective error is a condition for inclusion.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 90 / 89 | 89 | 39 / 50 | 7 / 3 | 35 / 50 |
| HiGHS 1.16.1 | 90 / 86 | 86 | 82 / 4 | 80 / 3 | 13 / 1 |
| HiGHS IPM 1.16.1 | 90 / 88 | 88 | 86 / 2 | 86 / 2 | 15 / 0 |
| Gurobi 14 | 90 / 62 | 62 | 62 / 0 | 58 / 0 | 7 / 0 |

The candidate lost 50 of 89 medians and 50 joint comparisons
against the previous build. Only `dfl001` still timed out for jkopt. The new build also beat
HiGHS IPM on `nesm` and `stocfor2`, which the previous build lost.
The three disjoint regressions against the previous build were
`sc205`, `scorpion` and `ship04l`. Median increases were 15, 16 and
36 microseconds respectively. The table shows medians and ranges in
milliseconds. A timeout means at least one trial missed the limit.

| Model | Previous | jkopt | HiGHS | HiGHS IPM |
| --- | ---: | ---: | ---: | ---: |
| pilot | 382.997 (380.492–400.745) | 361.383 (343.824–371.475) | 684.648 (683.771–687.172) | 428.953 (426.824–439.028) |
| pilot87 | Timeout | 737.885 (710.773–748.063) | Timeout | 975.222 (966.244–998.872) |
| greenbeb | 649.114 (643.223–669.508) | 615.598 (597.212–818.765) | 370.063 (366.938–380.606) | 176.616 (173.803–187.009) |
| stocfor2 | 44.948 (44.239–45.343) | 19.090 (19.003–19.248) | 17.202 (16.966–34.214) | 34.003 (33.705–44.257) |
| nesm | 74.990 (74.400–75.077) | 43.395 (41.968–44.383) | 107.905 (105.880–116.342) | 66.969 (66.857–69.334) |
| dfl001 | Timeout | Timeout | Timeout | Timeout |
| maros-r7 | 416.753 (389.561–512.378) | 397.323 (395.030–401.099) | 513.387 (510.694–515.756) | 346.150 (344.776–358.374) |

In a [seven-round follow-up](results/pareto/netlib-green.tsv) on
`greenbeb`, median time fell from 648.583 ms (634.409–762.312) to
606.245 ms (600.446–634.824). The ranges overlap. The exploratory run
took 6,770 pivots with sparse auxiliary pricing and 7,672 with exact
pricing. HiGHS still had a substantial lead in the full sweep.

### Mandatory integer costs

The [root proof](../docs/architecture.md) in `61d3011` rules out a
zero value for every costly integer variable simultaneously. On
`neos-1396125`, this establishes a minimum integer cost of 1,000.
Pricing disjoint continuous demands adds about 0.03333.

At ten seconds, the [previous build](results/activation-before.tsv)
reported a lower bound of 388.5524. The new build reported 1,000.0333
in both comparisons. [HiGHS 1.16.1](results/activation-peers.tsv)
reported 1,000. All runs timed out without an incumbent. The reference
objective is 3,000.0453373. This improves the bound on one development
case and leaves a large gap to the reference. Each pair ran once
with the candidate first, so these runs cannot establish a speedup.

The [ten-second regression check](results/activation-proofs.tsv)
selected the 24 accepted cases from the [project replay](holdout.md#project-replay).
Both builds retained 21 optima and two infeasibility proofs. The
21 comparable objectives and 22 bounds tied, and no audits failed.
Both builds timed out on `neos-2626858-aoos`, which the historical
build had proved infeasible. This is a shared failure against the
older result. The remaining 35 cases of the 60-model set were not rerun.

A [30-second follow-up](results/activation-long.tsv) on the missing
proof also timed out for both builds. Compilation shared the host.
The candidate explored 119,518 nodes without closing the tree.
The [earlier replay](holdout.md#quota-replay) needed 23,157 nodes,
so elapsed time alone cannot explain this difference.

### Iteration accounting

In `e582018`, each propagation and demand pricing pass consumes a
shared iteration, leaving at least one iteration for simplex.
The [ten-second repeat](results/activation-charged.tsv) returned
the same jkopt and HiGHS bounds as the earlier peer comparison on
`neos-1396125`. The [single-build replay](results/activation-charged-proofs.tsv)
overlapped heavy compilation and verified 21 of the 24 historical
proofs. In the [paired rerun](results/activation-final.tsv) with no
Rust build running, both `131ca4f` and `e582018` verified 23.
Both builds finished `aligninq` and `neos-1445743`
within budget on this repeat. Both builds still missed
`neos-2626858-aoos`. The LP and QP runs above predate this change
to the MILP search.

### Transpose storage

In `06d48c0` each column's write position starts one slot to the
right of its usual CSR offset. Once all entries have been scattered,
the position is the final end offset. This removes one allocation
of `4 × (columns + 1)` bytes. The inner loop traverses paired slices
of indices and values.

The [isolated timings](results/transpose-cursors.tsv) include allocation
and dropping the result. Three runs alternated order on each of ten
rounds, dropping the first two rounds of each run from the summary.
The table reports median and range in microseconds per transpose.
The wide sparse case saves more work on column offsets per entry.
The 40,000 by 5,000 case was slightly slower, with overlapping ranges.
Other builds shared the host and timings varied even in a control
with two copies of the old source.

| Rows × columns | Entries per row | Previous | New |
| --- | ---: | ---: | ---: |
| 400 × 500 | 5 | 4.80 (4.58–7.65) | 3.40 (3.25–6.05) |
| 1,000 × 30,000 | 6 | 89.38 (85.46–158.77) | 27.92 (27.31–51.49) |
| 40,000 × 40,000 | 5 | 903.65 (832.28–1759.00) | 787.50 (728.02–2012.14) |
| 40,000 × 5,000 | 15 | 1693.47 (1626.31–5091.33) | 1708.59 (1572.65–5262.71) |
| 512 × 512 | 250 | 200.95 (193.58–623.66) | 184.33 (179.97–1793.62) |

The driver compiled both versions of `src/sparse.rs` with `rustc -O`.
For shape `(m,n)` and row width `k`, entry `j` in row `i` has value
`1.0_f64` and column `(71*i + 97*j) % n`, starting from zero.
Before timing, the driver checked exact equality of the three output
arrays. Each batch transposed the same input `floor(2000000/(k*m))`
times with `std::hint::black_box` on both input and output.

### Reproduce the three solver comparisons

Use the cached inputs and save binaries outside the checkout. Run
the first build at `131ca4f` and the second at `c737068`. The two
Maros commands build the checked-out candidate automatically.

```sh
d=$(mktemp -d)
save_build() {
  mkdir -p "$d/$1"
  mise exec -- cargo build --locked --release --features direct --bin jkopt
  cp target/release/jkopt "$d/$1/jkopt"
  PYTHONPATH=scripts python3 - "$d/$1" <<'PY'
import sys
from pathlib import Path
import bench_binary
for name in ("netlib", "maros"):
    bench_binary.build(Path(sys.argv[1]), name, ["direct"])
PY
}
# At 131ca4f
save_build base
# At c737068
save_build after
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 3 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi >"$d/maros-refinement.tsv"
uv run --with gurobipy==14.0.0 scripts/compare_netlib.py --tier 2 --rounds 3 --time-limit 1 --tolerance 1e-8 --before-binary "$d/base/netlib" --auto-binary "$d/after/netlib" --solvers auto before highs highs-ipm gurobi >"$d/netlib-trials.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1396125 >"$d/activation-peers.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1396125 --baseline "$d/base/jkopt" >"$d/activation-before.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 30 --names neos-2626858-aoos --baseline "$d/base/jkopt" >"$d/activation-long.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --baseline "$d/base/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names $(awk -F '\t' '$5=="jkopt" && $10=="1"{print $1}' benchmarks/results/project-holdout-10s.tsv) >"$d/activation-proofs.tsv"
uv run scripts/compare_netlib.py --tier 2 --rounds 7 --time-limit 1 --tolerance 1e-8 --before-binary "$d/base/netlib" --auto-binary "$d/after/netlib" --solvers auto before --only greenbeb >"$d/netlib-green.tsv"
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 9 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only qsctap1 qsctap2 qsctap3 qscsd8 qgrow7 qgrow15 qgrow22 qrecipe powell20 qadlittl cvxqp3_s qscfxm1 lotschd qbore3d qship04s s268 qsierra primalc8 >"$d/maros-refinement-focus.tsv"
# At e582018
save_build charged
proofs=$(awk -F '\t' '$5=="jkopt" && $10=="1"{print $1}' benchmarks/results/project-holdout-10s.tsv)
uv run scripts/compare_miplib.py "$d/charged/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1396125 >"$d/activation-charged.tsv"
uv run scripts/compare_miplib.py "$d/charged/jkopt" --jkopt-only --manifest benchmarks/holdout.tsv --seconds 10 --names $proofs >"$d/activation-charged-proofs.tsv"
uv run scripts/compare_miplib.py "$d/charged/jkopt" --baseline "$d/base/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names $proofs >"$d/activation-final.tsv"
```

From the revision containing the archives, use the commands in
[the benchmark guide](README.md) to summarize the recorded results.

## Sparse constraint setup and centering

These comparisons use the same local setup and solve timer as the
previous Maros runs. Unless specified otherwise, each model gets five cold solves per solver in
rotating order with one thread, a 0.5 s budget and independent
1e-6 checks on the original problem. The baseline is `ed44f0b`.
All models were available for development. Median wins count any
strict reduction. A disjoint win requires the slowest run to beat
the peer's fastest run. Joint wins require weak improvement on
median time, primal and dual residuals and gap, with at least one
strict improvement. The Gurobi adapter includes Python model setup
after environment startup. Its license limits the comparison to small
models where setup can account for a large share of elapsed time.

### Development runs

A CPU sample on the 30,000 nonzero subset showed repeated triangular
solves and Newton direction calculations among the hottest routines.
A custom triangular solve with cached reciprocal pivots matched the
reference test but lost time on the target cases. It was discarded.
Filtering additional ratios out of the step length calculation gave
inconsistent gains and was also discarded.

In `8b61113` the solver emits scaled inequalities directly into
compressed sparse rows. The input already has unique sorted columns.
In Phase I, the shared violation variable is always the last column.
In `3629203` subsequent Newton steps reuse the buffers of rejected
points. A saved best point keeps its own storage.

The centering floor limits how quickly the predictor-corrector
method can drive complementary products to zero. A smaller floor
can save steps but can also stall a solve. A global change from
0.02 to 0.005 increased the iteration count on `qadlittl` from
28 to 66. The [20-model pilot](results/pareto/maros-centering-focus.tsv)
and [development sweep](results/pareto/maros-centering-full.tsv)
limited this change to ordinary QP trials with at most 4,096
variables, fewer Hessian entries than columns and scaled Hessian
entries of magnitude below 1,000. The starting one-minute load
averages were 21.68 and 20.49 on a shared ten-core Mac. The first
round of the development sweep briefly overlapped heap tracing.

In the pilot, all 20 models passed. The new build beat the previous
median on 15 and lost on five. In the full development comparison
both builds passed 130. The new build won 76 medians and lost 54.
Only four wins and one loss had disjoint ranges. The loss was on
`dual4`. Against PIQP it won 71 of 120 paired medians. Against
Gurobi it won all 30 shared medians.

Twenty models changed residuals. On five of them, the new median
was higher and the step count stayed the same. All five had fewer
than half as many Hessian entries as variables. The final rule
keeps the original floor on this sparse group. This threshold is
empirical and the final comparison reuses the development cases.

### Coupled objectives

The [seven-round comparison](results/pareto/maros-coupling-focus.tsv)
isolated a change to the starting slack and price floors against
`3b3ddb6`. The heuristic uses a Hessian entry count above the number
of variables as evidence of coupling. For coupled equality models
with bound scale above 1,000 and peak scaled curvature at least
1,000, it sets a starting margin of 0.3. For coupled models with
bound scale at most one and peak curvature strictly between one
and 100, it uses 0.2. Objective normalization on retry is unchanged.
The initial one-minute load average was 10.59.

| Model | Before (ms) | After (ms) | PIQP (ms) |
| --- | ---: | ---: | ---: |
| qgrow7 | 4.462 (4.308–4.504) | 3.417 (3.240–3.709) | 3.630 (3.573–3.729) |
| qgrow15 | 9.933 (9.658–10.243) | 7.543 (7.358–8.107) | 8.216 (7.969–8.574) |
| qgrow22 | 17.379 (17.260–18.661) | 14.410 (14.236–15.043) | 14.213 (14.073–14.500) |
| qadlittl | 0.773 (0.722–1.260) | 0.455 (0.442–0.650) | 0.371 (0.360–0.752) |
| qscsd8 | 9.593 (9.577–9.882) | 8.935 (8.832–9.155) | 6.310 (6.254–6.577) |

Each entry gives a median and the observed range. All 11 models
verified. Eight medians improved and three rose. The new build moved
ahead of PIQP on `qgrow7` and `qgrow15` with overlapping ranges.
PIQP retained the lower median on the other nine. In development,
widening the starting margin on distant bounds without the coupling
and equality checks increased the iteration count on `qrecipe` from
11 to 592. That model keeps its original starting margin.

### Solve-time allocations

The [first heap comparison](results/maros-interior-heap-pilot.tsv)
at `3629203` showed lower cumulative allocation but higher peak
live bytes on all three cases. Reserving arrays for every finite
side and the optional Phase I column in `3b3ddb6` removed the peak
increase. The [repeat at `584e196`](results/maros-interior-heap.tsv)
includes the centering and starting margin changes too.

| Model | Steps before / after | Allocation count | Cumulative bytes | Peak live bytes |
| --- | ---: | ---: | ---: | ---: |
| qsctap3 | 16 / 15 | 222 / 153 | 7,864,364 / 6,260,620 | 3,145,952 / 3,142,552 |
| qgrow22 | 26 / 20 | 242 / 153 | 4,900,480 / 3,429,346 | 2,028,984 / 1,983,234 |
| qshare1b | 21 / 21 | 221 / 153 | 751,823 / 563,197 | 287,659 / 283,409 |

These are single macOS malloc traces of each build with a five-second
limit. They count allocations made under `Solver::solve` and exclude
preexisting memory, anonymous VM regions and allocator overhead.
The difference in whole-process memory was small. In five alternating
runs under `/usr/bin/time -lp`, median peak RSS in MiB went from
7.58 to 7.59 on `qsctap3`, 6.23 to 6.09 on `qgrow22` and 3.83 to
3.86 on `primalc8`. All ranges overlapped. Wall and CPU times were
0.00–0.03 s at 0.01 s resolution. Use the untraced solver timings
for speed comparisons.

### Full comparison at `584e196`

The [138-model run](results/pareto/maros-storage-full.tsv) started
at a one-minute load average of 11.50 on the shared ten-core host.
The [12-model retest](results/pareto/maros-storage-focus.tsv) added
Clarabel, OSQP and ProxQP on the models with changed residuals.

| Peer | Verified jkopt / peer | Both | Faster / slower | Disjoint wins / losses | Joint wins / losses | License exclusions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous | 130 / 130 | 130 | 82 / 48 | 7 / 1 | 72 / 48 | 0 |
| PIQP 0.8.2 | 130 / 120 | 120 | 73 / 47 | 66 / 40 | 25 / 29 | 0 |
| Gurobi 14.0.0 | 130 / 30 | 30 | 30 / 0 | 30 / 0 | 7 / 0 | 102 |

Both jkopt builds timed out on `boyd1`, `boyd2`, `cont-201`,
`cont-300`, `cvxqp1_l`, `cvxqp2_l`, `cvxqp3_l` and `exdata`.
Each verified every model either peer verified. Gurobi returned
optimal status on 36 models. Six failed the independent checks.
PIQP missed the budget on one `qship12l` trial. The strict dominance
check still fails.

In the 138-model run, 118 of 130 shared passes had identical median objectives
and residuals. The other 12 appear below with median
times and ranges in milliseconds.

| Model | Previous | jkopt | PIQP 0.8.2 |
| --- | ---: | ---: | ---: |
| qsctap1 | 2.497 (2.452–2.562) | 2.433 (2.367–2.539) | 1.754 (1.733–1.910) |
| qsctap2 | 11.889 (11.716–12.412) | 11.146 (10.882–12.242) | 8.757 (8.602–8.933) |
| qsctap3 | 17.932 (17.452–17.982) | 17.294 (16.591–18.015) | 12.231 (11.900–13.058) |
| primalc1 | 0.214 (0.198–0.222) | 0.200 (0.188–0.266) | 0.781 (0.768–0.829) |
| primalc2 | 0.129 (0.122–0.146) | 0.121 (0.119–0.124) | 0.649 (0.625–0.700) |
| primalc5 | 0.124 (0.122–0.132) | 0.124 (0.116–0.172) | 0.656 (0.615–0.697) |
| primalc8 | 1.237 (1.174–1.278) | 0.241 (0.226–0.242) | 1.625 (1.613–1.692) |
| qgrow7 | 4.393 (4.243–4.530) | 3.428 (3.377–3.554) | 3.637 (3.517–3.679) |
| qgrow15 | 9.899 (9.829–10.197) | 7.472 (7.375–7.542) | 8.202 (7.934–8.354) |
| qgrow22 | 17.501 (17.326–17.752) | 14.301 (13.918–14.457) | 14.272 (13.818–14.596) |
| qadlittl | 0.741 (0.731–0.772) | 0.456 (0.443–0.470) | 0.375 (0.369–0.474) |
| qscsd8 | 9.722 (9.605–9.759) | 8.968 (8.718–9.173) | 6.193 (6.161–7.584) |

Eleven of these models were faster, with one or more larger residuals
on ten of the eleven. On `qsctap2` the gap rose from 7.5e-8 to 7.2e-7.
On `qgrow7` the primal residual rose from 7.3e-7 to 9.4e-7. The
1e-6 threshold did not change. On `qgrow22`, all three residuals
improved. The `primalc5` median rose by about 0.1 microseconds.
The only disjoint loss against the previous build was on `hs21`,
from 69 to 74 microseconds. The largest slowdown was on `qship12l`,
from 141.60 to 154.94 ms with overlapping ranges.

The 12-model retest began at a one-minute load average of 6.05.
jkopt was faster than Clarabel on all 12, ProxQP on all seven
shared passes, and Gurobi and OSQP on one shared pass each. Against
PIQP the split was six faster and six slower. The `qgrow7` and
`qgrow15` wins had disjoint ranges. Only one of the six wins held
when also comparing residuals. The other six included three models
where PIQP dominated.

In the full run, jkopt kept all 69 median wins the previous build
had against PIQP in the same trials. The four additional wins were
`qgrow7`, `qgrow15`, `cvxqp3_s` and `hs268`. The latter two had
unchanged residuals and overlapping timing ranges.

The [nine-round retest](results/pareto/maros-storage-retest.tsv)
compared `3078085` with `ed44f0b` on 15 models. Of the four new wins against PIQP, only the two
`qgrow` wins repeated. Medians were 3.438 vs 3.735 ms
on `qgrow7` and 7.691 vs 8.353 ms on `qgrow15`, with overlapping
ranges on both. PIQP narrowly led on `qgrow22` at 14.437 vs
14.485 ms. Against the previous build, jkopt improved 11 medians
and lost four. Three wins and no losses had disjoint ranges.
The `hs21` medians both rounded to 72 microseconds and `qship12l`
improved from 143.559 to 140.323 ms. The speedup on `primalc8`
repeated at 1.240 vs 0.2440 ms.

The [final repeat](results/pareto/maros-reservation.tsv) used the
same 15 cases after making reservations for inequality assembly fallible.
The run overlapped the Rust checks. The two additional PIQP median
wins repeated, with overlapping ranges. On `primalc8`, the median
fell from 1.205 to 0.2445 ms. These timings compare the entire series
with `ed44f0b` and cannot isolate the cost of the reservation change.

### Reproducing the comparisons

Use the same input cache in the indicated checkouts. Save the
binaries outside the checkout. For the two development runs only,
use a disposable checkout of `40dd0a7` with the lower density
guard removed as shown below. In the coupled comparison the
benchmarked build preceded a Phase I guard and test updates at
`584e196`. The guard does not change ordinary QP trials.

```sh
saved=$(mktemp -d)
save_maros() {
  mkdir -p "$saved/$1"
  PYTHONPATH=scripts python3 -c 'from pathlib import Path
import bench_binary, sys
bench_binary.build(Path(sys.argv[1]), "maros", ["direct"])' "$saved/$1"
}
compare_interior() {
  rounds=$1
  before=$2
  shift 2
  uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds "$rounds" --time-limit .5 \
    --baseline "$saved/$before/maros" --solvers jkopt piqp gurobi "$@"
}
# ed44f0b
save_maros base
# 3629203
save_maros reuse
# 3b3ddb6
save_maros reserved
# Disposable checkout of 40dd0a7 only
python3 -c 'from pathlib import Path
p = Path("src/pdlp/direct/interior.rs")
guard = "&& q.nnz() >= q.nrows().div_ceil(2)"
assert p.read_text().count(guard) == 1
p.write_text(p.read_text().replace(guard, ""))'
compare_interior 5 base --only qsctap1 qsctap2 qsctap3 qscsd8 qgrow22 qgrow15 qpilotno qadlittl qafiro primalc1 primalc2 primalc5 primalc8 qbrandy qscrs8 qship12s qscagr25 qship04s qscorpio qstandat > "$saved/maros-centering-focus.tsv"
compare_interior 5 base > "$saved/maros-centering-full.tsv"
# Clean checkout of 584e196
save_maros measured
compare_interior 7 reserved --only qgrow7 qgrow15 qgrow22 qadlittl qscsd8 qbore3d qrecipe qscsd1 qscsd6 qsctap2 qsctap3 > "$saved/maros-coupling-focus.tsv"
compare_interior 5 base > "$saved/maros-storage-full.tsv"
compare_interior 5 base clarabel osqp proxqp --only qsctap1 qsctap2 qsctap3 primalc1 primalc2 primalc5 primalc8 qgrow7 qgrow15 qgrow22 qadlittl qscsd8 > "$saved/maros-storage-focus.tsv"
# 3078085
compare_interior 9 base --only cvxqp3_s hs268 hs21 dual4 qship12l qship08l stcqp2 qgrow22 primalc5 qgrow15 qgrow7 primalc8 qadlittl qscsd8 qsctap3 > "$saved/maros-storage-retest.tsv"
# Checkout containing the fallible reservations and final archive
compare_interior 9 base --only cvxqp3_s hs268 hs21 dual4 qship12l qship08l stcqp2 qgrow22 primalc5 qgrow15 qgrow7 primalc8 qadlittl qscsd8 qsctap3 > "$saved/maros-reservation.tsv"
python3 -B scripts/netlib_heap.py --maros "$saved/base/maros" "$saved/reuse/maros"
python3 -B scripts/netlib_heap.py --maros "$saved/base/maros" "$saved/measured/maros"
for trial in 1 2 3 4 5; do
  for model in qsctap3 qgrow22 primalc8; do
    set -- base measured
    if [ "$((trial % 2))" = 0 ]; then set -- measured base; fi
    for build do
      /usr/bin/time -lp "$saved/$build/maros" --max-nnz 1000000 --method auto --only "$model" --time-limit .5 --tolerance 1e-6
    done
  done
done
for mode in '' --ranges --quality; do
  python3 -B scripts/pareto_report.py $mode --suite maros-storage-full --suite maros-storage-focus --suite maros-storage-retest --suite maros-reservation \
    --suite maros-coupling-focus --suite maros-centering-full --suite maros-centering-focus
done
```

## Equality rows, margins and control models

The [first five-round run](results/pareto/maros-equality-focus.tsv)
at `08bb9d0` tested row-price solves on separable equality QPs.
The [next five-round run](results/pareto/maros-price-focus.tsv)
at `db15c8e` added state elimination, common margins and a wider
starting margin for mixed constraints. The baseline for both was
the solver at `5a8f5c7`, also used in `9fddd77`. Each run used one
thread, a 0.5 s budget, original-coordinate 1e-6 checks and rotated
solver order. The initial one-minute load averages on the shared
ten-core Mac were 10.81 and 13.35. Times include setup and show
medians with observed ranges in milliseconds. Any strictly lower
median counts as faster, even if the ranges overlap. These were development
cases. The Gurobi license excluded every case in both runs.
Rows through `huestis` use `08bb9d0`. Rows from `ubh1` onward use
`db15c8e`. All speedups over `Previous` are cumulative from `5a8f5c7`,
including the fixed endpoint comparison below.

| Model | Previous | jkopt | PIQP 0.8.2 |
| --- | ---: | ---: | ---: |
| cont-050 | 74.460 (73.920–76.426) | 5.146 (5.118–5.658) | 41.996 (41.771–43.660) |
| cont-100 | 356.420 (345.982–370.227) | 20.650 (19.465–21.352) | 360.253 (358.644–373.788) |
| cont-200 | Missed budget | 91.181 (90.647–105.969) | Missed budget |
| hues-mod | 39.427 (38.664–40.095) | 0.915 (0.911–0.983) | 17.786 (17.582–18.033) |
| huestis | 10.518 (10.490–10.802) | 0.940 (0.923–1.005) | 20.325 (20.169–21.005) |
| ubh1 | 56.290 (55.695–56.536) | 2.431 (2.333–2.477) | 29.935 (29.372–30.562) |
| primal1 | 3.258 (3.221–3.323) | 0.453 (0.445–0.472) | 2.259 (2.206–2.278) |
| primal2 | 4.996 (4.934–5.110) | 0.431 (0.424–0.459) | 2.865 (2.819–2.930) |
| primal3 | 14.315 (14.218–14.730) | 0.844 (0.839–0.900) | 10.688 (10.474–10.952) |
| primal4 | 24.049 (23.488–25.150) | 0.474 (0.471–0.485) | 7.763 (7.556–7.964) |
| qscorpio | 2.467 (2.387–2.569) | 1.540 (1.513–1.636) | 1.247 (1.213–1.285) |
| qship04l | 12.176 (11.885–12.256) | 8.074 (7.959–8.261) | 5.063 (4.947–5.129) |
| qship04s | 8.273 (7.977–8.381) | 5.492 (5.404–5.640) | 3.637 (3.409–5.204) |
| qship08l | 154.335 (152.345–160.056) | 90.070 (87.602–95.426) | 136.991 (134.838–142.805) |
| qship08s | 45.861 (45.607–46.999) | 24.632 (24.115–25.099) | 34.027 (33.828–34.663) |
| qship12l | 270.109 (263.549–274.077) | 135.160 (134.877–138.357) | 248.775 (244.909–252.825) |
| qship12s | 53.097 (52.563–53.390) | 25.515 (25.270–26.417) | 24.509 (24.216–25.282) |

### What changed

For positive diagonal curvature and equality rows, eliminate the free
coordinates and solve for row prices. With up to eight rows, update
the set of clamped coordinates and rebuild the small matrix. Larger
systems try the most violated bound with a rank-one inverse update,
then refine feasibility using the same factorization. The solver
checks the original KKT conditions before accepting the result.
`cont-200` needed the larger factor limit already used for refinement.

When unpenalized free variables can be eliminated in sequence, a
reverse pass on the pivot equations recovers the prices. On `ubh1`
that leaves six equations from the original 12,000. For `primal1`
through `primal4`, eliminating the free coordinates instead leaves
a dual projection with one inequality. Its price recovers the common
margin. This reduced the `primal4` median by a factor of 50.7.

On mixed constraints where the scaled bounds and Hessian entries
have magnitudes at most one, the initial slack and price margin
increased to 0.1. On `qship12s` this cut the Newton count from 36 to
14. PIQP retained a smaller median, with overlapping ranges.
These choices are empirical. The margin search included the shipping
cases and measured iteration counts at several starting values.

### Full comparison before the endpoint change

The [138-model sweep](results/pareto/maros-price-full.tsv) at
`db15c8e` started at a one-minute load average of 8.08. All five
trials passed on 130 models for jkopt, 128 for the previous build
and 120 for PIQP. The two coverage gains over the previous build
were `cont-100` and `cont-200`. The former is sensitive to timing.
The previous build passed four trials and timed out once at 617 ms,
despite passing every trial in the focused comparison.
Among the 128 shared passes, jkopt
had 98 lower and 30 higher medians. Only 17 wins had disjoint
timing ranges. No loss had disjoint ranges.

On all 15 shared passes with changed median residuals, the new
build was faster. Nine of those had a tradeoff against the previous
build on at least one of the three residuals. For example, the
median gap on `qship12l` rose from 6.7e-8 to 5.4e-7. The unchanged
1e-6 threshold still accepted the solution.

Against PIQP, jkopt won 67 of 120 paired medians and lost 53.
Requiring disjoint ranges gave 60 wins, 44 losses and 16 overlaps.
Requiring dominance on median time, primal residual, dual residual
and gap gave 23 wins, 30 losses and 67 tradeoffs.

### Fixed endpoints at `00463ca`

The [14-model retest](results/pareto/maros-endpoint-focus.tsv)
added two ways to exploit fixed observations. For `dtoc3`, subtract
the fixed coordinates from the equality right hand side before
inverting the remaining positive diagonal. For `yao`, try a straight
segment ending at the penultimate observation, with the last
observation fixed separately. Minimize over the segment slope,
recover prices by summing the gradient twice and check the original
problem. A failed trial leaves the remaining budget to the solver.

| Model | Previous | jkopt | PIQP 0.8.2 |
| --- | ---: | ---: | ---: |
| dtoc3 | 23.617 (23.287–24.437) | 3.956 (3.568–5.193) | 10.592 (10.258–10.894) |
| yao | 20.598 (20.263–23.999) | 0.159 (0.152–0.176) | 14.580 (14.251–17.910) |

The run started at a one-minute load average of 18.82. jkopt
verified all 14 cases. Its slowest trial beat the fastest trial on
every shared pass against PIQP (12), Clarabel (8) and OSQP (4).
Gurobi excluded all 14. Against PIQP, nine wins also held on all
three residuals. The roughly 130× speedup on `yao` over the previous
build came with a primal residual of 1.13e-15, up from zero. PIQP
had a smaller primal residual of 2.93e-19. On `dtoc3`, jkopt beat
both on time and all three residuals.

The [full endpoint sweep](results/pareto/maros-endpoint-full.tsv)
started at a one-minute load average of 13.24. Across five rounds
jkopt passed 130 of 138 models, including all 121 passed by PIQP.
The median comparison gave jkopt 68 wins and 53 losses. Disjoint
ranges gave 56 wins and 40 losses, with 25 overlaps. Considering
time and all three residuals together gave 25 wins, 31 losses and
65 tradeoffs. The eight jkopt timeouts were `boyd1`, `boyd2`,
`cont-201`, `cont-300`, `cvxqp1_l`, `cvxqp2_l`, `cvxqp3_l` and
`exdata`. The timer is cooperative and some calls exceeded 0.5 s.
All such failures remain in the archive.

A subsequent routing check at `0aaea34` verifies that the missing
quadratic costs are on the fixed coordinates. Only `dtoc3` met the
old fixed-endpoint test in this manifest. It also met the new one.

### Process measurements

In a separate five-round check with alternating order, the median
peak resident set size fell from 59.84 to 28.94 MiB on `cont-100`,
30.19 to 16.31 MiB on `dtoc3` and 7.44 to 4.66 MiB on `yao`.
For `cont-100`, whole-process wall time fell from 0.38–0.39 s to
0.04 s and CPU time from 0.36–0.38 s to 0.03 s. These include startup
and parsing. The 0.01 s clock resolution is too coarse to compare
the short solves. To repeat, run each binary at `5a8f5c7` and
`00463ca` under macOS `/usr/bin/time -lp` with
`--max-nnz 1000000 --method auto --only cont-100 --time-limit .5 --tolerance 1e-6`
and substitute each model name.

### Mixed constraints with partial curvature at `f45577b`

A [13-model comparison](results/pareto/maros-curvature-focus.tsv)
against `00463ca` tested a second use of the 0.1 starting margin.
It applies when the scaled bound magnitude is at most one, the
peak scaled curvature is in [100, 1000), the Hessian has fewer
nonzero entries than columns and the rows mix equalities and
inequalities. The thresholds are empirical. The development sweep
compared starting margins and objective scales by iteration count.
For example, `qsctap2` needed 13 Newton steps instead of 20.
The one-minute load average started at 16.85.

| Model | Endpoint build | jkopt | PIQP 0.8.2 |
| --- | ---: | ---: | ---: |
| qbrandy | 5.190 (5.036–5.855) | 2.747 (2.643–3.273) | 2.888 (2.798–3.132) |
| qshare1b | 2.857 (2.799–2.942) | 1.663 (1.640–1.723) | 1.352 (1.308–1.430) |
| qsctap1 | 3.172 (3.079–3.384) | 2.533 (2.444–2.762) | 1.794 (1.748–2.134) |
| qsctap2 | 15.703 (15.408–16.377) | 11.576 (11.280–12.249) | 8.847 (8.645–9.026) |
| qsctap3 | 20.287 (19.854–21.142) | 18.036 (17.575–18.681) | 12.555 (12.317–14.900) |

All 13 models verified in every round. All nine with changed
residuals had lower median times. Six wins had disjoint ranges.
The one higher median was on `qetamacr`, an unchanged control with
overlapping ranges. Seven of the nine changed solutions had a larger
residual on at least one measure. On `qbrandy` the dual residual
increased from 1.8e-12 to 3.0e-7. Its median time improved enough
to pass PIQP's, but their ranges overlap.

Against PIQP, jkopt won four paired medians and lost nine. It won
every paired median against Clarabel (12), OSQP (2) and Gurobi (3).
The license excluded ten models. All three Gurobi comparisons had
tradeoffs when residuals were included.

### Full comparison at `f45577b`

The [five-round comparison](results/pareto/maros-curvature-full.tsv)
used the same 0.5 s budget and independent checks. The initial
one-minute load average was 10.59. Part of the first round overlapped
with Lean replay. These are local setup and solve times. For Gurobi
they include Python model construction after environment startup.
Reading inputs, conversion to the common representation and external
verification are outside the timer.

| Peer | Verified jkopt / peer | Both | Faster / slower | Disjoint wins / losses | Joint wins / losses | License exclusions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PIQP 0.8.2 | 130 / 121 | 121 | 69 / 52 | 64 / 45 | 25 / 31 | 0 |
| Gurobi 14.0.0 (includes Python model setup) | 130 / 30 | 30 | 30 / 0 | 30 / 0 | 7 / 0 | 102 |

The license restricted Gurobi to small models, where setup can
account for a large fraction of elapsed time. Joint wins require
a lower median on at least one of time, primal
residual, dual residual and gap, with no increase on the other three.
Gurobi returned an optimal status on 36 models. Six missed the
independent check. The dual residual exceeded 1e-6 on `dpklo1` and
the gap exceeded it on `dual4`, `hs268`, `hs35mod`, `hs51` and
`s268`. License exclusions provide no evidence of a speed advantage.

jkopt verified every model either peer verified, with the same eight
timeouts as the endpoint build. Its 30 timing wins over Gurobi had
disjoint ranges. On 23 of those, the residuals produced tradeoffs.
Against PIQP there were 12 overlapping timing ranges and 65 joint
tradeoffs. The largest remaining median deficits were `qsctap3`
(17.31 vs 12.32 ms), `qscsd8` (9.42 vs 6.15 ms) and `qgrow22`
(16.96 vs 13.70 ms). The strict dominance check still fails.

### Reproduce these runs

Use the projection setup below to save the `5a8f5c7` baseline binary
as `$saved/maros`. Run the following in the indicated checkouts with
the same input cache. Use the reporting commands in a checkout with
the trial archives.

```sh
compare_prices() {
  price_baseline=$1
  shift
  uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 5 --time-limit .5 \
    --baseline "$price_baseline" --solvers jkopt piqp clarabel osqp gurobi --only "$@"
}
# 08bb9d0
compare_prices "$saved/maros" cont-050 cont-100 cont-200 hues-mod huestis yao aug2dcqp laser primalc2 cvxqp3_m qship12s ubh1 > "$saved/maros-equality-focus.tsv"
# db15c8e
compare_prices "$saved/maros" ubh1 dtoc3 qscorpio qship04s qship04l qship08s qship08l qship12s qship12l primal1 primal2 primal3 primal4 primalc2 qscfxm3 > "$saved/maros-price-focus.tsv"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 --baseline "$saved/maros" \
  --solvers jkopt piqp > "$saved/maros-price-full.tsv"
# 00463ca
compare_prices "$saved/maros" dtoc3 yao liswet1 liswet7 ubh1 cont-050 cont-100 cont-200 hues-mod huestis primal1 primal2 primal3 primal4 > "$saved/maros-endpoint-focus.tsv"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit .5 \
  --solvers jkopt piqp > "$saved/maros-endpoint-full.tsv"
# Save the endpoint build separately for the next comparison.
mkdir -p "$saved/endpoint"
PYTHONPATH=scripts python3 -c 'from pathlib import Path
import bench_binary, sys
bench_binary.build(Path(sys.argv[1]), "maros", ["direct"])' "$saved/endpoint"
# f45577b
compare_prices "$saved/endpoint/maros" dtoc3 qafiro qbrandy qetamacr qfffff80 qpcblend qscagr25 qscagr7 qscrs8 qsctap1 qsctap2 qsctap3 qshare1b > "$saved/maros-curvature-focus.tsv"
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 5 --time-limit .5 \
  --solvers jkopt piqp gurobi > "$saved/maros-curvature-full.tsv"
for mode in '' --ranges --quality; do
  python3 -B scripts/pareto_report.py $mode --suite maros-curvature-full --suite maros-curvature-focus \
    --suite maros-endpoint-full --suite maros-endpoint-focus \
    --suite maros-price-full --suite maros-price-focus --suite maros-equality-focus
done
```

## Flow networks at `07319e1`

In a quadratic flow problem, a node with a disposal arc can absorb
surplus locally. The trial initially fixes bounded arcs going from
such nodes into the interior at their lower limits. For the other arcs,
stationarity gives flows directly from the node prices. Substitution
leaves one equation per node. The solver revises the active bounds
from the prices and checks the original KKT conditions, including any
unpenalized disposal arcs. An unsuccessful trial falls back to the
direct solver. The initial bound choice is a heuristic.

The [eight development models](results/pareto/maros-flow-focus.tsv)
were the only Maros instances meeting even the dimension and nonzero
filters. Five rotating rounds used the same peers and 0.5 s budget
as the sparse sweep below. The load average was 11.33 at the start.
Times include setup and show median (minimum–maximum) in milliseconds.
The previous build is `bf3a8c6`. The comparison includes all intervening
changes, including the sparse cache.

| Model | Previous | jkopt | PIQP 0.8.2 | Clarabel |
| --- | ---: | ---: | ---: | ---: |
| aug2d | 39.81 (38.43–106.89) | 10.11 (9.92–15.40) | 33.30 (32.73–34.18) | 25.75 (24.82–29.12) |
| aug2dc | 38.64 (37.73–41.19) | 9.75 (9.72–11.43) | 38.83 (37.30–39.46) | 25.65 (24.55–32.37) |
| aug2dcqp | 177.88 (172.74–180.80) | 34.99 (32.98–38.94) | 104.67 (103.42–106.76) | 267.17 (255.36–275.16) |
| aug2dqp | 188.47 (185.62–190.35) | 18.24 (17.70–19.54) | 128.10 (123.73–137.49) | 327.81 (313.87–343.25) |
| aug3d | 7.19 (6.89–7.55) | 1.78 (1.73–2.05) | 3.88 (3.79–4.15) | 4.41 (4.32–4.44) |
| aug3dc | 7.33 (7.03–7.34) | 1.84 (1.78–1.91) | 4.04 (3.88–4.20) | 4.40 (4.38–4.57) |
| aug3dcqp | 22.03 (21.50–22.62) | 3.85 (3.81–3.97) | 15.97 (15.52–16.43) | 34.84 (33.51–35.79) |
| aug3dqp | 23.70 (22.94–24.68) | 3.84 (3.74–4.02) | 15.76 (15.60–16.30) | 38.07 (37.14–40.43) |

jkopt's slowest run beat the fastest run of each verified peer on
every shared model. OSQP passed six, ProxQP passed two and the Gurobi
license excluded all eight. Against PIQP, only one of the eight also
showed dominance on median time and all three residuals. The other
seven had tradeoffs. All eight took one to four node solves. On all
eight the median primal residual exceeded both the previous build's
and Clarabel's. The largest jkopt median primal residual was 1.05e-12
or less, still below the 1e-6 threshold.

The [full five-round comparison](results/pareto/maros-flow-full.tsv)
used a fresh run against PIQP alone at a starting load average of 7.66.
jkopt verified 129 models. PIQP verified 120, all shared. PIQP solved
`q25fv47` but exceeded the time budget once (0.516 s), excluding it
from the shared passes and reducing the count from 121. The same nine
models listed below timed out for jkopt. Against PIQP, jkopt won
56 and lost 64 median timings. The ranges separated on 47 wins
and 55 losses, with 18 overlapping. Joint comparison of median time,
primal and dual residuals and gap gave 17 wins, 30 losses and 73
tradeoffs or ties. The largest median deficits were `cont-050`
(32.7 ms), `qship12s` (29.6 ms) and `ubh1` (27.2 ms).

These are separate runs. The other peers were compared on the full
suite before adding the flow trial, then on the eight affected models.
The later retry for singular initial price systems at `5a8f5c7` is
outside these timing runs. A separate replay of all eight models
matched the timed solver on iteration counts, residuals and objectives
at benchmark precision.

## Sparse Newton updates at `1959dff`

Only the diagonal of the augmented Newton matrix changes between steps.
For sparse simplicial factors, jkopt now stores each row's predecessors,
the corresponding factor slots and the permuted off-diagonal inputs.
A numeric update can then reuse those lists and write the same LDLᵀ
storage that faer uses for the solves. The extra space counts against
the factor budget. Eligibility requires at most 262,144 factor entries
and an average of at most 16 entries per column.

In the [five-round development run](results/pareto/maros-sparse-focus.tsv)
the cache at `45365be` improved 18 of 21 medians against `22ef32d`.
The median on `qgrow22` improved from 19.875 to 17.569 ms but PIQP still
took 14.252 ms. The two builds beat PIQP on the same five cases. On the full set
of 21, PIQP dominated on nine and jkopt on none. The other 12
had tradeoffs. Gurobi verified four models, excluded 16 and missed
the independent check on one. Clarabel verified 20 of the 21.
A separate experiment replacing faer's triangular solves slowed 13 of
the 21 cases and was dropped. The subsequent storage check at `1959dff`
also accounts for the transpose and scratch arrays when deciding whether
to build the cache.

Use `python3 scripts/pareto_report.py --ranges --suite maros-sparse-focus`
to compare timing ranges. A lead needs the slowest time on one side
to beat the fastest on the other. Any overlap, including a shared
endpoint, goes in its own column. These ranges describe the observed
runs and have no statistical confidence level.

### Full comparison with the sparse cache

The [five-round sweep](results/pareto/maros-sparse-full.tsv) at
`1959dff` compares with `bf3a8c6` and adds ProxQP. Both jkopt builds
passed 129 of 138 models every round. The same nine models as in the
cold-start run below timed out. The host load average was 8.85 at
the start. Peer versions, settings and timing boundaries match the
cold-start run, with ProxSuite 0.8.4 added. Worker termination after
the solve limit plus one second of grace counts as failure.

The three comparisons use only shared passes. Each pair of counts
gives jkopt wins first and peer wins second. Ranges require strict
separation. Joint dominance uses median time, primal and dual residuals
and gap. The other cases overlap or have tradeoffs.

| Peer | Shared passes | Median time | Ranges | Joint dominance |
| --- | ---: | ---: | ---: | ---: |
| Previous jkopt | 129 | 109 / 20 | 63 / 2 | 60 / 19 |
| PIQP | 121 | 50 / 71 | 46 / 64 | 16 / 32 |
| Clarabel | 111 | 100 / 11 | 96 / 9 | 9 / 6 |
| OSQP | 51 | 43 / 8 | 41 / 7 | 17 / 0 |
| Gurobi | 30 | 30 / 0 | 30 / 0 | 7 / 0 |
| ProxQP | 61 | 49 / 12 | 45 / 11 | 8 / 2 |

The Gurobi license excluded 102 models and six other Gurobi cases
missed the independent checks. The two clear timing regressions
against the previous jkopt build were `ksip` (0.321 to 0.328 ms)
and `s268` (0.060 to 0.065 ms). On `qgrow22`, jkopt went from
18.57 to 17.35 ms. The candidate lost three median wins against PIQP
(`hs268`, `lotschd`, `s268`) and one against Clarabel (`qship12l`).
It gained 11 against PIQP and 17 against Clarabel.

### Netlib LP comparison

The [Netlib sweep](results/pareto/netlib-adaptive-full.tsv) used the
LP code and adapter at `4737863` with the first QP-only flow trial in
the working tree. The trial requires a quadratic objective, so it
cannot run on these LPs. Solver order alternated over five rounds.
The load average at the start was 8.77. The time limit was one second
per LP and the report requires residuals and relative objective error
at most 1e-8. Solver setup and timing follow the Netlib harness.
jkopt passed 89 of 91. `pilot87` and `dfl001` timed out. The adapter
records Gurobi size exclusions separately (27 models). It propagates
other optimization errors.

| Peer | Shared passes | Median time | Ranges | Joint dominance |
| --- | ---: | ---: | ---: | ---: |
| HiGHS 1.16.1 | 86 | 82 / 4 | 72 / 4 | 13 / 0 |
| HiGHS IPM 1.16.1 | 87 | 83 / 4 | 78 / 2 | 15 / 0 |
| Gurobi 14.0.0 | 62 | 62 / 0 | 49 / 0 | 7 / 0 |

HiGHS had the lower median on `woodw`, `stocfor2`, `80bau3b` and
`greenbeb`. HiGHS IPM led on `nesm`, `stocfor2`, `greenbeb` and
`maros-r7`. On `greenbeb` the medians were 648 ms for jkopt, 358 ms
for HiGHS and 179 ms for HiGHS IPM.

### Reproduce the flow, sparse and LP sweeps

Follow the projection setup below for each saved baseline. After
each build, move `$saved/maros` to `$saved/maros-22ef32d` or
`$saved/maros-bf3a8c6` as appropriate.
The sparse development run used baseline `22ef32d` and candidate
`45365be`. The two seven-way sweeps below it used baseline `bf3a8c6`.
Use the candidate checkout indicated before each command and a
checkout containing the archives for the reports.

```sh
compare_seven() {
  baseline_binary=$1
  shift
  uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 5 --time-limit 0.5 \
    --baseline "$baseline_binary" --solvers jkopt piqp clarabel osqp gurobi proxqp "$@"
}
# 45365be with the 22ef32d baseline
compare_seven "$saved/maros-22ef32d" --only hs268 lotschd gouldqp2 gouldqp3 qrecipe qscfxm3 qpcboei2 qgrow22 qshare2b qbrandy \
  qbandm qstair qpcstair qscsd1 qscsd8 qgrow15 qship04s qship12s qfffff80 laser cvxqp3_m > "$saved/maros-sparse-focus.tsv"
# 1959dff with the bf3a8c6 baseline
compare_seven "$saved/maros-bf3a8c6" > "$saved/maros-sparse-full.tsv"
# 07319e1 with the bf3a8c6 baseline
compare_seven "$saved/maros-bf3a8c6" --only aug2dqp aug2dcqp aug3dqp aug3dcqp aug2d aug2dc aug3d aug3dc > "$saved/maros-flow-focus.tsv"
uv run --python 3.14.6 scripts/compare_maros.py --rounds 5 --time-limit 0.5 --solvers jkopt piqp > "$saved/maros-flow-full.tsv"
# 4737863
uv run --with gurobipy==14.0.0 scripts/compare_netlib.py --tier 2 --rounds 5 --time-limit 1 --tolerance 1e-8 \
  --solvers auto highs highs-ipm gurobi > "$saved/netlib-adaptive-full.tsv"
for mode in '' --ranges --quality; do
  python3 -B scripts/pareto_report.py $mode --suite maros-sparse-focus --suite maros-sparse-full \
    --suite maros-flow-focus --suite maros-flow-full --suite netlib-adaptive-full
done
```

## Cold starts and structured QPs at `22ef32d`

The [development run](results/pareto/maros-adaptive-focus.tsv) compares
25 models in five rotating rounds. All passed independent checks with
both jkopt builds. The candidate beat PIQP 0.8.2 on time on 18 models,
up from nine for the `baseline` rows (`bf3a8c6`) in that same run.
The table shows medians and ranges in ms
including setup. Speedup compares the two jkopt medians.

| Model | Previous | jkopt | PIQP | Speedup |
| --- | ---: | ---: | ---: | ---: |
| cvxqp1_m | 69.252 (68.411–69.316) | 20.679 (20.415–21.409) | 54.075 (53.024–57.269) | 3.3× |
| cvxqp2_m | 48.451 (47.729–48.939) | 17.683 (17.541–18.065) | 29.103 (28.572–29.493) | 2.7× |
| cvxqp3_m | 344.545 (339.970–348.358) | 34.335 (34.188–35.294) | 69.200 (68.499–70.008) | 10.0× |
| qfffff80 | 143.392 (140.644–164.343) | 26.399 (25.995–31.703) | 30.049 (29.733–31.465) | 5.4× |
| laser | 12.954 (12.825–13.370) | 0.728 (0.701–0.751) | 2.892 (2.827–2.995) | 17.8× |
| primalc1 | 2.541 (2.463–2.588) | 0.232 (0.222–0.244) | 0.814 (0.749–0.838) | 11.0× |
| primalc2 | 2.782 (2.687–2.802) | 0.131 (0.121–0.135) | 0.636 (0.626–0.686) | 21.2× |
| primalc5 | 2.587 (2.565–2.620) | 0.123 (0.116–0.131) | 0.632 (0.623–0.644) | 21.0× |
| primalc8 | 5.735 (5.602–5.808) | 0.266 (0.264–0.280) | 1.622 (1.596–1.676) | 21.6× |
| gouldqp2 | 4.741 (4.725–4.786) | 2.225 (2.158–2.290) | 1.103 (1.096–1.166) | 2.1× |
| gouldqp3 | 4.707 (4.588–4.904) | 2.335 (2.235–2.438) | 1.351 (1.329–1.438) | 2.0× |
| qscfxm3 | 24.488 (24.221–24.654) | 21.378 (20.971–21.425) | 16.009 (15.577–16.418) | 1.1× |

On `cvxqp3_m`, a separate single-thread baseline run spent 0.34 s of
user CPU in 0.35 s of wall time. The old solve used 236 iterations
including warmup. Starting directly with scaled Newton steps took 11.
On `laser`, fitting the binding sides of local intervals took eight
steps with a four-diagonal LDLᵀ factor. On `primalc2`, removing 220 of
231 nonnegative variables left a much smaller diagonal QP. Every removed
coordinate could be set to zero without worsening the objective or
violating a row. Both specialized trials check the original system.
The Newton solver also reuses direction and refinement buffers. Across
ten spot checks before and after that storage change, the reported
iterations, residuals and objectives matched at benchmark precision.

### Full Maros comparison

The [138-model sweep](results/pareto/maros-adaptive-full.tsv) includes
the development cases. Each run used one thread, a 0.5 s solve limit
and independent 1e-6 checks. Python 3.14.6 ran the adapters on a shared
ten-core Mac. The one-minute load average was 10.15 at the start.
Solver order rotated by model and round. These comparisons use the
harness settings, without per-model competitor tuning.

Both builds verified 129 models in all five rounds. The other nine hit
the time limit in every round (`boyd1`, `boyd2`, `cont-200`, `cont-201`,
`cont-300`, the three large `cvxqp` instances and `exdata`). Counts below
cover only pairs where both passed every round. Dominance requires
no worse median time, primal residual, dual residual or gap and at
least one strict improvement.

| Peer | Shared passes | Faster | Slower | jkopt dominates | Peer dominates | Tradeoff or tie |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous jkopt | 129 | 110 | 19 | 102 | 18 | 9 |
| PIQP 0.8.2 | 121 | 50 | 71 | 16 | 33 | 72 |
| Clarabel 0.11.1 | 111 | 95 | 16 | 9 | 9 | 93 |
| OSQP 1.1.3 | 50 | 41 | 9 | 16 | 0 | 34 |
| Gurobi 14.0.0 | 30 | 30 | 0 | 7 | 0 | 23 |

Gurobi excluded 102 cases under the local license. The other six
unpaired Gurobi cases failed verification in at least one round.
Comparing both builds with the same PIQP 0.8.2 trials in the full
sweep, the candidate gained 11 timing wins and lost two (41 to 50).
Ten gains had disjoint jkopt and PIQP timing ranges. The exception
was `cvxqp3_s`.
The losses on `lotschd` and `hs268` were each about one microsecond.
The ranges overlap on both, so those median differences are inconclusive.
On `qgrow22` the median rose from 18.37 to 19.90 ms. Its primal residual
improved from 4.54e-7 to 3.76e-7 while its dual residual rose from
1.08e-16 to 1.42e-9.

### Reproduce the adaptive QP runs

Use the projection setup below with baseline `bf3a8c6`. Use `d48c5ea`
for the candidate with the same solver code and the 0.8.2 pin.
Run the reports from the checkout containing the archives.

```sh
compare_maros_qp --rounds 5 --time-limit 0.5 --only cvxqp1_m cvxqp2_m cvxqp3_m qfffff80 laser gouldqp2 gouldqp3 \
  primalc1 primalc2 primalc5 primalc8 ksip dualc1 dualc2 dualc5 dualc8 qpilotno qscfxm3 qscfxm2 qpcboei2 \
  qshare2b qrecipe stadat1 stadat2 stadat3 > "$saved/maros-adaptive-focus.tsv"
compare_maros_qp --rounds 5 --time-limit 0.5 > "$saved/maros-adaptive-full.tsv"
python3 -B scripts/pareto_report.py --suite maros-adaptive-focus --suite maros-adaptive-full
python3 -B scripts/pareto_report.py --quality --suite maros-adaptive-focus --suite maros-adaptive-full
```

## Mixed constraints and bounded slopes at `8ba39fc`

The [five-round comparison](results/pareto/maros-structured-focus.tsv)
covers nine development cases and five previous projection wins. All 14
passed every round at 1e-6 with a 0.5-second limit. The earlier solver
(`c9a306e`) passed 12. Times below are medians in milliseconds including
setup. A timeout is a failed solve and has no speedup ratio.

| Model | Previous | jkopt | PIQP | Gurobi |
| --- | ---: | ---: | ---: | ---: |
| stadat1 | 69.830 | 0.379 | 102.738 | License limit |
| stadat2 | 71.667 | 0.475 | 9.003 | License limit |
| stadat3 | 160.971 | 0.844 | 17.152 | License limit |
| qpilotno | Timeout | 110.447 | 150.779 | License limit |
| qscfxm3 | Timeout | 24.765 | 16.486 | License limit |
| qscfxm2 | 60.574 | 15.931 | 10.877 | License limit |
| qpcboei2 | 4.032 | 2.537 | 1.585 | 3.020 |
| qrecipe | 4.174 | 1.241 | 0.811 | 2.019 |
| qshare2b | 5.146 | 1.247 | 0.709 | 2.527 |

jkopt kept the fastest verified median on `ksip` and the four `dualc`
models. Some submillisecond times rose against the previous build.
For example, the median on `dualc1` rose from 0.079 to 0.098 ms.
The focus run lost no previous time wins against external solvers.
The independent checks use primal residual, dual residual and gap.
See the [audit](cross-solver-audit.md) for timer boundaries.

### Why these cases changed

On mixed equality and inequality QPs, automatic selection tries the
interior solver earlier. When the largest scaled Hessian coefficient
is at least 1,000, the first trial divides the objective by the square
root of that magnitude and widens the initial margin. When bound scaling
already exceeds 1,000, it instead starts with a smaller margin. The
retry still uses full normalization. The solver restores the dual prices
and tests the original KKT conditions. These starting choices are empirical.

For convex regression with uniform slope limits, the slopes are ordered.
Bounding the smallest and largest bounds them all. The nonnegative
increments between slopes, including the distances to the two limits,
sum to the width of the allowed interval. Positive increments mark the
knots of a piecewise linear fit. For fixed knots, each sample touches
at most two adjacent knot values. The resulting tridiagonal system
and the two cumulative sums that recover prices take linear time per
iteration. The trial can cycle, so it stops after at most 48 iterations
and reserves at least half the iteration budget for fallback. It must
pass the original checks including every slope constraint.

### All 138 QPs, two rounds with a 0.5-second limit

The [full sweep](results/pareto/maros-structured-full.tsv) verified 129
models twice, including all 127 verified by the previous build. Both
`qpilotno` and `qscfxm3` moved from timeout to verified. Nine still timed
out, including both `boyd` models, three large `cont` models, three large
`cvxqp` models and `exdata`.

| Peer | Verified twice | Both verified | jkopt faster | Peer faster |
| --- | ---: | ---: | ---: | ---: |
| Previous | 127 | 127 | 68 | 59 |
| PIQP | 121 | 121 | 42 | 79 |
| Clarabel | 111 | 111 | 82 | 29 |
| OSQP | 51 | 51 | 39 | 12 |
| Gurobi | 30 | 30 | 30 | 0 |

On time and the three residuals jointly, jkopt dominated the previous
build on 55 shared cases and was dominated on 58, with 14 ties or
tradeoffs. The corresponding focus counts were 3, 4 and 5. Identical
residuals and small timing fluctuations can decide these comparisons.

Gurobi's license excluded 102 problems. Six additional cases failed
independent verification. Across the 30 shared cases, jkopt dominated
on time and the three residual measures on seven. The other 23 had
tradeoffs. PIQP dominated on 39 cases. Small differences in two-round
medians can be noise, especially on unchanged solver paths.

The two-round sweep had two lost external time wins relative to the
paired baseline comparison, `lotschd` against PIQP and `qsc205`
against OSQP. The [11-round retest](results/pareto/maros-structured-retest.tsv)
included those two, `s268`, `dualc1` and four Gurobi comparisons. The
new median on `lotschd` was 2 microseconds faster than PIQP, too close
to call. On
`qsc205`, jkopt took 1.505 ms against OSQP's 1.770 ms. The two builds
do differ in accuracy there. In the full sweep the gap rose from 1.95e-9
to 4.23e-7, within the 1e-6 threshold. The retest is a selected subset
and does not replace the original measurements.

### Reproduce the structured QP runs

Use the setup in the projection section below with `8ba39fc` for the
candidate and `c9a306e` for the separate baseline worktree. The
`compare_maros_qp` function defined there supplies the same solver list,
package versions and saved baseline binary. The reporting commands need
the checkout containing the new archives.

```sh
compare_maros_qp --rounds 5 --time-limit 0.5 --only ksip dualc1 dualc2 dualc5 dualc8 \
  qpilotno qscfxm3 qscfxm2 qpcboei2 qshare2b qrecipe stadat1 stadat2 stadat3 > "$saved/maros-structured-focus.tsv"
compare_maros_qp --rounds 2 --time-limit 0.5 > "$saved/maros-structured-full.tsv"
compare_maros_qp --rounds 11 --time-limit 0.5 --only lotschd s268 qsc205 qpcblend \
  qpcboei2 qshare2b qrecipe dualc1 > "$saved/maros-structured-retest.tsv"
python3 -B scripts/pareto_report.py --suite maros-structured-focus --suite maros-structured-full --suite maros-structured-retest
python3 -B scripts/pareto_report.py --quality --suite maros-structured-focus --suite maros-structured-full --suite maros-structured-retest
```

## Tall dense QPs at `c9a306e`

Automatic mode tries dual active-set projection on QPs with 1–64 variables,
at least eight rows per variable, at least half the columns present on
average (rounded up), and at most 1,048,576 constraint nonzeros. Five of
138 Maros–Mészáros models qualify. These five informed development.

Factoring the signed Hessian as LLᵀ turns the objective into squared
distance in the coordinates z = Lᵀx. An entering face needs one triangular
solve to transform its normal. A thin QR factorization separates motion
along the existing faces from changes to their prices. If a price reaches
zero first, that face leaves and the trial recomputes the direction.
Only the small working set needs transformed normals.

If the factorization fails, the trial can shift the diagonal by 1e-10
times the largest absolute Hessian entry. The solver checks every candidate
against the **original** problem. A rejected trial leaves the remaining
budget to the direct solver, including construction of its factor.
The QR and triangular factors use O(n²) space and the row scales use O(m).
This describes the trial workspace. Peak process memory was not measured.

### Seven rounds with a two-second limit

The [first run](results/pareto/maros-projection-focus.tsv) overlapped
the end of the Rust checks. The [repeat](results/pareto/maros-projection-repeat.tsv)
ran after the full sweep with those checks finished. The table gives
median milliseconds including setup. The first two columns are jkopt
on each run. All other columns use the repeat. Baseline is `47a6aab`.

| Model | First | Repeat | Baseline | Speedup over baseline | PIQP | Clarabel | OSQP | Gurobi |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dualc1 | 0.0808 | 0.0820 | 1.7570 | 21.4× | 0.6479 | 1.3992 | 10.0622 | 1.3927 |
| dualc2 | 0.0629 | 0.0597 | 0.5932 | 9.9× | 0.5175 | 1.1204 | 2.4934 | 1.4116 |
| dualc5 | 0.0497 | 0.0505 | 0.4507 | 8.9× | 0.6716 | 1.3492 | 1.2398 | 1.2636 |
| dualc8 | 0.0621 | 0.0620 | 1.2772 | 20.6× | 1.3375 | 2.6551 | 1.9673 | 1.5815 |
| ksip | 0.3408 | 0.3300 | 447.6259 | 1356.3× | 5.4056 | 15.2108 | failed | 15.7940 |

Both runs gave jkopt the fastest verified median on all five development
models. These timings do not establish performance on unseen inputs.
OSQP reached its iteration limit on `ksip`. Each check requires a successful
status, time within budget and primal residual, dual residual and gap at
most 1e-6 from the independent checker. Reference objective error is
reported separately. On `ksip` it fell from 2.81e-6 to 1.24e-9.
In the repeat, jkopt beat PIQP on time and all three residual measures on
one model, `ksip`. The other four had tradeoffs. Against baseline, the
median gap on `dualc8` rose from 3.79e-11 to 9.29e-9, within tolerance.
A global shift can also distort small curvatures on badly scaled inputs
and cost a failed trial before fallback.

### All 138 QPs, two rounds with a 0.5-second limit

The [full sweep](results/pareto/maros-projection-full.tsv) verified the
same 127 models on both jkopt builds in both rounds. On 122 of those,
the reported objectives and all three residual measures matched exactly.
The other five are the models above. A time win requires a lower median
where both solvers passed twice. Outside the five affected cases, treat
timing differences from baseline as noise. The 83/44 split does not
establish a gain on the 122 unchanged cases.

| Peer | Verified | Both verified | jkopt faster | Peer faster |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 127 | 127 | 83 | 44 |
| PIQP | 121 | 119 | 39 | 80 |
| Clarabel | 111 | 109 | 71 | 38 |
| OSQP | 51 | 51 | 39 | 12 |
| Gurobi | 30 | 30 | 27 | 3 |

Gurobi was faster on `qpcboei2`, `qrecipe` and `qshare2b`.
Its license excluded 102 models. The remaining six failed verification.
The runs used Python 3.14.6, PIQP 0.8.1, Clarabel 0.11.1, OSQP 1.1.3
and Gurobi 14.0.0 with one thread per solver. See the
[audit](cross-solver-audit.md) for timer boundaries.

### Reproduce the comparison

Use the [audit setup](cross-solver-audit.md) and a checkout of `c9a306e`
with the same benchmark cache. The comparison script pins the open-source
solvers in its dependency list. Build the baseline in a separate worktree.
Use the report commands from a checkout containing the archived runs.

```sh
saved=$(mktemp -d)
git worktree add --detach "$saved/base" 47a6aab
(cd "$saved/base" && PYTHONPATH=scripts python3 -B -c 'from pathlib import Path
import bench_binary
bench_binary.build(Path(".."), "maros", ["direct"])')
git worktree remove "$saved/base"
compare_maros_qp() {
  uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --baseline "$saved/maros" \
    --solvers jkopt piqp clarabel osqp gurobi "$@"
}
compare_maros_qp --rounds 7 --time-limit 2 --only ksip dualc1 dualc2 dualc5 dualc8 > "$saved/maros-projection-focus.tsv"
compare_maros_qp --rounds 2 --time-limit 0.5 > "$saved/maros-projection-full.tsv"
compare_maros_qp --rounds 7 --time-limit 2 --only ksip dualc1 dualc2 dualc5 dualc8 > "$saved/maros-projection-repeat.tsv"
python3 -B scripts/pareto_report.py --suite maros-projection-focus --suite maros-projection-full --suite maros-projection-repeat
python3 -B scripts/pareto_report.py --quality --suite maros-projection-focus --suite maros-projection-full --suite maros-projection-repeat
```

## Current LP comparison

### Packing and signed LPs at `d3a55ae`

The packing trial bounds prices with eight alternating steps. It skips
strictly dominated columns during subsequent price iterations, tests one
extrapolation on slow solves and checks every column again before assigning
quantities. If each row owns one tight column and a sink exists, the trial
eliminates sources by forward substitution. Cycles and their dependents
still use iteration. After edits the solver rechecks the previous prices
before attempting a new quantity solve. All paths require the original LP
checks before returning an optimum.

For signed LPs the solver periodically revisits zero coordinates and
switches to full sweeps after step 32. It sums eight-entry columns in
pairs and increases momentum after 72 dual sweeps. Up to 192 extra
sweeps are available while the full scans show a normalized violation
of at most 1e-3. Every sweep consumes the shared trial budget.

An intermediate version took 46–50 ms on the two 1,536-row cases
from seed 122021. That seed became part of the [development
replay](results/pareto/generated-screened-replay.tsv). The final build
took 2.71 and 2.69 ms there, compared with 2.82 and 2.81 ms at
`7cf364d`. Across 60 development cases, 55 improved. Both scalings at
512 rows for seed 121832 slowed by 6–8%, the scaled 512-row case for
121911 by 0.7%, and both 1,024-row cases for 121912 by about 21%.

The [fresh comparison](results/pareto/generated-screened-holdout.tsv)
uses seeds 122031–122033, both row scalings, four rounds, one CPU
thread, a two-second limit and 1e-8 tolerance. The fastest peer on each
case is the minimum median time across Gurobi 14, HiGHS 1.16.1 and
HiGHS IPM. Speedups are medians of the six individual peer/jkopt ratios.
Times are medians across the same six cases in milliseconds.

| Family | Previous jkopt | Current jkopt | Fastest peer | Speedup | Range | Target |
|---|---:|---:|---:|---:|---:|---:|
| Packing 512 | 0.646 | 0.437 | 32.23 | 68.9× | 60.4–80.1× | 100× |
| Narrow 1536 | 2.485 | 1.977 | 162.15 | 78.5× | 71.2–104.3× | 150× |

Both targets remain open. The previous jkopt build was faster on
both narrow cases for seed 122031 by about 4%.

The [chain and cycle suite](results/pareto/generated-screened-chains.tsv)
uses the same settings and seeds. Use `--chains-only` with
`scripts/compare_netlib.py --generated-seed SEED --tier 2` to generate
16-row chains with shuffled columns, with and without cycles in alternate
blocks. The current build beat the previous build and each external
solver on all 36 cases. At 512 rows, median speedup over the fastest
external solver was 10.1× on chains and 9.1× with cycles.

At the earlier budgets jkopt again won **294 of 294 shared cases**
against Gurobi. In [12 Netlib rounds](results/pareto/netlib-screened-all.tsv)
jkopt passed 64 of 64, Gurobi 62 of 64. Gurobi missed verification on
`grow15` and `grow22`. The 232 generated cases comprise
[158 controls](results/pareto/generated-screened-controls.tsv),
[40 signed](results/pareto/generated-screened-signed.tsv),
[16 larger signed](results/pareto/generated-screened-large.tsv)
and [18 cascades](results/pareto/generated-screened-cascade.tsv).
These results measure median solve time among verified runs. They
do not establish a memory advantage.

In the separate [91-LP comparison](results/pareto/netlib-screened.tsv)
both builds passed every check. The reported objective, objective error,
residuals, gap, status and iteration count matched throughout. The new
build was faster on 49 of 91 cases over two rounds. The median time
ratio was within 0.4% of parity.

### Earlier simplex measurements at `7cf364d`

Packing simplex updates and reusing workspace at `7cf364d` reduced
cumulative solve-time heap allocation by **60.9%** across the five
profiled LPs. Allocation events fell from 62,924 to 29,491. Peak live
heap fell on all five, with the largest reduction on `maros` at 54.3%.

In the [12-round Netlib run](results/pareto/netlib-packed-eta-all.tsv),
jkopt passed 64 of 64 eligible LPs and had the lower median time on
**62 of 62 shared passes** against Gurobi 14. Both solvers ran on
one CPU thread with a 250 ms budget, a 1e-8 tolerance and a local
license limit of 2,000 rows and columns. Gurobi missed the independent
checks on `grow15` and `grow22`. On shared passes, jkopt's median
worst residual was lower on 19, higher on 42 and equal on one.

In the [12-round paired run](results/pareto/netlib-packed-eta-focus.tsv),
the median solve time fell on all five profiled LPs. The
[individual comparisons](results/pareto/netlib-packed-eta-retest.tsv)
included both builds and Gurobi. Each table entry below is a median in ms.

| Model | Before, paired | After, paired | Time reduction | After, individual | Gurobi 14, individual |
|---|---:|---:|---:|---:|---:|
| modszk1 | 1.861 | 1.794 | 3.6% | 1.846 | 3.794 |
| maros | 13.332 | 12.364 | 7.3% | 12.302 | 13.605 |
| ganges | 3.542 | 3.370 | 4.9% | 3.354 | 4.156 |
| degen3 | 57.070 | 54.578 | 4.4% | 54.537 | 59.302 |
| etamacro | 3.390 | 3.085 | 9.0% | 3.130 | 4.465 |

Both builds passed the [91-model comparison](results/pareto/netlib-packed-eta.tsv)
at 10 seconds. The reported objective, objective error, primal and
dual residuals, gap, status and iteration count matched on every LP.
In two paired rounds, median time fell on 71 and rose on 20.
The median per-model time reduction was 4.1%.
Four slowdowns above 5% received a
[12-round retest](results/pareto/netlib-packed-eta-controls.tsv).
Only `fit1p` remained slower, by 0.9%. In
[eight more rounds](results/pareto/netlib-packed-eta-large.tsv),
`pilot`, `greenbeb` and `stocfor2` improved by 0.6%, 9.8% and 7.2%.

In a [48-round comparison](results/pareto/netlib-packed-eta-margin.tsv)
on `maros`, the new solver won every round against both peers.
Median times were 12.168 ms for jkopt, 13.163 ms for the previous
build and 13.473 ms for Gurobi.

Across [40 signed LPs](results/pareto/generated-packed-eta-signed.tsv),
[16 larger signed LPs](results/pareto/generated-packed-eta-large.tsv),
[158 controls](results/pareto/generated-packed-eta-controls.tsv)
and [18 cascade LPs](results/pareto/generated-packed-eta-cascade.tsv),
jkopt won all 232 comparisons against Gurobi. The median speedup was
24.9×, with seven above 100×. Of the 18 cascade LPs, eight improved
against the previous build and ten slowed down. The six
[development cases](results/pareto/generated-packed-eta-projection.tsv)
remain separate.

### Heap measurements

The [allocation traces summarized here](results/simplex-heap.tsv)
cover one fresh process per build and LP. Values are before → after,
comparing `1a8a4ea` with `7cf364d`. Each percentage gives the reduction
from the baseline.

| LP | Allocations | Drop | Total MiB | Drop | Peak live MiB | Drop |
|---|---:|---:|---:|---:|---:|---:|
| modszk1 | 5,843 → 4,513 | 22.8% | 2.016 → 1.388 | 31.1% | 0.780 → 0.768 | 1.5% |
| maros | 13,728 → 5,371 | 60.9% | 8.313 → 2.651 | 68.1% | 2.409 → 1.102 | 54.3% |
| degen3 | 28,985 → 11,011 | 62.0% | 22.342 → 8.141 | 63.6% | 7.409 → 3.743 | 49.5% |
| ganges | 8,620 → 5,808 | 32.6% | 3.011 → 1.816 | 39.7% | 1.068 → 0.935 | 12.5% |
| etamacro | 5,748 → 2,788 | 51.5% | 2.859 → 1.077 | 62.3% | 0.654 → 0.434 | 33.7% |

The factor stores pivot updates and transposed triangular factors as
contiguous row indices and coefficients. Each nonzero uses four bytes
for its row and eight for its value. Pivot offsets use the platform's
index width because the accumulated fill can exceed a single matrix's
index range. The transpose scatter visits entries in their original
order. Mutable elimination rows keep their small buffers across rebuilds.
Within a simplex phase, refactorization refreshes the primal point,
reduced costs and pricing state in place.

On macOS, run `python3 scripts/netlib_heap.py BEFORE AFTER` with two
unstripped direct-feature Netlib binaries. The [profiler](../scripts/netlib_heap.py)
uses full malloc stack histories with compaction disabled. Total bytes
sum allocations attributed to `Solver::solve`. Peak live bytes count
only those allocations still outstanding at the same time. Parsing,
preexisting buffers and allocator overhead are outside this metric.
Allocation counts can vary slightly with in-place reallocations.
All timings come from separate runs with tracing disabled.

### Reproduction

Use the [previous LP protocol](#short-pivot-rows-and-price-projection)
with the builds above and the same CPU settings and generated seeds.
Use the five models in the timing table for the paired and individual
comparisons. Recheck all regressions over 5% for 12 paired rounds.
Also repeat `--only pilot greenbeb stocfor2` for eight paired rounds.
Use the original baseline for the seed 42 comparison. Run
`python3 scripts/pareto_report.py --suite netlib-packed-eta-all --require-dominance`
to check coverage and median times.

## Short pivot rows and price projection

At `b6c5f4b`, jkopt had the lower median solve time on **62 of 62
shared passes** in the [12-round Netlib run](results/pareto/netlib-short-row-all.tsv).
The previous build won 61. The CPU comparison used one thread, a
250 ms budget, a 1e-8 tolerance and the local Gurobi 14 license limit
of 2,000 rows and columns. jkopt passed the independent checks on
all 64 eligible LPs. Gurobi missed them on `grow15` and `grow22`
in every round.

| Model | jkopt (ms) | Gurobi 14 (ms) |
|---|---:|---:|
| maros | 13.424 | 13.762 |
| degen3 | 58.418 | 60.754 |
| ganges | 3.502 | 4.069 |
| etamacro | 3.274 | 4.215 |
| modszk1 | 1.778 | 3.650 |

This is a timing result at a fixed accuracy threshold. Across the
62 shared passes, jkopt's median worst residual was lower on 19,
higher on 42 and equal on one. Its largest individual primal residual
was 1.13e-9 and the largest relative objective error was 1.25e-9,
rounded up.

`maros` beat Gurobi in 9 of 12 rounds. The
[individual retest](results/pareto/netlib-short-row-retest.tsv)
was closer at 13.567 vs 13.596 ms, with 8 of 12 rounds faster.
In the [48-round retest](results/pareto/netlib-short-row-margin.tsv),
jkopt won 42 rounds against Gurobi and 47 against the previous build.
Medians were 13.789 ms for jkopt, 14.023 ms for Gurobi and 14.753 ms
for the previous build. This lead is small enough to vary by run.

Both builds passed all [91 LPs at 10 seconds](results/pareto/netlib-short-row.tsv).
In two rounds 49 medians fell and 42 rose. Only `maros` changed
iteration count, from 1,365 to 1,339. In the
[five-model comparison](results/pareto/netlib-short-row-focus.tsv)
`maros` improved in all 12 rounds. Of five initial slowdowns over 5%,
only `stocfor1` remained slower on
[retest](results/pareto/netlib-short-row-controls.tsv), by 0.7%.
The three largest absolute slowdowns got an
[eight-round retest](results/pareto/netlib-short-row-large.tsv).
`greenbeb`, `pilot` and `stocfor2` remained slower by 0.41%, 0.07%
and 0.31% respectively.

### Generated LPs

jkopt beat Gurobi on all **232** generated cases. The median of
the per-case speedups was 24.7×. Seven reached 100×, peaking at
230× on `packing-512-scaled` with seed 121831. These comparisons
include [40 signed LPs](results/pareto/generated-short-row-signed.tsv),
[16 large signed LPs](results/pareto/generated-short-row-large.tsv),
[158 controls](results/pareto/generated-short-row-controls.tsv)
and [18 new cascade LPs](results/pareto/generated-short-row-cascade.tsv).
The new cases used three fresh seeds after the solver was frozen.
Speedups over Gurobi ranged from 5.42× to 26.04×. Against the previous
build, seven cases were faster and eleven slower.

The [six development cases](results/pareto/generated-short-row-projection.tsv)
are separate. The projection change cut median time on the unscaled
512-row case from 7.191 to 0.348 ms and on its scaled copy from
6.996 to 0.328 ms, relative to the intermediate build.

### What changed

After a chain of forced zero substitutions, dual simplex can reuse its
row selection weights during the auxiliary solve when a pivot row has
one to four indexed entries. This saves a forward solve. The weights
guide pivot choice and can remain approximate in the main solve.
An empty index list denotes dense storage and still gets a full update.
The cutoff was selected on `maros`, so its results measure tuning on
a known instance.

The new `--cascade-only` family links eight nonnegative activities
through inequalities to one fixed zero. Each activity also participates
in a signed balance. Every generated model has a known optimum, and
each scaled copy has the same costs and variable order.

On development seed 42, clipping a row price to zero left a violation
of about 3.6e-15 on the 512-row case. The projection repeated without
moving, then fell back to simplex. The update now takes a minimum step
based on the magnitude of the cost. The next sweep checks the same
inequalities. Both 512-row variants fell from 503 to 32 iterations.

### Reproduction

Use the [triangular start protocol](#triangular-start) with direct
builds at `6bbf167` and `b6c5f4b`. Add `etamacro` to the individual
and paired runs. Repeat `--only maros` for 48 rounds with both builds
and Gurobi. Recheck increases over 5% in the two-round regression
run with 12 paired rounds. Use eight rounds for the three largest
absolute increases with `--only pilot greenbeb stocfor2`. For the new family, use the same comparison
command with `--tier 2 --cascade-only --generated-seed SEED --rounds 8`
and `--solvers auto gurobi before` for seeds 121921 through 121923.
For seed 42 use 12 rounds and the intermediate build at `3606c92` as
`before`. List missing checks and timing losses with
`python3 scripts/pareto_report.py --suite netlib-short-row-all --require-dominance`.

## Finite upper bounds after propagation

At `6bbf167`, jkopt won **61 of 62** common passes in the
[12-round Netlib run](results/pareto/netlib-unboxed-all.tsv). With
a 250 ms budget and 1e-8 tolerance, jkopt passed all 64 eligible
models. Gurobi 14 missed the independent checks on `grow15` and
`grow22`. The local license limits comparisons to 2,000 rows and
columns. The only remaining loss was `maros` at 14.639 vs 13.920 ms.
The sum of positive gaps fell from 7.74 ms in the [starting run](results/pareto/netlib-active-all.tsv)
to 0.72 ms. The new win on `modszk1` was 1.754 vs 3.695 ms.

The [individual retests](results/pareto/netlib-unboxed-retest.tsv)
included the starting build at `c4a150a`. Times are medians in ms.
The [five-model comparison](results/pareto/netlib-unboxed-focus.tsv)
also showed four improvements and a small slowdown on `etamacro`.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| modszk1 | 5.021 | 1.901 | 3.889 | 12/12 |
| maros | 21.455 | 14.955 | 14.048 | 0/12 |
| kb2 | 0.231 | 0.221 | 0.519 | 12/12 |
| standmps | 0.877 | 0.853 | 2.055 | 12/12 |
| etamacro | 3.544 | 3.577 | 4.442 | 12/12 |

Both builds passed all [91 Netlib checks](results/pareto/netlib-unboxed.tsv)
under a 10 s budget. Only `modszk1` and `maros` changed iteration
counts. Medians fell on 53 cases and rose on 38 in two rounds.
We [repeated the eight increases above 5%](results/pareto/netlib-unboxed-controls.tsv)
for 12 rounds. Five reversed. None exceeded 5% on repeat. The largest
remaining increase in this group was 3.9% on `agg2`. Against the
intermediate build, `etamacro` fell from 668 to 589 iterations and
from 4.028 to 3.589 ms.

All 214 repeated generated cases passed and beat Gurobi in four-round
comparisons covering [40 signed instances](results/pareto/generated-unboxed-signed.tsv),
[16 larger cases](results/pareto/generated-unboxed-large.tsv)
and [158 controls](results/pareto/generated-unboxed-controls.tsv).

### Why the solver checks for finite upper bounds

The [earlier propagation trial](#forced-zero-propagation) changed
the starting basis on `etamacro`. The current trial requires every
finite upper bound to be fixed at its lower bound. This preserves
the earlier strategy when simplex can flip a variable between distinct
finite endpoints. It retains the cascade on `maros`, where every
variable with a finite upper bound is fixed.

### Reproduction

Use the [triangular start protocol](#triangular-start) with builds
`c4a150a` and `6bbf167`, adding `etamacro` to both the individual
runs and the five-model paired run. For the [intermediate comparison](results/pareto/netlib-unboxed-guard.tsv),
replace the first build with `a8abe74` and use
`--rounds 12 --only etamacro maros modszk1`. Recheck every increase
over 5% in the two-round comparison with 12 paired rounds. List
the outstanding comparisons with
`python3 scripts/pareto_report.py --suite netlib-unboxed-all --require-dominance`.

## Forced zero propagation

In the [12-round Netlib run](results/pareto/netlib-forcing-all.tsv)
at `a8abe74`, jkopt passed 64 of 64 eligible models and Gurobi 14
passed 62. The only loss on common passes was `maros`, 14.688 vs
13.889 ms. It took 1,365 iterations, down from 1,844. The reduced
model had 547 rows and 844 columns, down from 683 and 1,203.

The [12-round individual medians](results/pareto/netlib-forcing-retest.tsv)
in ms include the previous build at `6d53bd2`. A separate
[paired run](results/pareto/netlib-forcing-focus.tsv) improved on
two of the four cases.

| Model | Before | After | Gurobi 14 |
|---|---:|---:|---:|
| maros | 21.244 | 15.000 | 14.082 |
| modszk1 | 1.906 | 1.937 | 3.767 |
| kb2 | 0.220 | 0.222 | 0.515 |
| standmps | 0.898 | 0.921 | 2.157 |

Both builds passed [91 of 91 Netlib cases](results/pareto/netlib-forcing.tsv)
in two rounds. Medians fell on 64 and rose on 27. Of 14 increases
above 5%, only `etamacro` stayed above 5% in [12 more rounds](results/pareto/netlib-forcing-controls.tsv),
rising from 3.410 to 4.021 ms. Its iteration count rose from 589
to 668. All 214 generated cases passed and beat Gurobi on median time.

### How zero fixings propagate

For a row with upper bound zero, strictly positive coefficients and
nonnegative variables, every term must be zero. The same holds for
strictly negative coefficients with lower bound zero. Removing these
variables may expose further rows of either kind. The mixed simplex
trial tries up to eight passes on models with variables fixed at zero.
It can then substitute improving singleton columns in upper-bounded
rows, fold singleton bounds and scale the rows and columns by their
norms before solving. The auxiliary box uses the square roots of the
scale factors to balance the starting basis.

To recover a supporting price, process the forcing rows in reverse.
For each variable fixed by row `i`, let `r` be its reduced cost using
the already restored prices. The remaining requirement is
`r - a[i,j] y[i] >= 0`. For positive coefficients take the minimum
of zero and all ratios `r / a[i,j]`. For negative coefficients take
the maximum. Each recovered price then has the correct sign and
satisfies every column removed at that step. The solver checks the
recovered point in original units.

### Reproduction

Follow the [triangular basis comparison](#triangular-start) with
direct builds at `6d53bd2` and `a8abe74`. Run
`python3 scripts/pareto_report.py --suite netlib-forcing-all --require-dominance`
to identify unresolved comparisons.


## Triangular start

The [12-round Netlib comparison](results/pareto/netlib-triangular-all.tsv)
at `6d53bd2` gave jkopt **61 wins in 62 common passes** against
Gurobi 14. All 64 eligible models passed for jkopt. Gurobi missed
the independent primal check on `grow15` and `grow22`. The only
remaining timing loss was `maros` at 20.583 vs 13.704 ms.

[Individual runs](results/pareto/netlib-triangular-retest.tsv) with the
prior build at `c4a150a` used 12 rounds. The table gives medians in ms.

| Model | Before | After | Gurobi 14 |
|---|---:|---:|---:|
| modszk1 | 4.871 | 1.917 | 3.803 |
| maros | 20.860 | 20.981 | 13.870 |
| kb2 | 0.228 | 0.220 | 0.499 |
| standmps | 0.883 | 0.856 | 2.025 |

Both builds passed all [91 wider checks](results/pareto/netlib-triangular.tsv)
at 10 s. In two rounds 47 medians fell and 44 rose. Only `modszk1`
changed iteration count, from 556 to 548. All four models improved
in a separate [12-round paired comparison](results/pareto/netlib-triangular-focus.tsv).

### Starting basis for sparse equalities

The trial orders short zero-cost columns by length. Each selected
column must have a sufficiently large entry on a row absent from all
earlier columns. This makes the pivot submatrix triangular. The
remaining activity columns complete the basis. All basic costs stay
zero, so zero row prices remain dual feasible. The trial requires
nonnegative costs and finite lower bounds for every positive cost.
It charges one exchange per selected column but factors the entire
starting basis once. In a development run on `modszk1` the triangular start
selected 442 columns and left 106 iterations.

### Reproduction

Use the [previous protocol](#signed-sparse-projection) with direct
builds at `c4a150a` and `6d53bd2`. Use 12 rounds for the full Netlib
run, then each table entry separately with both builds and Gurobi.
Pass all four names together to `scripts/check_netlib_regressions.py`
with `--rounds 12 --only modszk1 maros standmps kb2`. Repeat the
generated suites for four rounds with auto and Gurobi. For the larger
signed set use the one-second budget. All 214 cases verified and
favored jkopt, including [40 signed instances](results/pareto/generated-triangular-signed.tsv),
[16 larger cases](results/pareto/generated-triangular-large.tsv)
and [158 controls](results/pareto/generated-triangular-controls.tsv).

## Signed sparse projection

On [40 signed LPs](results/pareto/generated-active-signed.tsv) with
256 and 512 rows, the median speedup at `c4a150a` over `5cf6443`
was **28.76×**. On the 20 cases
from the five new seeds the median speedup was 28.66×. Every case
passed the independent 1e-8 checks in all eight rounds. Across these
320 solves, the maximum reported dual residual was 4.95e-11 and the
maximum gap was 6.12e-11, both rounded up. Primal residuals and
objective errors were zero.

| Rows | Cases | Before (ms) | After (ms) | Gurobi 14 (ms) | Speedup over before | Speedup over Gurobi |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 20 | 8.371 | 0.293 | 9.341 | 28.56× | 30.88× |
| 512 | 20 | 17.347 | 0.587 | 29.511 | 28.95× | 51.60× |
| 1,024 | 8 | 32.090 | 1.325 | 90.636 | 24.89× | 68.86× |
| 1,536 | 8 | 49.289 | 2.038 | 174.189 | 24.14× | 84.90× |
| 4,096 | 2 | 136.920 | 5.815 | — | 23.56× | — |
| 8,192 | 2 | 276.104 | 14.718 | — | 18.78× | — |

Each timing column gives the median of case medians. Speedup columns
give the median of paired ratios. The budget was 250 ms for the first
two sizes. In the [250 ms run on larger LPs](results/pareto/generated-active-large.tsv)
Gurobi timed out once on scaled 1,536 with seed 121910. The table uses
the [one-second repeat](results/pareto/generated-active-repeat.tsv)
for both middle sizes. All 16 cases passed for all three solvers on
the repeat. Scaled 1,536 on seed 121912 reached 102.00× against Gurobi
in the first run and 99.96× on repeat. Seed 121910 reached 114.78×
when both passed. The local Gurobi license excludes larger sizes.

The [two-second run](results/pareto/generated-active-scale.tsv)
includes the 4,096-row pair. In the [five-second test](results/pareto/generated-active-stress.tsv)
the previous build solved both 8,192-row cases but timed out in all
eight trials at 16,384 rows. On a [single longer retry per case](results/pareto/generated-active-long.tsv)
the new build verified in 32.51 and 31.68 ms. The previous build
timed out at 60 s on both. These are coverage gains. No paired
completed-solve ratio is available. The larger pair has 36,864 rows
and columns combined, above the 32,768 limit for the old interior
trial. The previous build therefore took the simplex route.

The other [158 generated cases](results/pareto/generated-active-controls.tsv)
also passed and beat Gurobi. Six of those cases, the existing
512-row packing pairs, already use a separate solver path. Their
169–233× advantages over Gurobi do not measure this change.

In the [12-round Netlib run](results/pareto/netlib-active-all.tsv)
jkopt verified 64 of 64 models and Gurobi verified 62. The same 60
common passes favored jkopt. The two remaining losses were `maros`
(20.388 vs 13.656 ms) and `modszk1` (4.631 vs 3.621 ms).

Both builds passed all [91 Netlib cases](results/pareto/netlib-active.tsv)
under the 10 s budget with unchanged iteration counts. In two rounds
29 medians fell and 62 rose. We [repeated the 23 increases above 5%](results/pareto/netlib-active-retest.tsv)
for 12 rounds. Eight reversed and 15 stayed slower. Two remained above
5%, `kb2` (+6.76%, 15 µs) and `standmps` (+5.69%, 49 µs).

### How the trial works

For nonnegative variables and upper-bounded rows, suppose every row
is tight. Divide each row by the common magnitude of its entries.
The trial requires signed unit coefficients after scaling and integral
scaled right-hand sides. It rescales the signed objective to mean
absolute cost 16. With this scaled data, each coordinate update
minimizes

```text
c'x + ||b - Ax + y||² / 2
```

over one nonnegative variable with the others held fixed. The squared
norm of its column equals the number of entries. After a sweep, update
the multipliers by adding the residual `b - Ax`. Every fourth sweep,
try rounding to nonnegative integers. Continue to the price search
only if the rounded point satisfies every original row at equality.

Project the prices toward `y <= 0` and `A'y <= c`, with equality
on positive variables. Between full scans the solver revisits only
positive variables and nearly tight dual inequalities. Restore the
original units before the standard optimality check. Tight rows and
integral solutions are hypotheses. Either can fail. The trial charges
each sweep to the iteration limit and shares the solve deadline with
the fallback. It can cost time on problems where the hypotheses fail.

### Reproduction

Use direct builds of the Netlib benchmark at `5cf6443` and `c4a150a`
with `scripts/compare_netlib.py` from `4669e14`. Use the same CPU
configuration as the [previous run](#sorted-sparse-substitutions),
including `--tier 2 --time-limit .25 --tolerance 1e-8 --max-dimension 2000`.
Use `--solvers auto gurobi before` with both binary paths for the
eight-round comparisons.

* For `--narrow-only`, use seeds 121732, 121733, 121832, 121833,
  121893 and 121910 through 121914.
* For `--narrow-sizes 1024 1536 4096`, use seeds 121832 and 121910
  through 121912. The dimension limit excludes the 4096-row pair.
* For larger comparisons, use `--solvers auto before`, seed 121910
  and four rounds. Raise the dimension limit to 6000 and the time
  limit to 2 s for the same three sizes. Then remove the dimension
  limit and use `--narrow-sizes 8192 16384 --tier 1 --time-limit 5`.
* Compare auto and Gurobi for four rounds on the remaining generated
  controls using the same seeds as before, including 121893 for all
  families. Run 12 rounds on Netlib. Use the default two rounds of
  `scripts/check_netlib_regressions.py` for the wider comparison.
* Repeat the 1,024 and 1,536 sizes with the same four seeds,
  `--narrow-sizes 1024 1536 --time-limit 1` and eight rounds. Repeat
  the stress run with `--narrow-sizes 16384 --time-limit 60 --rounds 1`.
* For the 12-round regression retest, use `--only agg agg2 capri cycle
  degen3 fit1d ganges gfrd-pnc grow15 grow22 kb2 modszk1 pilotnov
  recipe sc50a scagr25 ship04s ship12l sierra stair standata standmps woodw`.

## Sorted sparse substitutions

The [12-round Netlib run](results/pareto/netlib-packedrows-all.tsv)
at `5cf6443` favored jkopt on **60 of 62** common passes by median
solve time. The [four-round run](results/pareto/netlib-packedrows-peer.tsv)
had the same two losses. At 1e-8 and 250 ms, jkopt passed all 64
models within the local Gurobi license limit of 2,000 rows and columns.
Gurobi 14 returned optimal on `grow15` and `grow22` but missed the
independent primal feasibility check. Neither counts as a timing win.

| Full run | jkopt (ms) | Gurobi 14 (ms) |
|---|---:|---:|
| maros | 20.545 | 13.619 |
| modszk1 | 4.741 | 3.475 |
| vtpbase | 0.423 | 0.486 |
| seba | 0.586 | 0.880 |

The sum of positive gaps fell from 8.63 to 8.19 ms. The new win
on `vtpbase` held in all 12 individual trials, as did the earlier
narrow win on `seba`. These [individual retests](results/pareto/netlib-packedrows-retest.tsv)
include the previous build at `8db091f`. Times are medians in ms.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| maros | 21.266 | 21.020 | 13.913 | 0/12 |
| pilot4 | 14.973 | 14.600 | 15.739 | 12/12 |
| perold | 28.106 | 27.855 | 41.021 | 12/12 |
| modszk1 | 5.089 | 4.792 | 3.679 | 0/12 |
| scrs8 | 3.252 | 3.184 | 3.458 | 11/12 |
| vtpbase | 0.631 | 0.517 | 0.601 | 12/12 |
| sc205 | 0.571 | 0.508 | 0.891 | 12/12 |
| scorpion | 0.755 | 0.688 | 0.849 | 12/12 |
| gfrd-pnc | 2.045 | 1.928 | 2.212 | 12/12 |
| ganges | 3.866 | 3.557 | 4.386 | 12/12 |
| degen3 | 58.832 | 58.929 | 62.043 | 12/12 |
| seba | 1.005 | 0.711 | 0.963 | 12/12 |
| boeing1 | 2.849 | 2.728 | 3.112 | 11/12 |
| bnl1 | 11.373 | 11.229 | 13.600 | 12/12 |
| bandm | 2.978 | 2.862 | 3.571 | 12/12 |
| finnis | 1.899 | 1.817 | 2.176 | 12/12 |
| e226 | 2.766 | 2.640 | 3.241 | 12/12 |
| scfxm3 | 11.377 | 10.980 | 13.911 | 12/12 |

Both builds passed [91 of 91 Netlib models](results/pareto/netlib-packedrows.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 61 and
rose on 30. We [retested](results/pareto/netlib-packedrows-controls.tsv)
the ten increases above 5% or 1 ms for 12 rounds. Five persisted,
from 0.3% on `degen3` to 2.0% on `ship08s`. The two largest absolute
increases were 12.69 ms on `greenbeb` and 6.14 ms on `greenbea`.
The [first batch](results/pareto/netlib-packedrows-focus.tsv) improved
on three of five models and the [second](results/pareto/netlib-packedrows-next.tsv)
on all five over eight rounds.

All 148 repeated generated cases and [30 new cases](results/pareto/generated-packedrows-unseen.tsv)
passed and beat Gurobi on median solve time. On the new seed, 11
medians improved over the prior build, 18 rose and one tied.
The largest increase was 0.076 ms on `narrow-512-scaled`.

### Sparse substitutions

CSR already stores each row in increasing column order. Scanning the
rows in order also produces sorted columns. The reduction now appends
both views to vectors, then uses binary search to locate coefficients
during substitution. Insertions and removals can shift a long suffix.
For fixed columns the solver therefore shifts the row bounds first
and removes all fixed entries in one pass over the rows.

On compact trials below 256 rows with fixed columns, the solver
visits rows with the shortest incident column first, breaking ties by
row width. This limits how many other rows a substitution can affect.
Across the 91 models only `vtpbase` changed iteration count, from
152 to 125.

### Reproduction

Use direct builds at `8db091f` and `5cf6443` and the [previous
protocol](#unit-sums-and-sparse-factors). The repeated generated
families use seed 121831 for the default set, 121832 and 121833 for
narrow LPs, 121834 and 121881 through 121891 for mixed LPs, and
121892 for small mixed LPs. The older repeat uses 121731, 121732,
121733, 121734 and 121781 through 121791 in the same order, omitting
small mixed LPs. For the new set use `--generated-seed 121893 --rounds 8
--solvers auto gurobi before` with each of the four families.
Run `python3 scripts/pareto_report.py --suite netlib-packedrows-all --require-dominance`
to list unresolved full-suite comparisons.

## Unit sums and sparse factors

In the [12-round comparison](results/pareto/netlib-seeded-all.tsv),
`8db091f` verified all 64 eligible Netlib models at 1e-8 within
250 ms. Gurobi 14 verified 62 under the same checks. The local license
limits the comparison to 2,000 rows and columns. Median solve time
favored jkopt on 59 of 62 common passes, up from 58. Positive gaps
totaled 8.63 ms, down from 11.35 ms. The three losses were `maros`,
`modszk1` and `vtpbase`.

The [four-round comparison](results/pareto/netlib-seeded-peer.tsv)
also lost `seba`. Its lead in the longer full run reversed again
in the [individual retests](results/pareto/netlib-seeded-retest.tsv)
shown below in ms. The new win on `scrs8` held in all 12 individual
rounds. It took 866 iterations including the initial exchanges, down
from 1,380.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| maros | 22.339 | 21.438 | 14.049 | 0/12 |
| pilot4 | 14.929 | 14.969 | 15.681 | 12/12 |
| perold | 28.338 | 28.470 | 40.977 | 12/12 |
| modszk1 | 5.687 | 5.177 | 3.782 | 0/12 |
| scrs8 | 4.875 | 3.315 | 3.532 | 12/12 |
| vtpbase | 0.751 | 0.632 | 0.598 | 2/12 |
| sc205 | 0.601 | 0.590 | 0.938 | 11/12 |
| scorpion | 0.749 | 0.753 | 0.898 | 11/12 |
| gfrd-pnc | 2.536 | 2.219 | 2.382 | 10/12 |
| ganges | 4.202 | 4.047 | 4.689 | 11/12 |
| degen3 | 61.680 | 59.454 | 62.374 | 12/12 |
| seba | 0.987 | 1.008 | 0.985 | 4/12 |
| boeing1 | 2.961 | 2.892 | 3.073 | 10/12 |
| bnl1 | 11.972 | 11.571 | 13.733 | 12/12 |
| bandm | 3.140 | 3.019 | 3.764 | 12/12 |
| finnis | 1.912 | 1.889 | 2.200 | 12/12 |
| e226 | 2.902 | 2.803 | 3.422 | 12/12 |
| scfxm3 | 12.080 | 11.648 | 13.953 | 12/12 |

Both builds verified [91 of 91 models](results/pareto/netlib-seeded.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 67 and
rose on 24. Both increases above 5% reversed in [12 more rounds](results/pareto/netlib-seeded-controls.tsv).
All five [first-batch models](results/pareto/netlib-seeded-focus.tsv)
and four [second-batch models](results/pareto/netlib-seeded-next.tsv)
improved over eight rounds.

All 148 generated LPs verified and beat Gurobi on median solve time.
These reuse earlier seeds. Both groups of four mixed LPs were slower
than the prior build on [121834](results/pareto/generated-seeded-mixed.tsv)
and [121881](results/pareto/generated-seeded-held.tsv).

### Changes to the starting basis and factorization

If nonnegative variables sum to one, each is at most one. Setting
every improving variable to one can violate the equality by a large
amount. On long, disjoint unit sums, the new simplex trial puts a
minimum-cost member into the basis and the others at zero. In
minimization units the group price is the minimum cost, so all other
members have nonnegative reduced costs. The selected columns form a
diagonal submatrix on those rows. This permits direct exchanges with
the activity columns. Each exchange consumes one iteration. Other
rows can still be infeasible, and original-model checks still apply.

The trial uses groups of at least eight members and skips this start
if more than 32 groups qualify. Each variable must name its group as
the witness for its implied bound. This ensures disjointness even
when the model contains other overlapping sums. The trial doubles
the relative weight of equality violations during row scaling and
uses the unit reference for approximate dual pricing.

Sparse, wide equality trials now visit longer rows first and use
unit-reference pricing. Small inequality-heavy trials that remove fixed
columns can keep a bound on a substituted variable as a short row.
The factorization also recycles storage from the previous basis during
each rebuild. Unused buffers are released at the end of the rebuild.

### Reproduction

Use the [previous comparison](#interior-margin-and-recession-box)
with direct builds at `417847e` and `8db091f` and the same generated
models. For the two eight-round batches, use
`--only maros modszk1 scrs8 vtpbase ganges` and
`--only bnl1 seba degen3 scfxm3 sc205`. Retest each table entry
separately for 12 rounds. To list unresolved full-suite comparisons,
run `python3 scripts/pareto_report.py --suite netlib-seeded-all --require-dominance`.

The control command uses `--rounds 12 --only adlittle stocfor1`.

## Interior margin and recession box

In the [12-round full comparison](results/pareto/netlib-margin-all.tsv),
`417847e` verified all 64 eligible Netlib models at 1e-8 within
250 ms. Gurobi 14 verified 62 under the same checks. The local license
limits the comparison to 2,000 rows and columns. Median solve time
favored jkopt on 58 of 62 common passes. The four losses were `maros`,
`modszk1`, `scrs8` and `vtpbase`. Their positive gaps totaled 11.35 ms.

The [four-round comparison](results/pareto/netlib-margin-peer.tsv)
went from 56 to 57 wins, adding `pilot4`. Its total positive gap
fell from 23.58 to 11.52 ms. The loss on `seba` reversed in both
longer runs. The following medians in ms come from [separate 12-round
runs](results/pareto/netlib-margin-retest.tsv) with the previous build.
`pilot4` took 27 interior steps instead of 39 and `perold` took 23
instead of 33. On `maros` the iteration count fell from 2,143 to 1,844.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| maros | 30.477 | 22.257 | 13.997 | 0/12 |
| pilot4 | 19.786 | 14.944 | 15.574 | 12/12 |
| perold | 38.186 | 28.015 | 40.890 | 12/12 |
| modszk1 | 5.532 | 5.560 | 3.721 | 0/12 |
| scrs8 | 4.736 | 4.781 | 3.588 | 0/12 |
| vtpbase | 0.744 | 0.733 | 0.585 | 0/12 |
| sc205 | 0.583 | 0.601 | 0.865 | 12/12 |
| scorpion | 0.755 | 0.752 | 0.848 | 11/12 |
| gfrd-pnc | 2.073 | 2.083 | 2.285 | 12/12 |
| ganges | 4.002 | 4.035 | 4.345 | 12/12 |
| degen3 | 61.628 | 61.501 | 62.151 | 11/12 |
| seba | 1.004 | 1.006 | 1.017 | 7/12 |
| boeing1 | 2.883 | 2.920 | 3.228 | 12/12 |
| bnl1 | 11.778 | 11.790 | 13.706 | 12/12 |
| bandm | 3.098 | 3.133 | 3.796 | 12/12 |
| finnis | 1.910 | 1.916 | 2.327 | 12/12 |
| e226 | 2.904 | 2.884 | 3.441 | 12/12 |
| scfxm3 | 11.936 | 12.009 | 13.881 | 12/12 |

Both builds verified [91 of 91 models](results/pareto/netlib-margin.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 52 and rose
on 39. All six models with changed iteration counts got faster. Eight
increases exceeded 5%. None exceeded 3% on [12 more rounds](results/pareto/netlib-margin-controls.tsv),
although seven of those eight medians remained higher.
All five [first-batch models](results/pareto/netlib-margin-focus.tsv)
and three [second-batch models](results/pareto/netlib-margin-next.tsv)
improved over eight rounds.

All 148 generated LPs verified and beat Gurobi on median solve time.
These use the previous seeds. Five of eight [small mixed LPs](results/pareto/generated-margin-small.tsv)
had higher medians than the previous build.

### Initialization changes

After fixed-column elimination on mixed LPs with sparse costs, the
interior trial initializes inequality slacks and prices to at least 0.2
in scaled units. The earlier floor was 0.01. In development, floors
from 0.15 through 0.25 gave the same step counts on `pilot4` and
`perold`. The usual Ruiz scaling, stopping checks and shared budgets
remain in place.

Simplex can look for a dual-feasible starting basis by minimizing the
objective over recession directions inside a temporary box. Every
improving ray intersects any box with positive finite radii near zero.
Changing those radii preserves the existence of an improving direction,
though the basis and search time can change. For at least 512 rows,
1.75 columns per row and six entries per row on average, the new radii
are `1/√d` for structural columns and `√d` for row activities, where
`d` is the corresponding scale factor. The original bounds are restored
before optimizing the given problem. Early cost perturbation also helped
on some seeds but slowed others and was excluded.

### Reproduction

Use the [previous comparison](#monotone-inequalities) with direct
builds at `c607cde` and `417847e`, repeating the same generated families
and seeds. Use `--only maros pilot4 perold scrs8 vtpbase` and
`--only bnl1 seba degen3 ganges sc205` for the two eight-round batches.
Repeat the full Gurobi comparison with `--rounds 12` and run each
table entry separately for 12 rounds with both builds and Gurobi.
Run `python3 scripts/pareto_report.py --suite netlib-margin-all --require-dominance`
to list unresolved comparisons.

The control command uses `--rounds 12 --only agg agg2 gfrd-pnc maros-r7 scrs8 sctap1 seba ship08s`.

## Monotone inequalities

On the [four-round comparison](results/pareto/netlib-monotone-peer.tsv),
`c607cde` verified 64 of 64 eligible Netlib models at 1e-8 within
250 ms. Gurobi 14 verified 62 under the same checks. The local license
limits the comparison to 2,000 rows and columns. Median solve time
favored jkopt on 56 of 62 common passes. The sum of positive median
gaps fell from 24.86 to 23.58 ms between runs.

The [12-round retests](results/pareto/netlib-monotone-retest.tsv)
confirmed the new win on `sc205`. The four-round loss on `seba` by
0.012 ms reversed in the retest. Five models lost every round, with
`maros` accounting for two thirds of the total four-round gap.
Times below are medians in ms.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| sc105 | 0.307 | 0.204 | 0.521 | 12/12 |
| sc205 | 1.134 | 0.583 | 0.890 | 12/12 |
| modszk1 | 5.937 | 5.666 | 3.779 | 0/12 |
| vtpbase | 0.752 | 0.752 | 0.603 | 0/12 |
| pilot4 | 20.230 | 20.023 | 15.699 | 0/12 |
| maros | 29.504 | 29.719 | 13.650 | 0/12 |
| scrs8 | 4.727 | 4.755 | 3.502 | 0/12 |
| scorpion | 0.735 | 0.760 | 0.852 | 12/12 |
| gfrd-pnc | 2.050 | 2.047 | 2.203 | 12/12 |
| ganges | 3.986 | 3.957 | 4.193 | 12/12 |
| degen3 | 58.992 | 58.797 | 58.972 | 9/12 |
| seba | 0.969 | 0.977 | 1.015 | 10/12 |
| boeing1 | 2.851 | 2.863 | 3.096 | 11/12 |
| bnl1 | 11.421 | 11.441 | 13.241 | 12/12 |
| bandm | 3.070 | 3.090 | 3.582 | 12/12 |
| finnis | 1.903 | 1.886 | 2.190 | 12/12 |
| e226 | 2.855 | 2.861 | 3.261 | 12/12 |
| scfxm3 | 11.606 | 11.516 | 13.383 | 12/12 |

Both builds verified [91 of 91 models](results/pareto/netlib-monotone.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 61 and rose
on 30. Only `sc105`, `sc205` and `modszk1` changed iteration counts.
All three improved in the [eight-round batch](results/pareto/netlib-monotone-focus.tsv).
Only one of five [additional controls](results/pareto/netlib-monotone-next.tsv)
improved over eight rounds.

All 148 generated LPs verified and beat Gurobi on median solve time.
These were repeat trials using the same seeds. Seven of the eight
[small mixed cases](results/pareto/generated-monotone-small.tsv)
had higher medians than the previous build.

The five increases above 5% in the broad run were all under 4% or
reversed on [12 rounds](results/pareto/netlib-monotone-controls.tsv).

### When an upper row can be tight

Consider a minimization problem with `a x + t ≤ b`, where `a > 0` and
`t` depends only on other variables. Suppose `x` has no upper bound,
its objective coefficient is nonpositive, and increasing it relaxes
every other row containing it. Any feasible point can then set
`x = (b − t)/a` without increasing cost. This gives an equal optimal
value even when some optimal points have slack. The lower bound on
`x` still applies after substitution. Restore its row price by reversing
the substitution and check the recovered answer on the original LP.

The implementation checks these conditions on the current rows and
costs after each substitution. It tries this rule on mixed simplex
trials with at most 256 rows, at least as many rows as columns, and at
most three entries per column on average. These trials and equally
sparse equality-only simplex trials allow up to 12 estimated new entries
net of removals per pivot before counting any retained bound row.
Broader use slowed `scorpion` and `gfrd-pnc` in development.

### Reproduction

Use the [previous run](#simplex-pricing-and-sparse-bounds) with direct
builds at `3ef37cf` and `c607cde`, the same generated families and
seeds, and eight-round batches `--only sc105 sc205 modszk1 scorpion gfrd-pnc`
and `--only stocfor1 scagr7 shell vtpbase scrs8`. Retest each table entry
separately for 12 rounds. Run
`python3 scripts/pareto_report.py --suite netlib-monotone-peer --require-dominance`
to list unresolved comparisons.

The control command uses `--rounds 12 --only agg3 etamacro israel scsd1 standata`.

## Simplex pricing and sparse bounds

On the [four-round comparison](results/pareto/netlib-weights-peer.tsv),
`3ef37cf` verified 64 of 64 eligible Netlib models at 1e-8 within
250 ms. Gurobi 14 verified 62 under the same checks. The local license
limits the comparison to 2,000 rows and columns. Median solve time
favored jkopt on 56 of 62 common passes, up from 50. The sum of positive
median gaps fell from 29.66 to 24.86 ms across the two runs.

All six new wins held in every [retest round](results/pareto/netlib-weights-retest.tsv).
All six remaining losses also held in every round. The table shows
medians in ms. Both `degen3` and `ganges` remain close.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| bandm | 5.705 | 3.116 | 3.810 | 12/12 |
| bnl1 | 14.374 | 11.759 | 13.515 | 12/12 |
| boeing1 | 4.208 | 2.851 | 3.098 | 12/12 |
| e226 | 3.439 | 2.876 | 3.335 | 12/12 |
| finnis | 2.482 | 1.905 | 2.368 | 12/12 |
| modszk1 | 7.883 | 6.080 | 3.913 | 0/12 |
| vtpbase | 1.038 | 0.735 | 0.601 | 0/12 |
| scfxm2 | 7.791 | 6.825 | 8.648 | 12/12 |
| scfxm3 | 13.722 | 11.713 | 13.646 | 12/12 |
| grow7 | 4.637 | 3.891 | 4.779 | 12/12 |
| sc205 | 1.303 | 1.133 | 0.898 | 0/12 |
| pilot4 | 19.546 | 19.857 | 15.412 | 0/12 |
| scrs8 | 4.768 | 4.720 | 3.439 | 0/12 |
| ganges | 4.068 | 4.175 | 4.311 | 8/12 |
| degen3 | 60.529 | 60.432 | 61.098 | 8/12 |
| maros | 29.606 | 29.628 | 13.611 | 0/12 |
| seba | 0.967 | 0.965 | 0.999 | 11/12 |
| scorpion | 0.740 | 0.749 | 0.846 | 11/12 |
| gfrd-pnc | 2.084 | 2.060 | 2.219 | 12/12 |
| perold | 37.559 | 38.069 | 40.643 | 12/12 |

Both builds verified [91 of 91 models](results/pareto/netlib-weights.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 46 and rose
on 45. Eleven rose by over 5%. None of those increases exceeded 3% on
12 rounds, including `maros` above, `bore3d` among the
[six development controls](results/pareto/netlib-weights-slowdowns.tsv)
and [nine additional controls](results/pareto/netlib-weights-controls.tsv).
All ten models in the [first](results/pareto/netlib-weights-focus.tsv)
and [second](results/pareto/netlib-weights-next.tsv) batches improved
over eight rounds.

All 148 generated LPs verified and beat Gurobi on median solve time.
These reuse the previous seeds. Both groups of four narrow cases
were slower than the previous build. See the [first](results/pareto/generated-weights-narrow.tsv)
and [second](results/pareto/generated-weights-fresh.tsv) groups.

### What changed

Primal simplex skips the forward solve used to update dual steepest-edge
weights. A primal pivot starts with no row violation to price. Resetting
the weights to one leaves a valid starting point if an edit or numerical
drift requires dual simplex again. Sparse Devex updates visit the columns
in the pivot row when the update factors are finite.

Some reduced LPs use approximate dual weights. For pivot row `r` and
direction `d`, the new inverse row at `i != r` is the old row minus
`(d_i/d_r)` times row `r`. Exact steepest edge needs their inner product.
The trial uses `max(w_i, d_i² t)` instead, where `t` is either
`w_r/d_r²` or `1/d_r²`. It sets the pivot weight to `max(1,t)`.
These weights choose a row. They do not bound the solution error.
Using them indiscriminately slowed `degen3` in development.

Presolve can now retain variable bounds during substitution in
equality-only models with many singleton rows. On inequality-heavy
models, fixed columns and singleton rows can justify rebuilding the
matrix even when few equalities disappear. Recovered answers still
require an original-model check. All attempts share the solve budget.

### Reproduction

Use the [previous comparison](#small-and-sparse-lps) procedure and seeds
with direct builds at `9c6e722` and `3ef37cf`. For the two eight-round
batches, use `--only bandm bnl1 boeing1 e226 finnis` and
`--only modszk1 vtpbase scfxm2 scfxm3 grow7`. Retest each model in
the table separately for 12 rounds. For the six additional controls,
run `scripts/check_netlib_regressions.py BEFORE AFTER --rounds 12 --only agg2 bore3d scagr7 ship12s tuff wood1p`.
Run `python3 scripts/pareto_report.py --suite netlib-weights-peer --require-dominance`
to list unresolved comparisons.

The nine extra controls use the same command with `--only 25fv47 boeing2 brandy czprob fit1p nesm pilotnov ship12l woodw`.

## Small and sparse LPs

On the [four-round comparison](results/pareto/netlib-thin-peer.tsv),
`9c6e722` verified all 64 eligible Netlib models at 1e-8 within 250 ms.
Gurobi 14 verified 62 under the same checks. The local license limits
this comparison to 2,000 rows and columns. Median solve time favored
jkopt on 50 of the 62 common passes, up from 41. The sum of positive
median time gaps fell from 37.85 to 29.66 ms across separate runs.
The largest remaining gaps were `maros` (15.55 ms), `modszk1` (3.90 ms)
and `pilot4` (3.74 ms).

All 11 models with changed iteration counts improved on the prior
build in the [12-round retests](results/pareto/netlib-thin-retest.tsv).
Eight of them turned losses into wins in the four-round comparison
and beat Gurobi in every retest round. The unchanged models include
several close calls. On `degen3` the median favored jkopt despite winning
only five rounds. On `scfxm3` the four-round loss became a lead of just
0.002 ms. Treat these as unresolved. Times below are medians in ms.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| shell | 4.402 | 2.546 | 3.283 | 12/12 |
| modszk1 | 9.961 | 7.558 | 3.724 | 0/12 |
| lotfi | 2.339 | 0.612 | 0.950 | 12/12 |
| brandy | 2.832 | 1.893 | 2.776 | 12/12 |
| bore3d | 1.307 | 0.535 | 0.807 | 12/12 |
| scagr7 | 0.775 | 0.435 | 0.632 | 12/12 |
| scorpion | 1.362 | 0.756 | 0.862 | 12/12 |
| sc105 | 0.533 | 0.328 | 0.512 | 12/12 |
| sc205 | 1.929 | 1.297 | 0.869 | 0/12 |
| stocfor1 | 0.518 | 0.339 | 0.595 | 12/12 |
| share1b | 1.010 | 0.926 | 1.364 | 12/12 |
| ganges | 4.395 | 4.524 | 4.648 | 9/12 |
| degen3 | 60.937 | 60.991 | 61.209 | 5/12 |
| scfxm3 | 13.683 | 13.542 | 13.544 | 7/12 |
| grow7 | 4.717 | 4.614 | 4.725 | 10/12 |
| maros | 29.645 | 29.593 | 13.448 | 0/12 |
| seba | 0.978 | 0.977 | 0.981 | 7/12 |

Both builds verified [91 of 91 models](results/pareto/netlib-thin.tsv)
in two alternating rounds with a 10 s limit. Medians fell on 71 and
rose on 20. Both [first](results/pareto/netlib-thin-focus.tsv) and
[second](results/pareto/netlib-thin-next.tsv) five-model batches improved
on all cases over eight rounds. Two slowdowns exceeded 5% in the broad
run. On [12 more rounds](results/pareto/netlib-thin-slowdowns.tsv),
`25fv47` improved from 60.836 to 60.515 ms and `standgub` rose from
0.273 to 0.283 ms. Neither changed iteration count.

All 148 generated LPs verified and beat Gurobi on median solve time.
These comprise [70 repeats](results/pareto/generated-thin-repeat.tsv),
70 using new seeds across the same families, and
[eight smaller mixed LPs](results/pareto/generated-thin-small.tsv).
On the small signed pairs the median fell from 0.840–1.927 ms to
0.097–0.151 ms. Two small unit pairs were slower than the previous
build by 0.002 and 0.028 ms.

### Routing and reproduction

With the direct feature enabled, try simplex after equality substitution
on mixed LPs with at least 96 rows and at least seven columns per eight
rows. The new small or slightly tall cases need at least one third
equality rows, at most nine nonzeros per column on average, and at least
eight iterations of budget per row. The wider models still have aspect
ratio limits. In a separate trial for 512–1,024 rows and two to four
columns per row, require at least 90% equalities and more than one but
at most three nonzeros per column on average. The lower density limit
keeps independent columns on the existing equality path. Without it,
a test of postsolve and bound edits failed its iteration check.

Use the [wider presolve procedure](#wider-lp-presolve) with direct builds
at `27e3f54` and `9c6e722`. For the two eight-round batches, use
`--only shell modszk1 lotfi brandy bore3d` and
`--only scagr7 scorpion sc105 sc205 stocfor1`. Run each model in the
table separately for 12 rounds. Repeat the generated inputs below with
four rounds of auto and Gurobi, then add 100 to each original seed and
use the original round counts and solvers. For the new small models use
`--generated-seed 121892 --small-mixed-only --rounds 8 --before-binary BEFORE --solvers auto gurobi before`.
Run `python3 scripts/pareto_report.py --suite netlib-thin-peer --require-dominance`
to list unresolved comparisons.

## Wider LP presolve

On the [four-round Gurobi comparison](results/pareto/netlib-wide-peer.tsv),
`27e3f54` won 41 of 62 common passes, up from 34. At 250 ms and tolerance
1e-8, jkopt verified 64 cases and Gurobi 14 verified 62. The local
license limits the comparison to 2,000 rows and columns. The sum of
positive median time gaps fell from 69.32 to 37.85 ms across separate
runs. The largest remaining gaps were `maros` (15.69 ms), `modszk1`
(6.14 ms) and `pilot4` (4.33 ms).

The [12-round retests](results/pareto/netlib-wide-retest.tsv) confirmed
seven of the eight new wins. Both `scfxm3` and the earlier win `degen3`
switched to losses by under 1%. The previous win `grow7` trailed Gurobi
in both comparisons. The table reports median milliseconds.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| perold | 48.390 | 36.705 | 38.980 | 12/12 |
| stair | 10.462 | 6.775 | 7.223 | 12/12 |
| pilot4 | 22.274 | 18.788 | 14.742 | 0/12 |
| etamacro | 6.649 | 3.545 | 4.131 | 12/12 |
| gfrd-pnc | 5.873 | 2.014 | 2.128 | 12/12 |
| scagr25 | 4.658 | 1.649 | 2.401 | 12/12 |
| seba | 1.298 | 0.951 | 0.932 | 4/12 |
| degen2 | 7.752 | 6.015 | 7.091 | 12/12 |
| maros | 28.660 | 28.990 | 13.186 | 0/12 |
| ganges | 4.175 | 3.907 | 3.996 | 11/12 |
| degen3 | 58.119 | 57.980 | 57.670 | 4/12 |
| scfxm3 | 14.481 | 13.187 | 13.072 | 0/12 |
| bnl1 | 16.390 | 13.886 | 13.054 | 0/12 |
| grow7 | 4.505 | 4.569 | 4.533 | 4/12 |

Both builds verified [91 of 91 Netlib models](results/pareto/netlib-wide.tsv)
in two alternating rounds at 10 seconds. Sixty medians fell and 31 rose.
No median rose by more than 5%. All five [first-batch models](results/pareto/netlib-wide-focus.tsv)
and four of five [second-batch models](results/pareto/netlib-wide-next.tsv)
improved in eight alternating rounds.

All 70 generated LPs verified and beat Gurobi on median solve time.
The archive includes [14 original cases](results/pareto/generated-wide-peer.tsv),
eight narrow cases on [121732](results/pareto/generated-wide-narrow.tsv) and
[121733](results/pareto/generated-wide-fresh.tsv), and 48 mixed cases on
[121734](results/pareto/generated-wide-mixed.tsv), [121781](results/pareto/generated-wide-held.tsv)
and [ten additional seeds](results/pareto/generated-wide-seeds.tsv).
These are repeat runs of existing inputs.

### What changed

The automatic direct-feature LP path tries equality substitution on
more models, starting at 256 rows. For mixed models it requires at
least one third equalities and eight available iterations per row.
With at least 1.75 variables per row it also limits the trial to 1,024
rows and 2.5 variables per row. The wider path preserves existing
interior trials and sparse objective starts unless the fixed-column
rule applies.

When at most one cost in 32 is nonzero, at least one variable in 64
is fixed and columns average at least four entries, remove the fixed
columns before substituting equalities and using an interior solve.
For a fixed value `x_j = v`, shift each row endpoint by `−A_ij v` and
the objective constant by `c_j v`. Restore the value before reversing
the substitutions. This helps `perold`, where solving the reduced
problem by simplex more than doubled solve time during development.

For reduced simplex trials, convert singleton rows into variable bounds
when there are at least eight and they account for at least one row
in 16. A negative coefficient reverses the endpoints. After solving,
the last row to tighten the active side receives the reduced cost
divided by its coefficient. Transfer the price once per variable,
then undo earlier pivots. On sparse mixed systems with no fixed variables,
a substitution may keep a bound as a row with up to 15 terms.
Only an original-model check can accept the recovered point. Failed
attempts still share the time and iteration limits with fallback.

Temporary bounds on improving rays in `maros` reduced the pivot count
in some development runs but increased elapsed time. Two extra
centrality corrections reduced Newton steps on `perold`, with little
timing benefit after removing fixed columns. Both experiments were
left out.

### Reproduction

Build direct-feature `netlib` binaries at `baa12c8` and `27e3f54` with
`scripts/bench_binary.py`. Run `scripts/check_netlib_regressions.py BEFORE AFTER`
with its defaults, then with `--rounds 8 --only perold stair pilot4 etamacro gfrd-pnc`
and `--rounds 8 --only degen2 scagr25 seba capri maros`.
Run `scripts/compare_netlib.py` with Gurobi 14.0.0, `--tier 2 --max-dimension 2000`,
`--time-limit .25 --tolerance 1e-8 --auto-binary AFTER` and these options.

* Run `--solvers auto gurobi --rounds 4` alone, with `--generated-seed 121731`
  and with `--mixed-only --generated-seed SEED` for 121782 through 121791.
  Record each seed in the combined manifest column.
* Add `--before-binary BEFORE --solvers auto gurobi before` to the common
  options for three-way comparisons. Use `--rounds 12 --only NAME` for
  each of the 14 models in the retest archive. Use `--rounds 8 --generated-seed SEED`
  with `--narrow-only` for 121732 and 121733 and `--mixed-only` for 121734 and 121781.

## Scaling and nonzero support

At `f4960e8`, jkopt beat Gurobi 14 on **34 of 62** jointly verified
Netlib models in [four rounds](results/pareto/netlib-balance-peer.tsv).
The license limits this comparison to 2,000 rows and 2,000 columns.
At 250 ms and tolerance 1e-8, jkopt verified 64 of 64 models and Gurobi
verified 62. The new build retained all 30 [previous wins](results/pareto/netlib-presolve-peer.tsv)
and added `degen3`, `grow7`, `scfxm2` and `scsd6`. The sum of positive
median gaps fell from 98.06 to 69.32 ms across those separate runs.
The largest remaining gaps were `maros` (15.41 ms), `perold` (9.49 ms)
and `pilot4` (7.60 ms).

In [12 alternating rounds](results/pareto/netlib-balance-retest.tsv)
jkopt beat its previous build on all five models in every round.
The table reports median milliseconds. The lead on `degen3` is under
1% and the loss on `ganges` is under 2%.

| Model | Before | After | Gurobi 14 | Rounds faster than Gurobi |
|---|---:|---:|---:|---:|
| degen3 | 72.010 | 58.285 | 58.762 | 10/12 |
| ganges | 4.542 | 4.175 | 4.113 | 1/12 |
| maros | 34.892 | 28.963 | 13.437 | 0/12 |
| pilot4 | 25.761 | 22.420 | 14.874 | 0/12 |
| bnl1 | 19.480 | 16.451 | 13.186 | 0/12 |

Both builds verified [91 of 91 Netlib LPs](results/pareto/netlib-balance.tsv)
in two alternating rounds with a 10 s budget. Of the 91 medians, 70
fell and 21 rose. No increase exceeded 5%. All five [focus models](results/pareto/netlib-balance-focus.tsv)
and the five [previously slower cases](results/pareto/netlib-balance-slow.tsv)
had lower medians over eight alternating rounds. The latter differences
were all under 2%.

All 70 generated cases beat Gurobi on median solve time. These comprise
[14 original models](results/pareto/generated-balance-peer.tsv),
eight narrow cases on [121732](results/pareto/generated-balance-narrow.tsv)
and [121733](results/pareto/generated-balance-fresh.tsv), and 48 mixed
cases on [121734](results/pareto/generated-balance-mixed.tsv),
[121781](results/pareto/generated-balance-held.tsv) and
[ten more seeds](results/pareto/generated-balance-seeds.tsv).
Seven narrow cases rose by less than 1% relative to the old binary.
The mixed cases include rescalings and share a planted optimum structure.
They do not establish performance on arbitrary mixed LPs.

The earlier build slowed several wide models. The final build restores
the original ratio test. It scans eight entries at once only when
collecting the nonzero positions of an inverse row or pivot direction.
The scan preserves index order and retains nonfinite values for checking.
Wide scaling now requires fewer than ten nonzeros per column on average.
This restores the original scaling on `forplan` and `wood1p`.

For reproduction, follow the box corner commands below with `f4960e8`
as AFTER and the same `d9440c6` baseline. Skip the separate four-model
large case run. The mixed seeds below are repeat checks of the same
inputs used on `98e38ec`. They were held out only for that earlier build.

## Box corners, scaling and dual pricing

The [12-round retests](results/pareto/netlib-corner-retest.tsv) compare
`d9440c6` with `98e38ec` in milliseconds. All five medians improved.
The difference on `degen3` is smaller than 0.4%, so the lead may reverse.

| Model | Before | After | Gurobi 14 |
|---|---:|---:|---:|
| degen3 | 71.400 | 57.764 | 57.980 |
| maros | 34.531 | 28.879 | 13.236 |
| ganges | 4.571 | 4.403 | 4.038 |
| pilot4 | 25.654 | 23.119 | 14.860 |
| bnl1 | 19.484 | 16.651 | 12.998 |

In [four rounds at 250 ms](results/pareto/netlib-corner-peer.tsv),
jkopt verified 64 of 64 cases and Gurobi verified 62. The new build
retained all 30 earlier wins and added `degen3`, `scfxm2` and `scsd6`.
The sum of positive median gaps fell from 98.06 to 72.27 ms across
the 62 common passes in separate runs. Gurobi won 29 of those cases.

Both jkopt builds verified [91 of 91 cases](results/pareto/netlib-corner.tsv)
in two alternating rounds at 10 seconds. There were 55 lower medians and
36 higher ones. All five [focused cases](results/pareto/netlib-corner-focus.tsv)
improved over eight rounds. In [four rounds on larger cases](results/pareto/netlib-corner-large.tsv)
iteration counts were unchanged, but `woodw` rose from 78.275 to
85.807 ms. An [eight-round follow-up](results/pareto/netlib-corner-slow.tsv)
confirmed slowdowns on `woodw`, `fit2d`, `wood1p`, `czprob` and `forplan`.

All 14 [original generated LPs](results/pareto/generated-corner-peer.tsv)
and the eight narrow LPs across [121732](results/pareto/generated-corner-narrow.tsv)
and [121733](results/pareto/generated-corner-fresh.tsv) remained faster
than Gurobi. On the [mixed development seed](results/pareto/generated-corner-mixed.tsv)
and [fresh seed](results/pareto/generated-corner-held.tsv), all eight
cases beat both peers. A further [40 mixed cases](results/pareto/generated-corner-seeds.tsv)
all verified and beat Gurobi. The table shows medians of the ten
per-seed medians in milliseconds. These families share a construction
with tight inequalities, so this result only tests transfer within that
distribution.

| Family | jkopt | Gurobi 14 |
|---|---:|---:|
| Unit pairs | 0.260 | 6.052 |
| Unit pairs scaled | 0.217 | 6.699 |
| Signed pairs | 0.393 | 5.134 |
| Signed pairs scaled | 0.346 | 6.213 |

### How the solver chooses a candidate

In mixed presolve, prefer an equality pivot that makes the eliminated
variable's bounds redundant, then minimize column degree. For example,
in `x − y = 1` with both variables nonnegative, eliminating `x` leaves
`y ≥ 0` unchanged. Eliminating `y` requires keeping `x ≥ 1`.

After substitution, try a corner on nonnegative minimization models
with finite row upper bounds. If all upper bounds are zero, try the
origin. Otherwise require a unit box. Starting at the midpoint, project
onto each upper row with relaxation 1.5, clip to the box and extrapolate
by 0.9 of the previous sweep's displacement. Every four sweeps, round
to a corner and test all row upper bounds for equality. Stop after 48
sweeps. This search can miss an optimum even when a suitable corner
exists.

For a candidate with every upper row tight, seek prices `y ≤ 0`.
At lower bounds require `A_jᵀ y ≤ c_j`, and at upper bounds require
`A_jᵀ y ≥ c_j`. Together these conditions imply that any feasible
displacement has nonnegative cost. Project onto violated halfspaces
with relaxation 1.6 and a diagonal metric using squared row maxima,
then clip prices at zero. A sweep with no corrections must succeed
within 64 sweeps. Both stages together can spend at most a quarter of
the remaining trial iterations. Simplex inherits elapsed time and
iterations. Recovery and the original LP checks still decide acceptance.

For automatic simplex, systems with 128 to 1,024 rows, at least 1.75
columns per row, at least six entries per row on average and at least
four iterations per row can use Euclidean row and column scaling.
For large coefficient spreads, use row maxima and column absolute sums.
The new scaling requires nonzero magnitudes in [2⁻⁴⁰, 2⁴⁰]. All scale
factors are powers of two. Removing the size guard raised `greenbea`
from 4,731 to 14,911 iterations in development. The guard restored
the old iteration counts on `greenbea`, `greenbeb`, `woodw` and `80bau3b`.

On the existing narrow row-scaling path, signed unit matrices with
an explicit unit upper bound use Euclidean norms on inequalities and
absolute sums on equalities. During dual simplex, the dense ratio
test scans eight prices together, visiting qualifying indices in
increasing order. Cheaper approximate edge weights and combining the
two forward solves both caused slowdowns in development and were dropped.

### Reproduction

Build direct-feature `netlib` binaries at `d9440c6` and `98e38ec` using
`scripts/bench_binary.py`. Run `scripts/check_netlib_regressions.py BEFORE AFTER`
with its defaults and with `--rounds 8 --only degen3 ganges maros pilot4 cycle`.
Use `scripts/compare_netlib.py` with Gurobi 14.0.0 and the common options
`--tier 2 --max-dimension 2000 --time-limit .25 --tolerance 1e-8 --auto-binary AFTER`.

* Run `--solvers auto gurobi --rounds 4` alone, with `--generated-seed 121731`,
  and with `--mixed-only --generated-seed SEED` for 121782 through 121791.
  The combined archive records the seed in the manifest column.
* For three-way comparisons add `--before-binary BEFORE --solvers auto gurobi before`.
  Run `--rounds 12 --only NAME` separately for `degen3`, `maros`, `ganges`,
  `pilot4` and `bnl1`. Run `--rounds 8 --generated-seed SEED` with
  `--narrow-only` for 121732 and 121733 and `--mixed-only` for 121734 and 121781.

* For the larger cases use the regression runner with `--rounds 4 --only greenbea greenbeb woodw 80bau3b`.
  For the slowdown retest use `--rounds 8 --only fit2d wood1p czprob woodw forplan`.

## Mixed constraints and implied bounds

In [12 rounds per model](results/pareto/netlib-presolve-retest.tsv),
the new solver cut median solve time by 58% on `ganges`, 18% on
`degen3` and 7% on `maros`. Gurobi remained faster on all three.
The table reports median milliseconds. Both jkopt builds and Gurobi
passed every check in these retests.

| Model | Before | After | Gurobi 14 |
|---|---:|---:|---:|
| ganges | 10.710 | 4.548 | 4.066 |
| degen3 | 87.217 | 71.638 | 57.556 |
| maros | 37.354 | 34.567 | 13.224 |
| fffff800 | 11.058 | 2.779 | 4.028 |
| scfxm3 | 23.584 | 16.115 | 13.209 |
| scfxm1 | 3.441 | 3.427 | 3.488 |
| tuff | 2.380 | 2.329 | 2.423 |
| sctap2 | 5.110 | 3.333 | 3.786 |

In [eight alternating rounds](results/pareto/netlib-presolve-focus.tsv),
all five focused cases improved. The iteration count fell from 1,504 to
978 on `ganges`, 2,043 to 1,526 on `bnl2` and 1,567 to 899 on `cycle`.
It rose from 2,586 to 4,856 on `degen3` and 2,060 to 2,105 on `maros`.
Fewer iterations alone cannot explain the timing gains.

Both builds verified [91 of 91 Netlib models](results/pareto/netlib-presolve.tsv)
at 10 seconds in two alternating rounds. All ten models with changed
iteration counts got faster. Overall 51 medians fell and 40 rose.
In [four rounds at 250 ms](results/pareto/netlib-presolve-peer.tsv),
jkopt verified 64 models and Gurobi verified 62. On the common 62,
jkopt won 30 and lost 32. The sum of positive time gaps fell from
151.68 ms in the [previous run](results/pareto/netlib-starts-peer.tsv)
to 98.06 ms. All 26 previous wins held. Of the four new wins, only
`fffff800` and `sctap2` changed iteration counts. The previous binary
also beat Gurobi on `scfxm1` and `tuff` in the retests.

The [original generated suite](results/pareto/generated-presolve-peer.tsv)
retained 14 wins and the narrow models retained all eight across
[seed 121732](results/pareto/generated-presolve-narrow.tsv) and
[seed 121733](results/pareto/generated-presolve-fresh.tsv).
Six narrow medians rose relative to the old binary by less than 0.2 ms each.

The [new mixed suite](results/pareto/generated-presolve-mixed.tsv)
uses 320 two-variable equalities and 192 linking inequalities.
Each model has a known optimum from complementary primal and dual
solutions. Powers of two rescale the rows in the second copy.
All three solvers passed all eight rounds. Only the scaled unit pair
beat Gurobi (5.826 vs 6.022 ms), and it was slightly slower than the
previous build (5.814 ms). Both signed cases improved from about
18 to 15.5 ms but still trailed Gurobi at 5.168 and 6.295 ms.

### How the reductions work

The direct-feature auto solver tries mixed presolve on systems with at
least 512 rows, at least one third equalities, between 1 (inclusive)
and 1.75 (exclusive) variables per row and at least eight available
iterations per row. The existing caps of 32,768 rows plus variables
and 200,000 nonzeros still apply.

* On `degen3`, nonnegativity and a row with unit coefficients and
  upper bound one imply an upper bound of one on each member. The
  solver makes these bounds explicit when they cover every improving
  variable and all original variable domains are nonnegative rays.
  At a member's upper bound the other members are zero, so its negative
  reduced cost can move to the supporting row without making another
  member's reduced cost negative. This restores the original dual prices.
* On `ganges` and `maros`, the solver substitutes equality pivots into
  both sides of neighboring constraints. When eliminating a singleton
  column or using a two-term equality, a binding variable bound can
  survive as a row. For `ax + t = b` and `L ≤ x ≤ U`, keep
  `b − max(aL,aU) ≤ t ≤ b − min(aL,aU)`. Reversing the pivots restores
  the primal variables and adds the equality prices to the retained
  row prices. Requiring all eliminated bounds to be redundant slowed
  `maros` and `cycle` in development.

These are trial solves. The original model must pass the optimality
checks after recovery. Any fallback to the original simplex solver
shares the time and iteration budgets. Only the original solver can
report infeasibility or unboundedness.

### Reproduction

Build direct-feature `netlib` binaries at `b891079` and `5750384` using
`scripts/bench_binary.py`. Run `scripts/check_netlib_regressions.py BEFORE AFTER`
with its defaults and with `--rounds 8 --only degen3 ganges maros cycle bnl2`.
Use `scripts/compare_netlib.py` from `b8e7f09` with Gurobi 14.0.0,
`--tier 2 --max-dimension 2000 --time-limit .25 --tolerance 1e-8 --auto-binary AFTER`
and these options.

* Run `--solvers auto gurobi --rounds 4` alone and with `--generated-seed 121731`.
* Add `--before-binary BEFORE --solvers auto gurobi before` to the common
  options for three-way comparisons. Use `--rounds 12 --only NAME` for
  each model in the table. Use `--rounds 8 --generated-seed SEED` with
  `--narrow-only` for 121732 and 121733 and `--mixed-only` for 121734.

## Cold starts and local columns

The new auto solver at `88b1364` beat both the previous build and
Gurobi 14.0.0 on all four signed narrow LPs on each of two seeds.
Each cell is a median in milliseconds across eight rounds. The
[development seed](results/pareto/generated-starts-narrow.tsv) was
used for selection. The [fresh seed](results/pareto/generated-starts-fresh.tsv)
was first run with the policy fixed.

| Model | Before | After | Gurobi | Fresh before | Fresh after | Fresh Gurobi |
|---|---:|---:|---:|---:|---:|---:|
| narrow-256 | 8.615 | 8.164 | 8.579 | 10.043 | 7.574 | 8.089 |
| narrow-256-scaled | 8.376 | 8.188 | 9.673 | 9.925 | 7.255 | 10.285 |
| narrow-512 | 33.733 | 16.094 | 32.385 | 44.901 | 16.006 | 25.035 |
| narrow-512-scaled | 33.403 | 16.799 | 27.876 | 44.274 | 16.095 | 32.076 |

All three solvers passed every check. The new build matched each
reference objective. Its maximum measured primal, dual or gap residual
was 1.88e-16, versus 7.10e-25 for the prior build. This is a timing
comparison with a fixed acceptance threshold of 1e-8. Residual magnitude
within tolerance is a separate consideration.

In [eight alternating rounds](results/pareto/netlib-starts-focus.tsv),
`ganges` fell from 31.418 to 11.071 ms and 1,617 to 1,504 iterations.
The other four medians rose by 0.002 to 0.635 ms. Their iteration
counts stayed fixed, including both `grow` controls.

Both builds verified [91 of 91 Netlib models](results/pareto/netlib-starts.tsv)
with a 10 s budget and two alternating rounds. The new build had 71
lower medians and 20 higher ones. Only `ganges` changed its iteration
count. In [four rounds against Gurobi](results/pareto/netlib-starts-peer.tsv)
at 250 ms, jkopt verified 64 of 64 models and Gurobi verified 62.
On the 62 common passes jkopt was faster on 26, down from 28.
The sum of positive median time differences fell from 170.68 to
151.68 ms across separate runs. The [original generated LPs](results/pareto/generated-starts-peer.tsv)
retained 14 of 14 wins.

The two changed wins were `tuff` and `scsd6`. In a
[16-round comparison](results/pareto/netlib-starts-retest.tsv)
with all three solvers, `tuff` switched back while `scsd6` remained
slightly slower than Gurobi. These small differences have varied
across runs. Both still need attention. The three Netlib targets
remain slower than Gurobi.

| Model | Before ms | After ms | Gurobi ms |
|---|---:|---:|---:|
| tuff | 2.485 | 2.474 | 2.593 |
| scsd6 | 3.987 | 4.020 | 3.999 |
| degen3 | 93.118 | 92.656 | 62.186 |
| ganges | 32.072 | 11.359 | 4.333 |
| maros | 39.259 | 39.496 | 13.916 |

### What changed

For automatic simplex, start with the row activities basic. If the
current box endpoints violate a row and admit an improving move, check
whether the objective has a finite minimum over the variable bounds.
When it does, set each nonbasic variable with positive minimization
cost to its lower bound and each with negative cost to its upper bound.
The basic costs are zero, so the structural reduced costs are the
original scaled costs. This makes the starting basis dual feasible.
It leaves primal feasibility and the original-unit checks to the solver.

The extra check applies when there are at least 256 rows, more variables
than rows and at least four iterations available per row. An unconditional
switch increased `grow22` from 1,105 to 11,236 iterations during
development. The new rule preserves an already feasible starting point.
The previous rule for models requiring more flips than rows still runs
first.

For direct-feature automatic LP solves, consider a short interior trial
on one-sided systems with at least 256 rows and between 1 and roughly 1.5
columns per row. At least seven eighths of columns must have all their
entries within a quarter of the row count from first to last. The
existing bounds on size and density still apply. The test scans the
sparse matrix once and stores two indices per column. It estimates
locality in the input order. It cannot guarantee low factor fill, and
permutations can change the choice. Trial iterations and elapsed time
count against the same budget as any simplex fallback.

We used `degen3`, `maros`, `ganges` and `narrow-512-scaled` for
development. Forcing interior solves on all four increased runtime on
`degen3` and `maros`. Skipping the initial feasibility phase and
extending update chains also produced timeouts or numerical failures
in development. These experimental settings are absent from the solver.

### Reproduction

Save direct-feature `netlib` benchmark executables for the two revisions
using `scripts/bench_binary.py`. Use the baseline at `ba4893f`. Run
`scripts/check_netlib_regressions.py BEFORE AFTER` with its defaults,
then with `--rounds 8 --only degen3 ganges maros grow15 grow22`.
For the Gurobi comparisons run `scripts/compare_netlib.py` in the
Gurobi 14.0.0 environment with the following common options.

```sh
--auto-binary AFTER --tier 2 --max-dimension 2000 --time-limit .25 --tolerance 1e-8
```

Add `--rounds 4 --solvers auto gurobi` for Netlib and repeat with
`--generated-seed 121731`. For the two narrow suites add
`--rounds 8 --before-binary BEFORE --solvers auto gurobi before --narrow-only`
and `--generated-seed 121732` or `--generated-seed 121733`. Each
even round reverses solver order. The new seed tests different data
from the same generator. For the 16-round comparison use
`--rounds 16 --only MODEL --before-binary BEFORE --solvers auto gurobi before`
for each model in the table.

## Checking individual models

Run `python3 scripts/pareto_report.py --require-dominance` for the
archived comparisons. Use repeated `--suite NAME` arguments to select
specific archives. Exit status 1 means at least one unresolved pair.
Without a filter, the report includes old builds, internal baselines and
retests, so summing the rows double counts models. It cannot detect a
model absent from both sides of an archive or establish current results
on an unmeasured build.

Each model must pass every local trial. A verified local solve against
a peer that missed verification counts as a coverage win. When both
pass, jkopt must improve at least one measured cost and increase none.
The costs are median solve time and, where recorded on MILPs, median
wall time and peak resident memory. Ties, tradeoffs, missing pairs and
mutual failures remain open. The gate measures observed costs without
a noise allowance. It makes no claim of statistical significance.

## Simplex row scaling

[PDHCG's CPU scaling implementation](https://github.com/pdhcg/PDHCG/blob/0055bed82bef9c08dbb2c4cf5d625e67f3bf2aba/src/device/cpu/scaling.c)
motivated testing row and column sums alongside maximum and logarithmic
scaling. We varied the powers of the sums independently from 0 to 1 in
steps of 0.25 on `degen3`, `maros` and `ganges`. This was a simplex
experiment. No PDHCG iteration or convergence result transfers to it.

On a signed unit matrix, dividing by the maximum absolute entry does
nothing. Instead, for each nonempty row with absolute sum s in the
unclipped range, use the nearest power of two to s in log space.
The resulting absolute row sum lies between 1/√2 and √2. Thus for
any variable step with infinity norm at most one, the scaled activity
changes by at most √2 in exact arithmetic. This bounds row sensitivity
but gives no bound on basis conditioning or pivot count.

The heuristic applies only to automatic LP simplex with at least 256
rows, between 1 and 1.75 columns per row (upper endpoint excluded),
at least eight entries per row on average, at least one inequality and
at least four iterations available per row. Variables keep their
original units. A row sum above 2^40 or a normalized coefficient below
the square root of machine epsilon restores the original scaling for
the entire model. Explicit simplex and the ordinary MILP basis
constructor keep their previous scaling.

An [eight-round pilot](results/pareto/netlib-rows-pilot.tsv) exposed a
slowdown on `fffff800` from 11.81 to 13.00 ms even though the number of
pivots fell. Its largest coefficient is 108984.56 and the largest
absolute row sum is 108985.56. We now require the matrix infinity norm
to be at least twice the largest absolute coefficient. This rule
selects models where accumulating entries changes the maximum by at
least a factor of two. We developed it on known Netlib models.

### Results at 2852c44

The [full Netlib comparison](results/pareto/netlib-rows.tsv) retained
91/91 verified LPs in both rounds with a ten-second limit and 1e-8
tolerance. Only six iteration counts changed. The new build had 43
faster and 48 slower medians. Timing variation was substantial. For
example, the baseline took 11.72 and 39.39 ms on `fffff800`. The table
uses the eight-round comparison for the two jkopt columns and the
separate four-round comparison for Gurobi. Times are medians in ms.

| Model | Before | After | Gurobi |
|---|---:|---:|---:|
| degen3 | 145.859 | 88.820 | 59.175 |
| maros | 41.304 | 38.521 | 13.473 |
| ganges | 31.557 | 31.408 | 3.932 |
| boeing1 | 6.762 | 4.356 | 2.990 |
| stair | 11.072 | 10.804 | 7.326 |
| degen2 | 10.747 | 8.106 | 7.169 |
| fffff800 | 11.487 | 11.436 | 3.985 |
| cycle | 58.736 | 53.898 | outside license cap |

The guard restored the original pivot count on `fffff800`. The
`ganges` matrix has fewer than eight entries per row on average.
Neither model changed scaling, so their small timing differences give
no evidence of an improvement.

In [four paired Gurobi rounds](results/pareto/netlib-rows-peer.tsv)
jkopt verified 64/64 and Gurobi 62/64. All 27 earlier median wins
remained and `scsd6` joined them. Its [16-round retest](results/pareto/netlib-rows-retest.tsv)
gave 3.927 ms for jkopt versus 4.047 ms for Gurobi. This model had
unchanged iterations and previously changed sides. Summing only positive
jkopt minus Gurobi median differences over common verified models gives
170.68 ms, down from 227.21 ms in the previous archive. Independent runs
include changes in both solvers' timings.

The [existing generated suite](results/pareto/generated-rows-peer.tsv)
retained 14/14 verified wins. Both solvers verified the four new models.
Only `narrow-256-scaled` favored jkopt in four rounds and again in a
[16-round repeat](results/pareto/generated-narrow-retest.tsv). The
three remaining losses were 0.074, 1.870 and 5.516 ms for `narrow-256`,
`narrow-512` and `narrow-512-scaled` respectively.

### Repeating the comparisons

Use the frozen binary procedure below with the baseline at `b7fe7fa`.
For [the focused retest](results/pareto/netlib-rows-focus.tsv), add
`--rounds 8 --only degen3 maros ganges boeing1 stair degen2 fffff800 cycle`.
Both model and build order reverse in even rounds. To compare with
Gurobi use `scripts/compare_netlib.py` with `--tier 2 --rounds 4`,
`--time-limit .25 --tolerance 1e-8 --max-dimension 2000 --solvers auto gurobi`,
also repeating with `--generated-seed 121731`.

For the four new signed LPs, use `--tier 1 --narrow-only --generated-seed 121732`
with the same budget and rounds. Each variable contributes to eight rows
in a local neighborhood. The generator constructs feasible primal and
dual points with matching objectives. Positive row scaling leaves the
known optimum unchanged. The solver rule was fixed before measuring
these models. [Baseline](results/pareto/generated-narrow-before.tsv)
and [candidate](results/pareto/generated-narrow.tsv) each ran separately
against Gurobi. These runs do not alternate the two jkopt revisions.

## Narrow LPs and sparse transpose solves at 667f08f

Both builds passed all [91 Netlib cases](results/pareto/netlib-advance.tsv)
in both rounds with a 10 s budget and tolerance 1e-8. Worst primal,
dual, gap and objective errors remained 4.24e-9, 1.56e-9, 1.26e-9 and
1.20e-9 respectively. The sum of per-model medians fell from 6.363 s
to 6.294 s. Only 43 medians improved and 48 rose. The largest increase
was 64.5 ms on `dfl001`, whose 32 iterations and scores were unchanged.
Two rounds do not establish the cause of these timing differences.

Only three iteration counts changed from a8ebbde. We used these
models to develop the selector.

| Model | Before ms | After ms | Before iterations | After iterations |
|---|---:|---:|---:|---:|
| fffff800 | 89.37 | 11.42 | 1021 | 925 |
| maros | 70.98 | 40.44 | 46 | 2479 |
| cycle | 89.98 | 57.33 | 24 | 1620 |

In four fresh rounds with the same license cap, tolerance and 250 ms budget
as below, [Netlib](results/pareto/netlib-advance-peer.tsv) coverage was
64/64 versus 62/64 for Gurobi. The count of faster jkopt medians stayed
at 27 of 62 common passes. Summing only positive differences in median
seconds on those shared passes gives 227 ms behind, down from 341 ms
in the earlier archive. These are separate runs, so both solvers'
timings can move. [Generated LPs](results/pareto/generated-advance-peer.tsv)
remained 14/14 verified and faster with seed 121731.

The new four-round run gained `tuff` and lost `scsd6` on time.
In [16 additional rounds](results/pareto/netlib-advance-retest.tsv)
using `--only` for each model, Gurobi led on both. Median milliseconds
for jkopt and Gurobi respectively were 2.465 and 2.456 on `tuff`,
4.017 and 3.967 on `scsd6`. Neither is a secure win.

The [one-second compact MILP rerun](results/pareto/compact-advance.tsv)
compared the two jkopt release binaries with `--baseline` on the same
72 inputs. Both accepted the same 23 models. Eight solves were faster
and 15 slower. Their combined solve time rose from 395.84 to 398.09 ms.
Including wall time and peak RSS, five improved on the Pareto comparison,
seven regressed and eleven were tied or incomparable. This single trial
cannot establish stable differences.

With the selector held fixed, [six rounds](results/pareto/netlib-transpose.tsv)
compared 33a85b2 with 667f08f. All 91 models had identical iteration
counts, objectives and independent residuals across all twelve solves.
The sum of medians fell from 6.355 to 6.338 seconds. There were 46
faster and 45 slower medians. We extended the original two rounds after
a timing spike (`pilot87` took 1.816 s once versus about 0.8 s otherwise)
and retained every observation. The timing evidence for the sparse
optimization alone is inconclusive.

### Why skipping work is safe

For a simplex unit solve, start with the one nonzero entry of the unit
vector. Each transposed basis update reads its pivot and the entries in
its replacement column. It writes only the pivot. Store a bit for each
such reader on each row. Visit pending updates from newest to oldest,
adding earlier readers of each nonzero output. Inductively every
unvisited update with a nonzero input is pending. A skipped update has
only zero inputs and a finite nonzero pivot, so its output is zero.
Cancellation can leave extra work scheduled. It cannot remove a needed
update. The same argument skips triangular scatters before the first
possible nonzero source. The remaining operations retain their original
order. This argument concerns numerical values, including either sign
of zero, for the stored factors after the usual roundoff filtering.

With at most 100 updates, a row's readers fit in one 128-bit mask.
For a reached set of updates R, the update stage takes work proportional
to the sum over R of one plus each update's stored entry count. Index
maintenance scans each new column once and the triangular factors once
per rebuild. The extra storage on this machine is up to 24 bytes per
basis row for bases of at least 128 rows. Dense reachability can cost
more than scanning. No worst-case speedup follows.

### What needs empirical validation

Commit 33a85b2 changes automatic method selection. Within the existing
interior candidates with at least 512 rows and at most half singleton
columns, it prefers simplex below 1.75 columns per row when at least
four iterations per row are available. This is a heuristic. On the
development models, two faster solves used more iterations. With a
128-iteration limit, the release CLI still solved `maros` in 46 and
`cycle` in 24. Other iteration or time budgets can change coverage.

To repeat the full Netlib comparison, build the `netlib` bench with
`direct` at each revision using `scripts/bench_binary.py` and save
the two executables separately. Run
`uv run scripts/check_netlib_regressions.py BEFORE AFTER > trials.tsv`.
The command reverses build order for round two. It exits unsuccessfully
if any model passing both baseline rounds fails either candidate round,
including a reference objective miss. Inspect timings separately with
`python3 scripts/pareto_report.py --losses` for the archived runs.

## Gurobi comparison after 96f9585

The comparison uses Gurobi 14.0.0 on one Apple M1 Pro CPU thread.
We selected changes using known losses, so this measures performance
on the existing suites. The compact baseline was measured separately
during development. Its timing overlapped builds. Use the paired
Gurobi results for comparisons between solvers.

| Suite | Rounds | jkopt checked | Gurobi checked | jkopt faster on shared passes |
|---|---:|---:|---:|---:|
| [Compact MILP](results/pareto/compact-gurobi.tsv) | 1 | 23/72 | 21/72 | 17/19 |
| [Timing networks](results/pareto/timing-gurobi.tsv) | 1 | 17/17 | 17/17 | 17/17 |
| [Allocation](results/pareto/allocations-gurobi.tsv) | 1 | 17/17 | 17/17 | 17/17 |
| [Netlib](results/pareto/netlib-gurobi.tsv) | 4 | 64/64 | 62/64 | 27/62 |
| [Generated LP](results/pareto/generated-gurobi.tsv) | 4 | 14/14 | 14/14 | 14/14 |
| [Assignment](results/pareto/assignment-gurobi.tsv) | 2 | 1,280/1,280 | 1,280/1,280 | 1,280/1,280 |

The LP comparison uses 250 ms and 1e-8 tolerance. The first two rounds
overlapped some unrelated CPU activity. We retained both and repeated
them with the frozen benchmark executable. Gurobi missed the primal
residual check on `grow15` and `grow22`. Its largest time advantages
were on `fffff800` (4 versus 91 ms) and `degen3` (61 versus 142 ms).
The assignment driver has no time limit. Its timer excludes model setup.

The new build kept all 18 baseline passes and added five on the
[72 compact MILPs](results/pareto/compact-gurobi.tsv). Gurobi alone
of the pair solved `neos17` and `qnet1`. It also ran faster on `dell`
and `f2gap801600`. The table shows median solve time across the
[three paired runs](results/pareto/compact-retest.tsv) with a one-second
budget. Both solvers passed all three runs on every model shown.

| New jkopt pass | jkopt | Gurobi |
|---|---:|---:|
| bppc8-02 | 0.754 ms | 37.424 ms |
| mik-250-20-75-4 | 0.331 ms | 318.184 ms |
| mik-250-20-75-5 | 0.311 ms | 102.671 ms |
| neos859080 | 0.195 ms | 35.058 ms |
| nsa | 0.217 ms | 674.931 ms |

The MILP harness checks reported statuses against the reference and
audits returned incumbents. For infeasible models such as `neos859080`,
status agreement is weaker evidence than independent proof replay.
Across the 19 shared compact passes, jkopt dominated on solve time,
process wall time and peak resident memory together on 17. On the other
two, Gurobi won on solve time and jkopt won on process time and memory.
The latter two metrics include Python startup for Gurobi.

### Simplex pricing and assignments

For price vectors of length 128 through 2,047, simplex can now collect
sparse column indices in a reusable bitset. It switches back to scanning
when the estimated work exceeds one quarter of the vector. The
[paired Netlib run](results/pareto/netlib-pricing.tsv) used the same
direct-feature benchmark at `fb462aa` and `ba252b4`, ten seconds per
model, tolerance 1e-8, and two rounds in opposite build order. Times
include setup. All 91 models passed with identical iteration counts.
Among the 51 models in the new size range, 40 were faster and the sum of
medians fell from 398 to 385 ms. The largest slowdown in that range was
0.59 ms on `grow22`.

The [cold assignment comparison](results/pareto/assignment-gurobi.tsv)
includes 1,280 distinct cost matrices. Both solvers passed every check,
and jkopt had the lower median time on every matrix. Two orders give
limited information about tail latency.

### Where the additional proofs come from

- [Signed differences](../src/pdlp/milp/kernel.rs) replace opposite
  homogeneous columns by a single coordinate when integer switches
  prevent both parts from being positive. Elimination modulo 65,537
  excludes every nonzero lift in a bounded box on `neos859080`.
  A separate row rules out all zeros.
- [Peak load](../src/pdlp/milp/peak.rs) uses two time periods at a time.
  Each job that must occupy at least one of the two periods contributes
  a mandatory load or a choice between sides. Subset sums bound the
  best split. On `bppc8-02` the bound is 507, up from 486.5 in the
  LP relaxation. A separate bounded search attains it.
- [Pooled capacity](../src/pdlp/milp/pool.rs) prices the coupling rows at
  one. On both `mik-250` instances the reduced cost of even one shared
  integer unit excludes that entire branch. The other branch needs
  only the total continuous capacity, which can be rounded down
  because the remaining activities and right-hand sides are integral.
  The solver fills the cheapest capacity first and optimizes each
  private knapsack separately.
- [Parity costs](../src/pdlp/milp/parity.rs) propagate binary inputs
  through copies and four-inequality XOR relations. On `nsa` the cost
  separates into four groups of nine inputs, so only 2,048 assignments
  need scoring. Independent minimization gives a lower bound even
  with extra constraints. The combined point must pass all original rows.

These are structural tests. They do not read model names, reference
answers or other solvers' outputs. An inconclusive proof leaves the
remaining budget to regular search. The Rust tests include exhaustive
small controls. The Lean suite covers its existing example set and
does not formalize these four algorithms.

### Reproduction

Run `python3 scripts/pareto_report.py --losses` for the individual misses
and slower paired medians. A peer has to pass every round to appear
there. Use `--resources` to include peak resident memory and process
wall time in the MILP comparison.

Use the original commands below with `--solvers gurobi` for the compact
models and timing networks and the allocation commands with the same
solver selection. The nine-model repeat includes all seven previously
Gurobi-only compact passes and both previous shared timing losses.
It includes the original paired run and two additional trials.
For LPs run twice using `lp --solvers auto gurobi --max-dimension 2000` with and
without `--generated-seed 121731`. The cap reflects the local license.
The adapter builds the Gurobi model from the same row-wise arrays
used in independent verification. Its previous second MPS parse read
422 columns on `forplan` where the reference model has 421. Model
conversion is outside the optimization timer.

Build the current default [assignment driver](assignment-prices.md)
and pass its path as the only binary to
`scripts/compare_assignment_prices.py --gurobi-pair` in the same Python
environment. The harness combines the original and additional seeds,
then reverses both solver and input order for round two. It checks
objective agreement and the original assignment constraints.

## Five changes since f6330fc

The first three commits reuse sparse LDLᵀ scratch space, avoid redundant
scaling passes and assemble ordered KKT columns directly. Reusing the
workspace keeps the larger of the solve and refactor buffers alive for
the lifetime of the factorization.

The fourth commit extends the sparse Schur solve to diagonal QPs. Trials
require at least 8,192 entries in the full factor, short constraint columns
and at least 10% fewer entries in the reduced factor. Both factors must fit
the storage budget. These are selection heuristics. The solver checks
the recovered row equations and retries the full system if the reduced
solve fails. This measures residuals without estimating a condition number.

The fifth change ends Newton refinement early on QPs when every unshifted
equation satisfies `abs(residual) <= 1e-12 * (1 + abs(rhs))`. The final
optimality checks, LP refinement and Phase I are unchanged.

### Development runs

Each [paired trial](results/pareto/qp-trials.tsv) used the same 15 models
for two rounds. Each build passed the same 12 models in both rounds.
Times sum per-model medians over those 12. Each row has its own baseline
run, so the differences cannot be added.

| Candidate | Baseline | Baseline time | Candidate time | Faster |
|---|---|---:|---:|---:|
| setup (first three changes) | f6330fc | 1.379 s | 1.328 s | 9/12 |
| schur | 7bfbdc9 | 1.268 s | 1.153 s | 10/12 |
| rejected-bounds | 77b685a | 1.156 s | 1.158 s | 6/12 |
| refinement | 77b685a | 1.219 s | 1.157 s | 10/12 |

The Schur change reduced `hues-mod` from 137 to 44 ms. We discarded
a separate experiment eliminating only bound rows for coupled Hessians.
The refinement run overlapped other work and included a slowdown on
`qship08l` from 178 to 187 ms.

### Full Maros comparison

We ran [two rounds on 138 QPs](results/pareto/maros-five.tsv) on one
Apple M1 Pro CPU thread, rotating solver order. The 250 ms budget includes
solver setup. Both rounds must pass the independent original-unit KKT
checks at 1e-6. SGM10 uses a ten-second shift and charges 250 ms for
each failure or late solve. To reproduce, follow the Maros commands
below with the baseline built at `f6330fc`.

| Solver | Passed both rounds | Median SGM10 |
|---|---:|---:|
| f6330fc | 122/138 | 52.1 ms |
| jkopt | 122/138 | 49.7 ms |
| PIQP 0.8.1 | 119/138 | 58.9 ms |

jkopt kept every baseline pass and ran faster on 109 of 122. The sum of
per-model medians fell 10.5%, from 3.239 s to 2.898 s. The largest gain
was on `hues-mod` (136 to 41 ms) and the largest loss was on `powell20`
(92 to 114 ms).

PIQP was faster on 83 of 115 shared passes. Large gains on the LISWET
family helped jkopt win on total median time (2.717 s versus 3.175 s).
PIQP alone of the pair passed `cvxqp3_m`, `ksip`, `qpilotno` and `qscfxm3`.

We [repeated the three largest regressions and the largest gain](results/pareto/maros-retest.tsv)
for five rounds. Median time improved on `powell20` (96 to 86 ms),
`qship12s` (72 to 68 ms) and `hues-mod` (137 to 42 ms). The small loss
on `qscfxm2` persisted (61.02 to 61.47 ms). These selected reruns
do not replace any timings in the full comparison.

## Follow-up at f92d118

The baseline for this update is `90b2379`. We kept the original runs below
for comparison. The new build added a proof on a real allocation problem,
solved more quadratic programs, and brought one more cone problem under
the deadline. It still trails Gurobi on compact MILP coverage and the conic
solvers on CBLIB.

### Resource comparisons

Run `python3 scripts/pareto_report.py --resources` to compare three medians
on each MILP that both solvers passed in every trial. A solver dominates
when it uses no more solve time, process wall time or peak resident memory,
and uses strictly less of at least one. Wall time and memory include the
adapter process. jkopt runs as a native executable and the other solvers
use Python bindings. These measurements describe the tested commands.
They cannot isolate memory use inside each solver.

| Suite | Peer | jkopt checked | Peer checked | jkopt dominates | Peer dominates | Tradeoff or tie |
|---|---|---:|---:|---:|---:|---:|
| Allocation | Each of Gurobi, HiGHS and SCIP | 17/17 | 17/17 | 17 | 0 | 0 |
| Compact | Gurobi | 18/72 | 21/72 | 12 | 0 | 2 |
| Compact | HiGHS | 18/72 | 12/72 | 7 | 0 | 2 |
| Compact | SCIP | 18/72 | 13/72 | 10 | 0 | 1 |

The [compact rerun](results/pareto/compact-update.tsv) retained all 17
previous proofs. It reuses the archived competitor runs under the same
one-second budget. Of the 17 shared passes with the previous build,
seven were faster and ten slower. Comparing finite values without audit
flags at 1e-8 relative and absolute tolerance, two incumbents improved,
six worsened, 13 bounds strengthened and 12 weakened. These single runs
overlapped builds. The official audit still rejects `supportcase26`.
[Exact enumeration](milp-23.md#why-the-official-audit-fails) reproduced
1745.124182346033 from binary64 inputs. We retained the official reference.

### Max-min allocation

[The new presolver](../src/pdlp/milp/allocation.rs) counts how many items
each recipient needs for a target, assuming they can pick their favorite
items first. If these counts exceed the supply, the target is impossible.
It searches for a disjoint matching attaining the highest remaining target.
When matching fails with up to 10 items and 16 recipients, a subset
dynamic program maximizes the minimum utility over all partitions.
Larger unresolved cases continue through the usual search. The solver
checks the assignment on every original row and bound before acceptance.

On `opt1217`, improving the minimum utility beyond 16 would require at
least 49 items among the 16 recipients. Only 48 exist. Matching attains
16, giving objective −16 without branching. The baseline had the same
incumbent and a bound of −19.43 at timeout. Three fresh trials gave median
solve times of 0.064 ms for jkopt, 22.96 ms for Gurobi, 123.45 ms for SCIP
and 285.29 ms for HiGHS. Median process times were 13.2 ms for jkopt
and 134.2 ms for Gurobi.

The [new suite](results/pareto/allocations.tsv) combines this transfer case
with 16 [generated instances](../scripts/generated_allocations.py). The
generator enumerates all 59,049 assignments for three recipients and ten
items or all 65,536 for four and eight. Half of the instances give every
recipient the same favorite item. Each family uses seeds 100–103.
All 204 solver runs passed. The results apply to these families and sizes.
The compact and allocation counts overlap on `opt1217`.

### Quadratic programs

The [direct solver](../src/pdlp/direct.rs) eliminates one dual variable
per variable bound before factorization. For n variables and m rows the
system shrinks from 2n + m to n + m. The eliminated block contributes
a diagonal term, updated whenever the penalty changes. A test substitutes
the recovered direction into the original equations across four penalty
settings. On larger automatic solves the Newton trial gets up to 90% of
the solve budget. Wide and fully boxed problems retain a longer ADMM
warmup. The Newton solver delays iterative refinement until closer to
complementarity. Original-unit acceptance criteria are unchanged.

[Two further rounds](results/pareto/maros-update.tsv) ran after the builds
and verification jobs finished. On one Apple M1 Pro CPU thread, each solve
had a 0.25 second budget including setup. The original-unit KKT check
required 1e-6. SGM10 uses a ten-second shift and charges the full budget
for failed and late solves. The table gives its median across rounds.

| Solver | Round 1 | Round 2 | Passed both of 138 | SGM10 |
|---|---:|---:|---:|---:|
| Baseline | 114 | 114 | 114 | 59.7 ms |
| jkopt | 121 | 122 | 121 | 51.3 ms |
| PIQP 0.8.1 | 120 | 119 | 119 | 58.0 ms |

jkopt kept every baseline pass and lowered median time on 105 of 114.
The largest regression was 20.1 ms on `qscfxm2`. Against PIQP, jkopt
won on 32 of 114 shared passes. The sums of those medians were 2.75 s
for jkopt and 2.93 s for PIQP. A few larger gains outweighed many smaller
losses. PIQP alone of the pair passed `aug2dqp`, `cvxqp3_m`, `ksip`,
`qpilotno` and `qscfxm3` consistently.

In [two rounds overlapping builds](results/pareto/maros-load.tsv), jkopt
verified 122 and 117, the baseline 114 and 111, and PIQP 120 and 114.
jkopt was faster on 94 of 111 shared passes against the baseline and
31 of 107 against PIQP. Requiring every round to pass penalizes deadline
crossings. The two experiments are reported separately.

### Cone programs

The [paired CBLIB run](results/pareto/cblib-update.tsv) improved from two
to three verified cases out of 41. On `chainsing-1000-3`, total setup
and solve time fell from 334 ms to 133 ms. For affine cone problems with
at least 4,096 nonzeros, setup now tries at most 32 power iterations
before using the unit norm bound from diagonal scaling. Projection uses
one square root at ordinary magnitudes and recomputes the norm with
`hypot` if squaring overflows or underflows. Both shared passes sped up.
38 cases still missed the deadline. Some large cases spent more than
the entire budget in setup. The previous peer runs verified six each.

### Reproduce the update

Set `BEFORE` and `AFTER` to separate absolute directories. Run this
in a checkout of `90b2379` to save the baseline executables.

```sh
mkdir -p "$BEFORE"
PYTHONPATH=scripts python3 - "$BEFORE" <<'PY'
import sys
from pathlib import Path
import bench_binary

directory = Path(sys.argv[1])
bench_binary.build(directory, "maros", ["direct"])
bench_binary.build(directory, "cblib")
PY
```

With the pinned inputs cached, run the following commands from the
updated repository root. Repeat both MILP commands three times.
The compact model list and original budgets appear below.

```sh
mkdir -p "$AFTER"
PYTHONPATH=scripts python3 -c 'from pathlib import Path; import sys, bench_binary; bench_binary.build(Path(sys.argv[1]), "cblib")' "$AFTER"
mise exec -- cargo build --locked --release --features direct --bin jkopt
python3 scripts/generated_allocations.py
uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt --seconds 1 --manifest .cache/allocations.tsv --solvers highs scip gurobi
uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt --seconds 1 --manifest benchmarks/transfer.tsv --solvers highs scip gurobi --names opt1217
uv run scripts/compare_maros.py --baseline "$BEFORE/maros" --solvers jkopt piqp --rounds 2 --time-limit .25
uv run scripts/compare_cblib.py --jkopt-pair "$BEFORE/cblib" "$AFTER/cblib" --time-limit .25
```

## Original comparison at 36ceab2

| Suite | Models | Peer | jkopt checked | Peer checked | jkopt faster on shared passes |
|---|---:|---|---:|---:|---:|
| Netlib | 91 | HiGHS 1.16.1 | 84 | 81 | 49/81 |
| Netlib | 64 | Gurobi 14 | 64 | 61 | 26/61 |
| Generated LP | 18 | HiGHS | 18 | 18 | 18/18 |
| Generated LP | 14 | Gurobi | 14 | 14 | 14/14 |
| Compact MILP | 72 | Gurobi | 17 | 21 | 10/13 |
| Compact MILP | 72 | HiGHS | 17 | 12 | 6/8 |
| Compact MILP | 72 | SCIP 10 | 17 | 13 | 9/10 |
| Timing networks including Iskar | 17 | Each of Gurobi, HiGHS and SCIP | 17 | 17 | 17/17 |
| Maros QP | 138 | PIQP | 114 | 119 | 29/108 |
| CBLIB | 41 | Clarabel | 2 | 6 | 0/2 |

### Timing networks

The [projection](../src/pdlp/milp/paths.rs) recognizes a forest of bounded
times with at most one outgoing arc per vertex. Each arc limits
`y[v] - y[u] <= rhs + gain * x[k]`, with an optional binary switch and a
common positive gain. The cost counts enabled switches plus a constant.
Adding the rows on a path cancels intermediate times. The lower bound at
the end, minus the upper bound at the start and the sum of right-hand
sides, gives the deficit. Divide by the gain and round up to get the
minimum number of switch occurrences required along the path.

Repeated switches retain their multiplicities. Outward rounding can
weaken these constraints. A projected optimum only closes the original
model if backward propagation produces a feasible point on the original
rows and bounds with the same objective. Otherwise the solver falls back
with the remaining budget. Up to 20 switches, a bounded subset search
tracks remaining slack as it turns off switches. Larger projections use
the existing MILP search.

The [generator](../scripts/generated_paths.py) independently enumerates
all assignments and propagates upper bounds forward. Each of two families
(chains and merging trees) has 12 or 16 switches and six times as many
vertices. Seeds 0–3 were for development. Seeds 100–103 gave 16 held-out
instances. This suite deliberately targets the recognized structure.

On the existing transfer model `neos-3610040-iskar`, the baseline found
37 but timed out after one second with a lower bound of 35.28146.
The projection closed the bound at 37 in two nodes. Across three trials,
median solve times were 2.02 ms for jkopt, 119.46 ms for Gurobi, 498.13 ms
for SCIP and 665.92 ms for HiGHS. Iskar also appears in the compact set.
All four solvers passed [every timing trial](results/pareto/paths.tsv).
jkopt had the lowest median on each of the 16 generated cases and Iskar.

### Broader comparisons

On [72 compact MILPs](results/pareto/compact.tsv), the new build retained
all 16 previous proofs and added Iskar. Both builds returned 60 incumbents
without an audit flag. Among comparable finite values, five objectives
improved and four worsened. Six bounds strengthened and 19 weakened.
These are single one-second runs, sensitive to how much search fits
before timeout. Both builds failed the reference check on
[`supportcase26`](milp-23.md). The table excludes that result.

In the [longer Netlib comparison](results/pareto/netlib-pairs.tsv),
both builds passed all 91 cases in all three rounds at ten seconds per
case, with identical iteration counts. The new build reuses a bitset to
collect nonzero prices when a dense transpose solve would otherwise
lead to a full scan. It retains the previous strategy for tall matrices.
Median solve time fell from 11.35 to 5.51 ms on `sctap2`, 18.94 to
8.02 ms on `sctap3`, and 10.65 to 4.80 ms on `sierra`. Across all models
69 medians fell and 22 rose. The largest increase was 1.02 ms on `fit2d`.
The sum of medians fell from 7.03 to 6.61 seconds. Some variation comes
from unchanged cases, so the full difference cannot be attributed to pricing.

Quadratic and conic solves remain behind the leaders in coverage. An
experiment skipping the initial ADMM steps on cold quadratic solves
exchanged one verified case for another in two rounds. The published
build retains the existing warmup.

### Measurement and reproduction

Apple M1 Pro, one CPU thread per solver, release builds with `direct`.
The baseline is `e013d95` and the solver changes end at `36ceab2`.
There was other activity on this machine, including builds. Small timing
differences and deadline crossings need repetition on an idle host.
The QP and conic runs used the unchanged solver paths during development.

- LPs use two rounds at 0.25 seconds, with original-unit primal, dual,
  gap and reference objective checks at 1e-8. Gurobi ran separately on
  models with at most 2,000 rows and 2,000 columns under the local license.
  Solver time excludes parsing and external model construction.
- MILPs use one second and 1e-8. The harness checks status, gap and
  reference consistency, and replays jkopt and Gurobi points. Solver
  time excludes process startup and input parsing. Wall times are also
  recorded. The compact set uses the five manifests and names in
  [choices-four.tsv](results/choices-four.tsv). Competitors ran alongside
  the baseline and jkopt was rerun on the same list after the changes.
- Maros and CBLIB use one round at 0.25 seconds and 1e-6. Their harnesses
  include solver setup and independently check residuals and gap.
  Solver claims past the deadline count as failures.

With the benchmark inputs cached, run these commands from the repository root.
Repeat the timing network commands three times. For the longer comparison
run the Netlib command with only `auto`, three rounds and a ten-second limit
on each build, alternating the starting build.

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
uv run --no-project --with numpy==2.5.5 python scripts/generated_paths.py
mip() { uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt --seconds 1 --solvers highs scip gurobi "$@"; }
mip --manifest .cache/timing.tsv --names $(awk '$5=="0" {print $1}' .cache/timing.tsv)
mip --manifest benchmarks/transfer.tsv --names neos-3610040-iskar
for group in miplib holdout unseen transfer difficult; do
  mip --manifest "benchmarks/$group.tsv" --names $(awk -v g="$group" '$1==g {print $2}' benchmarks/results/choices-four.tsv | sort -u)
done
lp() { uv run --with gurobipy==14.0.0 scripts/compare_netlib.py --tier 2 --time-limit .25 --tolerance 1e-8 --rounds 2 "$@"; }
lp --solvers auto highs highs-default
lp --solvers gurobi --max-dimension 2000
lp --solvers auto highs --generated-seed 121731
lp --solvers gurobi --max-dimension 2000 --generated-seed 121731
uv run scripts/compare_maros.py --time-limit .25
uv run scripts/compare_cblib.py --time-limit .25
```
