# Dense budget QPs and tall sparse LPs

The [five-round comparison](results/traces/continuous/continuous.tsv)
uses the same CPU trace harness at `6a3c674` and `fcd1d5a`. All 85 solves
on each jkopt build passed the independent checks. HiGHS passed 80 of 85
and timed out five times on `cont-200`. Times below are medians in ms
with the full range in parentheses.

| Model | Before | After | HiGHS 1.16.1 |
| --- | ---: | ---: | ---: |
| `dual1` | 1.775 (1.757–1.858) | 0.194 (0.189–0.520) | 1.850 (1.789–1.922) |
| `dual2` | 1.566 (1.562–1.592) | 0.141 (0.138–0.148) | 2.408 (2.363–2.454) |
| `dual3` | 3.644 (3.527–3.757) | 0.222 (0.218–0.236) | 2.849 (2.834–2.929) |
| `dual4` | 0.704 (0.679–0.710) | 0.134 (0.130–0.167) | 1.344 (1.332–1.390) |
| `stocfor2` | 19.57 (19.19–24.30) | 16.83 (15.38–18.70) | 17.76 (17.53–30.19) |

## One equality and a dense Hessian

On `dual3`, numerical refactorization took 42.4% of
[earlier samples](results/traces/changes/profiles/cases.tsv).
The [projection method](../src/pdlp/direct/projection.rs) factors the metric
once and transforms row normals as they enter the working set. A single
equality adds at most one such normal beyond variable bounds. This makes the
method attractive up to 128 variables on these dense QPs. Longer dot
products use eight independent f64 sums. Short products through 64 elements
keep their previous summation order. The original KKT checks still decide
whether to accept a trial. In the [new profiles](results/traces/continuous/profiles/cases.tsv)
metric factorization leads at 45.0% of a much shorter solve on `dual3`.

The largest checked gap on `dual1` through `dual4` fell from 2.69e-7 to
2.75e-14. Each primal residual also fell. All dual residuals were zero.
HiGHS had smaller primal residuals on `dual1` and `dual4`.
On `dual3` both solvers now return 0.135755836866021 to 15 decimal
places. The [published reference](maros.tsv) is rounded to 0.13575584.
Distance to that value increased from 4.48e-10 to 3.13e-9 even as the
gap fell from 8.42e-9 to 2.34e-14. QP acceptance uses the recomputed
objective and residuals. The table records reference error separately.

The [36 generated portfolios](results/traces/continuous/portfolios.tsv)
use seeds 100–102, separate from development seeds 0–2. For each of 65,
96 and 128 variables we planted solutions with approximately 0%, 12.5%,
33% or 75% of coordinates at zero. Each Hessian is a rank-at-most-eight
positive semidefinite matrix plus a positive diagonal. The cost makes
the gradient one on free coordinates and strictly larger at zero.
All 540 solves passed at 1e-8. On each problem the slowest new solve
was faster than the fastest solve of either other worker.

| Worker | Median ms over 180 solves | Max primal | Max dual | Max gap | Max scaled objective error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Before | 1.577 | 1.4e-11 | 0 | 2.9e-9 | 5.9e-12 |
| After | 0.260 | 1.8e-15 | 0 | 5.8e-14 | 3.6e-15 |
| HiGHS | 1.723 | 4.4e-16 | 0 | 1.6e-12 | 6.7e-16 |

## Sparse LPs with nonnegative variables

For tall, nearly square LPs with short rows, a mix of equations and
inequalities, and no variable upper bounds, [automatic selection](../src/pdlp/auto.rs)
can try the interior method after equality substitution. On `stocfor2`
this replaced 1,588 simplex iterations with 21 interior iterations.
Refactorization and solves now account for 25.8% and 22.5% of the samples.
Primal residual, dual residual and gap all decreased on the original
ordering. The time ranges against HiGHS overlap.

[Ten row and column permutations](results/traces/continuous/permuted.tsv)
check ordering sensitivity on the same LP. The new median was lower
on all ten, with separate timing ranges on nine against each peer.
The worst gap grew from 1.9e-16 to 4.2e-10 at the requested 1e-8.
[Tightening both jkopt builds to 1e-11](results/traces/continuous/tight.tsv)
reduced the worst new gap to 2.6e-13. Median new time across 50 trials
rose from 16.60 to 18.10 ms. Both builds passed every check at both
tolerances. These permutations test one matrix, so generalization to
other tall LPs remains open.

## Coverage and remaining costs

Both builds passed the same 84 of 91 Netlib LPs and 129 of 138 Maros QPs
in the [250 ms screen](results/traces/continuous/continuous-screen.tsv).
All 16 other models timed out on both builds. Among the 213 checked
optima only nine changed iterations, objective, bound or residuals.
Besides the five above, `primal1` through `primal4` use the same dot
products in a transformed QP. Their iteration counts stayed fixed.
Their gaps moved in both directions and stayed below 6.1e-14.
The warm MPC controls retained the same residuals and overlapping times.

An earlier screen during compilation had an extra timeout on `cont-200`.
A [ten-round comparison](results/traces/continuous/recheck.tsv) alternating
only the two builds found 10/10 passes on each at 250 ms, with medians of
98.17 and 97.99 ms. The same comparison at one second per LP gave the
following results.

| LP | Before, ms | After, ms |
| --- | ---: | ---: |
| `stocfor2` | 19.24 (18.97–19.84) | 15.34 (15.13–15.75) |
| `woodw` | 71.17 (69.94–72.39) | 71.34 (70.70–72.30) |
| `greenbeb` | 530.38 (516.24–543.86) | 547.56 (527.11–574.54) |

**Open regression on `greenbeb`.** The new build was slower in nine
of ten pairs, with a 3.2% higher median. Both builds took 6,770 iterations
and returned identical results. Neither new method applies to its shape.
Longer profiles [before](results/traces/continuous/profile-before/cases.tsv)
and [after](results/traces/continuous/profile-after/cases.tsv) put basis
solves first at 16.4% and 16.2%. They do not isolate the cause.
Expanding bitset pricing to narrower matrices failed to improve this LP
and was discarded. HiGHS still leads on `greenbeb`, `woodw` and
`qbeaconf`. Sparse interior factorization accounts for 34.8% of samples
on `qbeaconf`.

## Reproduction

Use the [trace setup](tracing.md#reproduce) with the cached Netlib,
Maros and convex QP inputs. Build the workers with
`mise exec cmake@3.31.12 -- sh scripts/build_trace.sh` at each listed
revision. Save each `.cache/trace/bin/jkopt` before rebuilding, then set
`before` and `after` to those paths. Keep the final HiGHS worker and
sampler under `.cache/trace/bin`. Run the following from the revision
containing this report.

```sh
for group in continuous portfolios permuted tight continuous-screen recheck; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" > "$group.tsv"
done
d=.cache/trace/continuous
mise exec -- uv run scripts/trace_solvers.py "$d/raw" --suite netlib maros warm \
  --name dual1 dual2 dual3 dual4 qbeaconf stocfor2 lipmwalk1 lipmwalk6 --limit 1 --window 0.25
mise exec -- python3 scripts/report_traces.py "$d/raw" "$d/profiles"
```

For the longer profiles run the trace command at each revision with
`--suite netlib --name woodw greenbeb --limit 1 --window 1.5` and a fresh
output directory. All timings used a 10-core M1 Pro and one solver thread.
The timer covers setup, failed trials and fallback, excluding process
startup, input reading and validation. Warm steps reuse the previous
solution. The harness reverses worker order across inputs and trials.
The focused trials use one second each with tolerance 1e-8 for LPs
and 1e-6 for Maros and warm QPs. Timed runs and the final screen ran
after verification without the sampler. Sampling runs were separate.
