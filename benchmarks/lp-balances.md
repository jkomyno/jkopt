# Smaller LP bases and more accurate row corrections

On the original `greenbeb`, jkopt moved from **+23.10% time and −83.12%
error** against HiGHS IPM to **−4.96% time and −91.00% error** in the
first comparison. Against automatic HiGHS, the new solver measured
**−51.11% time and −93.87% error**. On `woodw` the new deltas were
**−45.96% time and −43.99% error** against automatic HiGHS and
**−76.18% time and −88.21% error** against IPM. Neither LP reached
the 100× goal of −99% on both axes.

## Against HiGHS 1.16.1

Each signed delta is 100 × (jkopt median / HiGHS median − 1). Negative
values favor jkopt. **Error** is the median of the worst scaled primal
residual, dual residual and relative gap in each trial. **Primal norm**
measures unscaled feasibility separately. The [independent scorer](../scripts/compare_netlib.py)
uses rational arithmetic for binary64 products, row sums and differences
from endpoints. It rounds those distances for the Euclidean norm and
checks the point before and after projection onto the variable bounds.

| Input | HiGHS | Pairs | Time Δ | Error Δ | Primal norm Δ | Old time Δ | Old error Δ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `woodw` | Auto | 5/5 | −45.96% | −43.99% | −74.69% | −27.31% | −38.84% |
| `greenbeb` | Auto | 5/5 | −51.11% | −93.87% | −95.78% | −37.55% | −88.49% |
| `woodw` | IPM | 5/5 | −76.18% | −88.21% | −74.94% | −68.53% | −87.12% |
| `greenbeb` | IPM | 5/5 | −4.96% | −91.00% | −95.03% | +23.10% | −83.12% |

The old columns show the previous build against the same HiGHS trials.
Relative to the old build in the [automatic comparison](results/traces/balances/lp-recheck.tsv),
`woodw` measured **−25.66% time and −8.42% error** and `greenbeb`
measured **−21.72% time and −46.70% error**. The exact-product norms
fell 26.16% and 31.91% respectively. The worst error can hide individual
components. The dual residual increased 13.67% on `woodw` and 41.96%
on `greenbeb` against automatic HiGHS. Both stayed below 2e-15.
Both builds passed `greenbea`, but neither HiGHS method met the
independent primal threshold there. Its peer percentages are undefined.

Because the first [IPM timing](results/traces/balances/lp-ipm.tsv)
was close, I ran [another five rounds](results/traces/balances/repeat-ipm.tsv).
The repeat measured **−6.89% time and −91.00% error** on `greenbeb`
and **−76.42% time and −88.21% error** on `woodw`. In each IPM batch
the slowest new jkopt solve on either model beat the fastest corresponding
HiGHS solve. The `greenbeb` timing margin is small enough to warrant
checking on other machines.

## Why the changes help

[Earlier work](propagation.md) removed variables forced to zero but
avoided any predicted matrix growth in subsequent substitutions.
On `greenbeb`, an auxiliary feasibility solve then left a large basis
for optimization. Changing the order of the rows changed the pivot
sequence substantially. I tried earlier cost perturbation, sorting
balances by length and solving the reduced LP by an interior method.
Earlier perturbation and row sorting had inconsistent results.
The interior method gave up too much precision on these inputs.

The [reduction](../src/pdlp/auto/reduce.rs) now allows a short equality
to eliminate a variable appearing in several other rows. This only
widens the existing substitution rule after a cascade on a wide LP
with free variables. For width w and column height h, the threshold
on (w − 2)(h − 2) is 20. This estimates the cost of substitution
before accounting for overlapping entries. The existing width limit
of 16 still applies. These are empirical choices from the development
models. On the original `greenbeb` the reduced system changed from
1,522 × 3,564 with 22,948 entries to 944 × 2,994 with 26,541 entries.
The solve took 5,070 reported iterations, down from 6,539.

More substitution changes the rounding error when reconstructing the
original point. Trying to correct one equation at a time can merely
move its error to another equation. The [correction](../src/pdlp/auto/reduce/polish.rs)
also considers a least-squares step along each interior variable.
For row errors d and column coefficients a, the step is
Σ(a d) / Σ(a²) on equalities and violated inequalities. Ordinary
and compensated sums give two proposals and their average. The solver
checks all incident rows, including currently satisfied inequalities,
before taking a step. Only a reduction in both the combined squared
loss and worst original KKT error can replace the candidate.

The correction never moves a variable sitting at a bound. Its row
scans can therefore omit zeros at bounds while keeping interior zeros
and every nonzero term in the original order. Both column scans and
candidate checks count toward the sweep budget. The solver still uses
up to three sweeps, the same time and iteration limits and the original
acceptance test.

## Sensitivity to ordering

The original inputs and seeds 0–2 informed development. I froze the
implementation before evaluating seeds 100–102. Each batch shuffles
constraint rows and whole columns cumulatively, keeping the objective
row in place. I checked the named coefficients, bounds and objective
against the source LPs. These are additional orderings of two models,
so they only test sensitivity to ordering.

| Input | HiGHS | Pairs | Time Δ | Error Δ | Primal norm Δ |
| --- | --- | ---: | ---: | ---: | ---: |
| `woodw-0` | Auto | 5/5 | −52.54% | −85.19% | −77.97% |
| `woodw-1` | Auto | 5/5 | −51.10% | −66.64% | −52.52% |
| `woodw-2` | Auto | 5/5 | −53.55% | −50.80% | −47.97% |
| `greenbeb-0` | Auto | 5/5 | −26.16% | −85.20% | −92.01% |
| `greenbeb-1` | Auto | 5/5 | −51.92% | −96.51% | −95.86% |
| `greenbeb-2` | Auto | 5/5 | −26.72% | −92.43% | −91.55% |
| `woodw-100` | Auto | 5/5 | −45.22% | −64.66% | −50.22% |
| `woodw-101` | Auto | 5/5 | −55.53% | −75.41% | −42.25% |
| `woodw-102` | Auto | 5/5 | −56.74% | −73.78% | −55.92% |
| `greenbeb-100` | Auto | 5/5 | −36.06% | −91.59% | −88.88% |
| `greenbeb-101` | Auto | 5/5 | −45.60% | −95.23% | −90.83% |
| `greenbeb-102` | Auto | 5/5 | −49.95% | −90.00% | −91.58% |

All 60 pairs on the shuffles passed. On every ordering, even the slowest
new jkopt trial finished before the fastest automatic HiGHS trial. Across
the six [fresh orderings](results/traces/balances/reordered-extra.tsv),
the median of the per-input deltas was **−47.78% time and −82.71% error**.
The median primal norm delta was −72.40%. Across the six
[development orderings](results/traces/balances/reordered.tsv) the
corresponding deltas were **−51.51% time and −85.20% error**, with
−84.76% primal norm.

Compared with the previous jkopt build, every ordering had lower median
time and a lower exact-product norm. One exception to the improvement
in checked error was `woodw-102` (**−24.53% time, +4.51% error**).
Its worst residual rose from 1.09e-14 to 1.14e-14 while the exact-product
norm fell 10.27%. On `greenbeb-101` the dual residual exceeded HiGHS's
by 298.31% (3.90e-15 versus 9.79e-16), even as the worst residual fell.

## CPU profiles

Separate diagnostic runs sampled both workers. Some overlapped builds.
The timing comparisons above ran after verification, without sampling.

* On `woodw`, [row checks](results/traces/balances/row-checks.tsv)
  fell from 179 of 624 samples (28.7%) to 21 of 615 (3.4%).
  The remaining largest cost was dual pivot selection (18.5%).
  Automatic HiGHS spent 11.6% pricing by row.
* On `greenbeb`, basis solves accounted for 20.9% of samples
  and pricing for 14.8%. Automatic HiGHS spent 14.4% pricing by
  column. Its interior method spent 16.1% in the maximum-volume
  basis search and 14.6% applying the split normal matrix.

See the individual [before](results/traces/balances/profile-before/cases.tsv),
[after](results/traces/balances/profile/cases.tsv) and
[interior comparison](results/traces/balances/profile-ipm/cases.tsv)
profiles. The row-check counts use samples in the Rust
`auto::reduce::polish::misses` function, including runs where that
function fell outside the top three. Shares describe sampled time in
each build.

## Protocol and coverage

The [single-round screen](results/traces/balances/continuous-screen.tsv)
covered 91 Netlib LPs and 138 Maros QPs at 250 ms each. Both builds
returned the same 213 checked optima and 16 timeouts. Only `woodw`
changed its worst error (**−26.95% time and −8.42% error** against
the previous build). Both green models timed out on both builds.
The reduced LP currently gets half the time limit. On `greenbeb` this
allows 125 ms before fallback, less than any completed one-second
trial needed. I kept this allocation unchanged while measuring the
cost of substitution and correction.

One thread per native worker on an Apple M1 Pro. The five-round
comparisons use one second per solver and 1e-8 tolerance. The runner
reverses solver order between rounds. Every solve starts fresh, including
setup, failed attempts, fallback and point recovery. Loading the input,
export and independent checks run outside the solver timer. Percentages
require all five pairs to finish within budget, pass the independent
checks and agree on the objective. Zero denominators give no percentage.
All attempts appear in the companion `-trials.tsv` files.

Build the [direct trace worker](tracing.md#reproduce) at `0eb0c47` and
`cdaa744`. Both use `Solver::new_lp`. The scripts include the extra
seeds from `7dcc1fb`. Profile configurations record binary hashes.

```sh
for group in lp-recheck lp-ipm reordered-extra reordered continuous-screen; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" \
    --summary "$group.tsv" > "$group-trials.tsv"
done
mise exec -- uv run scripts/compare_workers.py "$before" "$after" lp-ipm \
  --summary repeat-ipm.tsv > repeat-ipm-trials.tsv
# Install each worker as .cache/trace/bin/jkopt and use new directories.
mise exec -- uv run scripts/trace_solvers.py "$raw" --limit 1.5 --window .15 \
  --suite netlib reordered reordered-extra --name greenbea greenbeb woodw \
  greenbeb-{0,1,2,100,101,102} woodw-{0,1,2,100,101,102}
mise exec -- python3 scripts/report_traces.py "$raw" "$out"
# Repeat with --suite ipm for the interior comparison.
```
