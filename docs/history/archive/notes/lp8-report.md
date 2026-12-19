Archived from an untracked scratch note, `lp8/report.md` (2026-12-19).

# Smaller LP bases and more accurate row corrections

@lead

## Against HiGHS 1.16.1

Each signed delta is 100 × (jkopt median / HiGHS median − 1). Negative
values favor jkopt. **Error** is the median of the worst scaled primal
residual, dual residual and relative gap in each trial. **Primal norm**
measures unscaled feasibility separately. The [independent scorer](../../../../scripts/compare_netlib.py)
uses rational arithmetic for binary64 products, row sums and differences
from endpoints. It rounds those distances for the Euclidean norm and
checks the point before and after projection onto the variable bounds.

@original

@components

## Why the changes help

[Earlier work](../../../../benchmarks/propagation.md) removed variables forced to zero but
avoided any predicted matrix growth in subsequent substitutions.
On `greenbeb`, an auxiliary feasibility solve then left a large basis
for optimization. Changing the order of the rows changed the pivot
sequence substantially. I tried earlier cost perturbation, sorting
balances by length and solving the reduced LP by an interior method.
Earlier perturbation and row sorting had inconsistent results.
The interior method gave up too much precision on these inputs.

The [reduction](../../../../src/pdlp/auto/reduce.rs) now allows a short equality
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
move its error to another equation. The [correction](../../../../src/pdlp/auto/reduce/polish.rs)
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

@order

@exceptions

## CPU profiles

Separate diagnostic runs sampled both workers. Some overlapped builds.
The timing comparisons above ran after verification, without sampling.

* On `woodw`, [row checks](../../../../benchmarks/results/traces/balances/row-checks.tsv)
  fell from 179 of 624 samples (28.7%) to 21 of 615 (3.4%).
  The remaining largest cost was dual pivot selection (18.5%).
  Automatic HiGHS spent 11.6% pricing by row.
* On `greenbeb`, basis solves accounted for 20.9% of samples
  and pricing for 14.8%. Automatic HiGHS spent 14.4% pricing by
  column. Its interior method spent 16.1% in the maximum-volume
  basis search and 14.6% applying the split normal matrix.

See the individual [before](../../../../benchmarks/results/traces/balances/profile-before/cases.tsv),
[after](../../../../benchmarks/results/traces/balances/profile/cases.tsv) and
[interior comparison](../../../../benchmarks/results/traces/balances/profile-ipm/cases.tsv)
profiles. The row-check counts use samples in the Rust
`auto::reduce::polish::misses` function, including runs where that
function fell outside the top three. Shares describe sampled time in
each build.

## Protocol and coverage

@screen

One thread per native worker on an Apple M1 Pro. The five-round
comparisons use one second per solver and 1e-8 tolerance. The runner
reverses solver order between rounds. Every solve starts fresh, including
setup, failed attempts, fallback and point recovery. Loading the input,
export and independent checks run outside the solver timer. Percentages
require all five pairs to finish within budget, pass the independent
checks and agree on the objective. Zero denominators give no percentage.
All attempts appear in the companion `-trials.tsv` files.

Build the [direct trace worker](../../../../benchmarks/tracing.md#reproduce) at `0eb0c47` and
`@revision`. Both use `Solver::new_lp`. The scripts include the extra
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
