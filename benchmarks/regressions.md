# Solver regression checks on December 27

The [December 26 comparison](hillclimb.md#results-by-problem) gained
strict passes but lost ground on some unfinished solves. The checks
below separate a change in the search from a change in the amount
of work the solver can do before its deadline.

## Fixed work on integer models

The [paired measurements](results/repair/steps.tsv) use release CLIs
with `direct,threads` on one Apple M5 Pro CPU thread. The first two
series repeat the comparison of `1c9a633` and `e0a0a96`. The latter
has the solver code present at `e243367`. At a fixed number of nodes
the median costs rose from 28 to 41 on `markshare2` and from
11,801.19 to 11,978.80 on `mas74`. A node count includes child
probes and neighborhood LPs. It does not account for all presolve
or factorization work.

For each change we used five alternating pairs per model, identical
input bytes and tolerance 1e-8. Each fixed cap is 80% of the lowest
node count in the [original ten calls per model](results/climb/mip-cumulative.tsv),
rounded down. The three-second ceiling left time to finish every cap.
Rows with `series=time` use a one-second limit instead.
Every reported point passed the original input checks. The largest
violation in these measurements was 7.86e-10.

| Change and revision | Pairs | Better cost | Better bound | Median paired time change |
| --- | ---: | ---: | ---: | ---: |
| Reuse the certified box minimum, `c2c45d6` | 25 | 0 | 0 | −0.86% |
| Contiguous small simplex exchanges, `350ee79` | 25 | 0 | 0 | −2.53% |
| Reuse branch scores until the next probes, `285bb0e` | 35 | 0 | 0 | −0.57% |
| Recover integer multiples in continuous totals, `6a77406` | 25 | 5 | 10 | −0.06% |
| Avoid repeated candidate checks, `2b73c3c` | 35 | 0 | 0 | −0.37% |
| Contiguous prices for small dense LPs, `b109352` | 35 | 0 | 0 | −1.65% |

All remaining cost and bound comparisons in these six rows tied.
Each time change is the median of `100 × (after / before − 1)`
over the listed pairs. The model selections differ. Adding these
percentages would give a misleading estimate of the overall change.
Small differences can be noise.

An invoice constrained to equal five times a whole order count can
only change in multiples of five. Including the right side in the
divisor also handles nonzero constants conservatively. Only a
continuous total with an integral domain at its cheapest endpoint
and a unit coefficient in its defining equality can get this
stronger step. For `misc07` the final bound rose from 2,076 to
2,090, and for `aligninq` from 2,700 to 2,701. On `markshare2`
the cost fell from 41 to 38, leaving a gap to the earlier 28.

With contiguous pricing the medians on `mas74` and `mas76` fell
3.9% and 4.0%. The sparse controls `misc07` and `pk1` took
0.5% and 0.3% longer. The dense copy is limited to 512 KiB per
simplex instance. Nonfinite multipliers still take the sparse path
to avoid multiplying missing entries by infinity.

Three discarded trials appear as `experiment` in the raw table.
Bypassing the executor for synchronous simplex calls saved 0.41%
at the median over 30 pairs and duplicated solve dispatch. Changing
the selection of tied branches to a single maximum improved 10 costs
but weakened 20 bounds in 35 pairs. Counting free binary literals
instead of tracking their positions cost 0.16% more time at the
median of 25 pairs. None of these alternatives was retained.

## Recovering the two higher costs

The relaxation-induced neighborhood search (RINS) fixes integer
columns where the current LP and the incumbent agree. It usually
doubles the interval between searches after a failed attempt. At
`3e0bdc7`, a restriction solved optimally in presolve with zero
nodes keeps its current interval. A missed search that uses the
tree or runs out of budget still waits twice as long.

On `markshare2` this lowered the cost from 38 to **25** in all
five pairs at 78,700 nodes and in five more at one second. The
first five took 6.5% longer at the median. In the second five the
solver processed 6% fewer nodes. All 25 fixed-work bounds and the
20 control costs held. Median paired time rose 0.37% across the 25.

At `52a7ce7` both rounding heuristics share a work limit and a
maximum of eight binary choices. When a point is already feasible
and more than eight binaries are fractional, the solver lets the
tree improve the point. It can still flip a subset to find a first
point. This restored the previous full-budget result on `mas74`.

| Input | Nodes | Median cost before → after | Median bound before → after |
| --- | ---: | ---: | ---: |
| `mas74` | 29,184 | 11,978.80 → **11,801.19** | 10,870.85 → **10,873.05** |
| `mas74` | 14,592 | 12,101.89 → **11,801.19** | 10,799.58 → 10,788.06 |
| `mas76` reversed | 32,134 | 40,005.05 → 40,005.05 | 39,329.74 → 39,329.45 |
| `mas76` reversed | 16,067 | 40,005.05 → 40,005.05 | 39,242.48 → 39,242.25 |

The [`flips` rows](results/repair/steps.tsv) include both caps for
`mas74`, `mas76` and `markshare2`, each in original order, reversed
and shuffled with seed 475831. In 90 pairs, ten costs improved and
80 tied. Bounds improved in 15, tied in 60 and weakened in 15.
The gap fell in 20 and grew in ten, all on reversed `mas76`.
Time fell 0.32% at the median. These are development cases.

## Repeating a fixed cap

Build the CLI from each revision with
`mise exec -- cargo build --locked --release -p jkopt --features direct,threads --bin jkopt`.
Save each binary separately. The test uses the same archived inputs
as the [compact comparison](hillclimb.md#repeating-the-compact-comparison).

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --seconds 3 --names markshare2 mas74 mas76 aligninq misc07
```

Omit `--names` to cover all 36 shared timeouts. Add `--half` for half
the original cap or `--order reverse` to reverse both axes. An integer
such as `--order 475831` shuffles both axes without editing the decimal
coefficients. The CLI reports both the requested and actual node counts.
