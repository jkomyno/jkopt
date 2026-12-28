# Orion public demo pilot

The [announcement](https://x.com/DmitryRybin1/status/2136372410320326857)
describes 1,200 held-out models. Its [plots](https://x.com/DmitryRybin1/status/2136372592252711259)
count instances reaching a reported gap of at most 0.1% for linear problems
and 10% for quadratic problems and the combined set, up to 3,600 seconds.
The public demo returns primal solutions. A feasible point alone cannot
establish an optimality gap.

## Comparison protocol

On December 25, 2026 we submitted three public files once each to the
[demo](http://orion.slai.edu.cn/). These are small, familiar development
problems. The model bytes came from the pinned Netlib, Maros–Mészáros
and MIPLIB inputs. We sent the decompressed MPS files and the original
QPS with the half-Hessian convention. The demo's reported elapsed time
includes parsing and startup. Its host and other load are unknown.

Local runs used an Apple M5 Pro, release features `direct,threads`, one
CPU thread, binary64 and a 120 s limit. The five fresh CLI processes per
continuous problem used automatic method selection at 1e-10. The integer
run targeted a 0.1% relative gap. The continuous binary was built before
the branching change on top of `ece0fa2` and the pending PDHG accuracy
fix. The final integer run includes the branching change below.
Concurrent builds affected wall times. The recorded local process times
include model parsing and point export. Network and queue delays are
excluded from the demo's times. These observations cannot establish
a same-hardware speed ratio.

## Independent point checks

The [offline checker](../scripts/check_orion.py) verifies the pinned input
digests, reads each model with HiGHS and recomputes the objective, variable
bounds, row activities and integrality with rational arithmetic on the
parsed binary64 numbers. It uses the exported numeric coordinates and
expands omitted zeros only when the file declares zero as the default.
The absolute maximum violation and the absolute distance to the published
objective divided by max(1, |reference|) must each be at most 1e-6.
Published objectives have limited precision. The audit checks primal
points. It cannot certify a solver's search tree.

| Model | jkopt process time | Orion elapsed | jkopt max violation | Orion max violation | jkopt reference error | Orion reference error |
|---|---:|---:|---:|---:|---:|---:|
| share2b, LP | 3.000 ms | 2.123 s | 1.08e-13 | 2.99e-13 | 2.73e-16 | 1.40e-12 |
| cvxqp1_s, QP | 2.807 ms | 12.464 s | 1.89e-15 | 9.86e-7 | 1.03e-8 | 4.15e-7 |
| gen-ip002, integer | 107.408 s | 591.896 s | 0 | 0 | 8.36e-11 | 8.36e-11 |

Both solvers passed on all three. Local continuous times are medians,
with identical points across trials. Orion logged a QP objective of
11590.71811963 after 2.000 s, close to jkopt's final 11590.71811943.
Its exported point later reduced the objective to 11590.71319048 while
using nearly all of the allowed feasibility tolerance. Only the final
coordinates were available for independent checking.

On the integer problem both reached −4783.7333916. Orion's
[incumbent log](results/orion/orion-events.tsv) first recorded this
objective at 567.423 s and ended at its time limit. Its first feasible
point took 0.335 s. The local run recorded its first incumbent at
0.241 ms and ended with a lower bound of −4788.51711655, just within
the requested 0.1% gap. A separate 100,000-node run had already returned
the same objective in 5.51 s with a 0.6593% gap. The demo supplied no
corresponding bound or memory figure. Time to a proven gap, peak memory
and performance on the announced held-out set remain unranked.

## Branch selection experiment

A nearly integral LP solution can produce an outsized estimate of future
objective improvement when dividing by a very short distance to the next
integer. The [brancher](../src/pdlp/milp/branching.rs) now uses a minimum
distance of 0.01 for this estimate on pure integer searches with repeated
splits. Both the column estimate and the shared average use this floor.
Pruning and acceptance still use the original bounds and tolerances.
Binary and mixed continuous models retain the previous estimates.

| MIPLIB model | Gap before at 100,000 nodes | Gap after | Role |
|---|---:|---:|---|
| gen-ip002 | 0.9304% | 0.6593% | Development |
| gen-ip021 | 1.7054% | 1.6284% | Development |
| gen-ip054 | 1.1843% | 1.1533% | Development |
| gen-ip016 | 0.8325% | 0.7398% | First evaluation |
| gen-ip036 | 0.2639% | 0.2625% | First evaluation |

We tried multiplying the predicted gains and a larger floor of 0.1 on
the three development cases. Both worsened the gap on at least one.
We then tested the 0.01 floor on the remaining two gen-ip models in
[MIPLIB v38](https://miplib.zib.de/downloads/miplib2017-v38.solu).
All five now count as development inputs.

The [100,000-node replay](results/orion/branching.tsv) improved four
incumbents and tied one. Three bounds weakened. At the [10,000-node
limit](results/orion/short.tsv) the gap improved twice, tied once and
worsened on gen-ip036 and gen-ip054. All 20 returned points had zero
violation under [exact checks](../scripts/check_milp.py). Both builds
used the same 0.001 target and a 15 s time limit. Every run reached its
node cap. The SHA-256 values refer to the uncompressed MPS files.
For gen-ip002, extending the search to the target took 3,938,972 nodes
before and 3,900,908 with the experimental floor. The corresponding
single runs took 65.22 and 66.47 seconds. The improvement in node count
did not yield a measured speedup.

Both builds also matched [exhaustive enumeration](results/orion/enumeration.tsv)
on 64 small integer programs. Each had eight variables in {0, 1, 2}
and six inequalities. Using NumPy 2.5.5 `default_rng(seed)` for seeds
26120 through 26183, draw an integer matrix A of shape (6, 8) from
[−3000, 3000], six slacks from [10, 2500] and eight costs from
[−1200, 1200], all inclusive in that order. Minimize cost subject to
Ax ≤ A1 + slack. Check the returned point and bound against all 6,561
assignments with a 10,000-node limit, two seconds and tolerance 1e-8.
Only one case changed its node count.

## Reproduction

The following commands fetch public inputs and replay the recorded
[points and measurements](results/orion/) locally. No upload is needed.

```sh
mise exec -- python3 scripts/fetch_benchmarks.py --suite netlib --only share2b
mise exec -- python3 scripts/fetch_benchmarks.py --suite maros --only cvxqp1_s
mkdir -p .cache/benchmarks/miplib
curl -fsSL https://miplib.zib.de/WebData/instances/gen-ip002.mps.gz -o .cache/benchmarks/miplib/gen-ip002.mps.gz
mise exec -- uv run scripts/test_check_orion.py
mise exec -- uv run scripts/check_orion.py
```

For a new local run build with
`mise exec -- cargo build --locked --release --features direct,threads --bin jkopt`.
Run `target/release/jkopt solve FILE --method auto --threads 1 --time-limit 120 --tolerance 1e-10 --solution POINT`
with a fresh point path. For integer models use `--method milp --tolerance 0.001 --node-limit 1000000000`
instead of the continuous method and tolerance. To reproduce the branching
comparison use 15 seconds and the respective node caps above.

## Frozen comparison inputs

The [December 26 manifest](orion-frozen.tsv) pins 12 MIPLIB archives
before further solver tuning at `1c9a633`. The draw used
[`select_holdout.py`](../scripts/select_holdout.py) with the salt
`jkopt-orion-1c9a633-2026-12-26`, 12 draws and a 256 KiB cap per archive.
The script excluded names found as tokens in tracked files. It found
378 candidates with references in the pinned easy list. Eleven selected
models have an optimum and one has an infeasibility reference. Keep all
12 in the denominator, including failed reads and missing points.

Restore the same bytes from the repository root with
`mise exec -- uv run scripts/select_holdout.py --restore benchmarks/orion-frozen.tsv`.
The manifest is independent of the public pilot. A comparison still
requires both solvers on the same host with the same limits.

### Comparing local builds

For a baseline that accepts `--search-stats`, request
`--baseline-stats` to record tree information for both builds.
Use `--search-stats` alone if only the candidate supports it.
Each round rotates the order for every model. Times to gap targets
that a build cannot report stay empty. The report validates one
round against the full manifest at a time.

```sh
mise exec -- uv run --no-project scripts/compare_miplib.py "$after" \
  --baseline "$before" --manifest benchmarks/orion-frozen.tsv \
  --seconds 1 --rounds 5 --baseline-stats --exact-points > "$sweep"
mise exec -- python3 scripts/report_miplib.py "$sweep" \
  --manifest benchmarks/orion-frozen.tsv --round 1
```

Append `--row-order reverse --column-order reverse` to the comparison
for reversed inputs, or use integers for deterministic shuffles.
Keep a different file for each order. Local paired tests provide
no measurement of Orion.

## Local check on the frozen inputs

The [360 calls](results/climb/orion-local.tsv) compare jkopt at
`1c9a633` and `e0a0a96`. Both used `direct,threads` in release mode
on one Apple M5 Pro, one solver thread, one second per model and
tolerance 1e-8. Each layout had five alternating pairs per model.
No Orion executable was available on the same host. These results
measure only the two local builds.

Both builds passed **20 of 60 calls in every layout**, comprising
15 optimal returns and five infeasibility results. All 40 timeouts
per layout finished after the deadline. No input or point check
failed. The largest violation was 1.40e-9. All 55 runs on models
with known optima reported a bound in each layout. The [family
breakdown](results/climb/orion-local-summary.tsv) includes missing
points and one infeasible instance in each round.

| Layout | Points per build | Median first point, ms | Peak memory, MiB | Median gap on paired points | Median gap with missing last |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 40 | 4.354 → 4.383 | 33.30 → 34.92 | 41.95% → 41.59% | 82.32% both |
| Reversed | 45 | 5.074 → 4.987 | 33.28 → 33.59 | 40.77% → 40.78% | 41.47% both |
| Seed 741607 | 35 | 3.415 → 3.385 | 40.47 → 39.36 | 38.92% both | 79.11% both |

The differences across layouts were larger than the changes in
coverage between builds. In all rounds, `blend2` produced a point
only in reverse order. `drayage-25-27` had no point in the shuffle.
`neos-3373491-avoca` and `acc-tight5` had none in any layout.
Across 120 paired objectives the final build won three and lost one.
Across 165 paired bounds it won once and lost ten times. Median
bounds weakened on `k16x240b` in the original and reversed layouts
and on `neos-4736745-arroux` in reverse. No median bound improved.

Only the final build reported times to gap targets. Fifteen runs
per layout reached each target before the deadline. The medians
below are conditional on reaching the target. Timing differences
at this scale do not establish a faster build.

| Layout | 10% | 1% | 0.1% | 0.01% |
| --- | ---: | ---: | ---: | ---: |
| Original | 102 ms | 129 ms | 201 ms | 235 ms |
| Reversed | 102 ms | 134 ms | 169 ms | 231 ms |
| Seed 741607 | 103 ms | 140 ms | 174 ms | 200 ms |

To repeat, use the local build command above once per layout and add
both order arguments for `reverse` and `741607`. Save each table in
a separate file. To regenerate the [domain inventory](results/climb/mip-families.tsv)
and validate the three tables, run the following from the repository root.
The inventory reads the frozen inputs and the 72 compact model archives.

```sh
mise exec -- uv run --no-project scripts/report_miplib_progress.py inventory
mise exec -- python3 scripts/report_miplib_progress.py orion \
  original.tsv reverse.tsv 741607.tsv --combine > combined.tsv
mise exec -- python3 scripts/report_miplib_progress.py orion combined.tsv
```

### Matched node limits for the two weaker bounds

The [160 calls](results/repair/frozen-nodes.tsv) compare jkopt at
`1c9a633` and `570d4bc` on the same host and all three layouts.
For each model and layout we took the ten historical one-second node
counts. We used 80% of the smallest count and the median count,
rounding down. Each cell below covers five pairs that reached the
stated limit. All 12 median costs matched. The table shows the change
in median bound in the minimization direction.

| Model | Layout | Node limits | Lower cap | Higher cap |
| --- | --- | ---: | ---: | ---: |
| `k16x240b` | Original | 1,425 and 1,813 | +0.354 | +0.812 |
| `k16x240b` | Reverse | 1,565 and 2,078 | +0.864 | +0.617 |
| `k16x240b` | Seed 741607 | 1,536 and 1,938 | +0.985 | +0.267 |
| `neos-4736745-arroux` | Original | 558 and 770 | 0 | 0 |
| `neos-4736745-arroux` | Reverse | 652 and 829 | +6,725,752 | 0 |
| `neos-4736745-arroux` | Seed 741607 | 571 and 721 | 0 | 0 |

Across the 60 pairs, costs improved once, tied 58 times and worsened
once. Bounds improved 34 times, tied 23 times and weakened three
times. The [cost grid for flows](regressions.md#cost-bounds-for-flows-and-time-differences)
explains the median rounding on `k16x240b`. The larger gain on
`arroux` depends on how many cut rounds fit in the root time budget.

All 120 initial calls used a three-second ceiling. On the reversed
and shuffled `arroux` models, all 40 calls ran 19 cut rounds and
timed out at 20 nodes. For those four comparisons we repeated the
test with a 1.4-second ceiling. All 40 new calls completed their
node budgets with nine or ten cut rounds. The table uses these
repeats. The file retains both series. No call proved optimality.

Run the following once for each layout and again with `--median`.
For the second series use `--seconds 1.4` and omit `k16x240b`.

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/orion-local.tsv \
  --panel orion --names k16x240b neos-4736745-arroux --seconds 3
```

Omit the order flag for the original layout. Use `--order reverse`
or `--order 741607` for the other two.

### Finishing the current relaxation on `iis-glass-cov`

At one second, [five original-order pairs](results/repair/second/orion-local.tsv)
gave a median bound of 14.03847 on `1c9a633` and 14 on `cff2f1c`.
Both medians were measured at 50 nodes. The count includes the
relaxation in progress when the clock stops.

We repeated [five pairs at each of two caps](results/repair/cover-nodes.tsv)
with a three-second ceiling. All 20 calls reached the node limit
with the same cost of 25 and bound of 14.04776605770806. The two
builds thus agree at both completed work limits. Neither closed the
gap. Set `before` and `after` to the release CLIs for `1c9a633`
and `cff2f1c`. Use `--node-limit 50` for the second run.

```sh
mise exec -- uv run scripts/check_miplib_nodes.py "$before" "$after" \
  benchmarks/results/climb/orion-local.tsv --panel orion \
  --names iis-glass-cov --node-limit 49 --seconds 3 --rounds 5
```

## Variable freight rates on the shuffled network

The [third replay](regressions.md#third-full-replay) improved the
one-second cost on `k16x240b` with shuffle 741607 but lowered the
median bound from 7,775.28 to 7,771. We used this case for development.
The [new freight calculation](freight.md) closed the gap at 11,393
in all 75 comparisons across three orders and five limits. The
original manifest and earlier measurements remain unchanged.

## Pricing both sides of a cover split

The fifth replay had a weaker median bound on `iis-glass-cov` in the
original order. This case also informed development. The
[cover search](covers.md) reached a cost of 21 and a bound of 16 at
one second in all 15 trials across the three orders. On the original
layout the earlier median cost was 25 and the bound was 14. The
gap fell from 44% to 23.81%. The cost matches the published value,
but proving it remains open.
