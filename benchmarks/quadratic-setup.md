# Quadratic solver setup and iteration costs

In the [sixth replay](regressions.md#sixth-full-replay) all 138
quadratic programs passed the KKT check in every round. The total
time fell, but the three large `cvxqp` models and `liswet1` through
`liswet11` were slower than `1c9a633` in five successive comparisons.
The following trials use one Apple M5 Pro CPU thread, f64 and
release builds with `direct,threads`.

## Assembling the banded system

Before a general solve, the automatic solver tries a banded system on
sparse problems with few constraints. Its matrix has block rows
`[H Aᵀ]` and `[A 0]`. The Hessian rows arrive sorted and every column
of `Aᵀ` follows them, so `f5d3637` writes the rows directly in CSR
order. It drops explicit zeros, validates the completed matrix and
retains the original bandwidth and factorization checks. The same
routine serves diagonal metrics in the sparse nonlinear solver.

The [first screen](results/repair/qp/selectors.tsv) rotated seven
binaries over ten models for seven rounds. The
[second](results/repair/qp/ordering.tsv) covered all 12 `liswet`
cases and six `cvxqp` cases for eight rounds. Both used the automatic
method, a two-second limit and 1e-8 tolerance. All 1,066 calls
passed. Iterations, residuals and objective errors matched for each
model. Cells show the median percentage change in the sum of setup
and solve times for a round, paired against `77aab08`.

| Label | Change from `ridge` (`77aab08`) | Ten models | Eighteen models |
| --- | --- | ---: | ---: |
| `base` | Older baseline `1c9a633` | −1.87% | −1.36% |
| `newband` | Pack sorted rows, retained in `f5d3637` | −2.17% | −2.71% |
| `view-band` | Read both blocks again on each pass through the matrix | −0.14% | |
| `order-band` | Check bandwidth on the original blocks and pack only if eligible | | −1.88% |
| `offsetqp` | Include the fixed quadratic offset in the centered cost | −0.06% | |
| `reflectqp` | Use each reflected row product immediately | −0.18% | |
| `rowqp` | Both changes to split PDHG | −0.36% | |

Reading the blocks on demand cut setup on the large `cvxqp` cases,
but slowed `liswet1` and `liswet7` by 32%. Checking bandwidth first
avoided most of this cost. Packing the rows once was fastest across
the wider panel.

## Full controls for the assembly change

Five alternating rounds paired `77aab08` with `f5d3637`. The first
two columns of times are medians of round totals. The change is the
median of the five paired changes. The model counts compare individual
five-round medians.

| Panel | Before | After | Change | Faster / tied / slower |
| --- | ---: | ---: | ---: | ---: |
| [91 LPs](results/repair/qp/netlib.tsv) | 2.574 s | 2.564 s | −0.32% | 61 / 0 / 30 |
| [138 QPs](results/repair/qp/maros.tsv) | 1.815 s | 1.799 s | −1.10% | 68 / 5 / 65 |
| Nine `cvxqp` cases | 342.67 ms | 338.65 ms | −1.57% | 7 / 0 / 2 |
| Twelve `liswet` cases | 164.72 ms | 153.79 ms | −6.66% | 12 / 0 / 0 |

All five QP round totals fell. The largest slowdown on an LP was
2.76 ms on `pilot87`. No QP slowed by a millisecond. Five pairs
per model gave 2,290 calls with identical non-timing fields.
All KKT checks passed at 1e-8. Both builds still missed the
archived costs on 46 QPs per round.

One more run per model compared all 1,671,971 exported coordinates.
The [iteration counts and point digests](results/repair/qp/points.tsv)
matched. The [rational check on `liswet8`](regressions.md#linear-and-quadratic-controls)
returned the same interval on both builds.

On [fresh networks](results/repair/qp/networks.tsv), all 960 calls
passed at both tolerances. The 480 pairs matched in iterations, cost,
residuals and reference error. Median paired changes for automatic
selection were +0.70%, −2.61% and −0.34% at 32, 128 and 512 nodes.
Explicit split PDHG changed by less than 1% in each group.

## Reproduction

Save `netlib`, `maros` and `trace` under `$before` and `$after`
at the two revisions. Use the [full LP and QP commands](regressions.md#repeating-the-lp-and-qp-checks).
For the point checks, run the two commands below in each directory,
using an empty output directory per worker. Hash every line of each
TSV after the initial elapsed time with SHA-256. Compare the iteration
counts on standard output as well.

```sh
mkdir lp-points qp-points
./netlib --tier 2 --method auto --tolerance 1e-8 --time-limit 5 --points lp-points
./maros --max-nnz 1000000000000 --method auto --tolerance 1e-8 --time-limit 2 --points qp-points
```

Run the network checks from the repository root.

```sh
mise exec -- uv run --no-project scripts/check_network_optima.py \
  --kind qp --seed 772314 --rounds 5 "$before/trace" "$after/trace"
```

## Updating the direct solver

A proximal ADMM step solves the cached linear system, projects the
bound variables and relaxes the primal point. The projection uses
the just-solved step. The previous loop alternated projections and
updates of the point. In `9730789` the two operations run in separate
loops so the dense update can stream over adjacent elements. The
curvature correction also walks the diagonal and point together.

The [first seven rounds](results/repair/qp/direct-steps.tsv) tried
four edits on `band1` (`f5d3637`). Fusing curvature and objective
updates (`fuse-rhs`) slowed all three large `cvxqp` cases. Iterating
over the input slices together helped the curvature correction
(`zip-rhs`) and the project-and-relax loop (`update-x`). Doing the
same in the objective update (`private-rhs`) gave little benefit.
The earlier `ridge` and `base` builds ran alongside these trials.

[Ten further rounds](results/repair/qp/direct-combinations.tsv)
compared these changes on the medium and large `cvxqp` models.
All 654 calls across the two screens passed. The same-model
non-timing fields matched. The percentages below compare paired
round totals with `f5d3637` in the ten-round comparison.

| Build label | Curvature inputs | Projection and relaxation | Change |
| --- | --- | --- | ---: |
| `stage-x` | Indexed | Separate loops | −0.91% |
| `update-x` | Indexed | Together, zipped | −1.32% |
| `pair-x` | Zipped | Together, zipped | −1.93% |
| `staged-pair` | Zipped | Separate loops | −2.19% |

Five alternating rounds paired `f5d3637` with `9730789` at the
same limits as the [assembly controls](#full-controls-for-the-assembly-change).

| Panel | Before | After | Change | Faster / tied / slower |
| --- | ---: | ---: | ---: | ---: |
| [91 LPs](results/repair/qp/direct-netlib.tsv) | 2.564 s | 2.566 s | +0.02% | 39 / 0 / 52 |
| [138 QPs](results/repair/qp/direct-maros.tsv) | 1.808 s | 1.805 s | −0.22% | 55 / 15 / 68 |
| Nine `cvxqp` cases | 338.84 ms | 332.17 ms | −2.27% | 6 / 1 / 2 |

Every earlier [point digest and iteration count](results/repair/qp/points.tsv)
matched across both builds, as did verification, residuals and
objective errors. No LP or QP median rose by a millisecond. The
three large medians fell on `cvxqp1_l` (142.47 to 137.81 ms),
`cvxqp2_l` (43.96 to 42.15 ms) and `cvxqp3_l` (90.78 to 89.78 ms).
All 960 [network calls](results/repair/qp/direct-networks.tsv)
passed again with unchanged metrics apart from timing. No size and
method combination moved by 1% in median paired time.

## Split PDHG

Two changes reduce work on every iteration. At `2c3e1a5` each
restart adds the fixed quadratic offset to the new centered cost.
At `2d9c897` each row product goes straight into the auxiliary update,
removing a vector with one element per column.

The [pilot](results/repair/qp/split-pilot.tsv) used explicit PDHG
with the same labels as the [assembly screen](#assembling-the-banded-system).
On six nondiagonal QPs at 1e-8, the changes reduced median paired
time by 2.18% and 2.26% separately and 4.41% together against
`77aab08`. The next comparison ran against `9730789` after the direct
solver changes. The offset alone took 1.59% less time at
[1e-6](results/repair/qp/offset-6.tsv) and 1.88% less at
[1e-8](results/repair/qp/offset-8.tsv). One median on `cvxqp2_s`
rose by 0.015 ms at 1e-6.

The final comparison rotated all three builds for ten rounds.
Times are median totals per round in ms, including setup.
The last column compares the first and last builds in each round
and takes the median. All six model medians fell at both tolerances.
All 750 calls across the three experiments passed with identical
iterations, residuals and reference errors within each comparison.

| Tolerance | `stepx` (`9730789`) | `priceoffset` (`2c3e1a5`) | `reflectrow` (`2d9c897`) | Both changes |
| --- | ---: | ---: | ---: | ---: |
| [1e-6](results/repair/qp/split-6.tsv) | 201.82 | 197.70 | 194.29 | −3.59% |
| [1e-8](results/repair/qp/split-8.tsv) | 248.61 | 243.68 | 239.14 | −3.67% |

The [macOS allocation trace including setup](results/repair/qp/split-setup.tsv)
showed one fewer allocation on each input. Peak live bytes fell from
54,556 to 53,732 on `cvxqp1_s` and from 472,040 to 464,016 on
`cvxqp2_m`. The [solve-only trace](results/repair/qp/split-solve.tsv)
matched in counts and bytes. Use the [split commands](hillclimb.md#split-pdhg-on-quadratic-programs)
with ten rounds and the three `label=path` arguments in table order.
Use the first and last binaries for the heap traces.

## All 83 nondiagonal QPs

To check the two split changes on the full panel, we ran
[all 83 cases](results/repair/qp/split-full.tsv) in five paired rounds.
The earlier build (`before` or `stepx`) is `9730789`. The later one
(`after` or `finale`) is `4dc4c76`. We requested PDHG explicitly and
used one CPU thread. Verification includes setup, iteration time and
a separate KKT calculation in original units.

| Trials | Before | After | Median paired change |
| --- | ---: | ---: | ---: |
| 83 models per round | 13.562 s | 13.276 s | −2.15% |
| 68 common passes per round | 5.615 s | 5.334 s | −5.00% |

Times are medians of five round totals. Individual medians fell on
69 cases and rose on 14. Both builds passed the same 340 of 415
calls. Every pass matched on iterations and independently checked
residuals. In ten passing calls per build, the cost differed from
the archive by more than 1e-6.

The same 15 cases hit the half-second limit in every round. The
maximum independently checked residual fell in 56 of 75 pairs,
tied in 11 and rose in eight. All five increases on `qscsd8` and
three on `qship12l` came with more completed iterations.

At the [101 distinct model and iteration pairs](results/repair/qp/split-stops.tsv)
observed across all 150 timeout calls, the two CLIs reported identical
objectives, dual estimates, primal and dual errors, gaps and restart
counts. This includes all 13 stopping points on `qscsd8` and `qship12l`.
The timed calls stopped at different iterations along the same sequence.
The values at the matching caps are the solver's own residuals. Every
one also matched the corresponding timed solver measurement after
rounding to the harness precision.

To repeat the check, take each distinct `name` and `iterations` from
the `TimeLimit` rows in the panel. Run both release CLIs at that cap.
The expected status is `IterationLimit` and the exit code is 1.

```sh
"$binary" solve ".cache/benchmarks/maros/$name.qps" \
  --method pdhg --tolerance 1e-6 --threads 1 --precision f64 \
  --iteration-limit "$iterations" --time-limit 5
```

On [fresh network QPs](results/repair/qp/split-networks.tsv), the
same pair of builds passed all 960 checks, including the cost against
a known optimum. The 480 pairs matched on all fields except the build
and time. With 32, 128 and 512 nodes, median paired time changed by
−1.74%, −1.39% and −1.62% in explicit PDHG and by −0.64%, +0.20%
and −0.05% in automatic mode. The automatic results give little
reason to change dispatch.

Use release builds with `direct,threads`. For the panel supply the
`maros` harnesses, and for the networks supply `trace`. Build 0 is
the earlier revision and build 1 is the later revision.

```sh
mise exec -- uv run --no-project scripts/compare_qp_splitting.py \
  before="$maros_before" after="$maros_after" --method pdhg \
  --subset nondiagonal --tolerance 1e-6 --time-limit .5 --jobs 1 --rounds 5
mise exec -- uv run --no-project scripts/check_network_optima.py \
  --kind qp --seed 370767 --rounds 5 "$trace_before" "$trace_after"
```

## Ten additional rounds on selected models

The [five full rounds](regressions.md#linear-and-quadratic-controls)
showed both large gains and small increases. We repeated five LPs
and eight QPs, including the slowest regressions in absolute time.
In the [260 calls](results/repair/qp/ten-rounds.tsv), `before` means
`1c9a633` and `after` means `4dc4c76`. Each model alternated which
build ran first. Both columns of times give medians in milliseconds
including setup. The last two columns give median changes within pairs.
The instruction count from `/usr/bin/time -l` covers the whole process,
including input and the export of each solution.

| Model | Before (ms) | After (ms) | Time | Instructions |
| --- | ---: | ---: | ---: | ---: |
| `pilot87` | 565.839 | 569.280 | +0.61% | +0.74% |
| `80bau3b` | 52.951 | 53.656 | +1.42% | +0.18% |
| `fit2p` | 73.678 | 73.784 | −0.09% | +0.61% |
| `pilot` | 217.426 | 217.835 | +0.21% | +0.44% |
| `dfl001` | 854.452 | 711.482 | −16.73% | −4.29% |
| `cvxqp1_l` | 139.244 | 136.382 | −2.10% | −3.84% |
| `cvxqp2_l` | 43.141 | 41.519 | −3.60% | −5.80% |
| `cvxqp3_l` | 89.126 | 88.802 | −0.33% | −1.80% |
| `liswet1` | 3.523 | 2.711 | −22.63% | −6.03% |
| `liswet7` | 3.507 | 2.707 | −22.74% | −6.04% |
| `liswet8` | 7.468 | 6.622 | −11.63% | −4.63% |
| `qship04l` | 3.441 | 3.555 | +3.40% | +1.58% |
| `qshell` | 59.108 | 59.285 | +0.32% | +0.09% |

All 260 calls passed the solver's residual checks at 1e-8. On
`dfl001` the iteration count fell from 35 to 34 and the exported
point changed. Every other case had identical iteration counts,
residuals and point digests. Both builds still missed the archived
cost on `cvxqp3_l`, `liswet8`, `qship04l` and `qshell`.

Use the same automatic harnesses and limits as in the full comparison.
Run each once per model per round with `--only` and `--points`. Take
the first line of the output point file as elapsed seconds and compare
the SHA-256 digest of the remaining lines.

## Reusing PDHG buffers

At `d08f2a7` the solver converts each candidate back to original units
in place. On restart, the old Hessian product can hold the shifted
cost. Without cones the old row activities can also hold the price
shift. Cones still need both arrays at once.

Against `4dc4c76` this saved two allocations in both
[setup plus solve](results/repair/qp/buffer-setup.tsv) and the
[solve alone](results/repair/qp/buffer-solve.tsv). The table includes
setup. Both runs took 844 and 830 iterations respectively.

| Model | Allocations before | After | Peak live bytes before | After |
| --- | ---: | ---: | ---: | ---: |
| `cvxqp1_s` | 130 | 128 | 53,732 | 52,532 |
| `cvxqp2_m` | 161 | 159 | 464,016 | 454,016 |

Five paired rounds in automatic mode kept all 455
[LP passes](results/repair/qp/buffer-netlib.tsv) and 690
[QP passes](results/repair/qp/buffer-maros.tsv). The same 46 QPs
missed the cost reference in every round. All 1,671,971 exported
coordinates matched the [earlier digests](results/repair/qp/points.tsv).
Median paired total time changed by −0.30% and −0.10% respectively.
The evidence for this change is the lower allocation count.

We also compared [full cone iterates](results/repair/qp/buffer-cones.tsv)
on nine chains and six other models in both precisions. We set the
`cblib` harness iteration limit to 128, used CPU PDHG with tolerance
1e-6 and allowed 20 seconds. The 30 pairs matched in status, residuals,
objective and every exported coordinate. Each digest excludes the
elapsed time on the first line. The [network checks](results/repair/qp/buffer-networks.tsv)
at seed 370767 passed all 960 calls. The two builds agreed on every
result field apart from elapsed time.

## Prices at a limit

The [earlier replay](#all-83-nondiagonal-qps) showed how an extra
batch of split PDHG iterations could reduce primal error and leave
worse prices. At `c52d0b3` double-precision CPU split PDHG can
compare the current prices with those from the start of the last
epoch. This happens only at a time or iteration limit when the dual
residual has grown. Both candidates use the final primal vector.
The solver accepts the earlier prices only if they lower the dual
residual and increase neither the normwise dual error nor the gap.

This costs at most one extra KKT evaluation, included in solve time.
It uses existing buffers, keeps the limit status and leaves the last
iterate available for the next solve. The comparison below uses
`4dc4c76` (`before` or `finale`) and `c52d0b3` (`after` or
`centerprices`), including [buffer reuse](#reusing-pdhg-buffers).

### Holding iterations fixed

In the [CLI replay](results/repair/qp/price-stops.tsv) of the
previous 101 stopping points, 13 improved and 88 tied. All objectives,
primal residuals, iteration counts and restart counts matched.
The table shows median values of the largest independently checked
primal residual, dual residual and gap. Each distinct iteration limit on a model
counts once.

| Model | Limits | Before | After |
| --- | ---: | ---: | ---: |
| `qscsd8` | 8 | 5.2445e-4 | 4.3927e-5 |
| `qship12l` | 5 | 5.6748e-3 | 2.9005e-3 |

### Half-second runs

The [five paired rounds](results/repair/qp/price-full.tsv) on the
same 83 nondiagonal QPs retained all 340 of 415 passes. Every common
pass kept its iteration count, independently checked residuals and
reference error. Ten passing calls per build still missed the
archived cost by more than 1e-6. Median paired time including setup
rose 0.10% overall and 0.24% on shared passes. The median time over
the deadline among timeouts rose from 8.42 to 8.51 ms including setup
and from 0.76 to 0.94 ms for the solve alone.

The same 15 models timed out every round. The largest independently
checked residual improved in 33 pairs, tied in 19 and rose in 23.
All ten pairs on `qscsd8` and `qship12l` improved. Their medians
fell by 90% and 55% respectively. Twenty of the 23 worse results
came with fewer iterations and three with more.

We replayed [every distinct iteration limit](results/repair/qp/price-stop-points.tsv)
from both timed comparisons. Their 300 timeouts gave 192 pairs on
15 models. All 192 pairs returned the same primal vector and objective.
At equal work, the maximum residual fell at 15 limits on `qscsd8`,
eight on `qship12l` and one on `qship12s`. The other 168 tied.
None of the independent primal residuals, dual residuals or gaps
rose. This includes all 23 cases where the later timed run had a
larger residual.

Use the [Maros iteration limit](maros.md)
from `754a227` with both revisions. Pass `--only` and `--iteration-limit`
from each row of the table and allow five seconds to reach the cap.
We ran `verify_maros.check` on each export. The two digests cover
the named primal and dual lines separately, including line endings
and excluding elapsed time. The `previous_timeouts` and `current_timeouts`
columns count observations per limit across both builds in each study.

### Other checks

The [91 LPs](results/repair/qp/price-netlib.tsv) and
[138 QPs](results/repair/qp/price-maros.tsv) passed in all five
automatic rounds at 1e-8. Both builds matched the
[point digests](results/repair/qp/points.tsv) again, including all
1,671,971 coordinates. The same 46 QPs missed the archived cost in
each round. Median paired total time changed by −0.32% for LPs and
+0.01% for QPs. The [960 network runs](results/repair/qp/price-networks.tsv)
passed with identical results apart from time. Ten rounds on six
smaller QPs kept all 240 passes across both builds, with paired time
up 0.21% at [1e-6](results/repair/qp/price-6.tsv) and 0.55% at
[1e-8](results/repair/qp/price-8.tsv).

### Rejected alternatives

- [Saving the whole point](results/repair/qp/prior-points.tsv)
  with the smallest solver residual made all five independent
  residuals worse on `qship12l`. Here `inplace` denotes the buffer
  change alone, `savebest` the whole-point rule alone and `inbest`
  the two together against `finale`.
- [Ranking points by normwise residual](results/repair/qp/prior-norms.tsv)
  improved 44 timeout results, tied 12 and worsened 19. On `cvxqp3_l`
  the median relative cost error rose from 1.07e-5 to 1.05e-3.
- [Saving prices by dual error and gap](results/repair/qp/prior-prices.tsv)
  improved 25 timeout results, tied 23 and worsened 27. Both full
  comparisons here include the buffer change and kept all 340 passes.
