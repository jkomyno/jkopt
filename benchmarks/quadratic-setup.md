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
