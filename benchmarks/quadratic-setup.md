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
