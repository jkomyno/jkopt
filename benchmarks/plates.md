# Plate loads, exact bounds and sparse Newton performance

The [follow-up](packing-and-plates.md#independent-bounds-on-the-180-grids)
extends the interval file to both 180 grids. The results below describe
the original six-grid audit and its historical verification rules.

The archived objectives for six CBLIB plate models lie outside the
[checked intervals](results/plates/bounds.tsv). Three of the models
have an exact optimum of zero even though several solvers report values
near −0.94. The discrepancy survives parsing the coefficients as exact
decimals and as binary64 numbers.

This study compares `bb025e4` and `900cf8f` on an Apple M5 Pro running
macOS, using the release CBLIB harness with `direct`, automatic selection,
CPU binary64 and one solver thread. Builds, traces and some experiments
overlapped. Treat timings as local measurements. The solver uses only the
input matrix. The benchmark separately applies bounds by archive SHA-256.

## How the score changed

At 1e-6 and 0.5 seconds the [41-model comparison](results/plates/panel.tsv)
gave 21 to 23 numerical passes and **20 to 23 verified solves**. The earlier
build passed the residual tests at the wrong objective on `nql30`. The new
build gained that model, `nql60` and `nql90`, retaining all other passes.
The shifted geometric mean fell from 0.2619 to 0.2247 seconds with a
ten-second shift and misses charged at the deadline.

The [tight comparison](results/plates/tight.tsv) at 1e-8 and 35 seconds
gave eight numerical passes each and five to eight verified solves.
Both builds solved `nql180` in this run. The [earlier timeout](recovery.md#conic-loads)
remains part of the record. Neither 180 grid has an independent enclosure here.

- `kkt_pass` requires success within budget and primal, cone, dual and
  relative gap errors at or below tolerance in the original CBF units.
- `bound_error` is the distance from the reported objective to the binary64
  interval divided by one plus the magnitudes of the objective and nearest
  endpoint. A blank means no independent bound was applied.
- `verified` also requires this error to pass when available. `objective_error`
  continues to compare against the original archive. Historical files
  retain their historical definition of verification.

The [peer run](results/plates/peers.tsv) used the same six bounded models
at 1e-8 with five seconds each. ECOS 2.0.14 passed the numerical check on
all six and the interval check on the three QSSP models. Clarabel 0.11.1
and SCS 3.3.2 had no full passes at this target. jkopt passed all six
in the tight run, each in under 0.31 seconds. The different deadlines
and selected inputs limit any general solver ranking.

## Why three loads are zero

Write the homogeneous balance equations as
`Bx + Fw + at = 0`, with each block of x in a unit ball and w free.
If a combination z satisfies `zᵀ[B F] = 0` and `zᵀa ≠ 0`, then t must
be zero. Setting the tails, free variables and load to zero and the heads
to one attains it. The multipliers that isolate the load can be enormous.
On `nql30`, one combination of decimal rows leaves only `1.8e-10 t = 0`.
Small residuals on the individual rows can therefore hide a large error in t.

The solver uses four inverse iterations with the initial regularized
factor to propose short integer weights. A second combination uses the
signs of the largest weights. An exact cross-product test on the binary
grid checks that the two combinations are proportional on every other
column and independent on the load. Unrepresentable coefficients, overflow
or a failed guess leave the normal solver available. A proved zero gets
both the original KKT test and a compensated stationarity check. If its
prices fail, the solver keeps the proved primal point and reports a
numerical failure. The search is incomplete for more general dependencies.

The [independent replay](../scripts/audit_plate_bounds.py) uses the prices
to suggest integer ratios, derives the correction again with fractions,
checks every column and tests the point on the original equalities and
cones. This establishes zero on `nql30`, `nql60` and `nql90`. On `nql180`
the analogous combination cancels the load too and implies no such result.

[Changing coefficients](results/plates/controls.tsv) by at most 2.4e-12
to the nearest multiple of 0.5 gave numerical objectives −0.94602849,
−0.93505294 and −0.93138316 respectively. These are different problems.
The archive stays unchanged. In a separate change of units, multiply
each equality and each complete cone by a positive power of two using
exponents from −8 to 8 or −20 to 20. After mapping prices back, the new
solver passed all eight scaled tests at 1e-8 in two seconds each. The
baseline timed out on all eight. All [18 permutations](results/plates/permuted.tsv)
passed too. For each of the six bounded models, reset NumPy's default
generator to 9731, 9732 or 9733, permute the first equality block then
all variable columns, and invert both permutations before scoring.

## Bounding QSSP

For these models F is absent. Normalize the balance multiplier y by
`aᵀy = 1`. The negative sum of the three-coordinate block norms of
`Bᵀy` is a lower bound on t. The checker uses rational products and
rounds each square root up with integer arithmetic.

For an upper bound the checker constructs a right inverse with a
bounded norm. Sparse LU proposes P on a grid of spacing 2⁻²⁶. The checker
streams 64 columns at a time, verifies the error in the rounded B against
both representations and bounds all integer products before multiplying.
It bounds the infinity norm of a matrix by its largest entry magnitude
times the number of columns, or uses the row width for the sparse rounding
error. If `e ≥ ‖I − BP‖∞` and `e < 1`, the geometric series gives a
right inverse `P(BP)⁻¹` of norm at most `‖P‖∞ / (1 − e)`.

Multiplying this bound by the exact maximum balance residual gives a
coordinate correction bound δ. A three-dimensional ball's radius grows
by at most √3 δ, so dividing the corrected tails and t by the larger of
one and the maximum original radius plus 2δ restores feasibility.
The checker rounds endpoints outward. All six QSSP intervals across
the two coefficient representations are narrower than 8e-9. These
are arithmetic checks in Python, separate from the repository's Lean
examples. Checking the dense right inverse on larger grids remains costly.

## Time and memory

The [three process runs](results/plates/process.tsv) per build used 1e-8
and a 60-second limit, reversing order on the second run. Medians use
solve seconds excluding setup and peak process RSS in decimal MB.
The earlier NQL 30, 60 and 90 points fail the objective check.

| Grid | Seconds before | Seconds after | RSS before | RSS after |
| --- | ---: | ---: | ---: | ---: |
| nql30 | 0.151 | 0.0035 | 10.0 | 8.1 |
| nql60 | 1.146 | 0.0167 | 31.1 | 23.6 |
| nql90 | 2.074 | 0.0334 | 62.5 | 54.8 |
| nql180 | 14.277 | 5.383 | 299.1 | 233.3 |
| qssp30 | 0.061 | 0.0288 | 11.5 | 9.4 |
| qssp60 | 0.163 | 0.0959 | 43.7 | 38.6 |
| qssp90 | 0.480 | 0.3135 | 91.1 | 84.9 |
| qssp180 | 3.346 | 2.337 | 326.4 | 353.0 |

The new tangent predictor differentiates the smoothed gradient at fixed
y. With `s = Bᵢᵀy`, `r = sqrt(µ² + sᵀs)` and `g = s/(µ+r)`, its
derivative in µ is `−g/r`. The predictor reuses the Newton factor and
inverse load, projects back onto the normalization plane and takes a
more conservative step with free columns. A cheap gap test skips early
reconstruction. The final unsmoothed check stays mandatory. The QSSP
gaps fell from around 2e-9 to 5e-10. On `nql180` dual error improved,
but primal error rose from 6.92e-11 to 7.59e-11 and gap from 7.55e-9 to
8.85e-9.

Compact indices and reuse of a single scratch buffer for the sparse
pattern reduced allocation counts, cumulative bytes and peak live heap
in all five [complete heap pairs](results/plates/heap.tsv). For example,
`nql60` went from 25,378 allocations to 3,697 and 21.36 to 16.27 MB
peak live heap. On `qssp60` cumulative allocation fell from 421 to 260 MB.
The macOS trace counts malloc events with a pdlp stack frame. It excludes
parsing and anonymous VM. Incomplete `qssp90` traces were discarded.

The `qssp180` RSS regression of 26.6 MB reproduced in a separate run.
An earlier version with individual column buffers used about 320 MB
on that grid but needed many more allocations on smaller grids. Reserving
block entries up front and separating scratch storage from the scatter
indices each left RSS above 352 MB. Measure the large grid's allocation
lifetimes before changing the pattern builder again.

## Replay

Build the two harnesses at the revisions above with
`mise exec -- cargo build --locked --release --features direct --bench cblib --message-format=json`.
Save the reported executables as `$before` and `$after`. With the pinned
archives in the [CBLIB cache](../scripts/fetch_cblib.py), run

```sh
mise exec -- uv run scripts/audit_plate_bounds.py "$after"
mise exec -- uv run scripts/audit_plate_bounds.py "$after" --controls "$before"
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --time-limit 0.5 --tolerance 1e-6
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --time-limit 35 --tolerance 1e-8 --only nql30 nql60 nql90 nql180 qssp30 qssp60 qssp90 qssp180
mise exec -- uv run scripts/compare_cblib.py --solvers clarabel ecos scs --time-limit 5 --tolerance 1e-8 --only nql30 nql60 nql90 qssp30 qssp60 qssp90
```

To exercise large independent factors, apply two row scalings and
two radius changes to each of `qssp90` and `qssp180`. This extra
suite uses a ten-second limit per solve and tolerance 1e-8. It
checks each exported point after undoing the change of units.

```sh
mise exec -- uv run --no-project scripts/audit_plate_bounds.py "$after" --large-controls "$before"
```

For the linked disks in `nql180`, repeat those four transformations
with a 35-second limit and the same tolerance. Its coefficients already
match the exact half units, so rounding them would repeat the original.

```sh
mise exec -- uv run --no-project scripts/audit_plate_bounds.py "$after" --linked-controls "$before"
```

For each change of units, both the submitted and restored points
must pass the residual checks. The archived interval applies only to
the restored point. The table shows the restored residuals and reports
a failed `kkt_pass` if either check fails. For fresh row multipliers
append `--scale-seed 936047` or `--scale-seed 380572` to any control
command. The default seed is 42. The radius and rounding cases stay
the same across seeds.

To compare the points retained on timeout, apply the same changes to
both 180 grids with a half-second limit. Compare primal, cone and dual
errors as well as the objective gap. Keep every timeout in the count.

```sh
mise exec -- uv run --no-project scripts/audit_plate_bounds.py "$after" --partial-controls "$before"
```

For heap traces save the first result of `compare_cblib.jkopt_input`
for each model as a text file. Pass those paths to
`mise exec -- python3 scripts/netlib_heap.py "$before" "$after" --cblib --only`.
For RSS, run each harness under `/usr/bin/time -l` with that input path,
`--method auto --precision f64 --device cpu --tolerance 1e-8 --time-limit 60`
and a temporary `--point` path.
