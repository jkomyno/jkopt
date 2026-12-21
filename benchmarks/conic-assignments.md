# Native conic assignments

On the [41 pinned CBLIB models](cblib.tsv), automatic CPU selection went
from **10 to 18 verified solves** at `1e-6` and 0.5 s. It retained every
previous pass. All eight schedules timed out before the change. They
now pass in both input orders. The [paired results](results/conic-assignments.tsv)
include the residuals and gaps at cutoff for all 23 remaining timeouts.

This was a development panel on an Apple M5 Pro, with one solver thread
and f64. We compared `e1cb75b` with `0ee1899`. We alternated binary order by case
for one full sweep. The shifted geometric mean with a 10 s shift and a
0.5 s charge per failure fell from 378.4 to 281.4 ms. A timeout gives
no completion time for computing a speedup.

## Scheduling results

The [native repeats](results/conic-assignment-trials.jsonl) cover six
trials at `1e-6` and two at `1e-8` per input and order. The table shows
medians at `1e-6` in milliseconds. Reordering reverses blocks and linear
coordinates while preserving the order inside each Lorentz cone.
The last column shows the larger exact interval width across the two
orders from a separate run at `1e-11`.

| CBLIB input | Original ms | Reordered ms | Absolute width |
| --- | ---: | ---: | ---: |
| sched_50_50_orig | 1.60 | 1.65 | 2.01e-8 |
| sched_50_50_scaled | 1.61 | 1.63 | 5.92e-12 |
| sched_100_50_orig | 5.73 | 5.79 | 8.49e-7 |
| sched_100_50_scaled | 5.72 | 5.80 | 3.24e-10 |
| sched_100_100_orig | 8.10 | 8.48 | 6.51e-6 |
| sched_100_100_scaled | 7.71 | 8.84 | 2.70e-10 |
| sched_200_100_orig | 12.08 | 12.45 | 8.04e-7 |
| sched_200_100_scaled | 12.23 | 12.54 | 2.66e-10 |

All 144 native runs passed the [independent CBF checks](../scripts/compare_cblib.py)
for linear rows, cones, dual feasibility and relative gap. The measured
solver time includes setup and solve. Conversion, process startup, point
transfer and independent checks are outside that timer.

On the same eight schedules, the [separate peer sweep](results/conic-assignment-peers.tsv)
at `1e-6` and 0.5 s recorded six success claims from Clarabel 0.11.1,
one from SCS 3.3.2 and four from ECOS 2.0.14. Each passed only
`sched_50_50_scaled` under the common check. These are eight related
development inputs and a single peer trial. Reordering and repeating
them add no independent models.

## Reduction and safeguards

The [Rust trial](../src/pdlp/conic/assignment.rs) recognizes disjoint
nonnegative unit sums, a linear lower bound on the objective variable
and one of two cone encodings. It inspects coefficients and incidence.
For loads `z = Bx` and `w = t - cᵀx`, the direct cone `(1+w, 1-w, z)`
gives `w ≥ ‖z‖²/4`. Two cones `(h,z)` and `(u,v,h)` with `u+v=1` and
`u-v=2w` give `w ≥ ‖z‖²/2`.

The reduced problem minimizes the maximum of a linear and a convex
quadratic cost. The trial bisects the price of the quadratic between
zero and one. For each price, sparse exchanges move mass within a group.
A full pass finds the cheapest choice in every group and a lower bound
from the tangent. Between full passes the solver works on the active
choices plus one candidate per group. When loads overlap it subtracts
the columns before squaring. A regression with loads 1000 and 999
previously exhausted 500 ms using a conservative curvature bound. The
directional calculation solves it in two passes.

At tight tolerances, large terms in an equality can cancel. When the
quadratic alone carries the price and the estimated roundoff exceeds
the tolerance, the trial also checks weights rounded to a binary grid.
It preserves each unit sum and the original dual prices. Failed rounding
leaves the unrounded candidate available. Every success must pass the
ordinary original-model KKT check. The trial shares the existing half
budget for structural attempts. Unsupported or rejected models fall
back to PDHG. Explicit PDHG and GPU selection are unchanged.

## Independent rational replay

The [replay script](../scripts/replay_socp.py) reconstructs witnesses from
the native solution. It repairs unit sums on a dyadic grid, rounds the
inner norm upward for nested cones and prices the dual independently.
The [existing verifier](../scripts/exact_socp.py) interprets the original
binary64 data as exact fractions. It checks all primal and dual constraints
and requires an absolute width of at most `1e-5`. It rejected both a
`2⁻¹⁰⁰` primal perturbation and a zero dual on every input in both orders.

All [16 intervals](results/conic-assignment-bounds.jsonl) passed. The two
orders overlap on every model. The largest relative width was `4.85e-12`
using `(upper - lower)/(1 + |lower| + |upper|)`. Native time plus rational
reconstruction and replay ranged from 43 to 429 ms, excluding transfer
and the negative controls. These bounds certify reconstructed witnesses
for the parsed coefficients. They do not prove the Rust implementation
correct or cover all SOCPs.

Only the reference for `sched_100_100_scaled` lies inside its tight interval.
All four unscaled reference objectives exceed feasible upper bounds by
0.000784 to 0.0372, about `2.9e-8` to `6.9e-8` relative. The other scaled
discrepancies are below `1.3e-10` relative. We keep the published values
as a separate comparison and leave the manifest unchanged.

## Recovering a split assignment at a tie

A later change keeps assignments on both sides of the price interval.
For example, minimizing `max(x, 1-x)` on the unit interval requires an
equal split. Weighted minimization away from the tie picks an endpoint.
Once the price interval is narrow, interpolate the two assignments
where the linear cost meets the chord of the quadratic. Convexity makes
that value an upper bound. Use the existing supporting prices for the
lower bound and check the whole point in original units.

The [crossing check](../scripts/check_socp_crossings.py) compares a
two-choice problem with the best of the endpoints, quadratic stationary
point and real crossings. In addition to checking CBF residuals, it
requires `|objective - optimum| / (1 + |optimum|) ≤ 1e-8` and a 100 ms
solve budget. We developed the fix on 120 cases with seed 3109 and
then used seed 942371 for a fresh sample.

| Two-choice sample | Verified | Median iterations | Over 4,096 iterations |
| --- | ---: | ---: | ---: |
| Initial reduction (`0ee1899`) | 998/1,000 | 25 | 94 |
| With interpolation | 1,000/1,000 | 25 | 0 |

Initially case 857 timed out. Case 204 met the residual targets but
missed the separate objective check at `1.55e-8`. They now pass in 50
and 52 iterations respectively. The maximum over all 1,000 cases was
56. Iterations count both structural passes and fallback steps, which
have different costs.

A second panel with seed 42 puts 3 to 40 choices in each of 2 to 100
groups. The two costs sum to twice the number of groups and each group
can split its weight to equalize the costs. All 20 cases passed in 29
iterations. These generated checks exercise a specific degeneracy.
They do not measure performance on arbitrary conic models. Repeating
the 144 public scheduling runs after interpolation reproduced all
non-timing fields, including the exact bounds.

## Next experiments

The closest misses by largest checked error were `nql30` and `nql60`.
At the deadline `nql30` had a linear residual of `2.69e-5` and a dual
residual of `1.75e-9`. On `nql60` the gap was `7.03e-5`, with linear
and dual residuals around `3e-5`. Trace these separately over iterations
and compare scaling and restart choices on the larger family members.
Test the assignment reduction on unseen load patterns and cost scales.

## Reproduce

Use the [pinned corpus](cblib.tsv). For the paired sweep, save the
`cblib` executables built by `mise exec -- cargo bench --locked --bench cblib --no-run`
at the baseline and current revisions as `$before` and `$after`. The
replay script builds the current harness automatically.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mise exec -- uv run scripts/compare_cblib.py --method auto --time-limit .5 --jkopt-pair "$before" "$after"
mise exec -- uv run scripts/compare_cblib.py --time-limit .5 --solvers clarabel scs ecos --only $(awk '/^sched_/ {print $1}' benchmarks/cblib.tsv)
mise exec -- uv run scripts/replay_socp.py --both-orders --tolerance 1e-6 --rounds 6
mise exec -- uv run scripts/replay_socp.py --both-orders --tolerance 1e-8 --rounds 2
mise exec -- uv run scripts/replay_socp.py --both-orders --tolerance 1e-11 --exact
mise exec -- uv run scripts/check_socp_crossings.py --seed 3109 --count 120
mise exec -- uv run scripts/check_socp_crossings.py
mise exec -- uv run scripts/check_socp_crossings.py --ties --seed 42
```
