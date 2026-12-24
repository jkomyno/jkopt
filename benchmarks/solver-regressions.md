# Twenty solver regressions

[All benchmarks](README.md) · [Nonlinear stress results](results/coupling-stress.tsv) · [Independent QP verification](conditioning.md#independent-check-on-published-qps)

The baseline is `10eb187`. Each row describes an observed failure and
the check used to distinguish a better solution from a misleading status.
The tables group related input variations under one numerical issue.

| Check | Baseline passes | Updated passes |
| --- | ---: | ---: |
| Nonlinear stress cases | 0/23 | 23/23 |
| QPs with independent row pairs | 297/378 | 378/378 |
| Boxed ellipsoids | 0/25 | 25/25 |
| Binary models checked by enumeration | 564/1,000 | 1,000/1,000 |
| Signed integer models checked by enumeration | 1,897/2,000 | 2,000/2,000 |

These are targeted regression cases and local generated sweeps. The
published [Maros–Mészáros set](maros.md) provided a separate check.
All 138 returned points passed independent KKT verification at 10⁻⁸
with the automatic method, the `direct` feature and two seconds per
solve. The median relative gap remained 1.36 × 10⁻¹⁴. The published
objective differed by over 1% on `liswet8` alone. Replaying the
[rational checker](../scripts/bound_liswet.py) gave an optimum between
714.470059 and 714.470060 for the pinned file.

## Smooth nonlinear optimization

| # | Failure | Change and check |
| ---: | --- | --- |
| 1 | Adding 10²⁰ to a quadratic hid changes in cost. | On rounded ties, use the Wolfe slope test or an estimate from the endpoint gradients with the actual row penalty. A constant slope alone cannot pass the Wolfe test. |
| 2 | Curvature of 10²⁰ exhausted the line search before the first step. | Use quadratic interpolation when two successive estimates agree after a steep overshoot. Both sizes converged in two steps. |
| 3 | One fixed variable at 10¹³ made ordinary steps look negligible. | Test displacements per coordinate and cap relative changes in derivative probes. Other coordinates now reach the known minimum. |
| 4 | Dense models with 96 or 128 rows stalled with uneven curvature. | Permit up to 256 active rows in the bounded dense Newton projection. Verify row prices, bounds and coordinates on mixed models. |
| 5 | Thousands of overlapping rows exhausted the step budget. | Reuse a band factorization for products in the tangent space. Test up to 32,769 variables and 16,384 rows with three objective shifts. |

Run the [new cases](harnesses/coupling.rs) with the same three-second and
100-step limits as the [coupling suite](coupling.md). The target is the
origin except for the fixed coordinate. Signed row terms vanish on
equalities and are nonnegative on feasible inequalities. The objective
offsets are intentional, so compare coordinates and KKT errors.

```sh
mise exec -- cargo bench --locked --bench coupling -- --stress
mise exec -- cargo bench --locked --bench coupling -- --stress --tight
```

The same harness was compiled against both revisions. Default runs used
10⁻⁸ as the limit for KKT residual, row violation and maximum coordinate
error. The tight run used 10⁻⁹ and a relative step tolerance of 10⁻¹².
The largest coordinate error fell from 0.5 to below 9.61 × 10⁻¹¹.
All 23 cases also passed the tight run with maximum coordinate error
below 5.89 × 10⁻¹². These results measure local convergence.

## Linear and convex quadratic optimization

| # | Failure | Change and check |
| ---: | --- | --- |
| 6 | Contradictory QP rows reached the iteration limit. | Check Farkas separators on the original linear constraints. Changing the rows to allow a feasible point invalidates the proof. |
| 7 | Coupled Hessians hid unbounded directions. | Check Qd = 0 with exact binary arithmetic and reject a ray after increasing one diagonal by a single representable step. |
| 8 | A nearly singular two-variable Hessian exhausted 2,048 iterations. | Extend the band solve to small unconstrained systems. Check both coordinates against the analytic solution. |
| 9 | Large objective offsets hid a positive gap, even returning zero instead of the active solution. | Preserve a positive normalized gap on underflow and reprice independent rows. Recheck after warm starts and cost changes. |
| 10 | Rescaling a constraint changed the QP solution or kept a stale LP point after a row edit. | Normalize coefficients before squaring and restore prices in original units. The LP edit moves x from 5 to 2 across row scales. |

The QP sweep used 8,192 variables, paired sums of one and a target pair
of (0, 1). Nine row scales from 10⁻¹⁸⁰ to 10¹⁸⁰, seven objective scales
from 10⁻⁴⁰ to 10⁴⁰, three offsets and two starting points gave 378 cases.
Each required an optimal status, coordinate error below 10⁻⁸ and a
zero-step repeat solve. Worst coordinate error fell from 1 to below
3 × 10⁻¹⁶.

The independent-row trials apply to automatic method selection.
Explicit PDHG retains its own iteration path. Exact ray checks decline
arithmetic overflow. See the [solver tests](../tests/solver.rs).

## Second-order cones

| # | Failure | Change and check |
| ---: | --- | --- |
| 11 | Rounding an affine coordinate hid a unit violation at 10¹⁶. | Carry the compensated sum into the cone distance check. |
| 12 | An unrelated cost of 10¹² masked an invalid dual multiplier. | Scale dual cone error locally. Reject the point at cost 0 when the optimum is −2. |
| 13 | Long tails lost small squared terms near either projection face. | Compare the compensated difference of squares with the cone boundary. |
| 14 | Extreme magnitudes overflowed cone distances or erased representable projected components. | Rescale before computing distances and narrow only after scaling the projected tail. |
| 15 | A shifted, boxed ellipsoid with 8,192 variables missed the 128-step limit. | Solve for a common step, removing capped axes. Recover the exact objective 4,096 in two passes. |

The ellipsoid sweep used 256 to 131,072 variables and up to 16 independent
cones with a 128-step limit and 10⁻¹⁰ tolerance. The largest absolute
objective error was below 3.64 × 10⁻¹². The ellipsoid trial requires independent axes, constant positive cone
heads and feasible centers. Tests cover [the projection](../src/pdlp/conic.rs)
and [fallback on shared coordinates](../tests/conic.rs).

## Mixed-integer optimization

| # | Failure | Change and check |
| ---: | --- | --- |
| 16 | A large integer coefficient erased the contribution of a continuous variable. | Reduce the spacing of dominant integer weights only when exact arithmetic and variable bounds preserve every integer slice. |
| 17 | Opposite large terms concealed a small residual. | Combine opposite rows before losing the small coefficient. Check both continuous and integer columns. |
| 18 | A switch forced by another constraint still required a finite inactive bound. | Propagate unconditional bounds first and apply or omit the indicator when its state is forced. |
| 19 | A loose finite variable bound gave an unnecessarily large indicator coefficient. | Use the tighter unconditional cap. Check the incumbent and upper bound agree. |
| 20 | Rounding a large indicator coefficient destroyed the active right-hand side. | Introduce a shared complement when needed and recheck in original coordinates. Test both switch states and objective senses. |

The two local enumeration sweeps used seed 78561, a 1,000-node limit
and 10⁻¹⁰ tolerance. Binary models have three to eight columns with
selected coefficients scaled by 2⁴⁰ or 2⁵⁵. Signed models have three to
five columns with values in {−1, 0, 1, 2} and scale factors 2²³, 2³³
or 2⁴⁴. Every feasible model required a feasible integral point with the
exact enumerated objective and a matching bound within 10⁻⁸. Infeasible
models required an infeasible status and no incumbent.

The [integer tests](../tests/milp.rs) exercise these cases. The new
reductions decline unsupported rows. The original model remains the
basis for validating an incumbent.

## Regression commands

```sh
mise exec -- cargo test --locked --release --test nlp --test solver --test conic --test milp
mise exec -- cargo test --locked --release --lib pdlp::conic
mise exec -- cargo test --locked --release --features direct,threads --test solver
```
