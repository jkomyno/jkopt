# Fixed fees and recourse

A demand can use several primary routes. Each active route incurs
a fee. The amount sent on some routes determines a second flow.
That flow must choose a single branch. Primary and response flows
can share capacity limits and usage charges. A charge is the
maximum of several affine functions of the loads.

## Independent comparison

The [input catalogue](recourse.tsv) pins each original MPS by its
SHA-256 digest and records the objective from HiGHS 1.16.1. The
[reference solver](../scripts/compare_known_milp.py) uses one
thread, zero absolute and relative MIP gaps and `1e-10` primal,
dual and MIP feasibility tolerances. The optima are numerical.
The comparison never passes these objectives to jkopt.

- `recourse-sample` has 3,200 development cases. The original
  [generator](../scripts/check_recourse.py) supplied 640 ordinary
  models and 640 with a capacity limit on the cheapest primary
  route. Another 12 families have 160 models each. They vary fees,
  tariffs, route conflicts and the number of demands that can
  benefit from splitting.
- `recourse-holdout` has 32 new seeds in each of those 14 families
  and 48 seeds in each of four additional families. These 640
  inputs were fixed before testing the revised solver on them.
  The extra cases move the first tariff change earlier, tilt the
  marginal prices of individual routes, let one tariff plane
  overtake an intermediate plane, or send an entire demand
  through a secondary branch regardless of its primary route.
- `recourse-stress` has 48 cases for each of ten additional
  families. They can change the relative costs of routes between
  tariff tiers, skip a tier, or introduce additional cost planes.
  Other cases add response fees, remove some primary fees, constrain
  a small fraction of a load or combine several of these changes.
- `recourse-validation` uses 80 further seeds in each of those ten
  families. The 800 cases and their independent objective values
  were fixed before testing jkopt on this group. No trial depends
  on the result of an earlier solve.

The [reader](../scripts/check_recourse_sample.py) rebuilds the MPS
from the family and seed. It verifies the digest before the
[runner](../scripts/check_milp_forms.py) creates an alternative
formulation. Returned points must pass checks on the rewritten
model and in original coordinates.

## Reproduction

To repeat all independent solves omit `--only`. To generate a fresh
catalogue on standard output, use `--generate`.

```sh
mise exec -- uv run scripts/test_check_recourse.py
mise exec -- uv run scripts/check_recourse_sample.py \
  --only mixed-4127340 triple-2526098 overtake-329357171
```

With two release binaries, compare a reformulation under the same
one-second and one-relaxation limits.

```sh
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --baseline "$BASELINE" --panel recourse-sample --form mixed-prices \
  --orders 13507 --nodes 1 --only mixed-4127340 triple-2526098 \
  free-2525617 varied-75399176 > comparison.tsv
mise exec -- python3 scripts/report_milp_forms.py comparison.tsv \
  --panel recourse-sample --form mixed-prices --orders 13507 --nodes 1 \
  --only mixed-4127340 triple-2526098 free-2525617 varied-75399176
```
