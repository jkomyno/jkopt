# Mixed-integer conic search on December 26

The [47-model panel](misocp.tsv) had 28 one-second timeouts in the
[earlier comparison](misocp.md#earlier-comparison-with-scip). The new
CPU searches close all ten shortfall portfolios and all eight service
assignments. The ten unit-commitment models still time out.

## Paired results

**26 of 47 models passed every check, up from 12.** Counts held across
three paired rounds with automatic selection on one CPU thread in
binary64. Each call had one second, 100,000 nodes and tolerance `1e-6`.
All 47 models informed development. These short local runs cannot
establish a ranking against the hour-long ASU comparison.

| Per round | [Before](results/misocp-search-before.tsv) | [After](results/misocp-search-after.tsv) |
| --- | ---: | ---: |
| Accepted by the original checker | 12 | 26 |
| Optimal status with numerical gap ≤ 1e-6 | 19 | 37 |
| Closed but outside the published objective tolerance | 7 | 11 |
| Timeouts | 28 | 10 |
| Feasible at return | 47 | 47 |
| Feasible within one second, rounds 1 / 2 / 3 | 44 / 46 / 46 | 47 / 47 / 47 |
| Median sum of 47 solver times, including timeouts | 26.67 s | 11.15 s |

Acceptance requires feasibility on the original CBF, objective
reconstruction, agreement with the published reference, optimal status,
a closed gap and an on-time return. Across all 141 updated solves, the
largest scaled linear violation was below `1.44e-16`, the largest scaled
cone violation was below `7.68e-17` and every integer coordinate was
integral. Relative objective reconstruction error stayed below `2.21e-16`.
Five control calls returned late. The longest took 1.101 seconds.

| Family | Models | Accepted before → after | Closed before → after | Updated median / maximum time |
| --- | ---: | ---: | ---: | ---: |
| Shortfall portfolios | 10 | 0 → 10 | 0 → 10 | 49.4 / 366.6 ms |
| Service assignment | 8 | 0 → 4 | 0 → 8 | 2.9 / 83.3 ms |
| Unit commitment | 10 | 0 → 0 | 0 → 0 | 902.2 / 903.4 ms |
| Assortment | 10 | 10 → 10 | 10 → 10 | 110.5 / 112.6 ms |
| Production planning | 1 | 1 → 1 | 1 → 1 | 1.66 / 1.68 ms |
| Quadratic shipping | 8 | 1 → 1 | 8 → 8 | 0.47 / 1.57 ms |

Family counts are per round. Times and the unit-commitment statistics
below pool all three rounds. Timeouts use the measured time at return.
The general MILP search reserves up to 10% of the time limit to return
an already checked point, so a `TimeLimit` result can arrive before one
second.

### Remaining unit-commitment gaps

| Relative metric | Before | After |
| --- | ---: | ---: |
| Median difference from the published objective | 11.11% | 0.0126% |
| Largest difference from the published objective | 13.83% | 0.0420% |
| Median gap between the feasible cost and solver bound | 24.18% | 0.0732% |
| Largest such gap | 26.57% | 0.1588% |

All 30 paired unit-commitment calls improved both the feasible objective
and bound. The widest remaining gap is on `50_0_1_w`. Even the smallest
gap, 0.0481% on `100_0_5_w`, exceeds the target of 0.0001%.

### Short limits and ordering controls

Two [additional runs](results/misocp-search-limits.tsv) tested all ten
unit-commitment models with tighter limits. With `--node-limit 2` and
one second, all ten returned feasible points in under 19 ms and stopped
at the node limit. With `--time-limit 0.05` and 100,000 nodes, all ten
returned feasible points in under 47 ms and stopped at the time limit.
Neither run closed a gap.

An [ordering control](results/misocp-search-reordered.tsv) repeated the 28
former timeouts at the original limits. It reversed the CBF constraint
blocks, reversed the rows and right-hand sides inside each linear block,
preserved the coordinate order within every second-order cone and reversed
the list of integer indices. The checker used the original inputs. All 28
points were feasible on time, 18 gaps closed and 14 results passed every
check. This control keeps the variable numbering and the model data fixed.

## How the searches work

[`MisocpMethod::Auto`](../src/pdlp/misocp.rs) recognizes coefficients and
domains on CPU in binary64. It checks each proposed solution against the
original model, including every integer, row, variable bound, cone and
the objective offset. Unsupported models and open gaps can use the general
MILP outer approximation with the remaining budget. The explicit methods
and GPU proposal paths are unchanged. These are numerical bounds. The
Lean replay does not prove mixed-integer conic optimality.

### Shortfall portfolios

[The detector](../src/pdlp/misocp/portfolio.rs) checks that nonnegative
weights sum to one, each positive weight needs its own integer switch
and a cardinality row caps the number of switches. A cash asset also
consumes a slot. The solver tries feasible return endpoints on small
supports and branches on the assets still available.

For a risk constraint `‖Vx‖ ≤ rᵀx − b`, [the search](../src/pdlp/misocp/portfolio/search.rs)
can rule out a target return `T` on many supports at once. It looks for a
vector `y` with `‖y‖ ≤ 1` and a multiplier `λ ≥ 0` such that every allowed
column satisfies `Vⱼᵀy > rⱼ − b + λ(rⱼ − T)`. Weighting by a feasible
portfolio with return at least `T` would give `yᵀVx > ‖Vx‖`, a contradiction.
The implementation checks the multiplier interval with a margin for dot
product error. With one slot left, a shared Cholesky factor proposes
directions for the remaining choices. An inconclusive test leaves the
branch open. An interrupted search retains the largest individual return
as an upper bound.

### Service assignment

[The assignment search](../src/pdlp/misocp/queue/partition.rs) checks
the load balances, job choices, exclusive service tiers and both rotated
cone formulations. For a nonempty group with load `w`, the dominant
tier has the highest rate `R` and lowest fixed fee `f`. With delay
penalty `M`, its cost before job charges is `f + Mw/(R − w)`. The
binary64 bound inflates the rate outward to account for rounding in the
rotated cone transformation below the current cutoff.

Charging a common price per unit of load leaves the total unchanged.
Each site can then minimize its own continuous delay cost less that charge.
The solver enumerates groups that can still beat the cutoff, adjusts job
prices and searches for one disjoint group per site covering every job.
Partial searches retain the last completed lower bound.

### Unit commitment

[The model checks](../src/pdlp/misocp/dispatch/model.rs) identify power
balances, switched quadratic costs, startup charges, minimum on and off
times, initial conditions and ramp limits. At fixed hourly prices each
unit can choose its own on intervals by dynamic programming. The solver
[updates prices](../src/pdlp/misocp/dispatch/prices.rs) from demand
imbalances and recomputes a lower bound with outward rounding. Multipliers
on adjacent periods account for the cost of respecting ramp limits.

[Schedule repair](../src/pdlp/misocp/dispatch/schedule.rs) first tries
all available generators. It then changes one schedule at a time and
[tests pairs](../src/pdlp/misocp/dispatch/schedule/exchange.rs) that
can replace each other at peak load. A final dispatch balances demand
against marginal costs with neighboring outputs fixed. The resulting
point must pass the original checks even if the price model predicts a gain.

Each portfolio search node, service catalog round or cover node, and
commitment price or schedule sweep consumes one node and one iteration.
These counts measure different operations from a simplex search node.
Compare outcomes under equal time limits across versions.

## Independent service check

The [standalone checker](../scripts/check_service_assignment.py) reads
the eight pinned decimal archives as fractions. It reconstructs the
domains, objective and every original constraint before eliminating
auxiliaries. It consumes neither solver output nor published objectives.

For an active tier the decimal cone gives `(t − u)(t + 1) ≥ t²`,
so the minimum delay at utilization `u = w/R` is `t = w/(R − w)`.
Unused tiers allow that delay in both formulations. The checker verifies
that one tier achieves both the maximum rate and the minimum fee.
It uses integer arithmetic at scale `10¹⁷`, prices loads and jobs, and
combines disjoint groups by dynamic programming over covered job sets.
Rounding down one division per open site costs less than eight units
at this scale. The [eight intervals](results/misocp-service-bounds.tsv)
are each `8e-17` wide and coincide for each strong and weak pair.

The binary64 service objectives agree with the decimal intervals to
within `1e-9` in absolute value. Four published comparisons miss the
relative `1e-6` tolerance, on `sssd-strong-15-8`, `sssd-strong-25-8`,
`sssd-weak-25-8` and `sssd-weak-30-8`. Their errors range from
`1.07e-6` to `1.58e-6`. These four and the [seven shipping disagreements](misocp.md#independent-shipping-check)
stay outside the accepted count. The interval checks give separate
evidence about the archive objectives.

## Reproduction

The [runner](../scripts/compare_misocp.py), [manifest](misocp.tsv) and
acceptance criteria are unchanged. The control was built at `2e260ed`.
The comparison used the same checkout with the MISOCP changes, default
Cargo features and Rust 1.100.0 on an Apple M5 Pro. Each binary was built
once and run without a concurrent build. The SHA-256 digests identify
the two executables used for these trials.

| Build | SHA-256 |
| --- | --- |
| Before | `9b8c66c81645a3884e1b48f57b0e9a48b58cad35b851d8bc9ea5843b8a14397e` |
| After | `b009c3c41e96545cbea4511f26553167d921a2e5908fab5662bb1eae30cc09a8` |

For each build, run the following from the repository root. The first
command checks the 47 pinned archives and their aliases. The panel
command runs three rounds on the current checkout. To alternate builds
as in the saved results, pass `--binary PATH` and run each build once per
round. The control ran first in rounds one and three. Only the round
number changed when joining the per-round TSVs.

```sh
mise exec -- uv run scripts/compare_misocp.py --fetch-only
mise exec -- uv run scripts/compare_misocp.py --solver jkopt --method auto \
  --device cpu --precision f64 --rounds 3 --time-limit 1 --node-limit 100000 \
  --tolerance 1e-6 > /tmp/misocp-search.tsv
```

The independent checks use the same archives and the Python standard
library. The service checker also has a [small exhaustive comparison](../scripts/test_misocp.py).

```sh
mise exec -- python -B scripts/check_service_assignment.py
mise exec -- python -B scripts/check_quadratic_shipping.py
mise exec -- uv run scripts/test_misocp.py
```
