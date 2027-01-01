# Overlapping switch requirements

A buyer wants the fewest switches that cover a list of demands. A
switch can contribute to several demands and supply more than one
unit to some of them. All switches cost the same. Reversing the
choices with negative prices puts them in this form when all rows
agree on the direction of each choice.

## Counting contributions

For any subset of requirements, let `D` be their total demand
and `M` the largest total contribution from a single switch.
A selection of `k` switches supplies at most `k M`, so it needs
at least `ceil(D / M)` switches. In a row with uniform weight
`w`, count hits and use `ceil(demand / w)` before summing. The
[solver](../src/pdlp/milp/cardinality/cover.rs) also tests weighted
rows and groups of rows ordered by the size of their support. Each
subset gives a valid bound, even if other rows are harder to meet.

When `D = k M`, a cover of size `k` must meet every selected demand
exactly. If all switches contribute `M`, the solver can group them
by their contributions to these tight rows. The
[exchange search](../src/pdlp/milp/cardinality/cover/propose.rs)
estimates how many to take from each class. It tests linear
independence modulo two to recognize when the equalities uniquely
determine these counts. Dependence leaves room to try exchanges
between classes. A failed proposal proves nothing. Only a feasible
point reaching a valid lower bound, or a completed search ruling
out a smaller cover, can close the gap. The original model checks
the returned point.

This path accepts up to 256 binary columns, 1,024 rows and 32,768
terms. Larger systems and unsupported coefficients fall back to
other methods. At most 64 tight rows guide the exchanges. The
lower bound can use more.

## Paired results

We compared `d861737f` with `eea96095` on one Apple M5 Pro CPU thread.
Each solve had one second, one LP and the usual `1e-8` tolerance.
The [generator](../scripts/check_switch_covers.py) enumerates small
models. For larger models it checks a feasible selection against a
lower bound from the generating rows. Only the MPS goes to the solver.

| Inputs | Pairs | Passes before → after | Pivots before → after |
| --- | ---: | ---: | ---: |
| Two difficult models in many orders | 95 | 73 → 95 | 46,755 → 0 |
| More orders of one overlapping model | 384 | 199 → 384 | 392,205 → 0 |
| Small, grouped and overlapping | 6,912 | 6,911 → 6,912 | 55 → 0 |
| Rewired groups | 2,880 | 2,873 → 2,880 | 2,680 → 0 |
| Nine other formulations | 1,836 | 1,836 → 1,836 | 0 → 0 |
| Further rewired groups and reformulations | 4,320 | 4,315 → 4,320 | 2,431 → 0 |
| **Total** | **16,427** | **16,207 → 16,427** | **444,126 → 0** |

The baseline hit its LP limit 220 times. The new build solved
every trial without an LP. The largest residual was below `2.85e-14`. Process instructions, including parsing, fell 13.50%
and cycles fell 12.67%. Total solve time fell from 6.631 to
2.445 seconds. Instructions rose in 4,281 pairs and solve time
rose in 3,485.

The first two rows account for 207 of the 220 gains. They repeat
difficult inputs. To vary the structure, we rewired edges between
groups while preserving degrees and varied group sizes, weights
and additional requirements. The first 960 rewired models ran in
three orders each. After the implementation was fixed, a further
1,200 models ran in three orders and 120 of them in six more
formulations. Those 4,320 pairs alone used 9.69% fewer instructions.
The generator ensures a tight aggregate bound by construction.
These results do not imply that arbitrary covers admit such a bound.

## Allocation checks

The [heap probe](harnesses/milp_heap.rs) measures only the solve,
without a clock. Every table repeated byte for byte. Peak is the
maximum live heap in any one solve. No pair increased any of
these three measurements.

| Inputs | LP limit | Pairs | Requests before → after | Requested bytes | Peak bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Covers | 1 | 16,427 | 249,340 → 104,532 | 157,350,606 → 83,248,910 | 204,316 → 100,562 |
| Public sample | 64 | 504 | 496,876 → 496,825 | 1,123,559,133 → 1,122,704,853 | 21,895,500 → 21,895,500 |

The 64-LP comparison kept all statuses, objectives, residuals and
pivot counts. At the limit all 21 unfinished `timtab1` trials had
stronger lower bounds. The other 483 bounds matched.

## Public sample

These controls include the preceding [timetable changes](milp-durations.md#stronger-bounds-before-a-pivot).
They compare `985d8b18` with `eea96095`. We ran five original-order
rounds, then 21 formulations in three orders each. At one second
per solve, every round passed 24/24 audited and 23/24 supplied
checks. See [the reference discrepancy](milp-sample.md#why-the-scores-differ).
Both builds returned the same status, objective, bound and
residual in every pair.

Across 1,632 pairs, LPs fell from 572,333 to 572,304 and pivots
from 12,253,759 to 12,253,701. All reductions were on `timtab1`,
which used fewer instructions in all 68 pairs. Across the sample
instructions fell 0.44% and solve time fell from 72.05 to 71.60
seconds. Individual instructions rose in 782 pairs and times
rose in 773. This small aggregate change includes timing noise.

## Reproduction

The [run list](results/milp/memberships/runs.tsv) gives every
option and pair of commits for the [replay loop](milp-windings.md#reproduce-the-comparison).
The [binary hashes](results/milp/memberships/binaries.sha256),
[pass counts](results/milp/memberships/passes.tsv) and
[allocation changes](results/milp/memberships/allocations.tsv)
cover all comparisons. To repeat the first reserved block, run

```sh
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --baseline "$BASELINE" --panel linked-covers --seed 67539281 \
  --count 40 --form ordered --orders original reverse 15174932 --nodes 1 > cases.tsv
mise exec -- python3 scripts/report_milp_forms.py cases.tsv \
  --panel linked-covers --seed 67539281 --count 40 --form ordered \
  --orders original reverse 15174932 --nodes 1
mise run bench-test
```
