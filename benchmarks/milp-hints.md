# Reusing an incumbent after a cost change

Use `solve_milp_with_hint` or `solve_milp_with_indicators_and_hint` with
a complete primal point in original column order. The [solver](../src/pdlp/milp.rs)
checks bounds, integrality, original rows and active indicators with
zero feasibility tolerance. It reprices the point using the current
objective and offset. A previously accepted point with small residuals
can fail this stricter check. Invalid hints return `MilpError::InvalidHint`.

An improving hint can start the incumbent comparison and choose initial
bound sides in a simplex root. Presolve can supply a better point.
Optimality still requires an independent bound. Pass `None` for a cold
solve. For several successive changes, [compare a single hint, a solution
pool and branching history](milp-sequences.md).

## Repeated solves

```sh
mise exec -- cargo test --release --locked --test milp \
  hints_follow_one_cost_change_per_solve -- --nocapture
```

The [test](../tests/milp.rs) maximizes profit with 16 binary choices and
three capacity rows. It changes one cost per solve and enumerates all
65,536 assignments once. Exactly 15,135 are feasible. Each pair uses
identical data, tolerance $10^{-8}$ and node allowance. The hinted solve
runs first at even steps and second at odd steps.

Two independent histories start on the unchanged model with eight or
4,000 nodes. The test saves both points before solving each changed model.
One eight-node pair reuses the preceding eight-node incumbent. The other
reuses the preceding proven optimum. The 4,000-node pair also starts
from that saved optimum. Only hinted solves with matching prior and
current budgets update the histories.

The [raw results](results/milp-hints.tsv) are nine release runs on one
Apple M5 Pro CPU thread after one warmup, with the extended comparison
on `9ed0572`. These measurements used the hint implementation in `9a13ead`.
Each series has 16 calls. Time includes hint validation and the search.
It excludes constructing the model, finding the initial seeds, checking
the answers and printing. The prior budget and repriced prior cost label
both rows of each pair. The cold call receives no point.

| Nodes per call | Prior nodes | Mode | Total nodes | Proven | Best value found | Mean gap | Median ms | Range ms | MIR ms |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,000 | 4,000 | Cold | 342 | 16 | 16 | 0% | 11.965 | 11.728 to 12.159 | 8.696 |
| 4,000 | 4,000 | Hint | 274 | 16 | 16 | 0% | 9.530 | 9.443 to 9.820 | 7.159 |
| 8 | 8 | Cold | 113 | 5 | 9 | 2.628% | 2.626 | 2.605 to 2.684 | 1.771 |
| 8 | 8 | Hint | 113 | 5 | 10 | 1.900% | 2.603 | 2.548 to 2.700 | 1.739 |
| 8 | 4,000 | Cold | 113 | 5 | 9 | 2.628% | 2.338 | 2.286 to 2.368 | 1.633 |
| 8 | 4,000 | Hint | 109 | 5 | 13 | 1.175% | 2.276 | 2.185 to 2.334 | 1.565 |

All nine runs agreed on nodes, bounds, objectives, statuses and gaps.
“Best value found” counts objective matches with enumeration, including
limited solves. All eight-node series stopped at the node limit on 11
of 16 calls. The gap uses the absolute difference between bound and
incumbent divided by the greater of one and absolute incumbent value.
Each mean includes the five zero gaps.

Mixed-integer rounding cuts (MIR) took most of the time in every series.
At eight nodes the rolling history improved the mean gap with the same
node count and overlapping timing ranges. Starting from proven optima
gave a smaller gap but required a larger budget on the previous solve.
At 4,000 nodes both methods proved every optimum. The timing ranges
separate on this model. Results need a new measurement on other data.
