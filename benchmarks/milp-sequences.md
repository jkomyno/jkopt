# Reoptimizing MILPs in sequence

Use [`MilpWarmState`](../src/pdlp/milp/warm.rs) for a sequence with the
same columns and changing objectives, row bounds or variable bounds.
The free functions keep no history. A [single explicit hint](milp-hints.md)
is still useful when the caller already knows a good point.

```rust
let mut state = jkopt::MilpWarmState::new();
for problem in &models {
    let result = state.solve(problem, &integers, settings.clone(), 64)?;
    println!("{:?} {:?} {}", result.status, result.gap, state.reused_columns());
}
```

The state retains at most eight distinct incumbents in original column
order, most recent first. Each solve discards points that fail the new
bounds, integrality, original rows or active indicators. It recomputes
each remaining objective including the offset and supplies the best
point. Explicit hints undergo the same strict check. A change to the
matrix, sense, integer column set or indicators starts a new sequence.

The solver tracks the rounding errors in each dot product. When those
errors leave a row comparison, price or bound uncertain, it sums the
binary64 products exactly with an integer accumulator. The check covers
new candidates too, so a point rediscovered in the search has the same
price. Candidates still use the solver's feasibility tolerance.

The solver transfers a column's up and down mean gains only when the cosine
between consecutive objective vectors is strictly above 0.8 by default.
A zero objective or a change in which integer columns can split disables
transfer. `set_similarity_threshold(1.)` keeps only the pool active.
Each direction needs two observations from the preceding tree. Presolve
maps surviving columns back to original indices. Auxiliary searches and
indicator expansions with extra variables skip transfer.

The new tree spends its 24 initial strong branching probes using fresh
scores. An imported mean can then fill at most one missing observation.
It gets that weight when only the variable box shrinks. Otherwise, each
new gain in the tree reduces the weight to `1 / (1 + fresh gains)`.
Reliability counts, global averages, bounds and bases stay local. Only
fresh observations can pass to the next solve. A successful call with
no observations clears the old costs.

## Reproduce the comparison

```sh
JKOPT_MILP_TRIALS=8 mise exec -- cargo bench --locked -p jkopt \
  --bench milp_reoptimization > calls.tsv 2> batches.log
```

The [harness](harnesses/milp_reoptimization.rs) prints individual calls on
stdout and batch summaries on stderr. Cargo also writes build diagnostics
to stderr. The [calls](results/milp-reoptimization/calls.tsv) and
[batches](results/milp-reoptimization/batches.tsv) came from the release
executable on one Apple M5 Pro CPU thread with Rust 1.100.0. One unrecorded
warmup preceded eight trials. Each family, method, budget and trial starts
with empty history. Methods run in rotating order at each step. Each method
occupies each position twice at each step.

Each family contains 50 consecutive maximizations. Sixteen binary choices
share four capacity rows. The first model sets each row's capacity to half
its total load, rounded down. The cost series changes one profit per step.
The RHS series changes one capacity by four. The variable-bound series
adds an integer earning two per unit and consuming one unit in every row.
Its upper bound decreases from 51 to 2. For each of the 65,536 masks, the
best value of that integer is the smaller of its upper bound and the least
remaining capacity if feasible. The enumerated optima are used only for
verification. In the export, bit j of `mask` gives column j and `extra`
gives the last integer in the bound series.

Cold solves start from scratch. Hint supplies the preceding incumbent,
charging an invalid hint and its cold retry to one time allowance. Pool
retains verified points with threshold 1. Warm uses the default threshold.
Each method gets tolerance 1e-8 and the same node and wall-clock limits.
Time includes validation, state updates and search. It excludes model
generation, enumeration, answer checks and printing.

The [MIPcc23 scoring protocol](https://optimization-online.org/wp-content/uploads/2024/02/MIPcc23.pdf#page=6)
defines `reltime` as elapsed time divided by the limit, floored at one
for an unfinished solve. The gap divides the absolute difference by the
larger absolute bound. Two zeros give zero. A missing bound or opposite
signs give one. `nofeas` is one for a missing incumbent and zero otherwise.
The score sums all three. `dual_error` applies the same gap formula to the
true optimum and the reported dual bound. Each ten-model batch and each
50-model total reports means, total nodes, total seconds and the count and
summed time of proven solves.

## What changed

All four methods proved all 150 optima per trial at 65,536 nodes and one
second per model. The number of nodes was stable across the eight trials.
Times are mean milliseconds for all 150 proofs.

| Method | Cost nodes | RHS nodes | Bound nodes | Total nodes | Proof ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cold | 2,169 | 3,178 | 3,825 | 9,172 | 211.00 |
| Hint | 1,999 | 2,918 | 3,606 | 8,523 | 195.22 |
| Pool | 1,994 | 2,986 | 3,606 | 8,586 | 195.43 |
| Warm | 1,994 | 2,986 | 3,568 | 8,548 | 195.29 |

Warm saved 624 nodes against cold. Its 38-node improvement over pool
came from tightening variable bounds. A single hint saved 25 nodes
against warm overall, mainly on RHS drift. Their mean proof times
differed by less than 0.1 ms across all 150 models.

At eight nodes no costs transferred. Mean gap fell from 5.628% cold to
4.564% with any of the three reuse methods, with 28 proofs instead of 23.
At 64 nodes the counts were 109 cold, 111 hint, 110 pool and 111 warm.
Hint gave a smaller mean gap than warm at this budget, 0.377% versus 0.380%.

## Short budgets and bounds

At eight nodes the solver rarely reaches branching. At 64 it can use
the history after probing. Both caps allow one second per call. The
[cap sweep](results/milp-reoptimization/caps.tsv) compares pool and warm
at every integer limit from 8 to 64. Use `JKOPT_MILP_TREE_NODES` to change
the second limit. This comparison isolates the effect of imported costs.
In the initial experiment, scoring with history before probing increased
the cost family's mean dual error by 0.0084 percentage points at 48 nodes.
This is why each tree starts with fresh probe scores.

With the final weights, mean dual error improved at 14 of the 171
family and node-limit combinations and tied at the others. Of 8,550
paired bounds, 32 were stronger, 8,518 tied within 1e-9 and none were
weaker. A single hint still did better at 64 nodes on the RHS family.

The [extended sweep](results/milp-reoptimization/extended.tsv) covers
every limit from 65 to 128. Of 9,600 paired bounds, 126 were stronger
and 38 weaker. Average error rose at nine limits on the variable-bound
family, including 80 and 101. Which branch looks better depends on
where the search stops. History remains opt-in.

The wall-clock experiment gives each call 500 µs and at most 65,536
nodes. Set `JKOPT_MILP_WALL_US` to change the limit. The table combines
the initial eight trials with [32 further trials](results/milp-reoptimization/extra-timing.tsv)
at the same limits, so each method made 6,000 calls. Timings include
any overrun. Elapsed time can also change the number of root cuts before
branching.

| Method | Proven | Mean reltime | Mean gap | Mean nofeas | Mean score |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cold | 5,613 | 0.54418 | 0.06679% | 0 | 0.54484 |
| Hint | 5,655 | 0.50971 | 0.05549% | 0 | 0.51026 |
| Pool | 5,696 | 0.50887 | 0.04646% | 0 | 0.50933 |
| Warm | 5,703 | 0.50814 | 0.04827% | 0 | 0.50862 |

Warm proved seven more optima than pool but had a slightly larger gap.
Mean dual error for pool and warm respectively was 0.00255% and 0.00347%
on cost drift, 0.03540% and 0.03822% on RHS drift and 0.06982% and
0.07080% on tightening bounds. These small differences include both
the cost of managing history and variation in the time to stop.

### Replay with the same node allowances

The [recorded limits](results/milp-reoptimization/node-limits.tsv) give
the number of nodes each method actually visited at every step of all
40 timed trials. Replay each row as a new sequence for both pool and warm.

```sh
JKOPT_MILP_REPLAY=benchmarks/results/milp-reoptimization/node-limits.tsv \
  mise exec -- cargo bench --locked -p jkopt --bench milp_reoptimization > matched.tsv
```

Each call has a two-second safety limit. A timeout fails the replay.
The [paired results](results/milp-reoptimization/matched.tsv) compare
the two independent histories under each schedule. A node limit can
change the search before it reaches that node, so this experiment does
not reproduce the exact path of the timed run.

| Family | Pool dual error | Warm dual error | Stronger | Tied | Weaker |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cost | 0.15425% | 0.15425% | 0 | 8,000 | 0 |
| RHS | 0.16336% | 0.16333% | 1 | 7,999 | 0 |
| Variable bounds | 0.21292% | 0.21024% | 302 | 7,568 | 130 |

## Single-solve controls

The [CLI comparison](results/milp-reoptimization/panels.tsv)
used parent `de3ab67` and this implementation on the five [Orion
inputs](orion.md) and six cases marked `development=0` in the
[MIPLIB manifest](miplib.tsv). Their default searches used one thread,
tolerance 0.001, 10,000 nodes and 15 seconds. Each pair matched in status,
objective, bound, node count, iterations and the hash of the named solution.
Four models reached optimality and seven reached the node limit per build.
The [independent MPS reader](../scripts/check_milp.py) checked all 22
points with rational dot products. The largest violation was below 1e-11.
For the seven node-limited models, [paired timing runs](results/milp-reoptimization/speed.tsv)
alternated which build ran first. Trial zero warmed both builds. Summing
the per-model medians over the next six trials gave 1.074 s on the parent
and 1.120 s here, a 4.3% increase. Cold calls also check uncertain row
activities and dual bounds with the new arithmetic. These results cover
this panel only.
