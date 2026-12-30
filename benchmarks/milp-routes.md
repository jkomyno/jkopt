# Fixed charges on routes and deliveries

Two changes of representation led to one-second timeouts. On
[`misc07` with reversed and shifted switches](results/milp/routes/compact-mixed.tsv),
the previous solver found the optimal 2,810 but could only establish a
bound of 1,901.67 after 4,244 LP solves. With the new solver both
numbers were 2,810 after 0.98 ms. On
[`sp150x300d` with split columns](results/milp/routes/wider.tsv),
it took 0.28 ms to match the cost and bound at 69. The previous solver
had reached cost 69 and bound 40 before timing out. Both new solves
finished before the first LP.

We compared `0a37088a` with `512ae6bb` on December 30, 2026 using
`direct` release builds, one M5 Pro CPU thread, no GPU, tolerance
`1e-8` and one second per invocation. The runner alternated solver
order. It verified the rewrites in rational arithmetic and checked
returned points in both coordinate systems. Solver time excludes
parsing and export. Process instructions include both. The
[run list](results/milp/routes/runs.tsv) and
[binary digests](results/milp/routes/binaries.sha256) identify the
commands and executables.

## How the solver prices a route

- A [binary switch](../src/pdlp/milp/units/polarity.rs) with zero
  objective coefficient can still have an unambiguous direction. When
  every inequality agrees, the solver tries the orientation in which
  setting it consumes capacity. Conflicting votes cancel. No switch
  is fixed by this rule.
- In a [fixed-charge network](../src/pdlp/milp/network.rs) each
  flow activates a private binary switch. If several variables carry
  the same flow, substitution can leave one of them with several gates
  and another with none. The [reader](../src/pdlp/milp/network/chains.rs)
  rewrites a tree of exact identities as a path through all its
  members. Each gate keeps its switch and the two external balances
  attach at opposite ends. The same assignments satisfy both systems.
- For one supply or one delivery, every feasible support contains a
  directed tree reaching all terminals after reversing the lanes if
  necessary. In [topological order](../src/pdlp/milp/network/tree/frontier.rs),
  only earlier vertices with an outstanding connection can affect the
  future. One bit per such vertex records whether the route reaches it.
  The next stop can use the cheapest incoming lane from any reached
  vertex. A slot becomes available again on its last outgoing lane.
  The solver stores one byte per state, then recovers actual volumes
  in reverse order. A cut wider than eight vertices or a cycle can use
  [subsets of up to eight terminals](../src/pdlp/milp/network/tree.rs)
  instead. Both searches cap their tables at 131,072 states.
- [Series and parallel joins](../src/pdlp/milp/network/series.rs)
  also handle supplies and deliveries inside a path. If the cheapest
  route cannot carry enough, the [capacity calculation](../src/pdlp/milp/network/series/capacity.rs)
  keeps changes in the minimum fee as the volume grows. A price buys
  a whole interval of flows. Consecutive paths intersect their intervals
  after adjusting for local demand. Parallel paths add intervals and
  drop any offer dominated in both price and capacity.

Dropping limits for a tree and rounding capacities outward for a path
give lower bounds. The solver checks the recovered assignment against
the original limits before it can establish optimality. A failed
recognition or exhausted table can fall back to the other solvers.

## Public cases under a one-LP cap

The two public regressions passed **196/196**, up from **110/196**.
Both models received the same 16 forms, six seeded orders per form
and two extra orders with no reformulation. The
[rewrite checks](../scripts/check_milp_forms.py) include
[reversed switches](results/milp/routes/gates-complement.tsv),
[explicit slacks](results/milp/routes/gates-expanded.tsv),
[auxiliary objectives](results/milp/routes/gates-objective.tsv),
[shifted domains](results/milp/routes/gates-mixed-shifted.tsv) and
[signed copies with all changes](results/milp/routes/gates-mixed-copies.tsv).
The solver sees the input matrix and its bounds without any generator
metadata.

| Model | Verified, before → after | Pivots | Instructions, billions | Solver time, ms |
| --- | ---: | ---: | ---: | ---: |
| `misc07` | 76 → 98 of 98 | 11,072 → 0 | 19.45 → 5.17 | 575 → 58 |
| `sp150x300d` | 34 → 98 of 98 | 25,226 → 0 | 5.50 → 3.25 | 163 → 24 |

Every new result matched its supplied reference before the first LP.
The largest residual was below 1.10e-11. All 98 `sp150x300d` trials
used less solver time and fewer instructions. On `misc07`, 37 took
longer and 41 used more instructions. Its median moved from 0.529 to
0.522 ms. Most savings came from removing expensive failures.

## Generated models

The [independent flow checker](../scripts/check_branch_flows.py)
walks the acyclic graph in order. At each vertex it tries every way of
dividing the available supply among outgoing lanes, including sending
zero. It keeps the cheapest bill for each list of shipments still on
the way. Integer amounts suffice. Once the switches are fixed, the
remaining constraints form a network flow problem with integer bounds
and demands. Any feasible set of open lanes admits an integral flow.
The [checker tests](../scripts/test_check_branch_flows.py) compare
96 small results against an independent enumeration of shortcuts and
64 inputs against HiGHS.

For [deliveries](../scripts/check_depots.py), the reference enumerates
customer assignments, sites and tours. Each optional reserve switch
uses space otherwise available for customers. Leaving it off preserves
every old plan. Turning it on cannot lower the optimum.

| Input family | Verified, before → after | Pivots, before → after | Instructions, billions | Solver time, ms |
| --- | ---: | ---: | ---: | ---: |
| [Reserves](results/milp/routes/reserves-mixed-copies.tsv) | 284 → 960 of 960 | 135,076 → 0 | 75.53 → 28.73 | 2,044 → 257 |
| [Small networks](results/milp/routes/branches-ordered.tsv) | 414 → 784 of 784 | 6,952 → 0 | 16.45 → 15.69 | 123 → 59 |
| [Long routes](results/milp/routes/long-branches-ordered.tsv) | 14 → 448 of 448 | 110,103 → 0 | 27.54 → 11.68 | 947 → 73 |
| [One source or sink](results/milp/routes/terminals-ordered.tsv) | 261 → 448 of 448 | 33,601 → 0 | 15.65 → 11.33 | 305 → 73 |
| [Many stops](results/milp/routes/distribution-ordered.tsv) | 86 → 280 of 280 | 27,127 → 0 | 8.72 → 6.63 | 167 → 38 |

Each link shows one formulation. The totals cover 15 variants per
delivery model and seven per network. We also included 948 trials on
other seeds. These include two development groups,
[128 terminal cases](results/milp/routes/held-terminals.tsv) and
[72 distribution cases](results/milp/routes/held-distribution.tsv),
as well as [152 longer routes](results/milp/routes/held-fees.tsv),
[84 networks with many stops](results/milp/routes/held-stops.tsv),
[160 deliveries](results/milp/routes/held-deliveries.tsv),
[96 replacement trials](results/milp/routes/held-renewal.tsv) and
[256 other controls](results/milp/routes/held-general.tsv).

Together, verified optima rose from **1,654 to 3,868 of 3,868** under
a one-LP cap. Every new result finished before the first LP. The
largest residual was below 3.42e-13. Total solver time fell from
4.38 to 0.70 seconds and instructions from 178.42 to 97.99 billion.
416 trials took longer and 641 used more instructions.

## Sample and wider controls

The frozen sample held **24/24 audited and 23/24 supplied** in all 15
trials per model. This includes six [order trials](results/milp/routes/sample.tsv)
per model and three each with [combined changes](results/milp/routes/sample-mixed.tsv),
[signed copies](results/milp/routes/copies.tsv) and
[both](results/milp/routes/mixed-copies.tsv). The supplied references
accepted 345 of the 360 trials. The 15 differences were all
[`ic97_potential` at 3,942](milp-sample.md#why-the-scores-differ).

Both builds completed 240 sample trials before the first LP. Each used
160,483 LP solves and 2,827,007 pivots in total. Solver time moved from
23.96 to 23.79 seconds, with a new maximum of 0.457 seconds. Retired
instructions moved from 472.78 to 472.82 billion. The largest residual
was below 2.49e-9. These are numerical results. The sample includes
infeasible cases checked against the reference classifications.

| Wider comparison, per 72 | Supplied, before → after | Audited, before → after | Timeouts after | Numerical errors after |
| --- | ---: | ---: | ---: | ---: |
| [Original, each of three rounds](results/milp/routes/compact.tsv) | 53 → 53 | 57 → 57 | 15 | 0 |
| [Combined changes](results/milp/routes/compact-mixed.tsv) | 41 → 42 | 43 → 44 | 27 | 1 |
| [Copies](results/milp/routes/wider.tsv) | 53 → 54 | 57 → 58 | 14 | 0 |
| [Combined with copies](results/milp/routes/wider-mixed.tsv) | 39 → 41 | 41 → 43 | 27 | 2 |

The copied order closes `aligninq` on both builds in 862 LP solves.
It still times out in the original order. Both combined forms report
a numerical error on `glass4`. With copies, `sp98ir` also fails
numerically. The previous numerical error on `sp150x300d` is gone.
At [64 LPs](results/milp/routes/fixed.tsv), all 72 statuses, objectives,
bounds and residuals matched. Two pivot counts differed, up 33 on
`neos-1396125` and down 21 on `tr12-30`.

A separate 72-pair comparison repeated the four slowest models in
[ordinary](results/milp/routes/repeat-sample.tsv) and
[rewritten](results/milp/routes/repeat-mixed.tsv) form. Solver time
moved from 19.95 to 19.77 seconds. The ordinary median on `timtab1`
moved from 430 to 421 ms, but its 169,133 pivots and instruction count
were effectively unchanged. The earlier timing regression did not
repeat here.

We repeated 20 unfinished searches at the individual LP limits in the
[run list](results/milp/routes/runs.tsv). The gap on
[rewritten `misc07`](results/milp/routes/repeat-mixed-small.tsv)
fell from 34.16% to zero and pivots from 92,889 to zero. The other
19 had unchanged objectives, bounds and statuses. Two used more
pivots, four on [`neos-1396125`](results/milp/routes/repeat-routes.tsv)
and 13 on [`berlin_5_8_0`](results/milp/routes/repeat-stages.tsv).

## Allocation counts

We [counted Rust requests](milp-coordinates.md#allocation-counts)
during the solve, excluding MPS parsing. A reallocation counts again.
Totals and largest live allocations are decimal MB. These measurements
exclude process overhead and do not give resident memory. Each of the
17 paired tables repeated byte for byte with no wall-time limit.

| Grid, LP cap | Pairs | Requests, before → after | Total MB | Maximum live MB |
| --- | ---: | ---: | ---: | ---: |
| [Original, 64](results/milp/routes/heap-original.tsv) | 72 | 599,773 → 599,359 | 1,648.53 → 1,648.46 | 9.84 → 9.84 |
| [Sample with combined changes, 1](results/milp/routes/heap-mixed.tsv) | 24 | 24,415 → 24,415 | 56.92 → 56.92 | 11.64 → 11.64 |
| [Sample including copies, 1](results/milp/routes/heap-copies.tsv) | 24 | 27,486 → 27,486 | 66.91 → 66.91 | 18.01 → 18.01 |
| [Two public cases, 1](results/milp/routes/heap-gates-ordered.tsv) | 52 | 1,735,679 → 10,630 | 14,196.41 → 25.76 | 14.66 → 0.76 |
| [Generated, 1](results/milp/routes/heap-branches-ordered.tsv) | 784 | 598,016 → 149,370 | 311.85 → 105.16 | 1.31 → 0.61 |

The last two rows sum multiple forms in the [run list](results/milp/routes/runs.tsv).
All 836 new solves in those rows matched their bounds with zero LPs.
Of 956 pairs, 764 reduced all three allocation measures. None increased
any of them. Most savings came from removing search. On the first
120 pairs, status, objective, bound, violation, LP count and pivot
count were identical between builds.

We tried the combined changes on the full panel. The allocation probe
stopped on a numerical error on `glass4` in both builds. We therefore
used the frozen sample for the two rewritten allocation rows. Separately,
with a one-second deadline and one LP, we kept all 72 cases for
[combined changes](results/milp/routes/limited-mixed.tsv) and
[combined changes with copies](results/milp/routes/limited-copies.tsv).
Audited passes rose from 32 to 33 and from 30 to 32. Both builds
returned a numerical error on `neos-4954672-berkel` in the first
comparison and on `sp98ir` in the second. We used those comparisons
only to check solver outcomes, since the probes ran concurrently.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/routes/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision to repeat the
allocation probes. Check the independent references and the saved grids
with the same thread settings.

```sh
mise exec -- uv run --no-project --python 3.12 --with highspy==1.16.1 --with numpy==2.5.5 \
  python -m unittest discover -s scripts -p 'test_check_branch_flows.py'
mise exec -- uv run --no-project --python 3.12 --with highspy==1.16.1 --with numpy==2.5.5 \
  python -m unittest discover -s scripts -p 'test_check_depots.py'
mise run bench-test
```
