# Solving binary choices with a small frontier

The solver now closes all [ten previously unfinished cover trials](milp-choices.md#generated-models).
Across 2,736 tests with independent answers, passes rose from 2,069
to 2,736. None of the new runs needed an LP. On the 72 original
public models with a 64-LP cap, the largest live Rust allocation
total fell from 9.81 MB to 7.78 MB. Public pass counts held steady.

The [run list](results/milp/frontiers/runs.tsv) compares `10dd5e59`
with `35a37a68` on December 31, 2026. Both [release builds](results/milp/frontiers/binaries.sha256)
use `direct` and one M5 Pro CPU thread. No GPU ran. The builds alternate
which runs first within each table, across 4,988 CLI pairs. Each solve
has one second, a tolerance of `1e-8` and any tighter LP limit in
the run list. Solver time excludes parsing and export. Instruction
counts include the whole process. Exact arithmetic checks each
reformulation. Returned points are checked on both input versions.

## Generated models

The [chain reference](../scripts/check_adjacent_covers.py) enumerates
groups of neighboring decisions. The new [tree reference](../scripts/check_tree_choices.py)
enumerates the choices at each vertex and combines its children
by count. Each vertex needs a nonempty proper subset of two to four
items. Prices may be positive, negative or zero. Local inequalities
can mix signs across an edge. A model may have a minimum count, a
count range or no global quota. Only the reference knows the groups,
tree edges and a feasible assignment. The solver gets a flat MPS.

Each link below opens the first table in a group. The run list
identifies all seeds, orders and transformations. These 2,736 trials
use 1,014 distinct generated inputs. Counts include reformulations.

| Group | LP cap | Passes | LPs | Pivots | Solver seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Costed covers](results/milp/frontiers/generated-costed-covers-ordered.tsv) | 1 | 228 → 228 | 0 → 0 | 0 → 0 | 0.036 → 0.035 |
| [Previous adjacent covers](results/milp/frontiers/generated-adjacent-covers-ordered.tsv) | 64 | 218 → 228 | 2,284 → 0 | 43,062 → 0 | 0.239 → 0.070 |
| [Other adjacent covers](results/milp/frontiers/held-chain-extra-odd.tsv) | 64 | 913 → 924 | 6,937 → 0 | 162,784 → 0 | 0.993 → 0.312 |
| [Tree choices](results/milp/frontiers/generated-trees-ordered.tsv) | 64 | 300 → 300 | 1,207 → 0 | 46,262 → 0 | 0.245 → 0.053 |
| [Additional trees](results/milp/frontiers/held-extra-tree-ordered.tsv) | 1 | 258 → 576 | 491 → 0 | 61,891 → 0 | 0.196 → 0.102 |
| [Fresh adjacent covers](results/milp/frontiers/held-blind-adjacent-covers-expanded.tsv) | 1 | 22 → 240 | 240 → 0 | 50,405 → 0 | 0.144 → 0.073 |
| [Fresh trees](results/milp/frontiers/held-blind-tree-choices-expanded.tsv) | 1 | 130 → 240 | 203 → 0 | 106,368 → 0 | 0.094 → 0.038 |

The final two groups used 240 new inputs after the solver changes.
Each ran in two orders. They test explicit slacks, mixed changes,
redundant rows and reversed decisions. The first five groups include
development cases. Across all seven, solver time fell from 1.947 to
0.683 seconds and instructions from 95.54 to 70.60 billion. The
largest checked residual fell from `1.0004e-10` to `9.095e-13`. Time rose in 65 pairs and instructions in 111.

An additional [1,072 trials](results/milp/frontiers/control-deliveries.tsv)
on 536 inputs across 13 other groups retained every pass and took
zero LPs in both builds.

## Which decisions still matter

Suppose a row says `x + y ≤ 3z` for binary variables. It rules out
`x = 1, z = 0` and `y = 1, z = 0`. After checking the first pair the
solver can discard the value of `x` if no other unfinished row uses
it. No comparison between `x` and `y` is necessary.

The [row compiler](../src/pdlp/milp/units/frontier/conflict.rs)
does this for up to four terms. Reversing the negative terms turns
each side of a row into a knapsack inequality. A subset violates it
minimally when its weight is above capacity and removing the smallest
weight brings it within capacity. The solver checks each such pattern
as soon as its last bit is available. Longer rows use the full activity.
The [unit tests](../src/pdlp/milp/units/frontier/conflict.rs) compare
both representations with direct evaluation of all assignments.

The [search](../src/pdlp/milp/units/frontier.rs) links decisions that
participate in the same check. It tries both ends of a component and
estimates the work by adding 2ᵏ at each step, where k is the number of
earlier decisions still needed. It prefers steps that retire earlier
decisions. When branches separate, it visits smaller ones first. Only
the cheaper order runs the dynamic program.

Each state holds those live bits and a count. Two prefixes with the
same state admit the same continuations. Keeping the cheaper one is
therefore sufficient. Its two 64-bit words retain a winning assignment
without a separate history of earlier layers.

### Counts and prices

A full signed row can count some decisions as `x` and others as `1 − x`.
The sign of the objective has no bearing on the count. Given a lower
quota, the solver can merge counts as soon as every feasible suffix
guarantees that quota, provided there is no ceiling. A pure ceiling on
selected items becomes a floor on excluded ones.

To bound future selections, give each previously charged column its
largest helpful contribution in a row. Divide the remaining demand by
the largest uncharged contribution and round up. Charging all the new
helpful columns prevents counting one choice twice. Repeating this
argument for exclusions also bounds how many selections can still fit.
Moving a cut by one decision can discharge at most one unit of demand.

The [budget reduction](../src/pdlp/milp/units/ordered.rs) can omit a
spending limit during minimization. A minimum of this relaxation
settles the original problem only when it passes the omitted limit.
Rounding a row's lower bound up and upper bound down is valid for
integer activities. The continuous cost equation stays intact.

The generic path accepts 13 to 128 binary variables, at most 2,048
rows and integer costs and coefficients of magnitude at most 65,535.
It permits at most 12 live decisions.
Each local row can involve at most 13 columns. Longer rows must
cover every decision with weights of magnitude one. Tables, retained states and row
checks also have explicit limits. Reaching a limit returns control to
the other search methods. The final point is checked on the original
model after reconstruction. Zero LPs means the solver avoided linear
relaxations. It still spent CPU time on ordering, state transitions and
validation.

## What changes inside an LP search

- [Neighborhood searches](../src/pdlp/milp/neighborhood.rs) delay
  constructing the LP until the price check leaves a reason to run it.
  They share unchanged data and update a private set of variable bounds.
- [Branch probes](../src/pdlp/milp/branching.rs) change one interval at
  a time. Serial probes consume the answer before the next relaxation.
  Parallel workers keep private sessions.
- [Simplex](../src/pdlp/simplex.rs) can share the scaled matrix while
  the coefficient storage and scaling agree. A changed matrix needs a
  fresh scaling. Each session retains its own basis and factorization.
- [Price checks](../src/pdlp/certificate/price.rs) reconstruct prices
  from the input. They can borrow idle workspace and stream the exact
  fallback over the active rows. The [infeasibility test](../src/pdlp/certificate.rs)
  retains the same separation threshold.


## Sample and wider controls

The [24-model sample](results/milp/frontiers/sample.tsv) ran twice in
each of three orders, then in three orders each of [combined changes](results/milp/frontiers/sample-mixed.tsv),
[signed copies](results/milp/frontiers/copies.tsv) and [both together](results/milp/frontiers/mixed-copies.tsv).
Both builds returned 255 numerical optima and 105 infeasibility
decisions. Both passed 345/360 supplied and 360/360 [audited checks](milp-sample.md#why-the-scores-differ).
Only `ic97_potential` separates the two scores.

Each build used 160,483 LPs and 2,827,007 pivots. Total solver time
was 21.56 and 21.61 seconds, with a slowest solve under 457 ms and
a largest residual below `2.49e-9`. In [72 extra pairs](results/milp/frontiers/repeat-sample.tsv)
on [four slower models](results/milp/frontiers/repeat-mixed.tsv),
both builds passed every check with identical LP and pivot counts.

| Wider inputs, per round, both builds | Supplied | Audited | Timeouts | Numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [Original, three rounds](results/milp/frontiers/compact.tsv) | 54 | 58 | 14 | 0 |
| [Signed copies](results/milp/frontiers/wider.tsv) | 54 | 58 | 14 | 0 |
| [Combined changes](results/milp/frontiers/compact-mixed.tsv) | 48 | 52 | 19 | 1 |
| [Combined with copies](results/milp/frontiers/wider-mixed.tsv) | 47 | 51 | 19 | 2 |

The four differences per row use the [same independent checks](exact/miplib.tsv)
as before. The combined versions of `bppc4-08`, `enlight8`,
`enlight_hard`, `f2gap401600`, `f2gap801600` and `pigeon-08` time
out. With copies, [`ran14x18-disj-8`](milp-transport.md) also times
out. Both combined trials report a numerical error on `glass4`.
The version with copies also reports one on `sp98ir`.

### Unfinished searches

With a one-second limit on the wider panel, four bounds improved
and 27 weakened. All 27 ran fewer LPs before timing out. The
[64-LP comparison](results/milp/frontiers/fixed.tsv) on the 72
originals and [20 comparisons at other fixed limits](results/milp/frontiers/repeat-bounds.tsv)
kept every objective and bound. The former took 25 more pivots on
`neos-1396125`. The latter took 424 more across `neos-1396125`,
`tr12-30` and `berlin_5_8_0`. [`tr12-30`](results/milp/frontiers/repeat-other.tsv)
still costs 130,967 with a bound of 130,153 after 1,800 LPs.

In [136 additional checks](results/milp/frontiers/pump-limit.tsv),
including [reversed decisions](results/milp/frontiers/pump-stress-complement.tsv),
one incumbent and two bounds improved on `neos-4954672-berkel`.
Pivots rose from 314,566 to 315,874. Timed runs can change how
much work fits into a heuristic even with the same overall LP cap.
The untimed allocation runs below give a separate check on equal work.

Across [88 comparisons](results/milp/frontiers/public-root-ordered.tsv)
of `22433` and `aligninq`, both builds closed all 66 gaps in the
one-second runs. At 64 LPs both closed all 11 on `22433` and none
of the 11 on `aligninq`. The total stayed at 19,360 LPs and 1,229,261
pivots.

## Allocation counts

We repeated all 44 [allocation tables](results/milp/frontiers/runs.tsv)
and compared them byte for byte. The [untimed probe](milp-coordinates.md#allocation-counts)
measures Rust allocations inside a solve, excluding parsing, stack
space and process overhead. Each reallocation counts as a request.
The peak is the highest live total for one solve in the group. Units
are decimal. In all 215 public pairs, status, objective, bound,
violation, LPs and pivots matched exactly.

| Input group | Pairs | Requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Originals, 64 LPs](results/milp/frontiers/heap-original.tsv) | 72 | 513,301 → 510,086 | 572.69 → 538.39 | 9.81 → 7.78 |
| [Combined sample, one LP](results/milp/frontiers/heap-mixed.tsv) | 24 | 24,053 → 24,034 | 54.55 → 54.50 | 11.64 → 11.64 |
| [Combined with copies, one LP](results/milp/frontiers/heap-copies.tsv) | 24 | 27,120 → 27,101 | 64.60 → 64.55 | 18.01 → 18.01 |
| [`22433` and `aligninq`](results/milp/frontiers/heap-public-root-ordered.tsv) | 26 | 652,798 → 647,362 | 804.79 → 695.51 | 4.61 → 4.10 |
| [Other public controls](results/milp/frontiers/heap-check-spread.tsv) | 69 | 2,319,609 → 2,298,516 | 4,552.85 → 4,155.82 | 16.30 → 16.30 |
| [Generated choices](results/milp/frontiers/heap-trees-ordered.tsv) | 627 | 666,095 → 129,043 | 393.58 → 95.33 | 0.63 → 0.28 |

Across all 842 pairs, request counts and requested bytes fell in
710 and held steady in the rest. Peaks fell in 697 and increased
in two. On [two trees with seed 141524](results/milp/frontiers/heap-extra-tree-ordered.tsv)
the peak rose by 76 bytes for `ranges` and 68 bytes for `reserves`,
from 25,652 bytes each. All 120 [fresh allocation checks](results/milp/frontiers/heap-blind-adjacent-covers-expanded.tsv)
improved on all three measures.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/frontiers/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision. Check the
reference generators and replay the recorded grids with the same
thread settings.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_adjacent_covers test_check_costed_covers test_check_group_costs \
  test_check_line_prices test_check_shared_lots test_check_overloads \
  test_check_selections test_check_tree_choices
mise run bench-test
```
