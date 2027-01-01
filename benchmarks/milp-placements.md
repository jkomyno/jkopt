# Continuous placements with alternative rules

The new solver verified `glass4` in all five one-second trials. It
returned the objective 1,200,012,600 with zero residual in 25–26 ms
each time. The old solver timed out in all five. This brought the
wider panel to 60/72 with audited references and 56/72 with supplied
references.

The [run list](results/milp/placements/runs.tsv) compares [release
builds](results/milp/placements/binaries.sha256) `b89c6541` and
`406e743a` on an M5 Pro on December 31, 2026. Each uses `direct` on one
CPU thread. The CLI allows one second per solve with tolerance `1e-8`
and the listed LP limits. Execution order alternates within tables.
Solve time excludes parsing and export. Instruction counts cover the
process. Times on this shared machine can vary.

## Sample and wider controls

The [two scores](milp-sample.md#why-the-scores-differ) check the same
solve against two sets of references. On the 24-model sample only
`ic97_potential` differs. The independent integer proof gives 3,942.

| CLI trials | Supplied, before → after | Audited, before → after | Total solve seconds, before → after |
| --- | ---: | ---: | ---: |
| 24 models × 49 trials | 1,127 → 1,127 | 1,176 → 1,176 | 69.69 → 69.77 |
| Four extra rewrites per model | 92 → 92 | 96 → 96 | 5.824 → 5.821 |
| 72 models × five rounds | 275 → 280 | 295 → 300 | 79.86 → 74.98 |
| 72 with shifts and other changes | 55 → 56 | 59 → 60 | 16.54 → 15.57 |
| 72 with signed copies and other changes | 54 → 55 | 58 → 59 | 18.12 → 17.15 |
| 72 with a limit of 64 LPs | 50 → 51 | 54 → 55 | 2.684 → 2.709 |

Across all 1,272 sample pairs, every status, objective, bound, residual,
LP count and pivot count matched. The new build reported 901 optima
and 371 infeasible results. The largest residual was below 2.49 × 10⁻⁹.
Neither build timed out. Both used 500,444 LP solves and 9,972,423
pivots. Instructions fell 0.16% and total solve time rose 0.11%.
The slowest solve with the new build took 461.31 ms.

`glass4` accounts for the wider gains. The five rounds left 12
timeouts each, down from 13. On the 60 unfinished searches, 12 bounds
strengthened and 17 weakened. The incumbent on `neos-1396125` improved
once and worsened once. With shifts, 12 searches timed out. With signed
copies as well, `ran14x18-disj-8` timed out and `sp98ir` returned a
numerical error. The latter run still had 12 timeouts in total.

At 64 LPs, only `glass4` changed objective or bound. On `neos-1396125`,
the same incumbent and bound required 23,362 pivots after the change,
up from 22,557. That increase did not recur consistently. All 20
additional pairs matched on objective and bound. The LP limit still
permits variation in the work inside a search.

| Cap on `neos-1396125` | Pairs | Median pivots, before → after | Median ms, before → after |
| ---: | ---: | ---: | ---: |
| 32 | 4 | 17,725 → 17,725 | 230.26 → 229.96 |
| 64 | 8 | 22,102.5 → 22,093 | 301.34 → 301.53 |
| 128 | 8 | 34,860 → 34,853.5 | 592.25 → 591.99 |

## Generated models

The three generators below supplied 1,010 models. Of those, 910
entered an initial comparison. Another 100 used separate seeds and
34 layouts each across 16 forms. The initial sloped cases allowed
64 LPs. All other cases allowed one LP.

| Family | Models | CLI trials | Verified before | Verified after |
| --- | ---: | ---: | ---: | ---: |
| Separation rules | 200 | 1,850 | 0 | 1,850 |
| Sloped boundaries | 390 | 1,380 | 675 | 1,380 |
| Alternative dependencies | 420 | 1,080 | 9 | 1,080 |
| Total | 1,010 | 4,310 | 684 | 4,310 |

All 4,310 new results were optima with maximum residual below
2.28 × 10⁻¹³. The comparison went from 7,192 LPs and 264,120 pivots to
zero of each. Total solve time fell from 1.118 to 0.419 seconds.
Each solve was faster in this run. Process instructions fell 10.41%
in total but rose on 1,004 individual trials.

## Rewriting `glass4`

Each row counts trials of one public model. The first row used
256 LPs. The others used one LP. The earlier solver verified none.
The new solver used zero LPs and pivots. A numerical error means
that it could not return a point meeting all checks.

| Layouts | Trials | Verified after | Numerical errors after |
| --- | ---: | ---: | ---: |
| Three column orders | 3 | 3 | 0 |
| Four mixed rewrites with shifts | 4 | 4 | 0 |
| 16 forms including the original order | 66 | 65 | 1 |
| Further rewrites with all slacks explicit | 450 | 317 | 133 |
| Further mixed rewrites | 122 | 120 | 2 |
| Total | 645 | 509 | 136 |

All 509 reported optima passed. The largest residual was
9.999895 × 10⁻⁹ rounded up. Fully expanded seed `351867` failed
in the 66 trials. In the last row of mixed rewrites, seeds `533219`
and `307265` failed. The stress cases include previously difficult
seeds. These counts describe the chosen tests and cannot estimate
failure rates on other models.

Across the 645 pairs, process instructions fell 33.17% while solve
time rose 11.70%, from 39.22 to 43.81 seconds. In the 450 additional
fully expanded cases the earlier solver stopped at the LP limit 447
times and returned three numerical errors. The new search spent more
time on recovery, taking 37.61 seconds overall, up from 28.58.

### Limits of binary64 output

Four of the unsuccessful rewrites admit no binary64 point that
can pass both the original and expanded checks near the reference
cost. These are expanded seeds
[`438205` and `438273`](results/milp/placements/stress-438201.tsv),
expanded seed [`687751`](results/milp/placements/stress-687591.tsv)
and mixed seed [`533219`](results/milp/placements/stress-weak-mixed.tsv).
This concerns the coordinates the solver can export. All four
remain failures in the score.

The [spacing diagnostic](../scripts/prove_slack_spacing.py)
finds two equations with the same continuous terms in each of
these four rewrites. Each equation also has a switch, a nonnegative
slack with coefficient three and an integer right side. If both
switches are off, each slack is at least `2^27`, so both binary64 values
are multiples of `2^-25`. Subtraction cancels the shared terms.
The difference of the right sides is indivisible by three, so
the distance to the nearest multiple of `3 × 2^-25` is at least
`2^-25`. This exceeds the combined allowance of `2 × 10^-8`.

At least one switch must therefore be on. The checker uses
nonnegativity of the corresponding slack to bound the shared
terms. It tests the union of the four necessary conditions against
the original placement choices, with bounds rounded outward.
For these four layouts the checker excludes every branch after
examining 17,097 boxes. The other 132 failures in that panel
remained open at the time.

A later test found a fifth such layout, expanded seed `76122779`.
Its shared terms have opposite signs, so adding the equations
eliminates them. With both switches off, the slacks are at least
`2^25` and both have coefficient seven. The sum of the right sides
is 662,400,000. Its distance from the nearest multiple of
`7 × 2^-27` is `3 × 2^-27`, again more than `2 × 10^-8`.

The diagnostic derives each spacing from the slack's lower bound
and coefficient. It keeps both possibilities for which switch is
on and checks the union across all five layouts in 17,279 boxes.
This rules out an acceptable binary64 point on those five layouts.
It leaves the real-valued feasible regions and the scores unchanged.

With the compact panel cached, replay the calculation and its
[negative controls](../scripts/test_prove_slack_spacing.py).

```sh
mise exec -- uv run scripts/test_prove_slack_spacing.py
mise exec -- uv run scripts/prove_slack_spacing.py
```

## Allocation counts

The [probe](harnesses/milp_heap.rs) measures allocations
during a single-threaded solve without a deadline, excluding parsing.
Total MB sums requested bytes, including allocations reused or freed
later. The peak is the maximum live allocation count in bytes across
the individual solves. Every complete table reproduced byte for byte.

| Allocation trials | Pairs | Requests, before → after | Total MB, before → after | Peak bytes, before → after |
| --- | ---: | ---: | ---: | ---: |
| Generated models | 4,310 | 1,719,528 → 306,959 | 400.70 → 68.68 | 185,863 → 25,468 |
| Targeted `glass4` runs | 28 | 297,228 → 4,338 | 1,786.32 → 16.61 | 2,158,389 → 282,340 |
| Sample and 72-model controls | 264 | 1,068,906 → 1,040,769 | 1,401.83 → 1,380.50 | 18,014,136 → 18,014,136 |

All generated trials used fewer requests, fewer requested bytes and
a lower peak. In the 264 controls, the new recognizer allocated memory
before declining some inputs. Eleven pairs requested more memory,
61,024 bytes in total across `pk1`, `neos-3135526-osun` and
`markshare2`. No peak increased. All controls except `glass4` matched
on status, objective, bound, violation, LP count and pivots.

The targeted runs cover the seven initial probes and 21 of the 24
additional mixed shifts. The baseline heap probe stopped with
`NumericalError` at one LP on seeds `193378`, `193388` and `193391`
on both attempts. Those three have no allocation comparison. All
24 remain in the [CLI table](results/milp/placements/stress-193370.tsv).

## Which models qualify

The [recognizer](../src/pdlp/milp/disjunction/extent.rs) looks for groups
that select exactly one alternative. An alternative activates one or
more affine inequalities on continuous quantities. A group can touch
up to four quantities. The objective prices the quantities individually
and also prices a shared maximum such as the latest finish time.

The solver reads the direction of the finish constraints to identify
that maximum. Its price can be below an individual start price. Each
switch can use either orientation of two consecutive integer values.
The recognition limits include 32 continuous coordinates, 128 groups,
32 alternatives per group, 4,096 columns, 4,096 rows and 32,768 matrix
entries. The solver can ignore disabled inequalities for a lower bound.
It checks all of them on a returned point.

## How the solver bounds the price

With [two or three coordinates](../src/pdlp/milp/disjunction/extent/vertices.rs),
the search can enumerate intersections of boundary planes. It includes
places where the identity of the last finish changes. On each resulting
piece the price is affine. Scaled integer determinants give candidate
rational vertices, and outward rounding gives price bounds. Before
exporting a rational point with a nonzero numerical residual, the solver
checks the unrounded point against every input row by exact sums of
products. The exported point still needs to pass the requested tolerance.

When each inequality has at most one positive coefficient after
orientation, a violated inequality determines which quantity must rise.
The [search](../src/pdlp/milp/disjunction/extent/raise.rs) follows the
effect through previously selected rules. It keeps a bit mask of groups
using each coordinate and revisits only affected choices. Forced choices
come first. Otherwise, the sum of the two cheapest possible moves helps
choose a group, and the cheaper move runs first. This score only sets
the order. Each price bound rounds down. A completed search can establish
optimality when the checked point's upward price meets the bound.

For general slopes, a [coarse grid](../src/pdlp/milp/disjunction/extent/grid.rs)
can propose a point. The [interval search](../src/pdlp/milp/disjunction/extent/proof.rs)
bounds the entire continuous domain. Within each box, it keeps every
alternative still possible, joins their coordinate intervals and charges
for later starts and finishes together. If the remaining T budget gives
an upper endpoint `e` for a coordinate starting at `l`, a rise to `x`
must satisfy `p x + c (x − l) ≤ p e`, where `p` prices the finish and
`c` prices the coordinate. A downward bound on the correction
`c (e − l) / (p + c)` safely tightens `e`.

For pure differences, any fixed feasible choice has a least solution.
Its coordinates are longest path lengths from the starting lower bounds.
The solver finds a binary unit shared by all those bounds and edge
lengths. It can then skip the gaps between consecutive multiples of
that unit. A general affine slope disables this shortcut.

The two branch searches share 32,768 visits. For difference rows where
individual prices sum to more than the peak price, the first can use
three quarters of the allowance. Otherwise it can use one quarter. The
second inherits all unused visits. The separate grid search has its own
limits. Running out of work leaves the general MILP solver available.
Zero LP solves still includes this work.

## Recovering the original variables

Introducing explicit slacks can make a feasible point hard to represent.
For example, at a magnitude of 2²⁷ the distance to the next larger
binary64 number is about 2.98 × 10⁻⁸. A slack on that scale can miss
a 10⁻⁸ row tolerance even after rounding to the nearest value.

If reconstruction fails, the [recovery search](../src/pdlp/milp/repair/lift.rs)
can exchange unpriced switches and consider simultaneous changes of
several coordinates in representable increments. It recomputes private
slacks and checks the price, rows, bounds and integrality on the input.
It first reserves some room for rounding on tight rows, then can spend
the full tolerance. After a successful retry, a shorter pass can move
the point away from the limit. The earlier point remains available if
that pass fails. The benchmark separately checks the original model
after undoing each rewrite. A numerical failure leaves feasibility and
optimality unresolved.

## Independent references

| Family | Reference calculation |
| --- | --- |
| [Separation rules](../scripts/check_separations.py) | Enumerate one choice per group and use longest paths. Include fractional distances, paired coordinates, coupled clearances and low or tied finish prices. |
| [Sloped boundaries](../scripts/check_affine_separations.py) | Intersect boundary lines in two dimensions, include finish ties and use integer arithmetic and rational costs. |
| [Alternative dependencies](../scripts/check_dependencies.py) | Enumerate choices, reject cycles with positive increments and compute least quantities in topological order. |

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/placements/runs.tsv` and builds
`b89c6541` and `406e743a`. Use the same comparison scripts for both.
The [solver counts](results/milp/placements/passes.tsv) and
[allocation changes](results/milp/placements/allocations.tsv)
give the expected totals for each table.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_separations test_check_affine_separations test_check_dependencies \
  test_check_milp_forms test_compare_known_milp
mise run bench-test
```
