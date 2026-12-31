# Recovering large slacks in mixed-integer models

With one LP available per solve, jkopt reached **10,152 of
10,152 optima** across 729 generated models, up from 314. The
new solver used no LPs or simplex pivots. It selected a cheapest
binary assignment, constructed continuous coordinates and checked
the original rows. This works when the cost of a relaxation that
keeps only some of the rows is attainable on the full problem.

## One LP per solve

| [Generated trials](results/milp/slacks/passes.tsv) | Pairs | Passes before → after | Earlier LPs | Earlier pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 7,776 | 282 → 7,776 | 7,505 | 1,794,311 | 4,904.23 → 186.69 | 257.394 → 1.029 |
| Holdout | 2,376 | 32 → 2,376 | 2,342 | 371,241 | 996.66 → 61.96 | 50.155 → 0.529 |
| Total | 10,152 | 314 → 10,152 | 9,847 | 2,165,552 | 5,900.88 → 248.65 | 307.549 → 1.557 |

The earlier solver reported 9,065 numerical errors, 724 node
limits and 363 optima. Of those optima, 38 signed and 11
redundant rewrites matched the objective but failed the independent
check in the original row units. For example, on
[`grid-0-332110`](results/milp/slacks/grid-signed.tsv) the original
residual was `19/1073741824`, above `1e-8`. The new solver's
largest residual across both rewritten and original rows was
`7.11e-15`, rounded up. Every paired solve took less time. The
process used more instructions on 98 pairs.

The [generator](../scripts/check_slack_steps.py) couples four
to nine switches to bounded continuous variables and large,
nonnegative private slacks. Every resource equality involves
switches and several shared variables. The private slacks in
the construction range from 9 million to 480 million. The
generator enumerates every binary assignment after dropping
rows with continuous terms. It checks a dyadic point at the
resulting bound using integer arithmetic. The solver receives
only the MPS file.

The development set covers 432 models in 18 forms each. The
first group uses a single selection count. The second introduces
signed counts, upper or lower limits, composite factors and
prime powers. The third uses disjoint groups, partially covered
switches or no count row at all. The [rewrites](../scripts/mps_forms.py)
change row units, split equations, complement or shift integer
variables, add copies, transfer objective coefficients or mix
several of these changes.

We drew new seeds after freezing the solver at `9100a613`.
The 297 holdout models used four forms at two orders each. The
last group had three or four selection groups, eight to 41 shared
coordinates, two to four resource equations per coordinate on
average and slack multipliers including 27, 39 and 49. Its
distribution was defined in advance. No model in that group
was used to tune the solver.

| Holdout family | Models | Trials | Earlier passes | New passes |
| --- | ---: | ---: | ---: | ---: |
| Single count | 54 | 432 | 10 | 432 |
| Signed counts | 54 | 432 | 9 | 432 |
| Partial coverage | 54 | 432 | 12 | 432 |
| Additional groups | 135 | 1,080 | 1 | 1,080 |

These are related models designed to expose a recovery problem.
They do not estimate the success rate on arbitrary MILPs.

## Why the cost is optimal

The [selection routine](../src/pdlp/milp/cardinality/selection/marginal.rs)
keeps disjoint sets of signed binary terms of equal magnitude.
It complements negative terms and merges matching sides of a
count, including a complete reversal of the signs. A mixed
row can give an upper bound on the count when the dropped
contribution is nonnegative throughout its box. The analogous
lower bound needs a nonpositive contribution. Partial overlaps
can stay in the final check.

In each group, the number of negative prices clamped to the
allowed count gives an optimal size. Partitioning the prices at
that rank finds a cheapest set. Each uncovered switch takes a
cheapest endpoint. If an equality carries a price on a private
continuous variable, exact row operations can move the price
back to the switches. Constants do not affect the ordering.
A residual continuous price or inexact substitution makes this
shortcut inapplicable.

This gives a lower bound for minimization, with the signs
reversed for maximization. It becomes the optimum only after
the solver verifies a completion at the same cost. The solver
checks bounds and rows and recomputes the original objective.
A rounded private slack can leave a small residual. In that case
each affected row must also have its own unpriced continuous
variable on a half-line. The check at its finite endpoint proves
that moving just this variable can meet the row exactly over
the reals. The returned floats must still pass the caller's
tolerance. No failed completion establishes infeasibility.

## Why a shared correction helps

For a private equation `a·x + c y = b`, rounding the dot
product before the division can put `y` one float too far
away. The [reconstruction](../src/pdlp/milp/reduce/singletons.rs)
uses a fused multiply-add to measure the remainder after the
division and corrects the quotient. Even the nearest float can
still miss when `|c|` times the local spacing of `y` exceeds
the allowed residual.

The [shared correction](../src/pdlp/milp/reduce/singletons/grid.rs)
expresses each spacing in row units as an odd factor times a
power of two. It chooses power-of-two steps for the shared
coordinates that move every incident row by whole units.
After cancelling common row factors, small integer equations
determine shifts that can align several private variables at
once. Each pass handles one prime power and preserves the
earlier corrections. When a diagonal has a common factor
with the modulus, a further equation on the remaining terms
retains the divisibility condition.

The calculation only proposes coordinates. The solver checks
the actual floats after reconstruction and undoes failed changes.
It can skip the correction above 64 moving coordinates, 4,096
rows or variables, 32,768 entries, reduced odd factors above 63
or a combined step of at least `2^30`. The direct selection
routine has tighter limits of 64 switches and 768 rows and
variables. Models outside these limits can still take other
solver paths.

## Independent checks

The [generator tests](../scripts/test_check_slack_steps.py) check
180 witnesses and read back 72 raw files through HiGHS, evaluating
their rows with exact fractions. Rust tests cover a quotient off by
one float, sign changes, common factors, nonunit diagonals, inexact
price transfers, impossible completions and the tolerance boundary.
The Lean replay checks the existing certificate corpus. It does
not prove this MILP search.

A separate numerical check used the first two shapes per
family at seeds 72145 and 72146, one thread, HiGHS 1.16.1,
zero relative MIP gap and primal, dual and MIP feasibility
tolerances of `1e-9`.

| HiGHS on 16 models | Correct costs | Solve errors | Reported infeasible | Other costs |
| --- | ---: | ---: | ---: | ---: |
| Original rows, presolve on | 4 | 11 | 0 | 1 |
| Original rows, presolve off | 3 | 0 | 9 | 4 |
| Rows divided by 4,096, presolve on | 16 | 0 | 0 | 0 |
| Rows divided by 4,096, presolve off | 16 | 0 | 0 | 0 |

For example, with presolve on, the unscaled `grid-1` at seed
72146 returned zero where enumeration and the exact witness
give −31. Dividing every constraint and its side by the same
power of two changes numerical conditioning. The jkopt trials
used the original generator and the stated rewrites throughout.
Their reference costs come from enumeration.

## Allocation counts

We repeated all [10,416 pairs](results/milp/slacks/allocations.tsv)
with the [counting allocator](milp-coordinates.md#allocation-counts)
and no time limit. Every repeated table was byte identical.
The counts include solver setup and the returned point. They
exclude parsing, stack space and allocator overhead. The peak
is the largest live total in any one solve.

| Cases | Pairs | Allocation requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| Development | 7,776 | 4,462,587 → 60,990 | 3,473.34 → 76.72 | 0.854 → 0.140 |
| Holdout | 2,376 | 1,690,510 → 58,714 | 1,464.95 → 82.43 | 1.128 → 0.143 |
| Public controls | 264 | 790,607 → 790,607 | 1,076.51 → 1,076.51 | 18.014 → 18.014 |

All 10,152 generated pairs used fewer requests, fewer requested
bytes and less peak live memory. Requests fell 98.05% overall on
these pairs and requested bytes fell 96.78%. In 6,804 cases the
only allocation was for the returned point. Shifts, copied columns
and some transfers of prices still use temporary storage. The
public controls matched on every recorded field, including the
original and reversed 72-model panel at limits of 64 and 32 LPs.

## Full sample

Both builds finished every model within one second in all
**217 trials per model**. We repeated the [previous 201](milp-horizons.md)
and added two fresh orders for each of eight forms. This gives
212 distinct combinations of form and order across 18 forms.
Every trial had **24/24 audited passes** and **23/24 supplied
passes**. The sole difference remains the
[reference for `ic97_potential`](milp-sample.md#why-the-scores-differ).

| Trials | Supplied checks | Audited checks | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous 201 | 4,623 | 4,824 | 1,879,952 | 36,305,976 | 5,233.17 → 5,244.37 | 257.589 → 257.980 |
| Extra 16 | 368 | 384 | 149,664 | 2,882,550 | 415.45 → 416.35 | 21.169 → 21.234 |
| All 217 | 4,991 | 5,208 | 2,029,616 | 39,188,526 | 5,648.63 → 5,660.72 | 278.758 → 279.214 |

The 3,689 optimal and 1,519 infeasible results agreed on
status, objective, bound, LP count and pivot count. The checked
residual decreased on 20 rewrites of `neos-3610040-iskar` and
15 of `prod1`. Every other residual was identical. Both maxima
were below `4.66e-10`.

Sample time rose by 0.16%, with 2,625 faster and 2,579 slower
solves. The slowest solve fell from 0.563 to 0.555 seconds.
Instructions rose 0.21% overall. The largest increase was on
`timtab1` at 0.68% more instructions. That model accounted for
38,491,779 of 39,188,526 pivots and 87.53 seconds in the new build.
The speedup on generated models did not carry over to this panel.

## Wider controls

| 72-model panel | Supplied checks | Audited checks | Timeouts | Stronger / weaker bounds on common timeouts |
| --- | ---: | ---: | ---: | ---: |
| Original, five rounds | 280 | 300 | 60 | 3 / 24 |
| Mixed shifts | 56 | 60 | 12 | 2 / 4 |
| Mixed signed copies | 55 | 59 | 13 | 1 / 5 |
| Transferred costs | 51 | 54 | 18 | 1 / 7 |
| Transfers with other changes | 48 | 51 | 21 | 1 / 8 |

Both builds passed the same checks. Every original round held
56 supplied and 60 audited passes. On the original timeouts
the weaker bounds occurred five times each on `gen-ip002`
and `mas74`, four times each on `gen-ip054`, `mas76` and
`neos17`, and twice on `sp98ir`. Incumbent costs changed only
on `neos-4954672-berkel`, worsening from 3,367,974 to 3,405,745
with [transferred costs](results/milp/slacks/wide-prices.tsv)
and improving from 3,759,538 to 3,719,618 with
[additional changes](results/milp/slacks/wide-mixed-prices.tsv).
The comparisons use `1e-8`, absolute or relative.

With a [64-LP limit](results/milp/slacks/fixed.tsv) both
builds reached 52 supplied and 56 audited passes. In
[reverse order at 32 LPs](results/milp/slacks/reverse.tsv)
both reached 51 and 55. All bounds and incumbent costs held.
At 64 LPs `neos-1396125` needed 21,988 pivots, down from
22,125. No other pivot count changed at these limits.

### Matched work on the 12 timeouts

To separate progress under a deadline from the cost of the same
search, we repeated the 12 original timeouts with LP limits low
enough for both builds to reach them. We chose the limits after
seeing the one-second runs. Each input ran five times. None
closed its gap.

| LPs per solve | Models | Pairs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| [128](results/milp/slacks/effort-128.tsv) | 2 | 10 | 232,768 → 232,377 | 98.94 → 98.74 | 5.044 → 5.268 |
| [2,048](results/milp/slacks/effort-2048.tsv) | 4 | 20 | 611,330 | 162.22 → 162.25 | 7.779 → 7.984 |
| [16,384](results/milp/slacks/effort-16384.tsv) | 6 | 30 | 2,721,620 | 176.14 → 176.18 | 9.064 → 9.059 |
| Total | 12 | 60 | 3,565,718 → 3,565,327 | 437.30 → 437.17 | 21.886 → 22.311 |

All 60 pairs agreed on status, bound, incumbent cost and residual.
Both used 533,760 LPs. Only `neos-1396125` changed its pivot
count. Despite 391 fewer pivots overall, the new build ran
slower on 53 pairs and took 1.94% more time in total. The
largest relative slowdown was 5.58% on `sp98ir`. The advantage
on the generated models comes with a measured cost here.

## Reproduce the comparison

The [run list](results/milp/slacks/runs.tsv) gives each
manifest, order, seed and budget. The [binary hashes](results/milp/slacks/binaries.sha256)
identify the release builds. The earlier CLI at `6d16c04b`
and allocation probe at `f656b450` use the same solver.
The newer probe records numerical errors so those failures
remain in the tables. Both candidate binaries use `9100a613`.

The CLI trials ran on December 31, 2026 on an Apple M5 Pro
with `direct`, one CPU thread, one second per solve and tolerance
`1e-8`. The builds alternated first position. Solve times exclude
parsing and export. Instructions cover the process. Other local
jobs ran alongside some trials. No GPU ran these solves.

Use the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and set `runs=benchmarks/results/milp/slacks/runs.tsv` in
the [replay loop](milp-windings.md#reproduce-the-comparison).
Use the same [allocation probe](harnesses/milp_heap.rs) for
both builds.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_slack_steps test_check_milp_forms \
  test_report_milp_forms.SavedComparisons.test_saved_slacks \
  test_report_milp_heap.HeapRecord.test_saved_slacks_heap
mise run bench-test
```
