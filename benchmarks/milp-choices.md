# Binary choices and shared production capacity

On the 72-model panel, jkopt closed one more gap in each of three
rounds. The additional solve was `aligninq`. On `22433` the solver
now closes the gap within 64 LPs on both rewrites where its previous
bounds had slipped. On `tr12-30` a shared production schedule reduced
the cost from 212,495 to 130,967 in the same 64 LPs. The lower bound
is 130,153, so this one remains open.

The [run list](results/milp/choices/runs.tsv) compares `92edd138` and
`10dd5e59` on December 30, 2026. Both [release builds](results/milp/choices/binaries.sha256)
use `direct` on one M5 Pro CPU thread, with no GPU. CLI trials use
one second per solve, a tolerance of `1e-8` and any tighter LP cap
listed in the run. The two builds take turns going first. Exact
arithmetic checks that each rewrite represents the same problem.
The harness checks returned points on both the rewritten model and
the input before the rewrite. Solver time excludes MPS parsing and
export. Retired instructions cover the whole process.

## Public models

These six inputs test different stopping conditions. The first
three have a cap of one LP. For the two covers we measure both early
progress and closure within one second. The production model has a
64-LP cap. Across all 161 pairs, the supplied and audited scores
agree. Passes rose from 76 to 139. Time fell from 49.39 to 29.37
seconds and instructions from 1,001.73 to 595.87 billion. Nine calls
took longer, six used more instructions and three used more pivots.

| Model | LP cap | Passes | Pivots | Solver seconds |
| --- | ---: | ---: | ---: | ---: |
| [`assign1-5-8`](results/milp/choices/public-pack-ordered.tsv) | 1 | 23 → 23 | 0 → 0 | 7.221 → 5.804 |
| [`neos-911970`](results/milp/choices/public-activation.tsv) | 1 | 16 → 16 | 0 → 0 | 0.075 → 0.074 |
| [`stein9inf`](results/milp/choices/public-extra-complement.tsv) | 1 | 0 → 23 | 251 → 0 | 0.004 → 0.001 |
| [`22433`](results/milp/choices/public-root-ordered.tsv) | 64 | 4 → 11 | 64,021 → 31,284 | 1.103 → 0.379 |
| [`aligninq`](results/milp/choices/public-root-mixed-copies.tsv) | 64 | 0 → 0 | 57,811 → 53,108 | 1.758 → 1.199 |
| [`22433`](results/milp/choices/public-close-ordered.tsv) | — | 33 → 33 | 251,469 → 89,562 | 4.136 → 1.181 |
| [`aligninq`](results/milp/choices/public-hold-expanded.tsv) | — | 0 → 33 | 1,681,593 → 1,055,307 | 33.005 → 19.719 |
| [`tr12-30`](results/milp/choices/public-line-ordered.tsv) | 64 | 0 → 0 | 148,375 → 57,006 | 2.088 → 1.015 |

Each link shows one contributing table. The other tables with the
same prefix, `public-extra-` and `public-hold-` cover further
transformations. The [form generator](../scripts/mps_forms.py)
can reorder rows and columns, rescale or duplicate rows, split
equalities, insert slacks and objective equations, reverse binary
choices, shift their origins and distribute a column across signed
copies. A rewrite tests the same underlying problem.

### Progress at fixed limits

- All 23 infeasibility decisions for `stein9inf` finished before
  the first LP. On `assign1-5-8` the median time to the same optimum
  fell from 315 to 253 ms.
- The [two weakened bounds](milp-groups.md#partial-searches) on
  `22433` now both reach 21,477. The [20 repeats](results/milp/choices/pump-limit.tsv)
  on the original each fell from 59 LPs and 4,100 pivots to 55 LPs
  and 2,844 pivots. Without the tighter cap, all 33 public trials
  used 50 LPs and 2,714 pivots. The LP limit also affects the work
  the solver can devote to heuristics.
- At 64 LPs each `aligninq` trial has a point costing 2,713 and
  a bound of 2,682. In the one-second trials, all 33 reach 2,713
  on both sides in 497 LPs and 31,979 pivots. The previous build
  timed out on every one.
- On `tr12-30` the 11 incumbents at 64 LPs previously ranged
  from 172,582 to 212,495. Every new incumbent costs 130,967.
  The supplied optimum is 130,596. The model still times out
  in every round on the wider panel.

## How the solver reduces work

### Binary choices

For a fixed count of [selected items](../src/pdlp/milp/cardinality/selection.rs),
the solver sorts the changes in price and bounds the resource consumption
of each possible suffix. If one resource cannot fit, no completion of
that prefix works. If no leaf survives a complete search, the problem is
infeasible. Running out of work or time leaves the question open.

For a range of counts, the solver can sometimes orient the decisions
so the price of each additional item is nonnegative. It then visits a
prefix once for all allowable counts. A feasible prefix can eliminate
all its extensions. One interval per resource and starting position
suffices to bound the activity of *any* remaining subset. A larger table
still gives sharper bounds for a fixed count. Both methods have a
512 KiB limit on stored intervals. A private total can be substituted
[when its cost and both limits transfer exactly](../src/pdlp/milp/reduce/singletons.rs).

The [partition search](../src/pdlp/milp/peak_partition.rs) carries
forward each resource's lower bound on the peak. With interchangeable
remaining groups it can anchor the first free job. When skipping a job
it can skip later equivalent choices after checking the whole collection
of job loads under a resource permutation. Total load is a quick
rejection test. Equal totals alone cannot authorize a swap.

### Larger covers

In [covers with an item count and a spending limit](../src/pdlp/milp/units/ordered.rs),
the solver puts the cheaper endpoint of each binary choice first. It
ranks constraints by the multisets of signed costs in them and uses
those ranks to break ties between equally priced choices. An auxiliary
total can remain in the LP. For a true range both sides stay in the
same row. This reduces sensitivity to input order without guaranteeing
a unique ordering for every model.

At the root, [zero-half cuts](../src/pdlp/milp/mir/half.rs) combine
tight inequalities. The search tries to cancel odd coefficients on
the most fractional variables first. For each proposed combination
it rebuilds the sum from original integral inequalities. For every
remaining odd coefficient it adds either `−x ≤ 0` or `x ≤ 1`. Every
coefficient is then even, so dividing by two and rounding the right
hand side down gives a valid inequality on binary points. The relaxation
guides selection. Integer arithmetic determines the cut. The search
retains at most 12 cuts per round for at most six rounds, then allows
ordinary mixed-integer rounding to continue.

[Tabu repair](../src/pdlp/milp/budget.rs) computes the cost of increasing
and decreasing a row activity once for each distinct coefficient
magnitude. Moves affecting the same row by the same amount share
those prices. Only a proposed improvement needs a full point.
After simplex, the [independent bound check](../src/pdlp/certificate/price.rs)
borrows three work arrays and overwrites their contents. A fresh
calculation still uses the original coefficients, row prices and box
endpoints, with exact replay when the rounding filter is inconclusive.

### Shared production capacity

Several [inventory paths](../src/pdlp/milp/flow/shared.rs) can compete
for the same machine time each period. A production run consumes the
quantity plus its setup time. For fixed setup decisions the remaining
production and storage problem is a network flow. Integral capacities
and demands admit an integral optimum. This justifies integer stock
states even when the input permits continuous quantities.

Small cases use [joint inventory](../src/pdlp/milp/flow/shared/stock.rs)
with two rows of costs and compact predecessor indices. The solver
derives minimum orders from future demand and reserves the line time
that other products must use. For larger state spaces it can
[charge a toll](../src/pdlp/milp/flow/shared/price.rs) per unit of
capacity, including setups. Nonnegative tolls give a lower bound. If
`Cᵢ(t)` is the minimum cost of product `i` including tolls `t`, and
`K` holds the capacities, a feasible schedule costs at least
`Σᵢ Cᵢ(t) − t·K`. Relaxing product limits makes this bound cheaper to
compute. Only a fresh evaluation of the priced paths can raise it.

[Repair](../src/pdlp/milp/flow/shared/repair.rs) reschedules one product
against the others' bookings. A candidate has to fit every period.
The solver can use [competing plans](../src/pdlp/milp/flow/shared/repair/support.rs)
to adjust tolls, then [search the remaining gap](../src/pdlp/milp/flow/shared/repair/trace.rs).
Each deviation from an independently cheapest plan and each unused
unit of priced capacity consumes part of that gap. The latter search
can exclude a better integer objective only after exhausting the
relevant possibilities.

## Generated models

The [eight panels](../scripts/check_milp_forms.py) include 364
distinct generated models across 26 families. For each family, eight
seeds have four formulations and two orders apiece. Six more seeds
have two orders with combined changes and reversed binary choices.
These additional seeds passed 310 of 312 checks, up from 184. Across
the full 1,976 pairs, passes rose from 1,192 to 1,966. Pivots fell
from 671,443 to 43,062 and solver time from 3.77 to 0.47 seconds.
The largest checked residual fell from `4.38e-12` to `4.55e-13`.

| Independent reference | LP cap | Pairs | Passes | Solver ms |
| --- | ---: | ---: | ---: | ---: |
| [Partitions](../scripts/check_group_costs.py) | 1 | 228 | 228 → 228 | 48.66 → 41.29 |
| [Excess capacity charges](../scripts/check_overloads.py) | 1 | 304 | 304 → 304 | 41.38 → 41.89 |
| [Fixed counts](../scripts/check_selections.py) | 1 | 228 | 228 → 228 | 25.21 → 27.01 |
| [Selection limits](../scripts/check_selections.py) | 1 | 228 | 182 → 228 | 304.28 → 23.33 |
| [Costed covers](../scripts/check_costed_covers.py) | 1 | 228 | 43 → 228 | 123.66 → 35.87 |
| [Adjacent groups](../scripts/check_adjacent_covers.py) | 64 | 228 | 205 → 218 | 554.51 → 240.05 |
| [Shared production](../scripts/check_shared_lots.py) | 1 | 304 | 0 → 304 | 240.38 → 25.81 |
| [Capacity prices](../scripts/check_line_prices.py) | 1 | 228 | 2 → 228 | 2,428.70 → 38.55 |

All 1,748 trials at the one-LP cap finished before the first LP,
including 86 infeasible selections. For small production cases the
reference enumerates joint production choices. In larger cases it
enumerates per-product inventory transitions at known capacity prices.
Assigning capacities to match the resulting schedules proves a
matching lower and upper bound. The solver receives only the model.

For adjacent groups the reference enumerates all masks per group.
It retains the cheapest prefix for each last mask and total count,
saturating the count at the minimum requirement. The MPS file
omits the group boundaries. LPs fell from 5,411 to 2,284. Of the 228
pairs, 20 took more LPs and 18 took more pivots. Ten trials still
reached the cap. They involve overlapping covers from seeds
[803648](results/milp/choices/generated-adjacent-covers-mixed-shifted.tsv),
[803649](results/milp/choices/generated-adjacent-covers-signed.tsv)
and [820608](results/milp/choices/held-adjacent-covers-mixed-complement.tsv).

A further 752 trials across seven other panels retained 752 passes
without an LP. They include delivery, replacement, general integer
models, shifts, inventory, group costs and weighted products. Solver
time was nearly unchanged at 255 and 256 ms in total.

## Sample and wider controls

In [two rounds on three orders](results/milp/choices/sample.tsv)
and three orders each of [combined changes](results/milp/choices/sample-mixed.tsv),
[signed copies](results/milp/choices/copies.tsv) and
[both together](results/milp/choices/mixed-copies.tsv), all 24
sample models finished. Both builds returned 255 numerical optima
and 105 infeasibility decisions. The supplied checks passed 345/360,
the [audited checks](milp-sample.md#why-the-scores-differ) 360/360.
The difference is `ic97_potential` each time.

Solver work was unchanged at 160,483 LPs and 2,827,007 pivots. Total
time moved from 21.72 to 21.69 seconds. The longest solve took 456 ms
rounded up and the largest checked residual was `2.49e-9`. In
[72 additional pairs](results/milp/choices/repeat-sample.tsv)
on [four slower models](results/milp/choices/repeat-mixed.tsv),
all passed, with identical work and time of 17.82 and 17.77 seconds.

| Wider inputs, per round | Supplied | Audited | Timeouts | Numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [Original, three rounds](results/milp/choices/compact.tsv) | 53 → 54 | 57 → 58 | 15 → 14 | 0 → 0 |
| [Signed copies](results/milp/choices/wider.tsv) | 54 → 54 | 58 → 58 | 14 → 14 | 0 → 0 |
| [Combined changes](results/milp/choices/compact-mixed.tsv) | 47 → 48 | 51 → 52 | 20 → 19 | 1 → 1 |
| [Combined with copies](results/milp/choices/wider-mixed.tsv) | 46 → 47 | 50 → 51 | 20 → 19 | 2 → 2 |

The four differences per row use the [same independent checks](exact/miplib.tsv)
as before. The combined versions of `bppc4-08`, `enlight8`,
`enlight_hard`, `f2gap401600`, `f2gap801600` and `pigeon-08`
still time out. [`ran14x18-disj-8`](milp-transport.md) also times
out with all changes and copies. Both combined trials report a
numerical error on `glass4`. The version with copies also reports
one on `sp98ir`.

At a one-second deadline, 12 unfinished comparisons had weaker
bounds. All 12 ran fewer LPs. The [64-LP comparison](results/milp/choices/fixed.tsv)
on all 72 originals had one better incumbent, two stronger bounds
and no worse incumbent or bound. Its pivot count fell from 119,590
to 109,591. A further 20 checks at fixed LP limits had no loss in
either measure. At 1,800 LPs [`tr12-30`](results/milp/choices/repeat-other.tsv)
improved its incumbent by 3,035 and its bound by 6,466. One of the
20 checks took more pivots. On [`neos-1396125`](results/milp/choices/repeat-routes.tsv)
23 extra pivots produced the same objective and bound.

## Allocation counts

We repeated all 43 [untimed allocation tables](results/milp/choices/runs.tsv)
and compared them byte for byte. Across 721 pairs, Rust requests fell
from 3,880,427 to 2,703,964 and requested bytes from 7.94 to 2.54 GB.
The [probe](milp-coordinates.md#allocation-counts) excludes parsing,
stack space and process overhead. Each reallocation counts as a
request. The peak is the highest live total for a single solve in
the row. Units are decimal.

| Problem set and LP cap | Pairs | Requests | Total MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Original, 64](results/milp/choices/heap-original.tsv) | 72 | 535,610 → 513,301 | 758.46 → 572.69 | 9.84 → 9.81 |
| [Combined sample, 1](results/milp/choices/heap-mixed.tsv) | 24 | 24,152 → 24,053 | 55.27 → 54.55 | 11.64 → 11.64 |
| [Combined with copies, 1](results/milp/choices/heap-copies.tsv) | 24 | 27,198 → 27,120 | 65.26 → 64.60 | 18.01 → 18.01 |
| [Public, several caps](results/milp/choices/heap-public-close.tsv) | 62 | 1,885,431 → 1,275,540 | 5,741.12 → 1,191.28 | 9.10 → 4.61 |
| [Generated, 1 or 64](results/milp/choices/heap-line-prices-ordered.tsv) | 520 | 694,266 → 166,380 | 709.35 → 92.50 | 1.27 → 0.45 |
| [`neos17`, 3,000](results/milp/choices/heap-check-spread.tsv) | 1 | 515,009 → 513,014 | 514.92 → 491.39 | 2.94 → 2.94 |
| [Six controls, 512](results/milp/choices/heap-check-roots.tsv) | 18 | 198,761 → 184,556 | 98.46 → 74.41 | 0.38 → 0.38 |

The public and generated rows combine several tables. Across all
pairs the number of requests rose in 49, total bytes in 66 and
peak bytes in 31. Selection and adjacent cover problems account for
23 of the peak increases. Seven are on `aligninq` and one on `22433`.
On the original `aligninq` at 64 LPs, the peak grew from 3.49 to
3.84 MB while requested bytes fell from 58.18 to 40.41 MB.

All three [previous increases on `fhnw-binpack4-4`](milp-groups.md#allocation-counts)
are gone. The original, combined and combined-with-copies peaks are
125,312, 252,290 and 349,702 bytes. On `tr12-30`, the untimed original
at 64 LPs improved from 175,319 to 130,967. All nine public production
pairs used fewer requests, fewer total bytes and a lower peak.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/choices/runs.tsv` and the two
revisions above. Build `jkopt-heap` for each revision. Check the
reference generators and replay the recorded grids with the same
thread settings.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_adjacent_covers test_check_costed_covers test_check_group_costs \
  test_check_line_prices test_check_shared_lots test_check_overloads \
  test_check_selections
mise run bench-test
```
