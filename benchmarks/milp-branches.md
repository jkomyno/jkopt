# Shared switches in inventory, networks and covers

jkopt solved **15,888 of 15,888 generated MILP trials** with at most
one LP allowed. The previous build solved 8,030 and hit the LP limit
on 7,858. The new build used no LPs or simplex pivots. It still did
work to construct and prove each optimum, including stock transitions,
path searches and price updates. Across 2,288 models the process
retired 79.6% fewer instructions in total.

## One LP per solve

| [Inputs](results/milp/branches/passes.tsv) | Pairs | Passes before → after | Earlier LPs | Earlier pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 8,912 | 4,899 → 8,912 | 6,133 | 807,138 | 1,034.63 → 200.18 | 44.758 → 1.168 |
| Revisited | 1,184 | 548 → 1,184 | 636 | 175,818 | 55.68 → 32.92 | 1.664 → 0.464 |
| Fresh holdout | 5,792 | 2,583 → 5,792 | 4,450 | 539,483 | 738.85 → 140.34 | 35.222 → 1.406 |
| All | 15,888 | 8,030 → 15,888 | 11,219 | 1,522,439 | 1,829.16 → 373.44 | 81.644 → 3.038 |

The development panel uses 58 generator streams and 1,416
models. We ran four forms on all models and another 14 on a
232-model subset. The [rewrites](../scripts/mps_forms.py) include
uneven row scaling, extra columns, variable complements and moving
costs along equalities. These are repeated measurements of related
models.

An initial [allocation run](results/milp/branches/allocations.tsv)
at `8f8c6566` found 520 one-LP stops in 5,408 trials. Those rows
are in the `heap-pre-` tables. Scaling a cost total could obscure
the rate on an order. Shifting costs along balances could also
make marginal rates negative. We corrected both cases on separate
development inputs. The revisited panel includes all 148 inventory
and supplier models from that run, including every miss.

After freezing `7fe4c338`, we drew fresh seeds for 724 models
across 67 streams, including three streams with actual rebates or
storage credits. Each model ran in two orders for each of four
forms. The holdout and revisited panels used the same four forms.
Their reference optima come from independent calculations.

| Structure | Models | Trials | Earlier passes | New passes | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cyclic inventory | 504 | 3,952 | 1,768 | 3,952 | 5.285 → 1.351 |
| Directed networks | 660 | 4,560 | 1,686 | 4,560 | 1.659 → 0.426 |
| Weighted covers | 1,124 | 7,376 | 4,576 | 7,376 | 74.700 → 1.261 |

All 67 streams took less total solver time. In individual pairs,
922 solves took longer and 1,576 processes used more instructions.
The longest new solve took 20.39 ms. The largest residual across
rewritten and original rows was below `4.55e-13`. Of the 8,030
pairs accepted on both builds, 298 residuals decreased and 340
increased, by at most `2.28e-13` in the latter group. Six
objective values and eight bounds changed by less than `1.78e-14`.
Every new objective matched the independent reference exactly
when read as a binary64 value.

## How the solver saves work

### Cyclic inventory

Between two open suppliers, each period without a purchase fixes
the previous stock. The [inventory solver](../src/pdlp/milp/flow/cyclic.rs)
combines those periods before generating stock levels. On a
backward walk it subtracts demand from each capacity and retains
the tightest bound on ending stock. Summing carrying rates prices
that stock. The cost of the intervening demand is fixed. Unreachable
states stay unreachable even when the next purchase earns a rebate.

Identical cycles can share a price under rotation when all demands,
capacities, rates, fees and supplier conditions match. The solver
reconstructs the winning plan for every cycle. When two active
suppliers violate an exclusivity row, a distinct binary code for
each supplier lets the solver represent the choice in logarithmically
many bits. Unused suppliers impose no restriction. The search
allows up to 16 shared fee and choice bits and up to 128 periods
per cycle. Limits on work and representable prices can trigger
ordinary MILP search sooner.

The [reference calculation](../scripts/check_stock_cycles.py)
enumerates half-unit stocks, purchases and sets of open suppliers.
With fixed switches the generated stock bounds and differences
have integral endpoints in half units, so this grid contains an
optimum. Small controls also enumerate every stock vector.

### Directed networks

In a [network with branching paths](../src/pdlp/milp/paths/branch.rs),
enabling a switch loosens one or more bounds on differences.
The solver propagates upper bounds in topological order, rounding
outward. It records the still available switches on the path
responsible for each bound. If a bound falls below the variable's
minimum, at least one of those switches must turn on.

Disjoint sets of switches give a lower bound. Singletons force a
choice. Otherwise the solver branches on the first enabled switch
in one conflicting set. This search accepts up to 32 switches,
512 variables and 1,024 arcs. It limits work to `2^21` vertex and
arc visits during inspection. A separate [path projection](../src/pdlp/milp/paths.rs)
for unique successors stores the endpoints first and builds sparse
weights for the surviving paths. The [reference](../scripts/check_switch_paths.py)
tries switch subsets by increasing cardinality and propagates
bounds with each subset fixed.

### Weighted covers

After complementing negative costs, a uniform objective counts
enabled switches. Given a cover of size `k + 1`, it suffices to
exclude size `k` in the monotone relaxation. Any smaller cover
could be padded. The [solver](../src/pdlp/milp/cardinality/cover.rs)
prices the rows with nonnegative integers. Each column's score
is its contribution to the priced sum. Take the fixed ones and
the best remaining scores up to size `k`. If their sum misses the
priced demand, the cheaper cover is impossible.

The same calculation fixes individual switches. If excluding a
chosen column loses more than the surplus even with the best
replacement, that column is mandatory. The reverse exchange
can exclude an unchosen column. Floating point steps propose
prices and exchanges. Only integer inequalities or complete
enumeration prove the bound. The solver checks the final point
against the original constraints. It falls back on interruption,
failed reconstruction or an unsupported structure.

The [cover generator](../scripts/check_switch_covers.py)
enumerates small instances. For larger ones it verifies a witness
against either a sum of disjoint group bounds or a bound on each
column's contribution to the sum of overlapping demands.

## Allocation counts

We repeated [all 16,152 final pairs](results/milp/branches/allocations.tsv)
with the [counting allocator](milp-coordinates.md#allocation-counts)
and no time limit. Every repeated table was byte identical.
The counts include solver setup and the returned point. They
exclude parsing, stack space and allocator overhead. The peak
is the largest live total in any one solve.

| Cases | Pairs | Allocation requests | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| Development | 8,912 | 3,836,343 → 450,334 | 2,430.10 → 234.08 | 5.504 → 0.665 |
| Revisited | 1,184 | 1,099,924 → 222,834 | 905.29 → 167.76 | 3.772 → 0.559 |
| Fresh holdout | 5,792 | 3,518,698 → 782,615 | 1,933.39 → 388.33 | 3.397 → 0.493 |
| All generated | 15,888 | 8,454,965 → 1,455,783 | 5,268.78 → 790.17 | 5.504 → 0.665 |
| Public controls | 264 | 790,607 → 750,493 | 1,076.51 → 1,042.48 | 18.014 → 18.014 |

No pair increased any of these measures. Among generated cases,
15,874 used fewer requests and fewer bytes, and 15,813 reduced
peak live heap. Requests fell 82.78% overall and bytes fell 85.00%.
In 5,474 cases the only allocation held the returned point.
Two earlier searches of `stock_cycles-mixed-223816` used more
pivots without a clock than in the CLI trial, for the signed
and odd rewrites. Both stopped at the LP limit in both settings.

On the public controls, 107 pairs used fewer requests, 108 fewer
bytes and 14 a lower peak. In the [original sample order](results/milp/branches/heap-sample.tsv),
`neos-3627168-kasai` kept the cost of 988,585.62 with 100 requests,
down from 3,579. On `neos-3610040-iskar` the solver kept the cost
of 37 while reducing requests from 2,282 to 53 and pivots from
101 to zero.

## Full sample

Both builds finished every model within one second in all
**225 trials per model**. We replayed the [previous 217](milp-slacks.md#full-sample)
and added two fresh orders for each of four forms. This gives
220 distinct combinations of form and order across 18 forms.
Every trial had **24/24 audited passes** and **23/24 supplied
passes**. The sole difference remains the
[reference for `ic97_potential`](milp-sample.md#why-the-scores-differ).

| Trials | Supplied checks | Audited checks | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous 217 | 4,991 | 5,208 | 2,029,616 → 2,029,182 | 39,188,526 → 39,168,132 | 5,660.63 → 5,619.67 | 270.107 → 267.901 |
| Extra 8 | 184 | 192 | 74,757 → 74,741 | 1,482,886 → 1,482,189 | 211.69 → 210.18 | 10.279 → 10.193 |
| All 225 | 5,175 | 5,400 | 2,104,373 → 2,103,923 | 40,671,412 → 40,650,321 | 5,872.32 → 5,829.85 | 280.386 → 278.094 |

Both builds agreed on status, objective and bound in every pair.
There were 3,825 optimal and 1,575 infeasible answers. The only
changes in LPs, pivots or residuals were on `neos-3610040-iskar`.
Its 450 LPs and 21,091 pivots disappeared. Twelve residuals
decreased and nine increased, by at most `1.78e-15` in the
latter group. The largest residual across either sample was
below `4.66e-10`.

Total solve time fell 0.82%, instructions 0.72% and cycles 0.83%.
There were 3,697 faster and 1,701 slower solves. The slowest solve
rose from 0.484 to 0.500 seconds. Most of the instruction savings
came from `neos-3627168-kasai`, down from 65.45 to 25.07 billion.
Across these trials its solve time fell from 1.645 to 0.601 seconds.
In the newer build `timtab1` still accounted for 39,948,908 of
40,650,321 pivots and 87.77 of 278.09 seconds.

## Wider controls

| 72-model panel | Supplied checks | Audited checks | Timeouts | Stronger / weaker bounds on common timeouts |
| --- | ---: | ---: | ---: | ---: |
| Original, five rounds | 280 | 300 | 60 | 17 / 7 |
| Mixed shifts | 56 | 60 | 12 | 6 / 0 |
| Mixed signed copies | 55 | 59 | 13 | 5 / 2 |
| Transferred costs | 51 | 54 | 18 | 6 / 2 |
| Transfers with other changes | 48 | 51 | 21 | 6 / 2 |

Both builds passed the same checks. Every original round held
56 supplied and 60 audited passes. At a tolerance of `1e-8`,
absolute or relative, three bounds weakened on `gen-ip002`, two
on `mas76` and one each on `gen-ip054` and `mas74`. On four
rounds the incumbent for `neos-1396125` improved from
3,000.05907 to 3,000.05454.

With [transferred costs](results/milp/branches/wide-prices.tsv)
the incumbent for `neos-4954672-berkel` improved from 3,405,745
to 3,367,974. With [other changes too](results/milp/branches/wide-mixed-prices.tsv)
two costs worsened. The same model went from 3,719,618 to
3,759,538 and `sp98ir` went from 243,922,368 to 254,514,372.

Both builds reached 52 supplied and 56 audited passes at
[64 LPs](results/milp/branches/fixed.tsv) and 51 and 55 in
[reverse order at 32 LPs](results/milp/branches/reverse.tsv).
All bounds and costs held. The solver saved 101 and 122 pivots
respectively on `neos-3610040-iskar`. At 64 LPs, pivots on
`neos-1396125` increased from 22,112 to 23,342. No other pivot
count changed at these limits.

### Matched work on the 12 timeouts

We repeated the [previous LP limits](milp-slacks.md#matched-work-on-the-12-timeouts)
for five rounds. These limits let both builds reach the same
LP count on the 12 original timeouts.

| LPs per solve | Models | Pairs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| [128](results/milp/branches/effort-128.tsv) | 2 | 10 | 232,810 → 232,273 | 98.93 → 98.75 | 5.168 → 4.942 |
| [2,048](results/milp/branches/effort-2048.tsv) | 4 | 20 | 611,330 | 162.24 → 162.27 | 7.819 → 7.631 |
| [16,384](results/milp/branches/effort-16384.tsv) | 6 | 30 | 2,721,620 | 176.19 → 176.22 | 8.886 → 8.987 |
| Total | 12 | 60 | 3,565,760 → 3,565,223 | 437.36 → 437.23 | 21.873 → 21.560 |

All 60 pairs agreed on status, bound, incumbent cost and residual.
Both used 533,760 LPs. Only `neos-1396125` changed its pivot
count, with four decreases and one increase. Total solve time
fell 1.43% and 50 pairs ran faster. The largest slowdown was
9.17% on `gen-ip021`. Instructions rose in 49 pairs and fell
0.03% overall. The [previous comparison](milp-slacks.md#matched-work-on-the-12-timeouts)
found a 1.94% slowdown against a different baseline. These two
runs do not establish full recovery.

## Reproduce the comparison

The [run list](results/milp/branches/runs.tsv) gives each order,
seed, budget and revision. The [binary hashes](results/milp/branches/binaries.sha256)
identify the release builds. Compare `9100a613` with `7fe4c338`.
Only the preliminary allocation tables use `8f8c6566` as the
candidate.

The CLI trials ran on an Apple M5 Pro with `direct`, one CPU
thread, one second per solve and tolerance `1e-8`. The builds
alternated first position. Solve times exclude parsing and
export. Instructions cover the process. Other local jobs ran
alongside some trials. No GPU ran these solves.

Use the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and set `runs=benchmarks/results/milp/branches/runs.tsv` in the
[replay loop](milp-windings.md#reproduce-the-comparison).
Build the [allocation probe](harnesses/milp_heap.rs) for all
three revisions.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_stock_cycles test_check_switch_paths test_check_switch_covers \
  test_check_milp_forms test_report_milp_forms.SavedComparisons.test_saved_branches \
  test_report_milp_heap.HeapRecord.test_saved_branches_heap
mise run bench-test
```
