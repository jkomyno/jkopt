# MILP results under changes of coordinates

Changing a binary variable from {0, 1} to {4, 5} preserves the two
choices when the constraints and objective move with it. After
[shifting the integer bounds](results/milp/coordinates/shift.tsv)
on the [24-model sample](milp-sample.md), the previous build passed
**4/24** audited checks. The new build passed **24/24**. Including
[two more demanding rewrites](results/milp/coordinates/mixed.tsv),
the total rose from 11 to 72 passes in 72 trials. Total solve time
fell from 63.57 to 4.56 seconds.

The supplied references accepted **69/72**. The sole disagreement in
each order is [`ic97_potential`](milp-sample.md#why-the-scores-differ).
An independent integer proof gives 3,942. Both scores use the same
solve, the same exported point check and the original `1e-8` tolerance.

## What changed

The [reader](../src/pdlp/milp/reduce/origins.rs) can shift both
integer endpoints and translate the right hand sides, objective
constant and starting point together. If an intermediate calculation
rounds, it checks whether the complete dot product is representable.
It skips the translation if any affected value would change. In
particular, eliminating a separate variable for total cost must
still preserve the constant. The original model checks the answer
after reversing the shift.

Several other changes matter when translation alone would lose
accuracy. The [orientation pass](../src/pdlp/milp/units/polarity.rs)
can reverse a choice and shift it in one step. The [row intersection
test](../src/pdlp/milp/slices.rs) groups identical contributions by
merging sorted sparse rows. The [stock model](../src/pdlp/milp/renewal/orientation.rs)
can leave some sale quantities in their original units when
shifting all of them would round the opening budget.

A two-position coordinate may also describe a rectangle. A regression
test caught a failure when only some positions on the same axis moved.
The [geometry reader](../src/pdlp/milp/rectangles/geometry.rs) now
measures each separation from the two individual lower bounds. It
restores each coordinate separately before checking the disjunctions.
The scheduling and center-distance tests include different origins
for rectangles sharing an axis.

## Sample and wider controls

The [two release builds](results/milp/coordinates/binaries.sha256)
compare `cb7ec97f` and `945bf78b` on an M5 Pro on December 30.
Each invocation used one CPU thread and a one-second solver limit.
No GPU work was requested. Instructions count the entire CLI process.
Solve times exclude process startup, parsing and external checking.

[Five additional rewrites](results/milp/coordinates/fresh.tsv) changed
20,297 integer origins and reversed 20,810 decisions. The solver
passed 120/120 audited and 115/120 supplied checks. The
slowest solve took 0.463 seconds. The changes include row and
column order, row signs and scales, duplicates, split equalities,
partial slack columns and an auxiliary cost. The [test driver](../scripts/check_milp_forms.py)
compares the two models using rational arithmetic and checks each
exported answer on both formulations.

Across [six ordinary runs per model](results/milp/coordinates/sample.tsv)
and [two further rewrites without translation](results/milp/coordinates/controls.tsv),
both builds passed 192/192 audited checks and 184/192
supplied checks. Each took 82,398 LP relaxations and 1,506,347
iterations. Total solver time was 12.44 seconds before and 12.46 after. The
aggregate instruction counts were 253.76 and 253.38 billion.

[Three rounds on the wider panel](results/milp/coordinates/compact.tsv)
retained 52 supplied and 56 audited passes per round. Each build had 16
timeouts per round. All available incumbent costs agreed. Of 192
comparable bounds, nine improved and seven weakened beyond a relative
tolerance of 1e-8. Median bounds weakened on `gen-ip002`, `mas74` and
`neos17`.

[At 64 LPs](results/milp/coordinates/cap.tsv) both builds returned
the same objectives and bounds. `neos-1396125` needed three extra
pivots. [At 160 LPs](results/milp/coordinates/routes.tsv) its six pairs
also kept their costs and bounds, with 93 fewer pivots in aggregate.

On the four models with individual bound losses, we compared two
rounds in three orders at caps both builds could reach. All 24 pairs
matched on objectives, bounds and iteration counts. None reached
optimality.

| Model | LP cap |
| --- | ---: |
| [gen-ip054](results/milp/coordinates/fixed.tsv) | 48,000 |
| [gen-ip002](results/milp/coordinates/zero-two.tsv) | 60,000 |
| [mas74](results/milp/coordinates/mas.tsv) | 36,000 |
| [neos17](results/milp/coordinates/neos-small.tsv) | 1,200 |

At [3,200 LPs](results/milp/coordinates/neos.tsv) the timer stopped
four of six `neos17` pairs before the cap. Two bounds improved and
the others tied. Those six pairs used 1,859 more pivots overall.

## Independent optima

The primary comparison allowed one LP per solve. [Eight families](results/milp/coordinates/core.tsv)
include small allocations, production batches, depots, networks,
equipment replacement and start windows. The [stock schedules](../scripts/check_renewals.py)
vary service lives, capacities and budgets. The [production cases](../scripts/check_shared_limits.py)
vary the number of sites and the number, coefficients and limits of
shared resources. Each site's upgrades have a fixed cost. Integer
enumeration prices every level of production before combining sites.

| Trials | Accepted before | Accepted after | Simplex pivots before | Simplex pivots after |
| --- | ---: | ---: | ---: | ---: |
| [Eight families, rewritten](results/milp/coordinates/core.tsv) | 30/512 | 512/512 | 175,340 | 0 |
| [Stock, ordinary](results/milp/coordinates/renew.tsv) | 288/288 | 288/288 | 0 | 0 |
| [Stock, rewritten](results/milp/coordinates/move.tsv) | 10/224 | 224/224 | 30,174 | 0 |
| [Sites, ordinary](results/milp/coordinates/sites.tsv) | 46/288 | 288/288 | 2,130 | 0 |
| [Sites, rewritten](results/milp/coordinates/prices.tsv) | 25/192 | 192/192 | 1,922 | 0 |

Together these trials took 5.22 seconds before and 0.35 after.
Instructions fell from 150.52 billion to 36.03 billion. Only the 64
cycle designs still opened an LP.

[At 4,096 LPs](results/milp/coordinates/full.tsv), both builds proved
all 96 site optima. Relaxations fell from 1,363 to 0, and solver time
fell from 23.76 to 6.38 ms.

The [production search](../src/pdlp/milp/blocks.rs) first finds
rows that would force too many local assignments if left inside
one site. It keeps only the cheapest local completion for a given
set of quantities. It updates prices for just the columns that change
when advancing from one assignment to the next.

For a large joint grid, [one backward table per resource](../src/pdlp/milp/blocks/suffix.rs)
bounds the remaining cost. The solver takes the largest of the
independent bounds because the same upgrade may cover several
requirements. It stores only the excess over each site's unavoidable
cost. When the range exceeds 16 bits, rounding this excess downward
keeps the bound valid. Every complete plan uses the exact cost.
A work cap and the original model check guard the result.

The [stock search](../src/pdlp/milp/renewal.rs) considers sales
in nondecreasing order of age. Selling units in another order gives
the same cash and inventory. A parent already processed at lower
cost with at least as much cash covers every further sale from that
state. [Forty public runs](results/milp/coordinates/stock.tsv)
confirmed infeasibility in both builds. The total went from 8.25 to 8.01
billion instructions, with solver time moving from 252.5 to 241.1 ms.

## Allocation counts

On [six equal-work controls](results/milp/coordinates/heap-64.tsv)
the two releases used exactly 384 LP relaxations and 76,588 pivots.
Rust allocation requests fell **81.3%** and requested bytes fell
**55.3%**. Peak live bytes fell on four models and tied on two,
including the largest. This comparison starts at `3f92de56`.

The older [macOS traces](milp-sample.md#heap-measurements) counted
allocation records with `pdlp` on the stack. A large buffer can appear
only as a virtual memory mapping. The [new probe](harnesses/milp_heap.rs)
counts requests inside the one-thread `solve_milp` call with
[allocation-counter 0.8.1](https://docs.rs/allocation-counter/0.8.1/allocation_counter/).
It checks a known 1,234,567-byte vector before recording results.
Parsing, native allocations outside Rust's allocator, stack space and
allocator overhead are excluded. Peak is the largest live byte count
on one solve. Repeated calls and byte counts matched exactly.
The separate timing binaries use the normal allocator.

| Inputs and LP limit | Requests, before → after | Total bytes, before → after | Peak bytes, before → after |
| --- | ---: | ---: | ---: |
| [Six at 64](results/milp/coordinates/heap-64.tsv) | 1,611,583 → 301,122 | 3,012,623,316 → 1,346,483,032 | 9,540,884 → 9,540,884 |
| [Twelve at 512](results/milp/coordinates/heap-512.tsv) | 2,794,058 → 46,258 | 6,500,579,529 → 87,885,318 | 59,105,612 → 3,149,064 |
| [Two at 10,000](results/milp/coordinates/heap-10000.tsv) | 2,445,124 → 43,877 | 1,546,594,070 → 80,394,243 | 5,979,379 → 4,207,432 |
| [Twelve production models at one](results/milp/coordinates/heap-limits.tsv) | 2,829 → 520 | 447,081 → 98,915 | 17,879 → 8,860 |
| [Same twelve rewritten](results/milp/coordinates/heap-shift.tsv) | 4,393 → 1,160 | 739,876 → 240,611 | 21,907 → 14,724 |
| [Twelve stock models at one](results/milp/coordinates/heap-renewal.tsv) | 2,714 → 660 | 1,312,054 → 345,786 | 50,898 → 20,112 |
| [Two public stock models, three orders](results/milp/coordinates/heap-periods.tsv) | 49,140 → 5,463 | 24,309,360 → 19,255,278 | 1,150,528 → 922,784 |

The first three rows compare `3f92de56` to `945bf78b`. Repeating the
historical comparison against `a75faf14` gave 301,116 requests at
[64 LPs](results/milp/coordinates/repeat-heap-64.tsv) and the same
counts as above at [512](results/milp/coordinates/repeat-heap-512.tsv)
and [10,000](results/milp/coordinates/repeat-heap-10000.tsv). The
last four rows start at `ca087487`, which shares the timed baseline's
solver. The probes impose no time deadline. At 512 the new build
finished 11 of 12, at 10,000 it finished both. Earlier exits account
for part of those savings.

On the [nine small production models](results/milp/coordinates/heap-grid.tsv)
where the full grid at `2b420a8a` fit, both builds proved every
optimum without an LP. The largest peak fell from 343,048 to 6,904
bytes. On [`neos-4954672-berkel` at 4,096 LPs](results/milp/coordinates/heap-fleet.tsv),
the new probe counted 655,552 requests at `70991771` and 424 at
`945bf78b`. The earlier build reached the cap. The newer one needed
206 relaxations.

## Reproduce the comparison

Follow the [release build steps](milp-sample.md#reproduce-the-comparison)
for each revision in the [run list](results/milp/coordinates/runs.tsv).
Put each CLI in `$BIN/<short revision>/jkopt`. For the allocation
rows, use `mise exec -- python3 scripts/build_milp_heap.py "$CHECKOUT" "$BIN/$REV/jkopt-heap"`
from the current repository. Point `CHECKOUT` at the corresponding
revision. Each probe checks the locked dependency versions. The runner
expects the benchmark inputs in the usual cache.

Run `mise run bench-test` to recount the saved trials. To regenerate
the tables in a separate directory, export absolute paths for `BIN`
and `OUT` and use the following POSIX shell commands.

```sh
set -ef
mkdir -p "$OUT"
runs=benchmarks/results/milp/coordinates/runs.tsv
tail -n +2 "$runs" | while IFS="$(printf '\t')" read -r name tool old new options
do
  set -- $options
  driver=scripts/check_milp_forms.py
  if [ "$tool" = jkopt-heap ]
  then
    driver=scripts/compare_milp_heap.py
  fi
  if [ "$old" != - ]
  then
    set -- --baseline "$BIN/$old/$tool" "$@"
  fi
  mise exec -- uv run "$driver" "$BIN/$new/$tool" "$@" > "$OUT/$name.tsv"
done
```
