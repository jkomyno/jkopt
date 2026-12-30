# Delivery calendars and reused prices

The solver proved the optimum of `neos-4954672-berkel` in 206
relaxations, down from 2,909. In [15 paired solves](results/milp/calendars/fleet.tsv)
over five orderings, the median fell from **38.54 to 9.85 ms**.
Every call returned 2,612,710 with zero residual. The largest residual
in [10 additional rewrites](results/milp/calendars/alias.tsv) was below
`6e-11`. Those medians fell from 39.47 to 10.55 ms.

The [release builds](results/milp/calendars/binaries.sha256) compare
`70991771` from the [first vehicle study](milp-fleet.md) with `cb7ec97f`
on an M5 Pro on December 30. Each call had one CPU thread, one
second and tolerance `1e-8`. The solver receives no reference values.
Instructions cover each entire solver process. Times cover solving.

## Where the savings came from

For each date a vehicle can serve either of two incompatible cargo
classes. A [pricing pass](../src/pdlp/milp/backlog/plan/vehicles/proof.rs)
now evaluates a whole family of vehicle assignments. For each
customer, record the best saving for each set of vehicles visited.
Taking maxima over subsets gives the best saving for every set of
available vehicles. Subtract the stock and capacity charges for that
assignment. Refine the weakest bound first and retain the strongest
valid bound for each assignment.

For the remaining stop plans, the solver keeps up to 24 recent
[sets of resource prices](../src/pdlp/milp/backlog/plan/vehicles/proof/dual.rs)
per cargo class. It recomputes demand savings and capacity charges
for the current stops before starting a new flow solve. Nonnegative
prices give an upper bound on the savings even when they came from
a different schedule. Only a fresh integer calculation can discard
a plan. Finding a better schedule still requires a feasible point
checked against the input.

Across the 15 pairs, iterations fell from 61,115 to 18,697 per
call and instructions from 13.17 to 4.32 billion in total. The
new pricing pass also needs a smaller initial search budget. At
[512 nodes](results/milp/calendars/small.tsv), the previous build
reached the node cap on all 10 calls. At [4,096](results/milp/calendars/cap.tsv)
it timed out on all 10. The new build proved all 20 optima.

## Longer schedules and different units

Each [generated calendar](../scripts/check_fleet_horizons.py)
has an independent optimum from enumerating joint inventory states.
Four families have 14 to 16 vehicles. Two others vary the available
capacity and the pressure to ship on a particular date. Scaling
multiplies each demand, stock arrival, vehicle capacity and fixed
stop price by the same positive integer between 11 and 82. The
bijection multiplies all continuous amounts and the bill by this
factor while leaving every discrete decision unchanged.

| Trials at one LP | Optimal before | Optimal after | Solver seconds, before → after |
| --- | ---: | ---: | ---: |
| [Long calendars, ordered](results/milp/calendars/week.tsv) | 0 | 240/240 | 2.728 → 0.056 |
| [Long calendars, rewritten](results/milp/calendars/mixed.tsv) | 2 | 160/160 | 4.366 → 0.074 |
| [Scaled, ordered](results/milp/calendars/batch.tsv) | 0 | 144/144 | 0.196 → 0.022 |
| [Scaled, rewritten](results/milp/calendars/scale.tsv) | 0 | 240/240 | 6.795 → 0.098 |

All 784 new results finished before any LP relaxation. The maximum
residual was below `1.5e-12`. The rewrites included 23,796 reversed
binary decisions. Total instructions fell from 371.67 to 23.61
billion. At [4,096 nodes](results/milp/calendars/week-full.tsv),
the first 80 calendars improved from 79 to 80 optima and from
3.381 s to 17.9 ms. There was still discrete work in every case.

The [dated tables](../src/pdlp/milp/backlog/plan/vehicles/proof/space/horizon.rs)
track products independently of the size of the vehicle subset
table. They first try a feasible allocation using the estimated
opportunity cost of each vehicle, then search both classes and
idle choices against a bound. When capacity is abundant, the solver
reduces that charge. Any nonnegative charge is valid
because each vehicle can be used at most once.

With stops and modes fixed, supplies, orders and vehicle limits
form a flow network. Dividing all those volumes by their greatest
common divisor preserves integer capacities. There is an optimal
flow on the resulting [grid](../src/pdlp/milp/backlog/plan/vehicles/proof/space/layout.rs).
A single step can represent several items or a fraction of one.
The solver converts the quantities back and rechecks the full bill.

## Heap measurements

These macOS solver profiles use the same node caps for each build.
They count allocations whose stack includes `pdlp` and may omit
large buffers recorded as virtual memory mappings. Peak is the
largest live heap in a single trace. Earlier optimality reduces work.
A [Rust allocation counter](milp-coordinates.md#allocation-counts)
later measured 655,552 requests on `berkel` at `70991771` and 424 at
`945bf78b` with the same 4,096 LP cap.

| Profile and cap | Allocation calls | Bytes allocated | Peak bytes |
| --- | ---: | ---: | ---: |
| [12 scaled cases, one LP](results/milp/calendars/scaled-heap.tsv) | 9,412 → 370 | 10,000,402 → 867,875 | 466,044 → 75,424 |
| [`berkel`, 4,096](results/milp/calendars/heap.tsv) | 515,004 → 336 | 823,927,409 → 969,800 | 7,728,234 → 729,674 |

All 13 cases improved on each measure. The `berkel` profile resolves
the [earlier increase](milp-fleet.md#memory) at 4,096 nodes. The
profiler uses a fixed cap with no one-second deadline, so the earlier
build did more work than in the timed comparison.

## Public controls

Both builds finished the [24-model sample](results/milp/calendars/sample.tsv)
twice in each of three orders and in [three additional rewrites](results/milp/calendars/rewrite.tsv).
That gives **207/216 supplied and 216/216 audited**. Only the
[disputed timetable reference](milp-sample.md#why-the-scores-differ)
differs. The maximum new solve time was 0.463 s or less, and the
largest residual was below `8.6e-11`. Both builds used 95,600
relaxations and 1,690,671 iterations in total.

Each of [three rounds on 72 models](results/milp/calendars/compact.tsv)
retained **52 supplied and 56 audited** passes with 16 timeouts.
No comparable incumbent cost worsened. Ten individual bounds weakened
and four strengthened. Median bounds weakened on `gen-ip002` and
`gen-ip054`. Six models ran twice more in each of
three orders with the same cap on both builds.

| Search limit | What changed at the cap |
| --- | --- |
| [160](results/milp/calendars/fixed160.tsv) | `neos-1396125` tied on all six bounds and all four comparable costs. Neither build found a point in the other two pairs. |
| [800](results/milp/calendars/fixed800.tsv) | `ran14x18-disj-8` retained cost 3,776. Both reverse orders had stronger bounds, both original orders tied and both seed 174387 bounds fell from 3,474.32 to 3,471.51. |
| [32,000](results/milp/calendars/fixed32000.tsv) | `mas74` and `mas76` matched on objectives, bounds and iteration counts. |
| [48,000](results/milp/calendars/fixed48000.tsv) | `gen-ip002` and `gen-ip054` matched on objectives, bounds and iteration counts. |

A node cap leaves time-based limits inside the search. Even repeated
runs on the same build can take different paths. The equal-cap tests
do not establish a uniform improvement in bound quality.

## Reproduce the comparison

Follow the [build steps](milp-sample.md#reproduce-the-comparison)
using the two revisions above. Set `BASE` and `NEW` to their executable
paths. Run `mise run bench-test` to recount the public panels and
`mise exec -- uv run scripts/test_check_fleet_horizons.py` for the
generated tables. The runner checks each submitted point on the
rewritten model and, after projection, on the original input.

```sh
compare_calendars() {
  mise exec -- uv run scripts/check_milp_forms.py "$NEW" --baseline "$BASE" "$@"
}
compare_calendars --panel long-fleet --seed 907831 --count 20 --nodes 1 \
  --orders original reverse 578111 > week.tsv
compare_calendars --panel long-fleet --form mixed-complement --seed 584813 \
  --count 20 --nodes 1 --orders 940637 43193 > mixed.tsv
compare_calendars --panel scaled-fleet --form mixed-complement --seed 781621 \
  --count 20 --nodes 1 --orders 82973 107521 > scale.tsv
compare_calendars --panel scaled-fleet --seed 501983 --count 12 --nodes 1 \
  --orders original 741103 > batch.tsv
compare_calendars --panel long-fleet --seed 907831 --count 20 --nodes 4096 \
  --orders original > week-full.tsv
compare_calendars --panel compact --orders original --rounds 3 > compact.tsv
compare_calendars --panel sample --orders original reverse 174387 --rounds 2 \
  > sample.tsv
compare_calendars --panel sample --form mixed-complement --orders 911547 \
  217661 708419 > rewrite.tsv
compare_calendars --panel compact --only neos-4954672-berkel --orders \
  original reverse 174387 435511 470194 --rounds 3 > fleet.tsv
compare_calendars --panel compact --only neos-4954672-berkel --nodes 512 \
  --orders original reverse 174387 435511 470194 --rounds 2 > small.tsv
compare_calendars --panel compact --only neos-4954672-berkel --nodes 4096 \
  --orders original reverse 174387 435511 470194 --rounds 2 > cap.tsv
compare_calendars --panel compact --only neos-4954672-berkel --form \
  mixed-complement --orders 201139 908861 451513 49013 680383 --rounds 2 > \
  alias.tsv
compare_calendars --panel compact --only ran14x18-disj-8 --nodes 800 \
  --orders original reverse 174387 --rounds 2 > fixed800.tsv
compare_calendars --panel compact --only mas74 mas76 --nodes 32000 --orders \
  original reverse 174387 --rounds 2 > fixed32000.tsv
compare_calendars --panel compact --only gen-ip002 gen-ip054 --nodes 48000 \
  --orders original reverse 174387 --rounds 2 > fixed48000.tsv
compare_calendars --panel compact --only neos-1396125 --nodes 160 --orders \
  original reverse 174387 --rounds 2 > fixed160.tsv
```

For the heap traces, use `leaks` and `malloc_history` on macOS.

```sh
inputs=$(mktemp -d)
PYTHONPATH=scripts mise exec -- uv run --python 3.12 --no-project \
  --with numpy==2.5.5 python - "$inputs" <<'PY'
import sys
from pathlib import Path
from check_milp_forms import generated
for case, _ in generated(501983, 2, "scaled-fleet"):
    (Path(sys.argv[1]) / (case["name"] + ".mps")).write_text(case["original"])
PY
profile_calendar() {
  mise exec -- python3 scripts/netlib_heap.py "$BASE" "$NEW" \
    --scope pdlp --allow-optimal --tolerance 1e-8 "$@"
}
profile_calendar --milp-nodes 1 --only "$inputs"/*.mps > scaled-heap.tsv
gzip -dc .cache/benchmarks/miplib/neos-4954672-berkel.mps.gz \
  > "$inputs/neos-4954672-berkel.mps"
profile_calendar --milp-nodes 4096 --only "$inputs/neos-4954672-berkel.mps" > heap.tsv
```
