# MILP transport and cycle results

The [72-model panel](results/milp/transport/compact.tsv) gained one
accepted result in each of three rounds. The new build passed **53/72**
with the supplied references and **57/72** with the independently
audited references. Fifteen models timed out each round. The gain
came from a fixed-charge transport model. Its answer meets the
numerical tolerance. [Checking the input coefficients exactly](#what-3712-means)
exposes a discrepancy.

Across 2,816 generated transport trials the number of accepted optima
rose from 599 to **2,816** at a limit of one LP relaxation. The new
build used no simplex pivots. It still did work to price shipments,
construct compatible allocations and check the returned point.

## Conditions

The [release binaries](results/milp/transport/binaries.sha256) compare
`945bf78b` with `45e2eed5` on an M5 Pro on December 30. Each invocation
used one CPU thread, a one-second solver limit and the same `1e-8`
tolerance. No GPU ran. Solve times exclude parsing and external
checks. Retired instructions count the entire CLI process. The
[run list](results/milp/transport/runs.tsv) records seeds, order,
limits and the two builds for each comparison. The driver alternates
which build runs first and retains timeouts and rejected answers.

Both builds passed all **216** audited checks on the sample. The
supplied references accepted 207. The only disagreement was
[`ic97_potential`](milp-sample.md#why-the-scores-differ). Across
[three orders twice](results/milp/transport/sample.tsv) and
[three rewrites](results/milp/transport/sample-mixed.tsv), both builds
used 94,204 LP relaxations and 1,713,116 pivots. Total solver time
went from 13.98 to 14.05 seconds and CLI instructions from 283.46
to 283.59 billion. The slowest new solve took 0.468 seconds.

## Fixed charges

The [transport solver](../src/pdlp/milp/flow/transport/proof.rs)
recognizes supplier and buyer balances joined by a flow variable and
a paid switch per lane. It finds exact common units for quantities and
costs. Fixing those switches leaves a bipartite flow problem with an
integral optimum in the recovered units. The lower bound can omit
extra rows. A proposed plan has to satisfy the original model and
attain that bound before the solver accepts it.

For [small problems](../src/pdlp/milp/flow/transport/proof/forest.rs),
relaxing the individual capacity limits allows an optimal forest.
Moving flow around a cycle in the cheaper direction until one shipment
disappears preserves every balance and cannot increase opening costs.
The net demand on either side of a tree edge fixes its shipment.

For larger problems the solver splits the cost of each possible
shipment between the two ends of its lane. Each site can now choose
its cheapest allocation in isolation. The sum of those minima is a
lower bound because a joint plan has to agree at both ends.
[Repeated pricing](../src/pdlp/milp/flow/transport/proof/prices.rs)
uses the cost of filling the rest of each order to adjust the split.
A forward pass saves the partial costs needed by the reverse pass.

For each site the solver [lists allocations](../src/pdlp/milp/flow/transport/proof/profiles.rs)
that could beat a trial price. The list excludes allocations whose
extra cost, including the minimum loss at distinct neighbors, already
exceeds the available margin. The [search](../src/pdlp/milp/flow/transport/proof/search.rs)
matches quantities using bit sets and charges each site's own loss
once. A complete search with no match rules out that price. Running
out of space rules out nothing. The solver tries a smaller price
window or returns to the general solver.

## What 3,712 means

On [`ran14x18-disj-8`](results/milp/transport/shipment.tsv), the
previous build timed out ten times. The new build matched 3,712 in
all ten trials with a median of 1.90 ms. It used zero LPs. Total
instructions fell from 207.96 billion to 0.94 billion. With [800 LPs
available](results/milp/transport/shipment-fixed.tsv), all six new
solves also passed. All six earlier solves reached the cap.

The [independent row check](../scripts/check_transport_rows.py)
pins the input archive and reads each binary64 coefficient as an
exact rational. There is one cheapest plan for the margins and gates.
It violates 11 extra rows by at most `2.500000401139957e-9`. Thus
**3,712 is a numerical result** under the original tolerance.

The smallest opening fee is 65. Below 3,777 an optimal flow for
a fixed set of paid lanes cannot leave one unused. Closing that
lane would beat the relaxed optimum. An optimal vertex therefore
uses every paid lane. Its positive support is a forest because
saturating a lane exhausts an endpoint and any remaining cycle
would admit a perturbation in both directions. The balances fix the
flow on this forest uniquely. This also covers continuous shipments
when testing the extra rows. Of **203** plans through 3,776, none
satisfy all parsed rows exactly. The smallest maximum residual was
`5.000003119870478e-10`.

With one LP available the new build passed **27/36** rewrites
across twelve forms and three orders. The other nine reached the
node limit. Scaling can push the same row discrepancy above the
absolute tolerance. For example, two [signed orders](results/milp/transport/rewrite-signed.tsv)
failed while all three [split orders](results/milp/transport/rewrite-split.tsv)
passed. The test did not relax the tolerance for scaled rows.

## Generated models

| Trials at one LP | Accepted before | Accepted after | Solve seconds before → after | CLI instructions, billions |
| --- | ---: | ---: | ---: | ---: |
| [Small transport](results/milp/transport/transport.tsv), [restricted lanes](results/milp/transport/lanes.tsv), [rescaling](results/milp/transport/scaled.tsv) and rewrites | 370/1,024 | 1,024/1,024 | 0.434 → 0.088 | 26.12 → 21.14 |
| [Larger transport](results/milp/transport/large-435303.tsv), including the holdout below | 229/1,792 | 1,792/1,792 | 2.731 → 1.544 | 87.42 → 79.60 |
| [Cycle networks](results/milp/transport/cycles.tsv) and [rewrites](results/milp/transport/cycles-mixed.tsv) | 165/200 | 200/200 | 0.854 → 0.035 | 15.21 → 5.37 |
| [Eight earlier families](results/milp/transport/other.tsv) | 512/512 | 512/512 | 0.239 → 0.130 | 14.74 → 13.29 |

The [small oracle](../scripts/check_transport.py) enumerates outgoing
amounts one supplier at a time and caches the remaining demand.
Tests include absent lanes, short capacities, credits, zero fees,
different units and changes of formulation. The [larger generator](../scripts/check_transport_scale.py)
varies size, density, charges and margins across eight families.
Its [Python checker](../scripts/prove_transport.py) independently
recomputes integer prices and enumerates matching plans. It uses
the same mathematical decomposition as the Rust solver. The saved
[reference values](results/milp/transport/optima.tsv) are keyed by
the entire generated MPS. Replay recovers a plan at the stated cost
and excludes every cheaper one.

The last 512 larger models used fresh seeds after tuning, half
[ordinary](results/milp/transport/fresh-orig.tsv) and half
[rewritten](results/milp/transport/fresh-mixed.tsv). Coverage rose
from 67 to 512 and total solve time fell from 0.940 to 0.481 seconds.
Across all 1,792 larger trials, 217 took longer and 647 used more
instructions. A baseline that reached the one-LP limit could stop
well before finding an optimum.

For [degree-one networks](../src/pdlp/milp/congestion/cycle.rs),
start after a busiest link. Net traffic through every prefix is then
nonpositive. The peak equals the demand sent backwards across the
chosen order. A subset search minimizes that sum separately on each
connected demand component. The [network oracle](../scripts/check_networks.py)
enumerates cycle covers and follows shipments on each. Both builds
kept all ten [higher-degree controls](results/milp/transport/degree.tsv),
using 20 LPs and 7,692 pivots each.

## Allocation counts

The [calibrated Rust probes](milp-coordinates.md#allocation-counts)
measured each pair twice without a time limit. The two tables for
each comparison matched byte for byte. Requests and total bytes sum
over all solves. Peak is the largest live byte count in any one
solve. Timing used separate release binaries.

| Inputs and LP limit | Requests, before → after | Total bytes, before → after | Peak bytes, before → after |
| --- | ---: | ---: | ---: |
| [Public shipping, three orders at 800](results/milp/transport/heap-pub.tsv) | 463,337 → 75 | 684,397,275 → 1,374,368 | 3,607,588 → 320,944 |
| [Small](results/milp/transport/heap-transport.tsv) and [restricted](results/milp/transport/heap-lanes.tsv) transport, including rewrites, 64 at one | 14,705 → 6,120 | 14,435,681 → 2,275,037 | 2,386,050 → 39,712 |
| [Cycles](results/milp/transport/heap-cycle.tsv) and [rewrites](results/milp/transport/heap-cycled.tsv), 40 at one | 18,489 → 13,717 | 13,318,222 → 8,883,204 | 366,408 → 254,335 |
| [Sample, 24 at 64](results/milp/transport/heap-sample.tsv) | 52,835 → 52,835 | 90,134,425 → 90,134,425 | 2,576,229 → 2,576,229 |
| [Compact, 72 at 64](results/milp/transport/heap-compact.tsv) | 662,025 → 600,089 | 1,809,681,507 → 1,656,106,567 | 9,837,328 → 9,837,328 |

The [larger transport comparison](results/milp/transport/heap-large-435303.tsv)
starts at `bb76af7b`, which already solved all 1,792 models without
an LP. Ending price updates when the bound changed little and sizing
the lane tables after counting margins cut requested bytes from
487,479,972 to 411,462,044. Peak fell on 747 cases and rose on 196.
Requests fell from 152,858 to 145,490, with 15 increases. Two
[rewritten models](results/milp/transport/heap-fresh-mixed.tsv)
had different residuals below `8e-15`. The checker found two optimal
plans for `sparse-718069` and four for `low-718073`. All 1,792
objectives and bounds agreed.

## Wider controls

With [64 LPs](results/milp/transport/fixed.tsv) the changes preserved
every previous objective and bound except the improvement on the
shipping model. In the three timed rounds `gen-ip054`, `mas74`
and `tr12-30` each had one weaker bound. Of the three, only `mas74`
had a weaker median. Two repeats each at [60,000](results/milp/transport/repeat-gen-ip054.tsv),
[24,000](results/milp/transport/repeat-mas74.tsv) and
[1,200](results/milp/transport/repeat-tr12-30.tsv) LPs matched on
objective, bound and pivot count.

The [combined rewrite](results/milp/transport/compact-mixed.tsv)
moved from 39 to 40 supplied passes and 41 to 42 audited passes.
It left 29 timeouts and a numerical error on `glass4` in both builds'
common set of failures. The new build reported weaker bounds on
`assign1-5-8`, `gen-ip054`, `mas74` and `supportcase20`.
Only [`supportcase20`](results/milp/transport/repeat-mixed-supportcase20.tsv)
still differed at a matched node limit. Its feasibility pump can stop
at different times within the one-second budget.

Without a deadline, both [allocation probes](results/milp/transport/heap-different.tsv)
reached the same cost 70,630, bound 18,588.02 and 394,847 iterations
at 320 LPs. They each requested 39.72 GB in total, peaking at 83.08 MB
live. A [follow-up](milp-inventory.md#allocation-counts) recovered
the inventory balances and reduced that solve to 2.91 MB of requests.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/transport/runs.tsv`.
`mise run bench-test` checks the 8,360 saved solver rows and 2,064
paired allocation measurements. To regenerate the independent
references from scratch, verify the saved optima using their costs
as inclusive limits, and check the pinned public model, run

```sh
dir=benchmarks/results/milp/transport
mise exec -- uv run scripts/check_transport_scale.py \
  --range 118731 16 --range 760137 64 --range 435303 80 \
  --range 175847 32 --range 718045 32 > "$OUT/optima.tsv"
cmp "$OUT/optima.tsv" "$dir/optima.tsv"
mise exec -- uv run scripts/check_transport_scale.py --replay "$dir/optima.tsv"
mise exec -- uv run scripts/check_transport_rows.py \
  .cache/benchmarks/miplib/ran14x18-disj-8.mps.gz
```
