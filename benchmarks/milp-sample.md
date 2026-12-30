# MILP coverage at one second

On December 30, 2026, jkopt finished **all 24 sample models** within
one second each. It returned 17 optima and seven infeasibility decisions.
The [standard sample](sampling.md#december-30-sample) accepted **23/24**,
up from 10. The remaining objective, 3,942, agrees with an independent
integer proof. Scoring the same answers against the audited references
gives **24/24**. Both scores use `1e-8`.

## Paired results

We compared `3f92de56` and `a75faf14` on one M5 Pro CPU thread in
binary64. Both [binaries](results/milp/sample/binaries.sha256) used
`--release --features direct`. Each solve ran in its own process.
The runner alternated which build ran first by model, order and round.
It kept the original feasibility, cost, bound, gap and time checks.
Each timeout or rejection counts as a miss. Every earlier pass held
on every paired trial under both catalogues.

| Input set | Trials per build | Supplied, before → after | Audited, before → after | Total solve seconds, before → after |
| --- | ---: | ---: | ---: | ---: |
| [24 models, three orders, three rounds](results/milp/sample/ordered.tsv) | 216 | 93 → 207 | 93 → 216 | 126.93 → 13.64 |
| [72 compact models, three rounds](results/milp/sample/compact.tsv) | 216 | 99 → 153 | 108 → 165 | 110.40 → 60.40 |
| [256 generated models, two formulations](results/milp/sample/generated.tsv) | 512 | 52 → 512 | 52 → 512 | 25.85 → 0.26 |
| [24 models, five combined reformulations](results/milp/sample/combined.tsv) | 120 | 115 | 120 | 8.08 |

The last row tests only the newer build. The compact panel contains
the 24 sample cases. On the other 48 models, passes per round rose
from 23 to 28 with supplied costs and from 26 to 31 with audited costs.
Five additional closures came from `csched008`, `csched010`, `misc07`,
`neos5` and `timtab1CUTS`. Both public sets informed development.
These are regression results. The generated inputs test transfer
within known families.

## Why the scores differ

The [MIPLIB page for `ic97_potential`](https://miplib.zib.de/instance_details_ic97_potential.html)
lists 3941.99993090225 in the header and 3,942 in both exact solution
entries. The supplied cost is the header value. Its distance from
3,942 is about 0.0000691. The allowed difference is
about 0.0000394. The solution satisfies every constraint. Its bound
correctly fails the supplied-reference test in all nine ordered runs.
The [separate checker](../scripts/prove_periods.py) reads the archived
input and [solution vector](results/milp/periods/ic97_potential.tsv).
The [saved proof](results/milp/periods/tree.txt) rules out any smaller
value. Replay uses HiGHS to parse the MPS file and solves no LPs.
The checker reconstructs each split from the original interval and
visits both branches. It verifies [2,357 objective bounds and 311
contradictions](results/milp/periods/proof.tsv) by integer addition
across 5,335 nodes. This proof applies only to this input.

The audited column uses [MIPLIB](exact/miplib.tsv) and
[holdout](exact/holdout.tsv) corrections only for matching archive
hashes. The other three corrections affect the wider panel.
[Independent checks for renewal models](results/milp/renewal.tsv)
also rule out feasible plans for `neos-2626858-aoos` and
`neos-2656603-coxs` with both decimal and binary64 input arithmetic.
For the remaining models, acceptance records a numerical gap and
checked solution or agreement with a known infeasibility decision.
There is no general proof replay of every branch-and-bound tree.

## Testing different formulations

The sample membership comes from the [December 25 run](results/sampling/2026-12-25/rows.jsonl).
The original files, reversed rows and columns, and shuffle `174387`
gave 10, 11 and 10 supplied passes per round on the older build.
The newer build passed 23 in each order and 24 in each audited order.
Its longest solve took 442 ms. The largest measured primal violation
was 6.8 × 10⁻¹¹.

The [form generator](../scripts/mps_forms.py) also rewrites binary
decisions as `1 - x`, changes signs and units, duplicates rows, splits
equalities, inserts some explicit slack variables, moves costs into
a separate equality and reorders rows and columns. It checks that the
transformed formulation reduces to the original with exact fractions
of the parsed coefficients. The runner checks the returned coordinates
both before and after projection. Five combined rewrites changed
20,338 binary orientations in 120 trials. All finished within 476 ms.

The generated comparison used 32 new seeds and eight families.
Small binary allocations, capacity-limited batches, dense and sparse
depot networks, single cycles, ageing inventories, start windows and
peak lateness have independently enumerated optima. Every input had
two combined rewrites, a one-second deadline and a cap of one LP
relaxation. The newer build solved 448 trials without a relaxation
and 64 with one. None required a simplex pivot. Larger generated
models can still be difficult. In a separate [timetable study](results/milp/timetables/README.md),
seven of 42 larger cases reached the deadline.
A [later comparison](milp-windings.md#independent-and-generated-schedules)
uses fresh seeds, larger exhaustive grids and matched LP limits.

## Where the work went

| Across the 216 ordered sample trials | Before | After |
| --- | ---: | ---: |
| LP relaxations | 2,057,847 | 85,098 |
| Simplex pivots | 16,590,913 | 1,645,035 |
| Whole-process instructions | 2,590.89 billion | 281.24 billion |
| Largest process peak | 145.67 MiB | 27.52 MiB |

Solve time excludes input parsing, independent checks and export.
Instruction counts come from macOS `/usr/bin/time -l` and include
parsing and export. The counters cover CPU execution. The solver
used no GPU. Zero pivots can still require substantial work in a
discrete search. The nine `timtab1` trials accounted for 1,522,197
pivots. `csched007` used no pivots and took 306 ms at the median.

The solver uses the coefficients, domains and constraints to find
structure. The [normalization pass](../src/pdlp/milp/units.rs) looks for
equivalent units and binary orientations. [Singleton elimination](../src/pdlp/milp/reduce/singletons.rs)
handles explicit slacks and aggregate objectives. Any reconstructed
incumbent must satisfy the original model. Unsupported structures
retain the general MILP search.

| Structure | Work avoided |
| --- | --- |
| [Periodic schedules](../src/pdlp/milp/tension/circuit/proof.rs) | Cycle lengths must be multiples of the period. Shortest paths suggest inequalities. Integer combinations certify the cutoffs. |
| [Shared resources](../src/pdlp/milp/neighborhood/project/calendar.rs) | Branch at release and completion events. A lower bound on the cost of waiting can force a start. |
| [Fixed-charge depots](../src/pdlp/milp/depots.rs) | Merge routes that serve the same customers when one costs less and requires a subset of the opening fees. |
| [Two capacity sizes](../src/pdlp/milp/mir/lots.rs) | Price slack once per residue class while lifting binary demand coefficients. |
| [Rectangle placement](../src/pdlp/milp/rectangles.rs) | Keep a common placement search across schedules and branch on collisions. |
| [Balances](../src/pdlp/milp/packing/balance.rs) | Check whether exact demand can be met before pricing any shortfalls. The dense case follows [Wassermann’s market split method](https://arxiv.org/abs/2508.08702). |

## Heap measurements

These separate macOS traces count allocations whose stack includes
`pdlp`, excluding MPS parsing, prior allocations and allocator overhead.
Peak is the largest live byte count in any single trace. All models
used the same cap on both builds with no wall deadline.

This filter can miss large requests recorded as virtual memory mappings.
A later [Rust allocation counter](milp-coordinates.md#allocation-counts)
measured 1,611,583 requests before and 301,116 after on the same six
models at 64 LPs. The table below preserves the original filtered counts.

| LP cap and inputs | Allocations, before → after | Total allocated bytes, before → after | Peak bytes, before → after |
| --- | ---: | ---: | ---: |
| [64, six controls](results/milp/sample/heap-64.tsv) | 1,147,323 → 249,779 | 2,417,033,150 → 1,141,292,443 | 9,541,164 → 9,541,164 |
| [512, twelve difficult sample cases](results/milp/sample/heap-512.tsv) | 2,109,098 → 41,651 | 5,550,840,791 → 66,685,426 | 59,104,740 → 3,148,872 |
| [10,000, `qnet1` and `timtab1`](results/milp/sample/heap-10000.tsv) | 1,968,885 → 39,688 | 1,074,984,928 → 59,861,832 | 5,931,723 → 4,207,432 |

All six controls exhausted the cap. The pivot counts matched on each
model, with 76,588 in total. Reusing the probe solver, cut buffers,
basis data and unchanged objective or variable bounds saved allocations
at equal work. Four peaks fell and two tied. The other traces allow
early optima, so their totals include both shorter searches and lower
allocation costs. At 10,000 LPs, `qnet1` used 11,110 pivots, down from
187,762. `timtab1` used 169,133, down from 278,463.

## What remains open

Seventeen compact inputs reached one second on every newer run.
The [compact rows](results/milp/sample/compact.tsv) retain the
incumbents and bounds. Comparing per-model medians over all three
rounds gives 13 better and 50 tied incumbent costs among 63 comparable
models. A further model gained a checked point. For bounds, 20
improved, 41 tied and three weakened. We compare finite values present
in all rounds on both builds under the audited references. Differences
up to `1e-8` times the larger magnitude or one count as ties.

| Weaker median lower bound | Before | After |
| --- | ---: | ---: |
| `mas76` | 39,378.52 | 39,377.53 |
| `neos-4954672-berkel` | 1,995,823.62 | 1,985,351.96 |
| `ran14x18-disj-8` | 3,481.46 | 3,479.94 |

The incumbent on `neos-4954672-berkel` improved from 3,004,124 to
2,929,313. Its relative gap decreased. The other two gaps increased.

A [later comparison](milp-delivery.md#public-controls) raises the
first bound on `neos-4954672-berkel` to 2,325,968. A subsequent
[shared-vehicle proof](milp-fleet.md#larger-deliveries) closes
the remaining gap in all three ordinary runs and five rewrites.

## Reproduce the comparison

Run `mise run bench-test` to recount all four panels and check the
expected counts. To inspect one table at a time from the repository root,
use the same input selection flags for the runner and the report.

```sh
tables=benchmarks/results/milp/sample
mise exec -- python3 scripts/report_milp_forms.py "$tables/ordered.tsv" \
  --rounds 3 --fail-on-loss
mise exec -- python3 scripts/report_milp_forms.py "$tables/compact.tsv" \
  --panel compact --orders original --rounds 3 --fail-on-loss
mise exec -- python3 scripts/report_milp_forms.py "$tables/generated.tsv" \
  --panel generated --seed 237589 --count 32 --nodes 1 \
  --form mixed-complement --orders 851383 392561 --fail-on-loss
mise exec -- python3 scripts/report_milp_forms.py "$tables/combined.tsv" \
  --single --form mixed-complement --orders 893213 672317 583039 572839 103139
```

Recounting checks the trial sequence, budget, reference values,
recorded residuals, numerical gaps and scores. A fresh run repeats
the point checks. Build each revision in its own checkout with
`mise exec -- cargo build --locked --release --features direct --bin jkopt`.
Set `BASE` and `NEW` to the executable paths. Use the current scripts
and the benchmark cache populated by `mise run bench-fetch --large`.

```sh
mise exec -- uv run scripts/check_milp_forms.py "$NEW" \
  --baseline "$BASE" --rounds 3 > ordered.tsv
mise exec -- uv run scripts/check_milp_forms.py "$NEW" \
  --baseline "$BASE" --panel compact --orders original --rounds 3 > compact.tsv
mise exec -- uv run scripts/check_milp_forms.py "$NEW" \
  --baseline "$BASE" --panel generated --seed 237589 --count 32 --nodes 1 \
  --form mixed-complement --orders 851383 392561 > generated.tsv
mise exec -- uv run scripts/check_milp_forms.py "$NEW" \
  --form mixed-complement --orders 893213 672317 583039 572839 103139 > combined.tsv
mise exec -- uv run scripts/prove_periods.py \
  .cache/benchmarks/miplib/ic97_potential.mps.gz \
  benchmarks/results/milp/periods/ic97_potential.tsv \
  --replay benchmarks/results/milp/periods/tree.txt
mise exec -- python3 scripts/prove_renewals.py --case aoos --case coxs
```

To regenerate the tree, replace `--replay` and its path with
`--write-tree /tmp/periods.txt`. HiGHS proposes steps in this mode.
The file lists nodes in preorder. `S r q` splits row `r` between
periods `q` and `q+1`. A `B` line gives a lower bound and an `R`
line proves infeasibility. Each `index:value` pair replaces a signed
row multiplier. Each kind starts from its own all-zero vector and
retains unchanged entries across leaves. Replay rejects an invalid
multiplier, a missing child or any extra node.

For the memory comparison on macOS, use `leaks` and `malloc_history`.
The following example expands the original files for the 64-LP table.
For 512 and 10,000, change the input table and cap, then add
`--allow-optimal` to the last command.

```sh
inputs=$(mktemp -d)
PYTHONPATH=scripts mise exec -- python3 - "$inputs" <<'PY'
import csv
import gzip
import sys
from pathlib import Path
from report_miplib_progress import manifest

cases = manifest("compact")
with open("benchmarks/results/milp/sample/heap-64.tsv") as table:
    for row in csv.DictReader(table, delimiter="\t"):
        if row["build"] == "before":
            name = row["name"]
            root = Path(".cache/benchmarks") / cases[name]["manifest"]
            with gzip.open(root / (name + ".mps.gz")) as archive:
                (Path(sys.argv[1]) / (name + ".mps")).write_bytes(archive.read())
PY
mise exec -- python3 scripts/netlib_heap.py "$BASE" "$NEW" --milp-nodes 64 \
  --scope pdlp --tolerance 1e-8 --only "$inputs"/*.mps
```
