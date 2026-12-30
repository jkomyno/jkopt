# Shared vehicles and divisible loads

jkopt solved **1,800 of 1,800** generated trials at the one-LP cap,
up from 160. The [longer calendars](results/milp/fleet/horizon-full.tsv)
also have a separate comparison in which both builds finished all
140 models. Total solver time there fell from 1.236 s to 29.6 ms.
The number of whole-process CPU instructions fell from 23.62 to
3.64 billion.

These December 30 measurements compare [two release builds](results/milp/fleet/binaries.sha256),
`7ee6d158` and `70991771`, on an M5 Pro. Each call had one CPU
thread, one second and a tolerance of `1e-8`. The solver receives
only the model and the usual resource limits. Reference objectives
are used after the solve.

A [follow-up comparison](milp-calendars.md) measures 784 additional
trials and resolves the allocation increase at 4,096 nodes.

## Generated models

Each of 18 families contributed 20 new instances for each of two
panels, giving 720 distinct models. Every ordinary instance ran
in three row and column orders. Each additional instance ran with
two combinations of changes to binary orientation, units, row
signs, ordering, duplicate constraints, equalities, explicit slack
columns and an auxiliary objective variable. In total 20,456
binary decisions changed orientation. The [formulation checker](../scripts/check_milp_forms.py)
verifies both coordinate systems.

| Cases and input layout | Optimal before | Optimal after | Iterations before | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: |
| [Shared vehicles, ordered](results/milp/fleet/shared.tsv) | 57 | 360/360 | 40,575 | 1.341 → 0.031 |
| [Shared vehicles, rewritten](results/milp/fleet/shared-rewrites.tsv) | 51 | 240/240 | 10,898 | 0.287 → 0.046 |
| [Divisible volumes, ordered](results/milp/fleet/volume.tsv) | 26 | 300/300 | 78,562 | 2.247 → 0.035 |
| [Divisible volumes, rewritten](results/milp/fleet/volume-rewrites.tsv) | 21 | 200/200 | 19,745 | 0.145 → 0.055 |
| [Long calendars, ordered](results/milp/fleet/horizon.tsv) | 3 | 420/420 | 349,858 | 16.720 → 0.090 |
| [Long calendars, rewritten](results/milp/fleet/horizon-rewrites.tsv) | 2 | 280/280 | 71,456 | 2.555 → 0.116 |

The earlier build hit the node cap 1,638 times and returned two
numerical errors. The new build finished every case before the first
LP. Its largest residual was `1.51e-13` or less. The reported counts
of LP relaxations and iterations exclude discrete table updates and
enumeration. The measured CPU cost includes them. Across these six
panels, total solve time fell from 23.29 s to 0.372 s. Whole-process
instructions, including parsing and export, fell from 595.37 to
44.76 billion.

The original 140 ordered long calendars also ran with a cap of 4,096
relaxations. The baseline used 18,483 relaxations and 220,469
iterations. At a cap of one it sometimes spent more time on heuristics
than it needed to finish a full search. Compare times within each
cap. These trials test new instances within the families used for
development.

## How the solver chooses a table

A vehicle can visit several customers and charge one stop fee for
several compatible products. Two cargo classes cannot ride together.
With stops and classes fixed, stock and unfilled demand follow a flow
network. If each item in a class uses the same amount of space and
draws on the same stock, integral *volumes* suffice. For example, a
vehicle with one space can carry a third of an item of size three.
The calculation keeps costs integral until it recovers the original
shipment quantities.

- [Small demand ranges](../src/pdlp/milp/backlog/plan/vehicles/combinations.rs)
  allow a table of outstanding orders. A single vehicle offers
  competing sets of paid stops.
- [Small capacities](../src/pdlp/milp/backlog/plan/vehicles/proof/space.rs)
  allow a table indexed by occupied space. Each customer contributes
  at most one plan. The solver checks every vehicle and cumulative
  stock limit together using separate fields in one machine word.
  A customer with several products needs only its total load and all
  but the last individual contribution for reconstruction.
- [Longer calendars](../src/pdlp/milp/backlog/plan/vehicles/proof/space/horizon.rs)
  can have far fewer possible quantities than possible vehicle loads.
  Working backward, each class values the option to use the next
  truck. The lower of the two average marginal savings sets a toll.
  Charge it on every use and refund it once in the bound. At most
  one class can use that truck, so the refund always covers the
  charge. Any nonnegative toll works. Rounding savings up and tolls
  down makes the bound conservative. The joint search retains the
  exact cost of each load.

The solver checks the recovered bill before the objective offset
and verifies the exported point against the original rows. When a
free cost column plus an offset skips a representable target, the
two adjacent values must bracket it. The solver keeps the conservative
primal value, the original bound and the resulting gap. The point
and gap must still pass the original tolerances.

The reference programs enumerate [whole loads](../scripts/check_shared_vehicles.py),
[customer volumes](../scripts/check_vehicle_volumes.py) or [joint
inventories](../scripts/check_fleet_horizons.py). The last program
retains both classes simultaneously and uses integer array shifts for
each possible shipment. The tests compare the enumerators on short
instances and check additional models with HiGHS.

## Public controls

| Trial set | Supplied, before → after | Audited, before → after | Total solve seconds, before → after |
| --- | ---: | ---: | ---: |
| [24 models, three orders, twice](results/milp/fleet/sample.tsv) | 138 → 138 | 144 → 144 | 9.053 → 9.116 |
| [24 models, three combined rewrites](results/milp/fleet/combined.tsv) | 69 → 69 | 72 → 72 | 4.669 → 4.691 |
| [72 compact models at one LP](results/milp/fleet/root.tsv) | 40 → 40 | 44 → 44 | 2.421 → 2.413 |
| [72 compact models, three rounds](results/milp/fleet/compact.tsv) | 153 → 156 | 165 → 168 | 60.29 → 57.45 |
| [Five more rewrites of `berkel`](results/milp/fleet/berkel.tsv) | 0 → 5 | 0 → 5 | 5.012 → 0.195 |

All 216 sample trials kept their costs, bounds, relaxation counts and
iteration counts. Total solve time rose about 0.6%. The nine rejections
came from [the supplied objective for `ic97_potential`](milp-sample.md#why-the-scores-differ).
On the compact panel each round finished with **52/72 supplied and
56/72 audited**. Sixteen inputs timed out. Against the previous
delivery build, CPU instructions fell from 1.282 to 1.224 trillion
and iterations rose from 8.18 to 8.28 million. Of 64 comparable
median bounds, six improved and 58 tied at the benchmark tolerance.

Five individual timed bounds weakened. We repeated those five models
and three others at fixed node limits, twice in each of three orders.
All 48 pairs hit their caps with equal objectives and bounds. Three
pairs used different iteration counts. The caps were [800](results/milp/fleet/fixed800.tsv)
for `aligninq` and `ran14x18-disj-8`, [1,600](results/milp/fleet/fixed1600.tsv)
for `neos17` and `tr12-30`, [32,000](results/milp/fleet/fixed32000.tsv)
for `mas74` and `mas76`, and [48,000](results/milp/fleet/fixed48000.tsv)
for `gen-ip002` and `gen-ip054`.

### Larger deliveries

On `neos-4954672-berkel` the incumbent cost at the one-LP
limit fell from 7,300,814 to 2,657,414 at the same 543 iterations
and bound of 2,325,968. All other comparable first costs and bounds
held. At one second the new solver closed the previous 20.60% gap.
It returned the optimum **2,612,710** in 38–39 ms in each of three
ordinary runs, using 2,909 relaxations and 61,115 iterations per run.
All five additional rewrites finished in under 41 ms.

This case needs a [different proof](../src/pdlp/milp/backlog/plan/vehicles/proof.rs).
For each date the solver assigns one vehicle to one of the classes.
A small LP suggests stock and capacity prices. The solver recomputes
each lower bound with integer tariffs by enumerating the customer
choices. If a customer uses two trucks on a date, moving the loads
to one regular stop in the relaxation saves at least one stop fee.
This limits the schedules that can improve the bound. The solver
checks surviving loads with [minimum-cost flows](../src/pdlp/milp/backlog/plan/vehicles/proof/flow.rs),
verifies residual prices and tests the resulting point against the
original model. These are solver checks. This comparison does not
supply Lean proofs of the search trees.

## Memory

The macOS heap profiles count solver allocations. Each row gives
the sum of calls, the sum of bytes allocated over time and the
largest live heap in any one case. Both builds had equal caps within
a comparison. Earlier proofs can reduce the work performed.

| Cases and node cap | Allocations, before → after | Bytes, before → after | Peak bytes, before → after |
| --- | ---: | ---: | ---: |
| [18 generated, one LP](results/milp/fleet/heap.tsv) | 8,532 → 493 | 5,958,727 → 822,938 | 244,082 → 90,706 |
| [`berkel`, 4,096](results/milp/fleet/berkel-heap.tsv) | 494,073 → 515,004 | 802,269,370 → 823,927,409 | 8,071,314 → 7,728,234 |
| [`berkel`, 12,288](results/milp/fleet/berkel-full.tsv) | 790,309 → 337 | 1,821,747,064 → 999,112 | 13,715,500 → 755,274 |

All 18 generated cases improved on all three measures. At 4,096 nodes
`70991771` reserved space in the search budget for 24 pricing rounds
per class and assignment. That exceeded the cap, so the regular tree
ran and made 4.2% more allocations. At 12,288 nodes the price proof
ran to completion. The [later build](milp-calendars.md#heap-measurements)
reduced allocations at 4,096 nodes to 336.

## Reproduce the comparison

Follow the [build instructions](milp-sample.md#reproduce-the-comparison)
using the two revisions above. Run `mise run bench-test` to recount
the public controls and `mise exec -- uv run scripts/test_check_fleet_horizons.py`
for the generated tables. Set `BASE` and `NEW` to the executable
paths and run these commands from the repository root.

```sh
compare_fleet() {
  mise exec -- uv run scripts/check_milp_forms.py "$NEW" --baseline "$BASE" "$@"
}
compare_fleet --panel fleet --seed 780263 --count 20 \
  --orders original reverse 250919 --nodes 1 > shared.tsv
compare_fleet --panel fleet --form mixed-complement \
  --seed 142817 --count 20 --orders 823117 172033 --nodes 1 > shared-rewrites.tsv
compare_fleet --panel volume --seed 113513 --count 20 \
  --orders original reverse 903541 --nodes 1 > volume.tsv
compare_fleet --panel volume --form mixed-complement \
  --seed 930737 --count 20 --orders 481043 105319 --nodes 1 > volume-rewrites.tsv
compare_fleet --panel horizon --seed 201733 --count 20 \
  --orders original reverse 613519 --nodes 1 > horizon.tsv
compare_fleet --panel horizon --form mixed-complement \
  --seed 382043 --count 20 --orders 918713 633071 --nodes 1 > horizon-rewrites.tsv
compare_fleet --panel horizon --seed 201733 --count 20 \
  --orders original --nodes 4096 > horizon-full.tsv
compare_fleet --panel sample --orders original reverse 174387 --rounds 2 > sample.tsv
compare_fleet --panel sample --form mixed-complement \
  --orders 241937 728711 500471 > combined.tsv
compare_fleet --panel compact --orders original --nodes 1 > root.tsv
compare_fleet --panel compact --orders original --rounds 3 > compact.tsv
compare_fleet --panel compact --only aligninq ran14x18-disj-8 --nodes 800 \
  --orders original reverse 174387 --rounds 2 > fixed800.tsv
compare_fleet --panel compact --only mas74 mas76 --nodes 32000 \
  --orders original reverse 174387 --rounds 2 > fixed32000.tsv
compare_fleet --panel compact --only neos17 tr12-30 --nodes 1600 \
  --orders original reverse 174387 --rounds 2 > fixed1600.tsv
compare_fleet --panel compact --only gen-ip002 gen-ip054 --nodes 48000 \
  --orders original reverse 174387 --rounds 2 > fixed48000.tsv
compare_fleet --panel compact --only neos-4954672-berkel \
  --form mixed-complement --orders 491117 201919 359237 611623 920573 > berkel.tsv
```

For the memory study, generate the first ordinary instance of each
family and decompress the archived public input. The [heap profiler](../scripts/netlib_heap.py)
uses `leaks` and `malloc_history`.

```sh
inputs=$(mktemp -d)
PYTHONPATH=scripts mise exec -- uv run --python 3.12 --no-project \
  --with numpy==2.5.5 python - "$inputs" <<'PY'
import sys
from pathlib import Path
from check_milp_forms import generated
for seed, panel in [(780263, "fleet"), (113513, "volume"), (201733, "horizon")]:
    for case, _ in generated(seed, 1, panel):
        (Path(sys.argv[1]) / (case["name"] + ".mps")).write_text(case["original"])
PY
profile_fleet() {
  mise exec -- python3 scripts/netlib_heap.py "$BASE" "$NEW" \
    --scope pdlp --allow-optimal --tolerance 1e-8 "$@"
}
profile_fleet --milp-nodes 1 --only "$inputs"/*.mps
gzip -cd .cache/benchmarks/miplib/neos-4954672-berkel.mps.gz \
  > "$inputs/neos-4954672-berkel.mps"
profile_fleet --milp-nodes 4096 --only "$inputs/neos-4954672-berkel.mps"
profile_fleet --milp-nodes 12288 --only "$inputs/neos-4954672-berkel.mps"
```
