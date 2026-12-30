# Delivery planning with shared fixed charges

On December 30, 2026, jkopt closed **1,200 of 1,200** small delivery
trials at a cap of one LP relaxation, up from 25. The new path used
no LP relaxations. Each trial had one second, a tolerance of `1e-8`
and one CPU thread on an M5 Pro. The [release binaries](results/milp/delivery/binaries.sha256)
compare `a75faf14` with `7ee6d158`. The intervening documentation
and reporting changes through `1a6250ea` left the solver unchanged.

## Independent checks

Each panel used 30 seeds per family. The [stock generator](../scripts/check_supply.py)
varies the number of products, the supply pools and which loads
can travel together. The [supplier generator](../scripts/check_backlogs.py)
adds per-unit charges, hard deadlines and exclusive offers. Together
they give eight families. The two panels have disjoint seeds, with
240 distinct instances in each. The reference programs enumerate
complete loads. Small tests also compare with continuous shipment
variables in HiGHS.

| Inputs | Optimal before | Optimal after | Pivots before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: |
| [Three row and column orders](results/milp/delivery/orders.tsv) | 15/720 | 720/720 | 147,200 → 0 | 4.377 → 0.027 |
| [Two combined rewrites](results/milp/delivery/rewrites.tsv) | 10/480 | 480/480 | 64,859 → 0 | 3.248 → 0.065 |

Of the 1,175 earlier misses, 1,173 reached the node cap and two
returned a numerical error. Whole-process CPU instructions, including
parsing and export, fell from 198.84 to 24.50 billion. Solve times
exclude those steps. The combined rewrites changed 3,737 binary
orientations and also changed signs, row units and order, split
equalities, introduced copies and slacks, and moved the objective into
a separate variable. Both the expanded and original coordinates were
checked. The largest residual on the new build was `7.11e-15`.

[One memory profile per family](results/milp/delivery/heap.tsv) used
the first seed in the ordered panel, with the same one-LP cap.
Solver allocations fell from 2,052 to 136, total allocated bytes from
684,253 to 49,445 and the largest live peak from 61,876 to 6,569 bytes.
These are solver-stack counts excluding parsing. The earlier solver
used 340 simplex pivots across these eight runs.

## Why the calculation works

[The solver](../src/pdlp/milp/backlog/plan.rs) finds a calendar by
following the balance equations. Once the switches and a compatible
load type are fixed, each vehicle draws on one pool. With integral
supplies and capacities, stock and order balances form a network
that has an integral optimum whenever feasible.

At each date, cumulative stock is determined by the unfilled orders.
The table therefore stores only the outstanding quantities and the
least cost of reaching them. For a shipment reducing those quantities
from `b` to `a` at unit prices `r`, add `r·b` to the input costs and
subtract `r·a` from the output. This leaves one fixed fee inside each
comparison. Competing offers read the same input so a delivery cannot
use two exclusive suppliers. The solver checks the recovered schedule
on every original row, including its cost before the objective offset.

The table size grows with the product of the demand ranges. The
implementation limits that size and the work per solve. For larger
instances, [a separate bound](../src/pdlp/milp/backlog.rs) relaxes
vehicle capacities, prices shared dispatch dates and charges for
scarce stock. The general solver continues the search.

## Public controls

| Paired trials | Supplied, both builds | Audited, both builds |
| --- | ---: | ---: |
| [Sample, three orders](results/milp/delivery/sample.tsv) | 69/72 | 72/72 |
| [Sample, two combined rewrites](results/milp/delivery/combined.tsv) | 46/48 | 48/48 |
| [Compact, one LP](results/milp/delivery/root.tsv) | 40/72 | 44/72 |
| [Compact, one second](results/milp/delivery/compact.tsv) | 51/72 | 55/72 |

The [reference discrepancy](milp-sample.md#why-the-scores-differ)
on `ic97_potential` accounts for the five sample rejections. All
120 sample trials kept their relaxation and pivot counts. The
slowest new sample solve finished in under 467 ms.

On `neos-4954672-berkel` the first lower bound improved from
1,150,229.18 to 2,325,968 at the same 543 pivots. On the other
71 inputs every comparable first bound held. Every incumbent cost
and pivot count matched at the one-LP cap. At one second 17 inputs
still timed out. On `berkel` the gap fell from 30.74% to 20.60%,
but the incumbent cost rose from 2,867,784 to 2,929,313. Three
other timed bounds weakened on `gen-ip002`, `mas74` and `neos17`.
The timed comparison has one round and the builds completed different
amounts of search before the deadline.

The [next comparison](milp-fleet.md#larger-deliveries) resolves
`berkel` in about 38 ms. It also checks the weaker bounds at fixed
node limits in three orders.

## Reproduce the comparison

Use the [sample build instructions](milp-sample.md#reproduce-the-comparison)
with the revisions above. Run `mise run bench-test` to recount all six
tables. To repeat the solves from the repository root, set `BASE` and
`NEW` to the respective executable paths.

```sh
compare_delivery() {
  mise exec -- uv run scripts/check_milp_forms.py "$NEW" --baseline "$BASE" "$@"
}
compare_delivery --panel delivery --seed 804253 --count 30 \
  --orders original reverse 102067 --nodes 1 > orders.tsv
compare_delivery --panel delivery --form mixed-complement --seed 425936 \
  --count 30 --orders 75449 670403 --nodes 1 > rewrites.tsv
compare_delivery --orders original reverse 174387 > sample.tsv
compare_delivery --form mixed-complement --orders 348703 184791 > combined.tsv
compare_delivery --panel compact --orders original > compact.tsv
compare_delivery --panel compact --orders original --nodes 1 > root.tsv
```

For the memory study on macOS, use `leaks` and `malloc_history`.

```sh
inputs=$(mktemp -d)
PYTHONPATH=scripts mise exec -- python3 - "$inputs" <<'PY'
import sys
from pathlib import Path
from check_milp_forms import generated
for case, _ in generated(804253, 1, "delivery"):
    (Path(sys.argv[1]) / (case["name"] + ".mps")).write_text(case["original"])
PY
mise exec -- python3 scripts/netlib_heap.py "$BASE" "$NEW" --scope pdlp \
  --milp-nodes 1 --allow-optimal --tolerance 1e-8 --only "$inputs"/*.mps
```
