# Splitting shipments between vehicles

Each vehicle pays an opening fee and travels a simple path. Each
shipment has an origin, a destination and a size. It can split
between vehicles. At a stop that forbids transfers, every vehicle
must carry out exactly as much of that shipment as it brought in.
A link costs the traffic rate times the fraction of the shipment
carried on it. Capacity measures the physical load.

## Independent checks

The [generator](../scripts/check_shipments.py) constructs seven
families with known costs. For example, an order larger than one
vehicle can use a direct link up to capacity and send the rest
via a second stop. When one fewer vehicle can carry everything,
the calculation also compares the saving on the opening fee
with the extra cost of the detour. The `shipments` panel covers
five families. The two `shipment-crossings` families vary which
links can follow each other on a path. Reference calculations
use rational arithmetic.

The [separate sample](shipments.tsv) contains 2,064 networks
generated without choosing the answer in advance. It records
1,797 optima and 267 infeasible cases. The
[reader](../scripts/check_shipment_sample.py) rebuilds the MPS
and checks its SHA-256 digest before running either solver.
HiGHS 1.16.1 supplied the numerical references. The objectives
and bounds are used only for scoring.

The [independent replay](../scripts/audit_shipment_sample.py)
can solve the original MPS directly or enumerate all admissible
vehicle paths first. The latter removes the clock variables.
Each vehicle either stays idle or chooses one path. Requiring
binary link use also suffices because every path with positive
weight in the mixture must agree on every link.

| Stored method | Model used by HiGHS | Optimal | Infeasible |
| --- | --- | ---: | ---: |
| `mps` | Original MPS | 728 | 116 |
| `routes` | Binary path choices | 94 | 51 |
| `links` | Binary link choices | 15 | 2 |
| `ordered` | Binary links with an ordering for interchangeable vehicles | 912 | 86 |
| `unpresolved` | Same ordering with presolve disabled | 48 | 12 |

Replay uses one thread and zero absolute and relative MIP gaps.
The feasibility tolerance is `1e-10` except for `links`, which
uses `1e-8`. Different formulations gave conflicting numerical
answers on four networks. Direct MPS solves confirmed the
[recorded values](../scripts/test_shipment_sample.py) on
`harder-renew-39829394`, `harder-renew-39829422`,
`densewide-canal-339928474` and `densewide-canal-339928497`.
These comparisons do not give formal certificates.

## Reproduction

Run the focused checks or verify an individual reference. Omit
`--direct` to use the stored method and `--only` to replay the
whole sample. The replay has a separate time limit per model.

```sh
mise exec -- uv run scripts/test_shipment_sample.py
mise exec -- uv run scripts/audit_shipment_sample.py --direct \
  --only noise-dense-936547
```

With a release binary in `$SOLVER`, generate a pair of networks
with additional variable copies, then exercise a fixed input.

```sh
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --panel shipment-crossings --seed 3098113 --count 1 \
  --form copies --orders 13507 --nodes 1
mise exec -- uv run scripts/check_milp_forms.py "$SOLVER" \
  --panel shipment-sample --only noise-dense-936547 \
  --orders original --nodes 128
```
