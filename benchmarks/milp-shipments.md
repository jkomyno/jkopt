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

## Results

We compared `61e8b427` with `4c280591` on January 1 using release
binaries built with `direct`, binary64, one CPU thread on an
Apple M5 Pro, one second per solve and tolerance `1e-8`. We
alternated the binaries. Some other local work ran at lower
priority. Solve time excludes parsing and export. Instruction and
cycle counts cover the process. No GPU ran these solves.

### One LP per trial

| Group | Layouts | Passes before → after | Pivots before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: |
| [neos-1396125](results/milp/shipments/f-public-ordered.tsv) | 63 | 0 → 63 | 111,087 → 0 | 5.590 → 0.054 |
| [First five families](results/milp/shipments/f-family-ordered.tsv) | 1,680 | 0 → 1,680 | 1,843,735 → 0 | 49.383 → 0.505 |
| [Crossing paths](results/milp/shipments/f-cross-ordered.tsv) | 672 | 0 → 672 | 1,262,407 → 0 | 29.609 → 0.235 |

The links show the first form of each group. We tested 21 forms
on one public model with three orders per form, then on 112
generated inputs with one order per form. The new build used no LPs.
Every solve finished faster and used fewer instructions.
Total instructions fell 95.77%. The largest checked residual was
below `4.69e-12`. All 63 public cases gave 3000.04533730195.

### Split loads

The separate sample used a limit of 128 LPs. Each row covers the
same 2,064 networks. All four representations of each network
agreed on optimality or infeasibility.

| Form | Passes before → after | LPs before → after | Pivots before → after | Solve seconds before → after |
| --- | ---: | ---: | ---: | ---: |
| [Original](results/milp/shipments/raw.tsv) | 273 → 2,064 | 242,847 → 230 | 12,346,493 → 1,609 | 145.04 → 0.38 |
| [Reverse](results/milp/shipments/shuffle.tsv) | 257 → 2,064 | 244,362 → 224 | 13,549,035 → 1,502 | 134.17 → 0.39 |
| [Copies](results/milp/shipments/more-copies.tsv) | 257 → 2,064 | 243,460 → 230 | 12,147,933 → 1,874 | 145.26 → 0.52 |
| [Transferred prices and other changes](results/milp/shipments/prices.tsv) | 263 → 2,064 | 244,850 → 226 | 15,420,419 → 1,794 | 214.91 → 0.90 |
| Total | 1,050 → 8,256 | 975,519 → 910 | 53,463,880 → 6,779 | 639.38 → 2.19 |

The new build returned 7,188 optimal points and 1,068 infeasibility
decisions. The largest checked residual was below `1.37e-12`.
The baseline reached its LP limit 7,191 times and timed out 15 times.
Of the new results, 8,043 needed no LP. The most expensive used
27 LPs. On every pair the solver used fewer pivots, fewer instructions
and less solve time. Total instructions fell 98.03%. Cycles rose
on four pairs.

### Memory

We repeated [31 allocation tables](results/milp/shipments/allocations.tsv)
twice with the [solver probe](harnesses/milp_heap.rs). The files
matched byte for byte. All 4,639 pairs used fewer allocation requests,
fewer bytes and a lower peak. These probes allowed one LP each.
In 55 pairs both builds reached that limit. All 55 passed with the
128-LP limit above.

| Measure | Before | After |
| --- | ---: | ---: |
| Requests | 33,748,515 | 186,192 |
| Bytes including reallocations | 139,800,382,506 | 271,856,202 |
| Sum of per-solve peak live bytes | 3,978,185,941 | 189,930,265 |
| Largest single peak in bytes | 9,072,496 | 725,685 |

### Wider controls

All [471 trials per sample model](milp-origins.md#results-on-public-models)
kept the same status, objective, bound, residual, LP and pivot counts.
Both builds passed all 11,304 audited checks and 10,833 supplied
checks. Total instructions rose 0.01% and solve time rose 0.03%.

On the [compact panel](results/milp/shipments/check-compact.tsv)
`neos-1396125` finished in all five rounds. Each round went from
61 to 62 audited and 57 to 58 supplied passes. Ten models timed
out in every round. Their 50 timed comparisons gave 14 stronger
bounds, 16 weaker ones and 20 ties within `1e-8`. One incumbent
improved. The other 49 kept their objective within that tolerance.

We also used [128](results/milp/shipments/check-effort-128.tsv),
[2,048](results/milp/shipments/check-effort-2048.tsv) or
[16,384](results/milp/shipments/check-effort-16384.tsv) LPs per case.
`neos-1396125` passed five more times. On the other 50 pairs
every status, incumbent, bound, residual, LP and pivot count
matched. Instructions rose 0.01% and solve time rose 0.45%.

| Additional 72-model check | Supplied before → after | Audited before → after |
| --- | ---: | ---: |
| Shifts with other changes | 57 → 58 | 61 → 62 |
| Copies with other changes | 56 → 57 | 60 → 61 |
| Origins or positive origins | 57 → 58 | 61 → 62 |
| Origins with other changes | 56 → 57 | 60 → 61 |
| Price transfers | 52 → 53 | 55 → 56 |
| Price transfers with other changes | 49 → 50 | 52 → 53 |

## How the solver handles shared loads

The [reader](../src/pdlp/milp/routes/loads/read.rs) recovers vehicle
switches, clock inequalities, arc loads and commodity balances. The
current limits are eight stops, four vehicles and 32 orders.
The [price calculation](../src/pdlp/milp/routes/loads/read/rates.rs)
uses the equalities to account for charges moved between columns.
The search can relax restrictions. It must still match its lower
bound with a feasible point on the original rows before reporting
an optimum.

1. Enumerate simple vehicle paths. Keep a longer path in place
   of a shorter one only if it preserves the needed choices.
   Compare the cost of opening more vehicles with any possible
   saving in traffic.
2. For each shipment find stops that every admissible route
   must visit. Each consecutive pair of such stops on opposite
   sides of a directed cut requires at least one crossing in
   that direction. Accumulate the resulting volumes. The
   [path pool](../src/pdlp/milp/routes/loads/pool.rs) filters
   many choices at once with bit masks.
3. For each surviving assignment, try to carry the shipments
   on their cheapest paths. If their loads fit, the lower bound
   already pays for the whole plan. The solver can also try
   other assignments at that price before solving a capacity LP.
4. When a split matters, the [dual simplex solver](../src/pdlp/milp/routes/loads/price/dual.rs)
   uses one basic path per order and one slack per leg to start.
   A path mask gives each entering column. The basis has at most
   60 rows regardless of how many paths are available. Integer
   elimination keeps a common determinant. Each LP attempt and
   each pivot still counts against its work limit.

The [final check](../src/pdlp/milp/routes/loads.rs) restores clock
values and shipment fractions. Unsupported rows, exhausted work
or failed arithmetic checks can leave the task to the general
solver. The search uses integer arguments and numerical checks.
Lean replay does not certify these structural arguments.

## Reproduction

The [manifest](results/milp/shipments/runs.tsv) lists all 211
commands. The [pass counts](results/milp/shipments/passes.tsv) and
[binary hashes](results/milp/shipments/binaries.sha256) identify the
results and executables. Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
and run the [replay loop](milp-windings.md#reproduce-the-comparison)
with `runs=benchmarks/results/milp/shipments/runs.tsv`. Run
`mise run bench-test` to check the stored decisions and resources.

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
