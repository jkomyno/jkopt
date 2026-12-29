# Solver experiments on December 26

All CPU trials use the Apple M5 Pro, Rust 1.100.0 and one solver thread.
The starting revision is `1c9a633`. Each experiment below names its own
settings and checks. Shared machine load can affect the deadlines.

## Results by problem

The three full panels compare `1c9a633` with `e0a0a96`. They use five
pairs per input, rotating the order of the builds. The time limit
applies to each solve. A strict pass requires an on-time return
and the original checks, including the reference comparison where
applicable. The final build kept every earlier strict pass and
added 40 across 800 pairs. That is 410 → 450 accepted calls, a
9.8% increase in the count. The panels have different deadlines
and checks. This total counts calls on these inputs only.

| Full panel | Strict passes per round | Remaining limitation |
| --- | ---: | --- |
| [72 compact MILPs, 1 s](#all-72-compact-integer-models) | 26 → 30 | Eleven median final bounds weakened. One median cost rose. |
| [41 continuous cone models, 0.5 s](#final-half-second-cone-comparison) | 30 → 31 | Ten models timed out. Peak memory rose 16.3%. |
| [47 mixed-integer cone models, 1 s](#final-one-second-mixed-integer-cone-comparison) | 26 → 29 | 79 of 224 numerical closures missed the published objective tolerance. |

Other studies use the controls named in their sections. The data
include timeouts, missing values and experiments that lost accuracy
or time. Each row describes its own panel.

| Problem | Measured result | Limit of the result |
| --- | --- | --- |
| [Frozen mixed-integer inputs](orion.md#local-check-on-the-frozen-inputs) | Both local builds passed 20/60 for each of three layouts | No same-host Orion comparison. The starting build won more bound comparisons. |
| [Short integer searches](#short-general-integer-searches) | 54 → 178 first-node points on 179 cases | Both `gen-ip` controls remained node-limited. |
| [Timetables](#public-schedules-and-transfer) | All 30 new paired bounds improved. Median first point time fell from 37.50 to 6.42 ms. | All 60 calls hit the one-second limit. |
| [Shared fleet slots](#repairing-shared-fleet-schedules) | 84 → 180 on-time proofs in 210 difficult trials | The separate 600 new nine-vehicle orders retained 17 timeouts. |
| [LP certificates](#proving-conflicts-with-cancelling-prices) | 21 → 78 exact proofs on 78 generated graphs | All 127 archive proofs replayed after retries. Three differed from the [decimal interpretation](hsd-exact.md#decimal-unboundedness). |
| [Dense LP factorization](#dense-lp-block-updates) | `dfl001` solve allocation fell 98.64% | Timing ranges overlapped. |
| [Split quadratic solves](#full-panels-and-fresh-networks) | 330 → 331 verified in 415 timed calls. Two allocation profiles improved. | Automatic selection retained 138/138 in a separate panel. |
| [Metal sessions](assignment-sessions.md#reusing-a-pdhg-session-when-costs-change) | 25 → 64 passes on 64 calls in two random streams | The loaded run missed 17 of 288 deadlines. |
| [Device choice](assignment-sessions.md#fresh-device-test) | The selected Metal auction won 49/50 process comparisons on new sizes | One GPU, with calibration cost excluded. Default routing is unchanged. |

For numerical discrepancies, see the independent checks of
[`supportcase26`](milp-23.md#why-the-official-audit-fails),
[shared products](#the-integral-optimum-of-neos-3754480-nidda),
[job proportions](#assigning-jobs-to-proportional-loads),
[equipment purchases](#equipment-renewal-under-a-spending-limit)
and [inventory](#inventory-proofs-before-branching).
The [simplex replay](#simplex-replay) still lacks the two original LP
inputs and oracle outputs. The [open problems](../PROBLEMS.md) track
remaining work and hardware requirements.

## Mixed models with a minimum selection

[The new panel](results/climb/mixed-required.tsv) requires at least ten
of twenty jobs. The two capacity limits are 91 and 65. Each unit of
overtime costs 2 or 3. For each of 32 seeds, the independent check
enumerates all subsets of size at least ten and charges only the
necessary overtime. It checks each returned point and bound at 1e-8.

At one node the control found 32 feasible points, reached 18 optima
and proved 13. The objectives exceeded the exact costs by 285 in total.
The bounds fell short by 61.020974. All 32 closed by 2,500 nodes.
The original 16 optional selections still had 22 total excess and
75.572819 total shortfall at one node. Both panels use a one-second limit.

```sh
mise exec -- cargo bench --locked -p jkopt --features direct --bench known_optima -- mixed
mise exec -- cargo bench --locked -p jkopt --features direct --bench known_optima -- mixed-required
```

### Integral overtime costs

Fix the integer variables. If each priced continuous variable has
integral finite bounds and every row that touches it has integral
data, a unit coefficient on that variable and no other continuous
term, its cheapest finite endpoint is integral. This permits the same
rounding of a certified objective bound as for integer costs. The
offset stays outside the rounding. Fractional data and coupled slacks
continue to use the continuous bound.

In [five alternating pairs](results/climb/mixed-endpoints.tsv),
`mixed0` is the control at `5793580` and `mixed1` uses that rule.
The file records the values shared by all five runs. At one node, 24
of 48 bounds improved, none weakened and all objectives stayed the
same. The sum of bound shortfalls fell from 136.593793 to 122.856587.
Proofs rose from 13 to 14. With a 2,500-node cap, all 48 still closed
and total nodes fell from 877 to 680. These are counts of search work.

### Exact cancellation on an unbounded slack

If the row coefficient is +1 or −1, an exact price can cancel its cost
without rounding. Giving that zero a negative lower endpoint would
lose the bound on an unbounded variable. For other coefficients the
test keeps outward rounding even if the floating-point product looks
exact.

Five further alternating pairs of `mixed1` and `mixed2` gave eight
tighter bounds and no losses. The sum of one-node shortfalls fell
from 122.856587 to 118.636364. All objectives stayed the same and
all 48 cases closed in 679 total nodes. See the [paired
records](results/climb/mixed-endpoints.tsv).

### Repair at the first node

When each row has at most one continuous variable, fixing the binary
choices gives independent intervals. The solver tries the rounded LP
choice and flips subsets of up to eight binaries with the smallest
absolute reduced costs. It recomputes the cheapest continuous values
and checks every improving candidate against the original rows and box.
It limits the panel to 256 trials and skips large models.

In [five more pairs](results/climb/mixed-endpoints.tsv), `mixed3`
improved 22 first-node objectives over `mixed2` and left all bounds
unchanged. A two-bit swap had found 45 of 48 optima in a preliminary
trial. Ranking found all 48 without using the oracle in the search.

| Build | First-node optima | First-node proofs | Objective excess | Bound shortfall | Nodes to close all 48 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Baseline | 26 | 13 | 307 | 136.59 | 877 |
| Integral endpoints | 26 | 14 | 307 | 122.86 | 680 |
| Exact cancellation | 26 | 14 | 307 | 118.64 | 679 |
| Ranked flips | 48 | 16 | 0 | 118.64 | 618 |

These trials measure objective quality at one node. Both builds had
already found feasible points on all models within that node. The
additional work may affect the time to the first point on other inputs.

## Simplex replay

I could not identify the two missing LPs in the repository history.
The [handoff](https://github.com/jkomyno/jkopt/blob/b8a9279/PROBLEMS.md#L18-L29)
mentions a 3.3e-15 row residual on one case and a conflict with four
correct answers on the other. It gives no models, generator
with the seeds or the corresponding exact oracle outputs. The later
[review](results/review-oracle.tsv) names 152 exceptions from a separate
experiment. Its exact optima all match the regenerated inputs.

[All 6,000 review cases and 50,000 new cases](results/climb/simplex.tsv)
passed the existing 1e-8 objective, point-cost and row-scaled checks.
On the new seeds the largest scaled violation was 4.925e-14 and the
largest absolute violation was 2.8610e-6, on different seeds. This audit
leaves the two original reports open.

```sh
mise exec -- cargo build --locked --release -p jkopt --example audit_simplex
mise exec -- python3 scripts/check_small_lp.py target/release/examples/audit_simplex --batch --point --start 0 --seeds 6000
mise exec -- python3 scripts/check_small_lp.py target/release/examples/audit_simplex --batch --point --start 5300000 --seeds 50000
```

## Peak partitions

[The generator](../scripts/check_peak_partitions.py) draws a total
`T` between 16 and 32 for each of 24 resources. It puts `T` units
in the first group and `T − 1` in every other group, then shuffles
the jobs. Every partition has peak load at least the ceiling of the
average, which is exactly `T`. The construction attains that bound
on all resources together. After a two-unit allowance, the optimum
is the sum of `T − 2` across resources.

Five group shapes cover 25 to 32 jobs, including a large and a small
exceptional group. The checker recomputes every assignment, group
size, peak and cost from the printed point. It checks each reported
bound and gap, and records missing values as empty cells. `on_time`
uses the CLI solve duration without a grace period.

All [15 control calls](results/climb/peak-control.tsv) at `1c9a633`
stopped on time limit after finding a valid point. All returned late,
between 40 and 47 ms, and none reported a bound. Running the same
checker with a failing executable gave five failures in five tries.

```sh
mise exec -- python3 scripts/check_peak_partitions.py "$before" --seconds .04
```

### Interrupted presolve

The partition search returned a finite bound. When propagation of
unbounded domains then ran out of time, the result lost that bound.
Both timeout paths now retain it in the original objective sense.
A gap requires a finite bound and an incumbent.

In [five alternating pairs](results/climb/peak-timeouts.tsv), build 0
at `8cafcdd` and build 1 with the fix each proved 5 of 75 by 40 ms.
The other 70 calls on each side returned late with valid incumbents.
Build 0 reported bounds on 5 calls. Build 1 reported checked bounds
and gaps on all 75. Both binaries used `--features direct`.

```sh
mise exec -- python3 scripts/check_peak_partitions.py "$before" "$after" --seconds .04 --rounds 5
```

### Exchanging jobs

A search that first tried to meet all resource floors proved 75/75
on the planted inputs at 40 ms. In a separate screen, 13 of 45
random load matrices got worse incumbents. That version was discarded.

The next version improves the first complete assignment by swapping
one pair of jobs at a time. Each exchange must reduce total peak cost.
Group sizes stay fixed, and the solver checks the winner on the original
model. It stops after at most one exchange per job.

In [five alternating pairs](results/climb/peak-exchange.tsv) at 40 ms,
the 15 planted cases gave 5/75 on-time proofs on build 0 (`0e2f1d0`)
and 15/75 on build 1. The other 70 and 60 runs returned late with valid
points. Fourteen case medians improved and one tied.

The random controls use independent weights from 1 through 8 with
[3](results/climb/peak-exchange-3.tsv), [8](results/climb/peak-exchange-8.tsv)
or [24](results/climb/peak-exchange-24.tsv) resources. The checker
recomputes each point and tests that the highest bound stays below
or at the cheapest observed point. These inputs lack independent
optima. Across 45 cases the median objective improved on 20 and tied
on 25. No median bound changed. Both builds had 60 on-time returns
in 225 calls. Build 0 had 160 timeouts and 5 late optimal claims.
Build 1 had 150 timeouts and 15 late optimal claims.

```sh
for resources in 3 8 24
do
  mise exec -- python3 scripts/check_peak_partitions.py "$before" "$after" \
    --random-resources "$resources" --seed 92650 --seconds .04 --rounds 5
done
```

### Repeated exchanges

Several groups can tie for the highest load. A single exchange may
leave that peak unchanged. With at least 16 jobs, the solver tries
up to 127 more starts. Each start moves eight pairs in the best
assignment found so far and repeats the improving exchanges. Each
restart preserves group sizes and the best schedule. When every
resource reaches its proven floor, the assignment proves optimality
without further enumeration.

The [paired trials](results/climb/peak-restarts.tsv) compare a single
start (build 0) to repeated starts (build 1) at 40 ms. Each model
has five trials per build. The fresh seeds were first run after choosing
the number of starts. Both builds returned checked points on all rows.

| Panel | Cases | On time before | On time after | Lower / tied / higher median cost |
| --- | ---: | ---: | ---: | ---: |
| Planted | 15 | 15/75 | 75/75 | 12 / 3 / 0 |
| Random loads | 45 | 63/225 | 75/225 | 15 / 30 / 0 |
| Fresh planted | 25 | 30/125 | 125/125 | 19 / 6 / 0 |
| Fresh random loads | 45 | 65/225 | 75/225 | 16 / 28 / 1 |

All on-time returns were optimal claims. All bounds stayed the same
by case median. Each random panel still had 150 timeouts per build.
Build 0 also had 12 and 10 late optimal claims on the two random panels.
On the eight-resource case with seed 92692 and group sizes 4,7,7,7,7,
both builds returned costs 249 and 250 at 40 ms. The median rose from
249 to 250. With the same one-node cap and a ten-second allowance,
all ten calls ended at the node limit with cost 249 and bound 242
to displayed precision.

[Five pairs and four row reorderings](results/climb/peak-miplib.tsv)
from `8cafcdd` to the repeated exchanges still proved 212 and −12 on
`assign1-5-8` and `cod105`. On the original assignment order, median
time rose from 560 to 615 ms. The large improvement on planted cases
does not extend to every workload.

```sh
mise exec -- python3 scripts/check_peak_partitions.py "$before" "$after" \
  --seconds .04 --rounds 5 --seed 261301 --count 5
# For the fresh random panel, use the loop above with --seed 92690.
mise exec -- uv run --no-project scripts/compare_miplib_root.py "$control" "$after" \
  --names assign1-5-8 cod105 --nodes 2500 --iterations 10000000 \
  --gap 1e-6 --seconds 10 --repeat 5
```

### Bounding incomplete groups

With one or two positions left in a group, the remaining jobs are a
subset of a suffix in the search order. Cache the lightest and heaviest
possible completions of that size per resource. The lightest bounds
this group's load from below. Subtracting the heaviest leaves a lower
bound on the load that the other groups must absorb. Take the larger of
these estimates, after dividing the remainder by the number of groups
left and rounding up, and the peak already required. Including previously
used jobs in the suffix can only weaken this bound. Partial checks count
against the same visit limit.

On [fresh partitions](results/climb/peak-suffix.tsv), the build at
`266d9cc` and the new bound both proved 125/125 planted cases in 40 ms.
On 45 fresh random load matrices with five trials each, on-time optima
rose from 75 to 80 out of 225. Timeouts fell from 150 to 145. Five
median costs improved and one median bound rose by seven, with no
median losses. All 700 exported schedules passed their original rows.

[All 44 MIPLIB checks](results/climb/peak-suffix-controls.tsv) retained
the optima 212 and −12, including four reorderings. Seven separate
[process measurements](results/climb/peak-suffix-work.tsv) with
`/usr/bin/time -l` on macOS showed that median instructions retired
on `assign1-5-8` fell from 14.56 to 9.48 billion (34.9%). Median
peak RSS rose from 4.33 to 4.37 MB. Median solve time fell from 1.25
to 1.11 seconds, with overlapping ranges of 1.06–1.37 and 0.94–1.17.
The workload reduction was more consistent than the timing change.

Use the commands for repeated exchanges with `--seed 261411 --count 5`
for the planted panel, `--seed 92760` for random loads and seven MIPLIB
repeats. For the process counters run the command below in alternating
build order with the uncompressed input.

```sh
/usr/bin/time -l "$binary" solve assign1-5-8.mps --method milp \
  --node-limit 2500 --iteration-limit 10000000 --time-limit 10 --tolerance 1e-6
```

### Testing successive objective bounds

A separate lower bound for each resource can be too optimistic when
the same job must satisfy several limits. The solver tries the current
total lower bound first and records the smallest cost bound above it
among pruned branches. An exhaustive pass can advance to this next
level or to the cost of a feasible assignment, whichever is smaller.
An interrupted pass cannot raise the bound. The first 262,144 visits
include these tests and the earlier two-group pass. The full visit
limit and clock are shared across all passes.

The [next fresh panel](results/climb/peak-levels.tsv) compares
`d936a54` with that search. Use the same commands as above with seeds
261521 and 92810. Both builds met all 125 planted deadlines. Both
timed out on 150/225 random-load calls. Over 45 random cases,
24 median lower bounds improved by a total of 255 and none fell.
All median costs matched. Total cost less bound across the five
repeats fell from 5,805 to 4,530, a 22.0% reduction. Larger trial
budgets had weakened some incumbents on the development panel.

[All 44 MIPLIB checks](results/climb/peak-levels-controls.tsv)
retained the optima. Median solve times on the original
`assign1-5-8` were 436 and 434 ms. The two ranges overlapped.
These measurements used less concurrent work than the previous panel.

## Split PDHG on quadratic programs

Each change was isolated on `1c9a633` with `direct` enabled, using
explicit CPU PDHG. The six [Maros controls](results/climb/split-kkt.tsv)
have nondiagonal Hessians. The [allocation counts](results/climb/split-heap.tsv)
use the macOS heap tracer. The `pdlp` scope includes setup. The `solve`
scope counts the solve itself. Peak live bytes in either scope exclude
allocations outside the traced call stacks.

```sh
for scope in pdlp solve
do
  mise exec -- python3 scripts/netlib_heap.py "$before" "$after" \
    --maros --method pdhg --scope "$scope" --only cvxqp1_s cvxqp2_m
done
for tolerance in 1e-6 1e-8
do
  mise exec -- uv run --no-project scripts/compare_qp_splitting.py \
    "before=$before" "after=$after" --method pdhg --tolerance "$tolerance" \
    --rounds 5 --time-limit 2 --jobs 1 \
    --only cvxqp1_s cvxqp2_m qsctap3 cvxqp1_m cvxqp2_s cvxqp3_s
done
```

### Owning scaled matrices

Moving the two scaled f64 matrices into the split engine saved six
allocations. Total PDHG bytes went from 200,140 to 189,692 on
`cvxqp1_s` and from 1,623,036 to 1,525,424 on `cvxqp2_m`. Peak live
bytes held steady. All 120 paired solves passed. The table gives
the iteration counts, KKT residuals and objective errors common to
all five runs of each build. A separate experiment sharing the
matrices through reference counts slowed all six medians and was
discarded. Timing ranges overlap for the retained change.

### Reusing shifted bounds

One vector per solve holds the four sides of the shifted row and
variable bounds across restarts. On `cvxqp1_s` the solve went from
123 allocations to 64 and 69,532 bytes to 38,332. On `cvxqp2_m`
it went from 139 to 70 and 599,840 bytes to 311,840. Both peaks fell.
The 120 checks matched the same [KKT values](results/climb/split-kkt.tsv).
Reusing the solver after changing row and variable bounds also passed.

### Intermediate split steps

The unobserved steps between movement checks can skip storing both
primal arrays. Hooks still receive the intermediate candidate and the
last step still records both arrays. A test counter multiplied skipped
steps by twice the column count. These [logical writes](results/climb/split-writes.tsv)
fell from 1,660,000 to 104,000 on `cvxqp2_m` at 1e-6. They measure
source-level array updates. The hardware traffic remains unmeasured.

The five paired rounds passed all 120 checks. In ten additional rounds
at 1e-6, each build passed 59/60 and timed out once on `qsctap3`.
One solve trace on `cvxqp1_s` recorded an extra 128 bytes after the
change. Three more paired profiles each recorded 64 allocations
and 38,332 bytes on both builds. There is no consistent heap change.

### Reusing corrections

A restart discards the old corrections. Reusing them for the boosted
objective and dual center saved another 12 and 14 solve allocations.
Packing those values next to the bounds had increased peak live bytes
by 6,000 on the larger model, so that variant was discarded.

| Model | Solve allocations | Solve bytes | Peak live bytes in solve |
| --- | ---: | ---: | ---: |
| `cvxqp1_s` | 123 → 52 | 69,532 → 28,732 | 9,736 → 9,336 |
| `cvxqp2_m` | 139 → 56 | 599,840 → 199,840 | 80,072 → 74,072 |

Both tolerance runs for all six models matched the iteration count,
KKT residuals and objective error in each of the five baseline runs.
The counts above use the solve scope at 1e-6. They exclude setup.

### Full panels and fresh networks

The [automatic run](results/climb/maros-auto.tsv) retained 138/138
Maros checks at 1e-8 within two seconds. All iteration counts and
independently recomputed KKT values matched. For [explicit PDHG](results/climb/maros-split.tsv)
on 83 nondiagonal models, five alternating pairs at 1e-6 and 0.5 s
gave 330/415 on time before and 331/415 after. There were 84 and 83
timeouts and one late optimal claim per build (`qe226` and `qscrs8`).
Only `qscrs8` gained an acceptance. The 62 models that passed every
time had identical iterations and KKT values. Their median ratio of
per-model median times was 0.976. These runs do not establish a speedup.

[Fresh flow networks](results/climb/network-qp.tsv) used three arcs
per node, mixed row senses, unit bounds and a tridiagonal Hessian.
[The generator](../scripts/check_network_optima.py) plants complementary
prices and bound multipliers at a known flow. It computes the optimum
from weighted squared differences of flows. HiGHS independently reads
the QPS and the checker recomputes primal and dual residuals, the gap
and the objective from the exported point. Changing the reference by
ten rejected a valid solve in both LP and QP negative controls.

Build 0 is `1c9a633` and build 1 is `32b81a3`. Both used CPU f64 with
one thread and the `direct,threads` features. All 960 solves passed
within one second including solver construction and any fallback.
Model parsing and verification are outside the timer. The table shows
medians in ms for build 1, taking the median of five trials first,
then the median across four seeds with and without row scaling.

| Nodes | Automatic 1e-6 | Split 1e-6 | Automatic 1e-8 | Split 1e-8 |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 0.392 | 1.209 | 0.405 | 1.331 |
| 128 | 2.645 | 5.872 | 3.542 | 6.470 |
| 512 | 40.105 | 24.313 | 63.945 | 29.016 |

Both builds favored automatic selection on every 32- and 128-node
network and explicit PDHG on every 512-node network. This comparison
covers one Hessian and constraint family on one CPU.

```sh
mise exec -- cargo build --locked --release --features direct,threads \
  --bench trace --bench maros
# Save each revision's workers in its own directory.
mise exec -- uv run --no-project scripts/check_network_optima.py \
  --kind qp --seed 262701 --rounds 5 "$before/trace" "$after/trace"
mise exec -- uv run --no-project scripts/compare_qp_splitting.py \
  "before=$before/maros" "after=$after/maros" --method auto --subset all \
  --tolerance 1e-8 --time-limit 2 --jobs 1
mise exec -- uv run --no-project scripts/compare_qp_splitting.py \
  "before=$before/maros" "after=$after/maros" --method pdhg --subset nondiagonal \
  --tolerance 1e-6 --time-limit .5 --jobs 1 --rounds 5
```

## Shared-slot fleet packing

Eight schedules from the [previous panel](results/problems/fleet.tsv)
have 7 to 9 vehicles, 5 jobs per vehicle and 12 slots. The first pair
of vehicles shares a resource. Each comparison here alternates two
CPU builds with `direct,threads` on both row and column orders five
times. The order of builds alternates with the seed, order and trial.
The budget is 250 ms, one million nodes and tolerance 1e-6.
[The replay](../scripts/replay_fleet.py) checks each point by job,
capacity, time slot and objective, then compares both cost and bound
with the independent HiGHS optimum. Variant a precedes the change and
b includes it. Each step has its own control measurements.

### Filtering incompatible job sets

An assigned job rules out every remaining set containing that job.
Filtering each list once per branch keeps the final list sorted for
binary search. For the shared pair the sum of the minimum placement
lengths must fit the union of the slots. Filtering uses the existing
work budget and falls back when it runs out.

[The first comparison](results/climb/fleet-cover.tsv) improved on-time
optima from 45 to 55 out of 80, including both orders of 8804 at cost
528. The other 35 and 25 calls timed out. Total excess over the reference
fell from 291 to 165. Total bound shortfall remained 151.154.

### Pricing contested slots

When the cheapest load profile fails, the solver looks for a set of
slots in high demand. Each scheduled job must consume at least the
minimum over all its placements in that set. An active machine can
offer at most the number of slots it can reach. Tracking this spare
capacity alongside unused energy rules out some impossible profiles.
The estimate relaxes placement choices, so it remains a lower bound.
The price tables are capped at 2 MiB. The solver keeps the simpler
bound if this table would exceed the memory or work limit.

[The second comparison](results/climb/fleet-prices.tsv) went from
60 to 80 on-time optima out of 80, including 10110 at 689 in both
orders. The control had 19 timeouts and one late optimal claim.
Excess cost fell from 88 to zero and bound shortfall from 121.154
to zero. Small exhaustive tests cover both objective senses, signed
job penalties and interruptions during the search.

### Counting distinct slots

Process the machines with shared slots first and cap the number of
spare slots at the size of their union after each machine. This cuts
off states that count the same slot twice. Job prices and the eventual
schedule still refer to the original machine indices.

[Both variants](results/climb/fleet-union.tsv) proved 80/80. The
relaxation on 8824 tightened from 509 to 525 in both orders. Median
time fell from 241.66 to 10.20 ms forward and from 158.89 to 19.41 ms
reversed. Reversed 10110 got slower, from 18.57 to 24.11 ms.
The [full comparison](results/climb/fleet-final.tsv) against
`1c9a633` improved from 57 to 80 on-time optima. The initial build
had 22 timeouts, one late claim, 142 excess cost and 116.923 bound
shortfall. Both sums reached zero.

The first twelve fresh seeds per size, 10551 through 10562, used
the same budgets and HiGHS with presolve off. Both builds proved
24/24 at [seven](results/climb/fleet-first-7.tsv) and
[eight](results/climb/fleet-first-8.tsv) vehicles, and 20/24 at
[nine](results/climb/fleet-first-9.tsv). Both orders of 10554 and
10559 timed out with the correct bound and total cost excess of 55.

```sh
for n in 7 8 9
do
  mise exec -- uv run --no-project scripts/replay_fleet.py "$before" "$after" \
    --no-reference-presolve --share-first-pair --shape "$n" "$((n*5))" 12 \
    --fresh-only --fresh 10551 --count 12
done
```

### Larger fleet replay

A [second comparison](results/climb/fleet-stack.tsv) used the integrated
solver at `64ab80f` against `1c9a633` on the same eight schedules and
both orders. On-time optima rose from 50/80 to 80/80. The initial
build had 30 timeouts, excess cost 194 and bound shortfall 144.154.
Both sums reached zero.

We extended the fresh panel to 100 seeds per size. The first twelve
seeds used the isolated fleet changes as above. The other 88 used the
integrated solver. All 600 pairs returned points checked against HiGHS.
The difference between calls and on-time optima consists of timeouts.

| Vehicles | Before | After | Cost excess before | After | Bound shortfall before | After |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [7](results/climb/fleet-more-7.tsv) | 190/200 | 195/200 | 57 | 35 | 14 | 14 |
| [8](results/climb/fleet-more-8.tsv) | 189/200 | 192/200 | 112 | 93 | 2 | 0 |
| [9](results/climb/fleet-more-9.tsv) | 187/200 | 187/200 | 153 | 165 | 4 | 3 |
| Total | 566/600 | 574/600 | 322 | 293 | 20 | 17 |

The seven-vehicle case 10592 forward and nine-vehicle case 10631 reversed
had higher costs in the new build on the first pass. We [repeated](results/climb/fleet-repeat.tsv)
both orders of every case that timed out or took more than 150 ms in
either build or order. This subset was chosen after seeing the results.
The two cost losses tied at medians of 569 and 681. Of 42 orders, ten
median costs improved and two median bounds strengthened. None worsened.
Optima rose from 29/210 to 80/210. The other 181 and 130 calls timed
out. [Independent slots](results/climb/fleet-independent.tsv) retained
456/456 optima.

```sh
# Extend the first twelve cases above using --fresh 10563 --count 88.
mise exec -- uv run --no-project scripts/replay_fleet_panel.py "$before" "$after"
mise exec -- uv run --no-project scripts/replay_fleet_panel.py "$before" "$after" \
  --panel benchmarks/results/climb/fleet-panel.tsv
mise exec -- uv run --no-project scripts/replay_fleet.py "$before" "$after" \
  --fresh 10551 --count 10
```

## Unit commitment

The [stage measurements](results/climb/dispatch-progress.tsv) use the
ten remaining unit-commitment models from the [MISOCP comparison](misocp-search.md).
Each build runs on CPU in f64 with one thread and tolerance 1e-6.
The normal budget is one second and 100,000 nodes. The short controls
limit time to 50 ms or nodes to two, separately. A gap uses the
computed lower bound. Reference error compares the checked objective
to the published value. Neither establishes exact optimality.

```sh
mise exec -- cargo build --release --locked --bench misocp
mise exec -- uv run --no-project scripts/compare_misocp.py --solver jkopt \
  --binary "$worker" --method auto --device cpu --precision f64 \
  --case 50_0_1_w --time-limit 1 --node-limit 100000 --tolerance 1e-6
```

### Prices at saturated output

The price shift for two adjacent periods depends on which generator
output can still move. At the crossing, only the tighter of the two
upper limits can bind, and likewise for the lower limits. Outward
rounding avoids a large price adjustment when a saturated output
misses a ramp by one ulp. A four-period example now reaches the
enumerated lower bound of −41 to within 1e-10.

From `before` to `shift`, the median gap fell from 0.073179% to
0.064301%. All ten bounds improved, with identical schedules by cost.
Both builds returned ten checked points in each control.
All ten normal runs per build reached the time limit.

### Initial capacity

A generator that starts in period one must run at its minimum. A unit
that is already online can have more capacity, but a planned shutdown
may cap its initial output. The new pass keeps the cheapest continuation
for each length of the initial run. It combines generators while keeping
enough capacity to cover initial demand. A state can be discarded if
another offers at least its capacity at no greater reduced cost. If the
next set would require over 16,384 combinations, the solver keeps the
earlier bound.

The `fast` build also reuses each period's sorted supply curve when
excluding one generator. It prices pairs of schedule changes only
after checking that they can cover one another's deficits. This keeps
time for the additional bound. The ten lower bounds rose by a total
of 15,664.50 over `shift`. All checked costs held and the median gap
fell from 0.064301% to 0.055459%. The ten normal solves still timed
out. All 20 short and two-node controls returned feasible schedules
within budget. The tests include forced startups and a nonzero offset.

### Reserving time to return a point

With a checked schedule, copying the entire model for the first
outer-approximation master can exhaust the time remaining before
simplex checks its deadline. The solver now stops with `TimeLimit`
before that copy if no more than one sixth of the budget remains,
capped at 150 ms. This check applies only after the structured search
and only with a checked incumbent. The ordinary master still handles
unsupported structure.

This guard was measured on the longer schedule search described below
and landed first to protect short calls. Without the guard, 5/10
calls returned within 50 ms. With it, 10/10 did. At one second all
ten costs and bounds matched. These are deadline observations on a
shared machine, with no hard real-time guarantee.

### Transferring output across periods

Starting from a checked schedule, add the same amount to one generator
and subtract it from another over a contiguous interval. This keeps
total demand and internal ramps unchanged. The solver minimizes a
one-dimensional quadratic subject to the capacity limits and both end
ramps, then rechecks the full schedule before replacing the incumbent.

The `block-guard` build reduced all ten costs while keeping the bounds
from `fast`. Total cost fell by 2,275.11. The median gap fell from
0.055459% to 0.053349%. All ten still timed out. Both short panels
returned ten feasible schedules on time.

### Repricing with ramp constraints

Starting at the best period prices, the `rerate` build tries prices
that account for output shifts along ramps. These proposals can skip
expensive interval checks. The final bound pass checks every interval
at the chosen prices, keeps the earlier lower bound if stronger and
shares the original node and time limits. Interrupted proposals never
replace the checked bound.

All ten bounds rose, by a total of 9,380.17. Costs were unchanged.
The median gap reached 0.047519%. All ten normal calls still timed out,
and all short and two-node schedules passed. This step was also
measured independently of the guard on master setup.

### Trying more commitment schedules

The search first runs its 24 schedule trials, refines the best dispatch
and checks its lower bound. If a gap remains and time and work are
available, it tries up to 40 further commitments. Each new schedule
competes before output transfers for ranking and after transfers for
incumbent replacement. This keeps a better checked schedule when a
later trial looks promising but cannot improve it.

In the table, `extend` is the development probe without the guard on
master setup, and `reserve` includes the guard as committed. The
additional trials improved costs on three models, by 744.30 in total.
Each of the other seven matched the previous cost. All bounds held
and the median reference error fell from 0.011994% to 0.011104%.
The median gap remained 0.047519%. Ten one-second timeouts remain.

### Five paired commitment trials

We compared `1c9a633` with the combined commitment changes, alternating
which build ran the ten cases first. [The 300 trials](results/climb/dispatch-pairs.tsv)
include all three budgets. Take the median across five trials of each
model first, then across the ten models. At one second all ten median
costs fell and all ten median lower bounds rose. The median gap fell from
0.073179% to 0.043006%, a 41.2% reduction. The median reference error
fell from 0.012648% to 0.006668%. The widest median gap, on `50_0_1_w`,
fell from 0.158802% to 0.093496%. All 100 one-second calls timed out
with a checked incumbent and a bound. The additional trials that fit
after the first 24 depend on system load.

| Budget | Checked points on time before | After | Bound available before / after |
| --- | ---: | ---: | ---: |
| 1 s | 50/50 | 50/50 | 50 / 50 |
| 50 ms | 45/50 | 50/50 | 0 / 0 |
| Two nodes | 50/50 | 50/50 | 50 / 50 |

The five late calls returned feasible points, the latest after 50.76 ms.
The two-node costs and bounds matched. In a separate [47-model run](results/climb/commitment-47.tsv)
all points were feasible on time, 37 returned numerically closed gaps
and 26 met the published objective check. Four service and seven shipping
references still disagreed. All ten remaining timeouts were unit
commitments.

For each build, use the command above with `--case` repeated for the
five `50_0_i_w` and five `100_0_i_w` models, with i from 1 to 5.
For the short controls change only `--time-limit` to .05 or only
`--node-limit` to 2. Omit `--case` for the full suite.

### Conic checks in original coordinates

The [small service](../tests/misocp/service.rs), [risk](../tests/misocp/portfolio.rs)
and [commitment](../tests/misocp/dispatch.rs) tests compare search with
enumeration. In addition to reversing or interleaving variables, they
vary the cost and capacity trade-off between service tiers, correlated
exposures and startup and shutdown ramps. The service search closed
24/24 cases at 64 steps, up from zero. The commitment search recovered
12/12 optima at 80 steps, up from one, and closed all 12 at 400 steps.
The priced portfolio switch test checks that unsupported objectives
still reach outer approximation. A separate diagnostic forcing outer
approximation on twelve single-job tier models returned twelve numerical
errors at 1e-9, even though automatic selection closed all twelve.

For the [archived models](results/climb/misocp-orders.tsv) we moved whole
cone blocks and individual scalar columns, then inverted the permutation
before computing residuals, integer errors and objective values. On the
same CPU limits as above all 188 points passed feasibility on time.
Original and reversed columns both gave 37/47 closed gaps and 26/47
accepted objectives. Both shuffles gave 36/47 and 25/47 respectively.
On each shuffle `shortfall_100_2` returned the correct objective with
a 9.44% open gap. The other ten timeouts and eleven reference rejections
persisted. These are single trials per order on a shared machine.

Run the 47-model command above with `--column-order reverse`, then with
`--column-order 317601` and `--column-order 317602`. For the small cases
run `mise exec -- cargo test --locked --test misocp`.

## Short general-integer searches

The [generator](../scripts/integer_trials.py) makes 179 minimization problems
with 13 integer quantities, five rows and upper bounds from two to six.
The families cover resource limits, minimum demands, a fixed total,
signed coefficients and exact multiples of 1.25. HiGHS ran to optimality
at zero relative gap to supply references. Another 256 instances have
eight quantities in {0, 1, 2} and signed rows. Their references come from
all 6,561 assignments each. We checked exported points on the original
MPS inputs and rejected bounds on the wrong side of the reference.

The fractional-price bound scales prices by 2²⁰ only if all scaled values
are small exact integers and all variables are integer with at least one
general domain. It rounds the checked lower bound outward before restoring
the objective offset. In a separate experiment, extending the cost cut to
every child on whole-price problems raised work from 132,130 to 132,967
nodes. Removing the short-step safeguard also increased the gap sum on
25 cases from 0.007033 to 0.007444. We kept both previous policies.

At the first node, up to eight fractional quantities give at most 256
adjacent roundings. If no checked point exists, unused trials can move
one other quantity by a unit. The search caps work at 200,000 combined
row, variable and matrix-entry visits as estimated from the model size.
Every point competes using the original objective and constraints.

[Five alternating pairs](results/climb/integer-summary.tsv) compared
`f01493e` with these three changes in isolation. One further replay
through 10,000 nodes with the combined changes through `98c3ea2` matched
all reported counts, bounds, gap sums and node totals on the generated
panels. At a fixed cap each row reports one run's counts. All five
repeats agreed on the deterministic results.

| Node limit | Feasible before / after | Proved before / after | Total nodes before / after |
| ---: | ---: | ---: | ---: |
| 1 | 54 / 178 | 14 / 16 | 179 / 179 |
| 10,000 | 179 / 179 | 153 / 167 | 546,580 / 476,105 |
| 100,000 | 179 / 179 | 179 / 179 | 686,107 / 523,779 |

At 10,000 nodes all incumbent objectives tied. Bounds improved on 17
models and weakened on zero. The 23 quarter-price cases account for
all 14 additional proofs. The sum of relative gaps fell from 0.054295
to 0.028634. Taking each round's median time to first solution across
all 179 models, the median fell from 0.311 ms (0.291–0.357) to 0.129 ms
(0.123–0.152). Fifteen models took more nodes at 10,000 and 16 did at
100,000. First-node gap sums cover different sets of points, so they
cannot establish improvement.

On the enumerated panel the first node found 45/256 points before and
246/256 after. Both matched all 256 optima by 10,000 nodes. The four
binary and four mixed controls matched on both builds. `gen-ip002`
and `gen-ip054` remained node-limited at both 10,000 and 100,000.
Their gap sums stayed at 0.029255 and 0.018126 respectively.

Build release `jkopt` binaries with `--features direct,threads`. Use a new
directory for each output. The CLI has one thread, a 15-second safety
limit and tolerance 1e-8 (0.001 for the two MIPLIB controls).

```sh
mise exec -- uv run --no-project --python 3.14 scripts/integer_trials.py "$before" "$after" out/final
mise exec -- uv run --no-project --python 3.14 scripts/integer_trials.py "$before" "$after" out/finalexact \
  --suites tiny dyadic_audit extra_small --caps 1 10000 --repeats 1
mise exec -- uv run --no-project --python 3.14 scripts/integer_trials.py "$before" "$after" out/finalold --suites old
mise exec -- python3 scripts/integer_summary.py out/final out/finalexact out/finalold
```

## Shortfall portfolio pricing

With only one asset left to choose, each candidate faces the same
fixed assets. We computed their common multiplier interval once, deferred
full pricing until a candidate survived and read prices in place. Reusing
all parent prices unconditionally lost 83 solved cases on generated
problems. Restricting that shortcut to one remaining slot still lost 11.
We dropped both shortcuts.

[Five alternating pairs](results/climb/portfolio-pairs.tsv) cover ten
portfolios in the original order, reverse order and shuffles 317601 and
317602. We compared `385b001` to the same build with only `10c8e73`,
`6f2e30c` and `9beeac4`. Both default-feature builds met the one-second
deadline, closed the gap and passed the reference check in 200/200
solves each. Every paired objective matched. Three more shuffles
(982451653, 961748941 and 15485863) passed 30/30 on the new build.

Median total solve time over the 40 cases fell from 4.526 s (4.465–4.561)
to 3.747 s (3.715–3.775), down 17.2%. Retired instructions per round
fell from 83.30 to 70.64 billion, down 15.2%. Every pair used fewer
instructions and 197/200 took less time. The counter covers the full
process including input and output. Times come from the solve timer.

For `shortfall_100_2`, median time over 20 pairs fell from 429 ms
(380–436) to 310 ms (285–320). Shuffle 317601 visited 45,511 nodes
instead of 51,023. The earlier deadline misses under load did not recur
on either build. Another run under load had overlapping time ranges.

Build the release `misocp` bench on each revision. On macOS, run the
command below once as written and again with each `--column-order`.
Omit `--instructions` on other platforms. For the last three shuffles
use `--solver jkopt --binary "$after" --rounds 1` in place of the pair
and its round count.

```sh
set --
for i in 0 1 2 3 4 5 6 7 8 9
do
  set -- "$@" --case "shortfall_100_$i"
done
mise exec -- uv run --no-project scripts/compare_misocp.py "$@" \
  --jkopt-pair "$before" "$after" --rounds 5 --instructions
```

## Tiered service with outer approximation

The [120 paired solves](results/climb/service-oa.tsv) use one job,
three choices across two sites, two formulations and three column
orders. The node and iteration caps are both 10,000. The feasibility
and gap tolerance stays at 1e-9.

| Cases | Method | Passed before | Passed after |
| --- | --- | ---: | ---: |
| Original | Automatic | 12/12 | 12/12 |
| Original | Outer approximation | 0/12 | 12/12 |
| Scaled cone tail | Automatic | 0/48 | 48/48 |
| Scaled cone tail | Outer approximation | 0/48 | 48/48 |

The failures were numerical errors. A reduced cost of −2.40e-15
selected an infinite endpoint in the master LP. Bounding the variables
on a conservative objective sublevel recovered a lower bound. On six
original examples the objective was still inaccurate. A supporting
cut at one eighth of the requested tolerance and at most one tighter
master solve removed the remaining errors. An interrupted refinement
preserves the earlier incumbent and a compatible bound. On the original
forced cases the worst node count rose from 47 at failure to 210 at
closure.

To check the objective independently, take each possible tier in turn.
For load divided by capacity `u`, cone-tail multiplier `s` and the stored
binary64 coefficient `a = 1/√2`, set `k = 1 − s²/(2a²)`. The least delay
is `2u / (1 − u + √((1 − u)² + 4ku))`. The cost is 100 times this delay
plus the job cost and fee, less the offset of three. Evaluating from the
exact binary64 inputs with 70 decimal digits, every final lower bound
was below the least cost. The worst relative objective error was
4.63e-11. These numerical checks have no formal optimality proof.

Run the two controls in [service.rs](../tests/misocp/service.rs) with
`mise exec -- cargo test --locked --test misocp service` and repeat with
`--features direct,threads` before the filter.

## Sparse cone factorization

[All 41 CBLIB models](results/climb/socp.tsv) ran with CPU f64, one
thread, automatic selection, 1e-6 and 0.5 s. From `1c9a633` to
`1404066`, accepted answers rose from 30 to 31. Every prior success
remained. The prism, the two yield-line models, all five `joint_FC`
cases and both 180 grids still timed out.

On `db-shear-wall` a simplicial LDLᵀ factor has little fill. Its
elimination pattern, permutation and constant entries can survive each
Newton step. Only the diagonal and the cone scaling blocks change.
Scalar nonnegative coordinates can use the slack-to-price ratio
directly. A version with only the cached pattern passed three times in
five trials. With both changes [five alternating pairs](results/climb/socp-cutoffs.tsv)
went from 0/5 to 5/5. Median solve time was 359 ms (357–369). The
largest residual or gap was 8.53e-7. The model has no published
objective in the manifest. This result uses the KKT check.

The same repeat retained 5/5 on `qssp90` with its shorter 0.4 s limit.
Earlier trials while compiling other binaries missed this cutoff on
both builds. The grid-specific change leaves that solve unchanged.

### Eliminating linked grid variables

On [five NQL180 pairs](results/climb/nql180.tsv) we gave each solver
12 seconds for diagnosis. Eliminating two groups of independent
variables without new fill reduced the factor from 7,477,138 values
in 162,480 rows to 6,160,508 values in 65,280 rows. We reused the
elimination plan and substituted back into the original problem.

Both versions took 65 steps and all ten results passed. Median time
fell from 4.095 s (3.608–4.238) to 2.664 s (2.526–3.146), down 34.9%.
The median of the five individual percentage reductions was 26.9%.
Median retired instructions fell from 71.61 to 50.41 billion. Maximum
resident memory fell from 230.87 to 212.52 MB. The independent
relative gap stayed at 7.26e-7. These timings isolate `da43d11` on
the starting revision. They include initialization and solve time,
excluding parsing and process startup.

All eight [grids](results/climb/grid-tight.tsv) passed on both builds
at 1e-8 with 35 seconds each. At this tolerance the NQL180 interval
error was 2.39e-10. The [17 controls](results/climb/plate-controls.tsv)
include rounded coefficients and fixed radii. All passed after the
change. The baseline timed out on the rounded NQL90 case.

### New assignments and exact schedule intervals

Seed 2631047 produced 1,000 crossing assignments and 20 ties. At
1e-8 and 0.1 s both builds verified 1,020/1,020. The largest relative
objective error was 9.67e-9. We also [replayed eight schedules in
both orders](results/climb/schedule-intervals.jsonl) at 1e-11. The
16 exact intervals had relative widths at most 4.85e-12. Only two
intervals contain the reference decimals. The interval calculation
uses the stored coefficients independently of the catalog values.

Build release `cblib` harnesses with `--features direct,threads`. Repeat
the first command with `--only db-shear-wall --rounds 5`, then with
`--only qssp90 --rounds 5` and 0.4 s. For the grid comparison use
`--only nql180 --rounds 5` and 12 s. Repeat the last two commands
with the baseline binary as well.

```sh
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --jkopt-pair "$before" "$after" --method auto --tolerance 1e-6 --time-limit .5
mise exec -- uv run --no-project scripts/audit_plate_bounds.py "$after" --controls "$before"
mise exec -- uv run --no-project scripts/replay_socp.py --binary "$after" --both-orders --exact
mise exec -- uv run --no-project scripts/check_socp_crossings.py --binary "$after" --seed 2631047 --count 1000
mise exec -- uv run --no-project scripts/check_socp_crossings.py --binary "$after" --seed 2631047 --ties
```

## Joint capacity bounds for unit commitment

At a one-second limit all ten models still timed out. [Five alternating
pairs](results/climb/peak-cover.tsv) improved all 50 lower bounds. The
median gap fell from 0.043006% to 0.037498%, down 12.8%. Each of the
five rounds had those same medians and the same ten incumbent costs.
The sum of per-model median bounds increased by 11,577.00. The sum of
median node counts rose from 8,967 to 9,347. The widest gap moved from
`50_0_1_w` at 0.0935% to `50_0_4_w` at 0.0585%.

The [individual trials](results/climb/peak-steps.tsv) isolate each change.
Tracking the first-period choices while repricing reduced the median
gap to 0.041219%. Requiring enough capacity at the first period and
one later peak reduced it to 0.037498%. The search keeps cheaper
schedules with at least as much capacity at both times. It drops a
partial calculation when the state limit or deadline intervenes.

On short calls the extra work initially cost all nine available
bounds in 50 trials. We reused interval costs, skipped a ramp
calculation when the existing tangent sufficed and saved a complete
bound halfway through pricing. In the last comparison alone, six
additional calls returned a bound. Of the 44 common bounds, four
improved and one weakened by 130.31. Comparing the five changes
together, bound availability rose from 2/50 to 50/50 within 50 ms.
All 25 smaller schedules cost less and the larger costs tied.
The median reference error fell from 7.728% to 3.374%. Two-node
answers matched. All 300 calls across the three budgets returned
feasible schedules on time. No gap closed.

### What remains after fixing the switches

In the [per-model comparison](results/climb/peak-gaps.tsv), the ten
median incumbent costs exceeded the published objectives by a net
12,150.60. The lower bounds fell short by 32,486.07. Their sum,
44,636.67, is the open cost across the ten models. These differences
are signed. The incumbent on `50_0_4_w` cost 38.83 less than the
published value. The reference values may be approximate.

We [fixed every binary](../scripts/check_commitment.py) to the checked
one-second schedule and independently minimized continuous production
costs with Clarabel 0.11.1 on one thread. All ten starting objectives
matched the paired medians. All ten [fixed solves](results/climb/commitment-fixed.tsv)
passed at 1e-9, with maximum residual, gap or switch error 2.11e-10.
The total objective reduction of 185.76 accounts for 0.42% of the open
cost. The next experiments should change the startup schedules and
strengthen their lower bounds. These numerical bounds have no Lean
optimality proof.

The [combined 47-case replay](results/climb/conic-orders.tsv) at
`a4a21f2` returned 47 feasible points on time, 37 numerical closures
and 26 strict reference matches in **each** of the original, reverse,
317601 and 317602 column orders. The four service and seven shipping
rejections remain. The largest commitment gap over all four orders was
0.0711%. The earlier portfolio timeout did not recur.

The isolated comparison used the default-feature release `misocp`
harness at `422026f` and that source with `57ccac1`, `2f00cbc`,
`4ec2c78`, `f277f13` and `bd43ee2` applied in order. Alternate the
build order across five rounds. In each round run the ten cases
first with `--node-limit 2`, then with `--time-limit 0.05`, then with
the one-second default. Run the independent check on the combined build.

```sh
set --
for n in 50 100
do
  for i in 1 2 3 4 5
  do
    set -- "$@" --case "${n}_0_${i}_w"
  done
done
mise exec -- uv run --no-project scripts/compare_misocp.py --solver jkopt --binary "$build" "$@"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  mise exec -- uv run --no-project scripts/check_commitment.py "$combined"
```

## HSD allocation and accuracy on LPs

The homogeneous self-dual solver now recovers rays in place, shares
matrix products between checks, computes the restart error without a
temporary difference vector and reuses the anchor and rounding buffers.
The changes span `8dfd0f4` through `385b001`.

[Five alternating pairs](results/climb/hsd-heap.tsv) on the CPU compared
`8f13dbf` with `385b001`. We applied the Netlib method option from
`52161e1` to both workers and used default features. Each process solved
one of `afiro`, `kb2`, `adlittle`, `share2b` and `stocfor1`. The table
gives medians of the sums across those five solves. All 100 solves
returned optimal status and repeated the same iteration counts.

| Tolerance | Steps | Allocations before | After | Cumulative bytes before | After |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1e-4 | 45,097 | 6,634 | 3,514 | 4,238,473 | 2,125,113 |
| 1e-8 | 45,697 | 6,711 | 3,539 | 4,255,393 | 2,130,785 |

Across both targets cumulative allocation fell 49.9%, from 8,493,866
bytes (8,492,978–8,495,026) to 4,255,898 (4,255,770–4,256,530).
Maximum live storage within a solve fell only 1.2%, from 165,443 to
163,531 bytes. These are allocations below `Solver::solve` recorded
by macOS stack logging. They exclude parsing and session construction.

### Fresh LP networks

[The flow generator](../scripts/check_network_optima.py) with zero
Hessian produced 24 additional LPs at 32, 128 and 512 nodes. Each size
used four seeds, both with and without row scaling. The [full
replay](results/climb/network-lp.tsv) used the same exported-point
checks and one-second timer as the QP networks above. Build 0 is
`1c9a633` and build 1 is `385b001`, both with `direct,threads`.
Both automatic and explicit HSD passed all 960 checks together.
Every pair used the same number of iterations.

| Target | HSD time before, ms | HSD time after, ms | Worst HSD gap | Worst relative cost error |
| --- | ---: | ---: | ---: | ---: |
| 1e-4 | 396 (331–406) | 386 (319–427) | 3.42e-6 | 1.03e-6 |
| 1e-6 | 492 (397–518) | 464 (438–514) | 1.98e-7 | 1.83e-8 |

Times are median totals and ranges across five rounds. The ranges
overlap. Automatic won every per-model median on either build at both
targets. This shared machine cannot establish that the earlier loose
Netlib regression is gone. HSD stays opt-in.

```sh
# Save each revision's release workers separately. Reverse their order
# on the second and fourth of five heap runs.
mise exec -- cargo build --locked --release --bench netlib
mise exec -- cargo build --locked --release --features direct,threads --bench trace
for tol in 1e-4 1e-8; do
  mise exec -- python3 scripts/netlib_heap.py "$before/netlib" "$after/netlib" \
    --method hsd --tolerance "$tol" --only afiro kb2 adlittle share2b stocfor1
done
mise exec -- uv run --no-project scripts/check_network_optima.py \
  --kind lp --seed 318301 --rounds 5 "$start/trace" "$after/trace"
```

## Repairing shared fleet schedules

The remaining nine-vehicle losses in the [larger replay](#larger-fleet-replay)
came from packing jobs into a fixed set of slots. Two vehicles share
a resource. Jobs that fit their own machines can still collide.
We first try reassigning jobs, then use prices from unsuccessful
placement searches to reject impossible combinations. A price vector
only cuts a combination after a fresh integer inequality proves it
cannot fit. The repair spends part of the existing visit allowance.

[Individual comparisons](results/climb/fleet-slots.tsv) use release
`direct,threads` workers based on `98c3ea2`. Apply the corresponding
changes in order to reproduce each build. Labels A and B in the files
denote the earlier and later worker in each comparison. Timeouts count
against the proof rate. Each worker had 250 ms, a million nodes and
a tolerance of 1e-6. We checked every returned schedule in original
coordinates and compared costs and bounds with HiGHS optima.

| Build | Change | On-time optima on 42 difficult orders × 5 |
| --- | --- | ---: |
| rebalance | `d463910` moves conflicting jobs | 80 → 135 |
| prices | `a40c80b` checks price inequalities | 140 → 150 |
| groups | `a4a21f2` filters one or two groups at a time | 150 → 170 |
| early | `67dea85` tries reassignment before cover search | 170 → 180 |
| defer | `763210a` defers reassignment on independent slots | 180 → 180 |

The starting counts move between pairs because the cutoff is timed.
On a [direct comparison](results/climb/fleet-paired.tsv) of base and
early, proofs rose from 84 to 180 out of 210. Timeouts fell from 126
to 30. Eighteen median costs and four median bounds improved. None
worsened. The nine-vehicle subset went from 5/70 to 70/70, with zero
cost excess and zero bound shortfall. In the table, times are medians
of the five early solves in each order. All 30 earlier calls timed out.

| Nine-vehicle seed | Checked optimum | Forward, ms | Reversed, ms |
| --- | ---: | ---: | ---: |
| 10554 | 683 | 32.219 | 4.084 |
| 10559 | 654 | 5.282 | 38.642 |
| 10631 | 648 | 30.753 | 29.487 |

### Replaying both orders on fresh schedules

Each comparison below used one pass with both orders of each seed.
Cost excess is the sum of the returned costs less the reference.
Bound shortfall sums reference less lower bound. No late proofs or
invalid points occurred. The six remaining development timeouts were
on the smaller fleets.

| Cases | Proofs, base → early | Cost excess | Bound shortfall |
| --- | ---: | ---: | ---: |
| 7–9 vehicles, seeds 10551–10650 | 575 → 594 of 600 | 226 → 49 | 16 → 6 |
| 9 vehicles only, same seeds | 187 → 200 of 200 | 127 → 0 | 2 → 0 |
| 9 vehicles, new seeds 10651–10950 | 571 → 583 of 600 | 359 → 240 | 0 → 0 |

On the [16 slow new seeds](results/climb/fleet-slow-nine.tsv) five
alternating pairs raised the count from 15/160 to 75/160. Twelve
orders improved in median cost and two worsened. Reversed 10727 went
from 640 to 642 and forward 10942 from 643 to 646. Across 15 further
pairs the medians tied at 644 and 646. All 120 calls in the latter
check timed out. The two reference values are 633 and 641.

The [sensitivity rows](results/climb/fleet-paired.tsv) also cover
the opposite order for each seed. Each cell below is the median
of 15 calls. The reference gives the optimum in either order.

| Seed | Order | Before | After | Reference |
| --- | --- | ---: | ---: | ---: |
| 10727 | Forward | 641 | 641 | 633 |
| 10727 | Reverse | 644 | 644 | 633 |
| 10942 | Forward | 646 | 646 | 641 |
| 10942 | Reverse | 651 | 651 | 641 |

### Independent slots

The early search slowed down the [456 independent
orders](results/climb/fleet-independent-panel.tsv). We moved
the placement buffers out of the recursive search and deferred
reassignment when no two machines can claim the same slot. In five
pairs the median time per 456 orders fell from 126.67 ms
(126.00–128.24) to 92.35 ms (92.11–92.60). The original build
and the deferred version took 92.60 and 90.65 ms in a separate
comparison. Both solved 2,280/2,280. On [another 200
orders](results/climb/fleet-unseen-independent.tsv) they took
30.89 and 30.93 ms with overlapping ranges and 1,000/1,000 each.

Retesting early against defer kept 594/600 and 583/600 on the two
shared panels. All costs and bounds matched within each pair. The
first panel had total excess 52 in that replay, up from 49 in the
previous comparison. The older eight schedules retained 80/80.

```sh
mise exec -- cargo build --locked --release --features direct,threads --bin jkopt
# Save each revision's executable before moving to the next revision.
mise exec -- uv run --no-project scripts/replay_fleet_panel.py "$base" "$early" \
  --panel benchmarks/results/climb/fleet-panel.tsv
mise exec -- uv run --no-project scripts/replay_fleet.py "$base" "$early" \
  --no-reference-presolve --share-first-pair --shape 9 45 12 \
  --fresh-only --fresh 10651 --count 300
mise exec -- uv run --no-project scripts/replay_fleet_panel.py "$base" "$early" \
  --panel benchmarks/results/climb/fleet-slow-nine.tsv
mise exec -- uv run --no-project scripts/replay_fleet_panel.py "$early" "$defer" \
  --independent-jobs 24 --panel benchmarks/results/climb/fleet-independent-panel.tsv
```

## Dense LP block updates

On `dfl001`, [five paired heap traces](results/climb/block-heap.tsv)
showed 89,137 allocations per numerical refactorization sequence
before the change and zero after. The [packed update](../src/pdlp/direct/interior/schur/blocks.rs)
stores the destination indices and both work buffers with the sparse
factor. It reuses 16-column panels and accumulates 8 × 4 tiles directly
into the lower triangle. The buffer setup still counts in the total
solver heap.

| Median over five solves | Before | Packed |
| --- | ---: | ---: |
| Numerical refactorization, bytes allocated | 2,685,182,655 | 0 |
| Numerical refactorization, peak live bytes | 4,845,939 | 0 |
| Entire solve, bytes allocated | 2,724,418,617 | 37,167,330 |
| Entire solve, peak live bytes | 31,025,327 | 23,918,660 |
| Newton steps | 35 | 38 |

These counts cover one CPU thread in the release build with `direct`.
The [profiler](../scripts/netlib_heap.py) requires a complete allocation
trace in the surrounding solve. For an empty refactorization trace it
also requires a separate sampled run with the same iteration count and
the `Blocks::refactor` frame on a sampled stack. This check distinguishes
a zero count from a missing trace.

Cumulative allocation fell 98.64% across the solve. Peak live storage
fell 22.91%. The [uninstrumented runs](results/climb/block-time.tsv)
all passed the independent objective and KKT checks at 1e-8 within
five seconds. Median time moved from 1.091 s [1.017, 1.159] to
1.095 s [0.996, 1.150]. The ranges overlap.

### Price corrections on reordered LPs

Earlier checks on five permutations of `dfl001` verified three baseline
solves and four packed solves. On seed 401 a nonzero price adjustment
was too small to change the stored value. The [price correction](../src/pdlp/boost.rs)
now reflects a one-sided constraint across its boundary after losing
part of a correction outside tolerance. It returns to ordinary projection
when the dual residual stops improving. Equality constraints keep their
original projection rule.

The [paired replay](results/climb/block-orders.tsv) at 1e-8 and five
seconds verified 42/55 permutations with the packed factor alone
and 55/55 with the price changes. All 13 misses were timeouts.
The largest relative objective error in the final 55 was 1.66e-9
and the largest KKT component was 2.20e-9. A separate three-second
trace under high system load verified 42 of 54 attempts. Twelve
timed out and the interrupted run omitted seed 444.

Both the initial and integrated builds verified
[91/91 unpermuted LPs](results/climb/block-netlib.tsv). On the
integrated build, `dfl001` took 34 steps. The new
[refactorization sample](results/climb/block-refactor.tsv)
still showed zero allocation events. The [full solve](results/climb/block-solve.tsv)
allocated 37,167,330 bytes and peaked at 23,918,660.

### Repeating the block measurements

The first five pairs used `1c9a633` and that source with the block
changes in `3267239`, built with `--features direct`. Alternate the
order for the five heap runs. The combined checks use `direct,threads`
with `before` at `1c9a633`, `packed` at `3267239` and `after` at
`bb864ad`. Each variable names a saved release `netlib` executable.
The macOS heap checks use `malloc_history` and `sample`. The timer
runs separately with tracing disabled.

```sh
mise exec -- python3 scripts/netlib_heap.py "$before" "$after" \
  --only dfl001 --scope refactor --sample-refactor
mise exec -- python3 scripts/netlib_heap.py "$before" "$after" \
  --only dfl001 --scope solve
mise exec -- uv run --no-project scripts/compare_netlib.py \
  --tier 2 --solvers before auto --before-binary "$before" --auto-binary "$after" \
  --time-limit 5 --tolerance 1e-8
for batch in 400-5 405-20 425-10 435-10 445-10
do
  mise exec -- uv run --no-project scripts/compare_netlib.py \
    --tier 2 --solvers before auto --before-binary "$packed" --auto-binary "$after" \
    --time-limit 5 --tolerance 1e-8 --only dfl001 \
    --generated-seed "${batch%-*}" --permutations "${batch#*-}"
done
```

Each batch starts at the archive order. Successive seeds shuffle
the preceding row and column order, leaving the objective row in place.

## Repeating the loose HSD refinement comparison

The [earlier measurements](solver-follow-up.md#hsd-proof-recovery-and-refinement) compared
separate runs at 1e-4. The sum rose from 28.2 to 28.9 seconds. We rebuilt
the two historical revisions and [alternated them](results/climb/hsd-loose.tsv)
across five rounds on the same 77 feasible LPs. Build 0 is `ba1acb9`
and build 1 is `401a324`. Both use the `direct` feature, f64 and a
60-second limit per solve.

| Sum over 77 LPs | Before | After |
| --- | ---: | ---: |
| On-time, independently verified points over five rounds | 385/385 | 385/385 |
| Iterations in each round | 1,740,563 | 1,211,862 |
| Process instructions, median | 679.69 billion | 573.22 billion |
| Solver seconds, median and range | 30.32 (28.96–31.16) | 26.17 (25.06–27.88) |

The later worker used fewer iterations on 17 cases, more on seven and
the same number on 53. Its full-process instruction count fell 15.7%.
Each round finished sooner, with a median paired time reduction of 14.2%.
The largest earlier losses were `fit2d`, `woodw` and `sierra`.
All three kept their iteration counts and showed overlapping time and
instruction ranges. Across the 77 cases, 29 individual time medians
rose, all with overlapping ranges. Both workers had a worst primal
residual of 9.60e-5 or less and relative objective error below 2.34e-5.

The timer covers construction and solve. macOS `time -l` also counts
parsing and export. The checker rereads each point and the original
model after the worker exits. The workers ran one at a time. Other jobs
shared this host, so the isolated-machine repeat remains open.

```sh
# Save the trace binary from each revision separately.
mise exec -- cargo build --locked --release --features direct --bench trace --message-format=json
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before/trace" "$after/trace" --tolerance 1e-4 --rounds 5 --instructions
```

## Periodic timetables

Some MILPs link event times through equalities of the form
`departure − arrival + wait − period × count = offset`. We tested
three changes separately and then compared `1c9a633` with `8f0e785`
on the same inputs.

1. `428ecb1` uses the equalities to propose a timetable. It scales
   prices for the search, then checks the unrounded model, including
   every side constraint, before accepting an incumbent.
2. `4298d5f` adds cuts on the continuous times. Eliminating a shared
   event from two equations preserves a congruence modulo the common
   divisor of the integer coefficients. Let the nonnegative distances
   from the chosen endpoints contribute P − N, with remainder r modulo
   d. Either P ≥ r or N ≥ d − r. This gives
   (d − r)P + rN ≥ r(d − r). The cut needs exact small integer input.
   The grid heuristic can run without this assumption.
3. `07a53bc` moves linked events together. It ranks moves by feasibility
   first, then price. A seed that passed the full model stays available
   if a joint move violates a side row or reaches the deadline.

The cuts alone raised one median cost on `timtab1` from 958,965 to
970,920 while improving its bound. The group move recovered that loss.
On [96 small cases](results/climb/timetable-tiny.tsv), both builds
reached all enumerated optima. Median nodes fell from 45 to 5.
For a fixed vector of period counts the remaining incidence matrix
with slack columns has integral vertices. This permits enumerating
integer phases even though the exported variables are continuous.
The panel includes shifted, reflected and reordered inputs.

### Public schedules and transfer

[Public results](results/climb/timetable-public.tsv) below are medians
of five alternating pairs with one second per solve at 1e-8. Both
builds used CPU f64 with `direct,threads` and one solver thread.
The initial LP bounds matched. For example, on `timtab1` both started
at 28,694. Cuts raised that bound to 459,365 before and 659,762 after.
The table reports the bound at interruption. Each column has its own
median. A missing incumbent has no gap.

| Input | First point before / after, ms | Cost before / after | Bound before / after | Gap before / after |
| --- | ---: | ---: | ---: | ---: |
| timtab1 | 262.1 / 8.7 | 1,223,909 / 859,557 | 482,839 / 678,693 | 60.93% / 21.04% |
| timtab1CUTS | 198.4 / 9.1 | 1,134,312 / 859,557 | 652,144 / 687,047 | 42.51% / 20.07% |
| timtab1 reordered | 253.5 / 9.1 | 1,289,054 / 798,251 | 483,041 / 670,295 | 62.53% / 16.03% |
| timtab1CUTS reordered | 262.5 / 25.6 | 1,190,565 / 894,964 | 649,529 / 670,661 | 45.55% / 25.06% |
| timtab2 | missing / 28.0 | missing / 1,318,043 | 435,884 / 848,262 | missing / 35.64% |
| ic97_potential | 1.51 / 1.58 | 4,064 / 4,064 | 3,868 / 3,868 | 4.82% / 4.82% |

All 60 public calls timed out. The starting worker returned 25 points,
missing `timtab2` in all five pairs. The new one returned 30.
The independent checker read every exported point in the original
model and measured at most 2.63e-13 violation on the new build.
The [MIPLIB 2003 table](https://miplib2010.zib.de/miplib2003/miplib2003.php)
lists 1,096,560 for `timtab2`. We first opened it after freezing the
initial repair, before the final two changes.

We reserved [six generated schedules](results/climb/timetable-transfer.tsv)
until all three changes were frozen. Each has 22–57 events and 64–171
links. Their planted costs are feasible upper bounds. Their optima are
unknown. Both builds returned checked points on all 30 calls. All 30
pairs improved the bound and gap, 25 improved cost and five tied.
The mean of six median gaps fell from 54.69% to 18.25%. All calls
timed out. Median time to the first point across the 30 calls fell
from 37.50 to 6.42 ms. The [development cases](results/climb/timetable-development.tsv)
retained five proofs and 25 timeouts per build. On seed 829 the median
first point took longer, 42.9 to 72.4 ms, despite a smaller final gap.
On the small cases 13 of 96 first points also took longer.

The [runner](../scripts/check_timetables.py) checks cached public
models by digest. Extract `timtab2.mps.gz` from the
[2003 archive](https://miplib2010.zib.de/miplib2003/download/miplib2003.tar)
without recompressing it. Use the same binary pair for each suite.

```sh
mise exec -- cargo build --locked --release --features direct,threads --bin jkopt
mise exec -- uv run --no-project scripts/test_check_timetables.py
for suite in tiny development transfer; do
  mise exec -- uv run --no-project scripts/check_timetables.py \
    --baseline "$before" --binary "$after" --suite "$suite"
done
mise exec -- uv run --no-project scripts/check_timetables.py \
  --baseline "$before" --binary "$after" --suite public --timtab2 timtab2.mps.gz
```

## Seven peak hours in unit commitment

At a one-second limit, [joint pricing](results/climb/commitment-seven.tsv)
reduced the median gap from 0.037498% to 0.020875% and the widest gap
from 0.05850% to 0.04286%. The ten schedules kept their costs. In every
round the sum of open costs fell from 44,636.67 to 28,365.85. All 50
paired lower bounds improved. The sum of node counts per round rose
from 9,347 to 111,266. The search now counts many partial combinations
of offers. Every solve stayed within its own 100,000-node budget.
All ten models still timed out.

The [capacity calculation](../src/pdlp/misocp/dispatch/prices/capacity.rs)
checks the seven periods with the largest positive premiums. Each
generator offers a set of feasible run patterns, each carrying an upper
bound on its output in those periods. Subtracting the premiums times
the capacities gives a discounted cost. Restoring the premiums times
demand gives a lower bound because a feasible schedule covers every
load. Charging for excess capacity can strengthen that bound.

The search tests a target halfway through the remaining gap. At each
partial choice, it distributes the remaining generators' extra costs
among the affected hours. It can then cover the hours independently
for a lower bound. It visits the cheapest lower bound first and keeps
a bound for all open choices if the search is interrupted. The separate
one-hour estimates and the original feasible schedule remain available.
This is a numerical calculation with directed rounding. There is no
Lean optimality proof for mixed-integer cone models.

Two other changes reduce the cost of searching for a feasible schedule.
At a fixed 480 nodes with a five-second ceiling, both retained every
objective, bound and status over five alternating pairs on ten models.
Times and instruction counts below are medians of ten-model sums.

| Change | Before, seconds | After, seconds | Process instructions, billions |
| --- | ---: | ---: | ---: |
| [Reuse the aggregate supply curve](results/climb/commitment-market.tsv) | 1.713 (1.707–1.722) | 1.538 (1.535–1.539) | 45.162 → 39.814 |
| [Reuse startup costs until shutdown limits output](results/climb/commitment-ramp.tsv) | 1.721 (1.676–1.790) | 1.599 (1.542–1.665) | 39.809 → 36.999 |

The first change invalidates only hours whose available production
changed. The second keeps the summation order through the startup
and shutdown ramps. An initial version disagreed by one floating-point
step at a crossing. Including the last rounded startup distance restored
bitwise agreement on 1,590,976 generated run costs.

Across all three comparisons, 1,280/1,280 calls returned feasible
schedules within their time budgets. The node limit stopped 500 and
the time limit stopped 780. The two-node answers matched. At 50 ms
all objectives matched. One supply-curve bound rose 505.75 and one
fell 57.94. One seven-hour bound fell 130.31. On three column
permutations, the seven-hour change improved 22 of 30 bounds with
eight ties. The other changes had two gains and 58 ties combined.

Each pair isolates one change on a branch starting at `4eca0c7`.
Apply the dispatch changes from `e37dcb6`, `49e17e7` and `8f0e785`
in that order. Save the default-feature release `misocp` benchmark
before and after each step. Use one solver thread and the ten `--case`
arguments from the [two-hour comparison](#what-remains-after-fixing-the-switches).

```sh
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project scripts/compare_misocp.py \
  --jkopt-pair "$before" "$after" --rounds 5 "$@"
```

For the short controls append `--time-limit 0.05` or `--node-limit 2`.
For fixed work append `--node-limit 480 --time-limit 5 --instructions`
on macOS. For permutations use one round each with `--column-order`
set to `reverse`, `317601` and `317602`.

## Large sparse cone systems

The 0.5 s cutoff still defeats the prism and both yield-line models.
A 12 s diagnostic distinguishes a slow factorization from a model
that never reaches the sparse solve. These [paired trials](results/climb/cone-projection.tsv)
include setup, solve and the original CBLIB point check. The time
limit applies to setup and solve. All runs used automatic selection
on one CPU thread in f64 at 1e-6.

| Change and model | Before | After | Worst checked error after |
| --- | ---: | ---: | ---: |
| Compact factor indices, prism | 5/5, 2.799 s (2.773–2.974) | 5/5, 2.380 s (2.255–2.462) | 8.42e-7 |
| Eliminate affine copies, yield-line | 0/5, all timed out | 5/5, 3.798 s (3.644–4.148) | 9.25e-7 |
| Update contiguous factor rows, prism | 5/5, 2.172 s (2.068–2.198) | 5/5, 1.909 s (1.826–2.048) | 8.42e-7 |

The table shows medians and ranges. Each comparison was run separately.
For the 3,545,868-entry prism factor, storing just the three indices
per off-diagonal entry put the pattern within the reuse budget.
Newton steps fell from 36 to 35. The maximum error rose from 5.34e-7
but stayed below tolerance. Processing consecutive groups of eight
cut [median instructions](results/climb/cone-factor-work.tsv) from
50.134 to 37.963 billion at the same 35 steps. Cycles fell 9.4%.
Process peak memory was 260.2 and 260.3 MB. Caching reciprocal pivots
as well took 2.013 s, so that variant was dropped.

On yield-line the unreduced equations exceed the dimension limit.
Eliminating 220,338 zero-cost copies made the direct solve possible.
The first trial divided by small coefficients and produced terms as
large as 9.93e12. It failed the original check. Pivoting on a larger
coefficient limits each substitution slope to magnitude one. Prices
return through the eliminated equations in reverse order. A separate
replay after adding cancellation checks went from a timeout to 3.549 s.
[Four generated models](results/climb/cone-copies.tsv) kept their
known optima and dual prices across more than 300,000 links in each
of two row orders. Coverage at 1e-8 and two seconds rose from 0/4 to
4/4. The largest residual was 4.72e-9 or less.

The controls include a slow interval when both builds missed all five
shear-wall deadlines at 0.5 s. Both passed 5/5 in the first and last
comparisons. At 0.4 s both passed 4/5 on qssp90. At 0.5 s both
passed 5/5. There was no new short-limit success in these trials.

Save the release `cblib` harness with `--features direct,threads`
at `bb864ad`, then with the cone and sparse factor changes from
`5bea844`, `9c4bca1` and `62582fb` in order. The table labels the four
versions `base`, `compact`, `projected` and `blocks8`. The cancellation
checks were added during review. The rows labeled `copied` and the
generated cases compare the integrated versions at `8f0e785` and
`9c4bca1`. The independent checks evaluate primal, cone, dual and
gap errors after recovery. Neither structural mechanics model in
the table has a reference objective in the manifest.

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --jkopt-pair "$before" "$after" --method auto --rounds 5 \
  --only db-plane-strain-prism db-shear-wall --time-limit 12
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --jkopt-pair "$compact" "$projected" --method auto --rounds 5 \
  --only db-plate-yield-line --time-limit 12
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$compact" "$projected" --copies --rounds 1 --time-limit 2
```

## First checked unit-commitment closure

`50_0_3_w` passed the unchanged 1e-6 check in five alternating
one-second trials and three column permutations. The five original
solves took a median 234 ms (232–263 ms) and 2,240 charged nodes each.
The objective was 9,061,792.892066, the lower bound 9,061,792.884447
and the relative gap 8.41e-10. The reference error was 4.59e-9 or
less. Nine other models still timed out.

[Repricing the incumbent](results/climb/commitment-polish.tsv) fixes
the switches, then projects each generator's output onto its ramp
limits. The repaired point goes through the original model check.
Over five pairs on ten models it lowered 45 costs with five ties.
Each round saved 166.02 cost units. All bounds held. The median of
the ten per-model median gaps fell from 0.020875% to 0.020715%.
With reordered columns 26 costs fell and four held.

[Searching the remaining schedules](results/climb/commitment-complete.tsv)
keeps distinct choices even when they offer equal capacity at peak
hours. The bound from clearing a single schedule applies only to
those switches. The global search takes the minimum over completed
schedules and the cheapest unexplored branch. At one second 20 of
50 bounds strengthened and 10 costs fell. None worsened. The sum of
open costs across ten cases fell from 28,199.84 to a median 25,104.60
(25,071.03–25,117.16). The median relative gap held at 0.020715%.
Three column permutations yielded 11 stronger bounds and six cheaper
schedules with no losses.

All 820 calls in both studies returned feasible points within budget.
Eight passed the strict check, 200 stopped at the node limit and
612 at the time limit. Two-node answers matched. At 50 ms the first
change weakened the median bound on `100_0_1_w` by 505.75. In five
further pairs that loss disappeared, the median bound on `100_0_5_w`
rose by 130.31 and one individual incumbent cost rose. The second
change kept all 50 short bounds and lowered one cost.

Use the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
with the dispatch changes from `a266d22` and `eb2e43b` in sequence.
For a separate [audit of the price bounds](results/climb/commitment-prices.tsv)
use the code at `142502d` in a clean checkout. Apply the diagnostic
patch there and save the resulting benchmark executable as `$instrumented`.

```sh
git apply benchmarks/results/climb/trace-dispatch.patch
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project scripts/check_dispatch_prices.py "$instrumented" \
  --case 50_0_3_w --trace prices.log
git apply -R benchmarks/results/climb/trace-dispatch.patch
```

The diagnostic has ten seconds to allow for logging. It must still
pass the original point and reference checks. The audit evaluates
the exact minimum of each quadratic over its printed output interval
at the reported prices, using fractions of binary64 values. It includes
startup fees, load prices and the penalties for ramp multipliers.
All 714 run bounds held over 12,866 hours. The smallest margin
between the recomputed and reported schedule bounds was 1.13575e-7
across 14 evaluations. This checks the arithmetic given the emitted
intervals. The separate search tests cover branch enumeration and
interruption. A formal optimality proof remains open.

## Reducing fill on the Fox plate

`db-plate-yield-line-fox` reached the sparse solve after affine
substitution. The default supernode merges still required 9,337,882
factor entries. Restricting merges to small blocks with fewer zeros
brought that count to 7,377,776, below the existing cap of 8,388,608.
The retry runs only when a reduced model fails symbolic analysis and
still has time. Trying the smaller merges first added 5.5% instructions
on the other yield-line model.

[Five alternating pairs](results/climb/cone-fox.tsv) went from five
timeouts to five verified answers in 62 iterations each at 12 s.
Median time was 4.239 s (4.051–4.661 s), with worst error 4.01e-7
or less. The manifest supplies no reference objective for this case.
At 0.5 s all ten Fox calls still missed. Both builds also missed all
five shear-wall deadlines in this busy interval. Shear-wall has no
affine projection and does not take this retry.

Repeat the [large cone comparison](#large-sparse-cone-systems) at
`62582fb` and with the `5421bfc` change to `cone.rs`. Use
`--only db-plate-yield-line-fox` at 12 seconds and add
`db-shear-wall` for the half-second control.

## Scaling cones with fixed variables

For each copy of the cone `(r, 3 + a z, 4)`, fixing `z` to zero makes
the minimum radius five for any finite `a`. A coefficient of 1e60
previously set the scale of the entire cone and hid both the radius
and the variable fixed to three. Ignoring just the zero term in cone
normalization and assembly keeps the original equality and the index
of every variable. Recovery sets the fixed value to exactly zero
before the original residual check.

[Five alternating trials](results/climb/cone-zero-scale.tsv) with 112
and 256 cones and six coefficients from 1 to 1e60 went from 35/60
to 60/60 at 0.1 s and 1e-8. All 25 misses were timeouts. The largest
new residual or objective error was below 1.26e-9. A [second panel](results/climb/cone-zero-links.tsv)
used banded cones, additional variables fixed to zero, and scaled
equalities in both orders. It went from 35/36 to 36/36 at 0.4 s.
The generators check an explicit primal and dual pair for each case.

An earlier attempt to eliminate whole variables changed the
shear-wall solve and was dropped. In this [paired control](results/climb/cone-zero-shear.tsv)
the half-second passes went from 1/5 to 2/5 under load, then held at
5/5 on both builds with less contention. Both passed 5/5 at two seconds.
Each accepted solve used 57 steps. Timing is inconclusive.

Build the `cblib` harness with `direct,threads` just before and after
`b706446`. The control labels `smaller3` and `terms` identify the two
versions in that order. Use the same one-thread environment as in
the [large sparse tests](#large-sparse-cone-systems).

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$before" "$after" --fixed-terms scale --time-limit .1 --rounds 5
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$before" "$after" --fixed-terms links --time-limit .4 --rounds 1
```

## Second checked unit-commitment closure

A schedule that can cover the seven peaks may fail an intermediate
load. [Checking every hour](results/climb/commitment-screened.tsv)
against the summed outward-rounded production intervals let the
search finish `50_0_2_w` at 74,956 nodes. All five one-second trials
passed, with a median 506 ms (487–517 ms), objective 8,615,999.959210
and lower bound 8,615,999.958105. The relative gap was 1.29e-10
or less. Both this model and `50_0_3_w` passed three column
permutations too. Eight cases still timed out.

The screen reached the 65,536-state queue limit earlier on
`50_0_5_w`. Its median bound lost 26.30 and two reordered bounds
also worsened. [Retaining the cheapest half](results/climb/commitment-trimmed.tsv)
of a full queue recovered all five original losses. The minimum
bound of the discarded subtrees still caps the reported global
bound. Median relative gap across ten cases fell from 0.020715%
to 0.014934%. All five sums of open costs fell, by a median
3,681.30 (807.33–4,028.41). Of 50 original pairs, ten improved costs,
22 strengthened bounds and one weakened the `100_0_2_w` bound by
68.69. On the permutations 19 bounds rose with no losses.

Rechecking the two sensitive models together from `eb2e43b` through
both changes gave eight stronger bounds and two ties in ten pairs.
All five costs fell on `50_0_5_w`. All 20 calls timed out with
feasible points. The combined improvement in open cost was 467.78
(435.19–492.67). At 100,000 nodes with five seconds allowed, both
bounds improved and costs held. The original 50 ms trials include
one weaker incumbent and three weaker bounds for the screen. Under
load, only 34/50 calls per build returned bounds in the queue
comparison. The repeat returned all 50 with no bound losses.
Two-node answers matched.

Repeat the [seven-hour comparisons](#seven-peak-hours-in-unit-commitment)
with `c091a3d` and `0671b7a` applied in order. The rows labeled
`complete_1s` and `complete_5s` in the queue table test both changes
together. The original time and node budgets apply separately.

### Exact feasible points below the reference

The [nine saved schedules](results/climb/commitment-points) include
five one-second exports from the queue build, one from three-switch
exchanges, one from redistributing projected costs and two from
repairing missed loads. Reconstructing
flows from the near-binding rows changed no switches. The largest
change to any of the 93,600 coordinates was 4.405e-14 or less.
[Exact rational replay](results/climb/commitment-primal.tsv) checks all
rows, variable bounds, rotated cones and 15,600 integer coordinates
against the original decimal CBF coefficients. On five models the
new feasible cost is lower than the published reference.

| Model | Feasible cost | Published cost | Difference |
| --- | ---: | ---: | ---: |
| `50_0_1_w` | 8,559,848.546435 | 8,560,032.285896 | −183.739461 |
| `50_0_4_w` | 8,391,124.695020 | 8,391,213.948059 | −89.253038 |
| `50_0_5_w` | 9,965,933.953771 | 9,966,077.799150 | −143.845380 |
| `100_0_1_w` | 17,326,134.315941 | 17,326,569.465358 | −435.149417 |
| `100_0_5_w` | 17,251,496.973396 | 17,251,512.708225 | −15.734828 |

Four of these exports timed out. The `50_0_1_w` export reached
100,000 nodes with a bound of 8,559,269.06. The exact points
establish upper bounds. The reference check and stopping rule
are unchanged. On `50_0_2_w` and `50_0_3_w`, costs exceeded the reference
by 0.02527 and 0.04152. The 100,000-node exports for
`100_0_3_w` and `100_0_4_w` cost 16,139,987.570956 and
15,751,373.511842. Those are 114.995500 and 2.966424 above
their respective published values.

After fetching the [MISOCP inputs](misocp.md), regenerate the
rational vectors and verify them a second time without reconstruction.

```sh
mise exec -- python3 scripts/check_commitment_points.py --emit .cache/runs/points
mise exec -- python3 scripts/check_commitment_points.py --replay .cache/runs/points
mise exec -- python3 scripts/test_commitment_points.py
```

The `--points` option also accepts a directory of original
`<case>.point` files from the default-feature `misocp` benchmark.
The checked-in compressed files are unmodified benchmark exports
with elapsed time on the first line. Only the reconstruction uses
a threshold to propose active rows. Replay uses exact fractions for
the archive and coordinates, with no residual tolerance.

### Reusing generator limits across pricing passes

The ramp limits stay fixed when the trial prices change. Keeping
the startup and shutdown tables for each unit avoids rebuilding
them on each of up to 192 passes. In five [alternating pairs](results/climb/commitment-startup.tsv)
at 480 nodes, all 50 pairs matched in objective, bound and status.
The median ten-model sum fell from 1.593 s (1.575–1.644) to
1.510 s (1.493–1.557), down 5.2%. Median process instructions
fell from 37.056 to 34.905 billion.

At 50 ms, 28 costs fell and 19 bounds rose, with no losses. The
median of the ten median gaps fell from 3.248% to 0.117%. At one
second the same two gaps closed in every trial. Costs held and 18
bounds rose. Two fell on `100_0_1_w`, by 33.55 and 3.21. The three
column permutations gained six bounds and lost three by at most
6.08. All two-node results held. Of 460 calls, 32 closed, 202
stopped at the node limit and 226 timed out. Every call returned
a checked feasible point within budget.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
with the pricing change in `ff7ff6b` applied to the queue
comparison build.

## Eliminating short cone definitions

The prism contains short linear equalities whose last variable is
free and has zero cost. For sufficiently many such rows, substitute
the earlier variables into later equations. Each expression can
use at most eight columns. Recover the eliminated variables in
forward order and their prices in reverse order. Then check the
original equations and cones. If cancellation leaves an unscaled
column, retry the original model within the same budget.

[Five alternating pairs](results/climb/cone-definitions.tsv) on
`db-plane-strain-prism` at 12 s and 1e-6 held all ten verified
solutions. Condensing the system cut median time by 28.8% from
2.023 s (1.925–2.102) to 1.441 s (1.386–1.505). It took 34 steps
instead of 35. Worst residual fell from 8.42e-7 to 3.40e-7 or less.
[Five process measurements](results/climb/cone-definition-work.tsv)
reduced median instructions from 37.950 to 28.708 billion. Median
peak RSS fell from 261.1 to 223.4 MB.

Across the [sparse cone changes](#large-sparse-cone-systems) from
`bb864ad`, five further pairs fell from 2.381 s (2.340–2.404) to
1.297 s (1.265–1.337) on the prism. At 0.5 s all ten prism calls
still timed out. Both builds passed 5/5 on shear-wall and qssp90.
Shear-wall used 57 steps with unchanged residuals but median time
rose from 307 to 322 ms. Qssp90 medians were 240 and 242 ms.
One integrated replay retained both yield-line models and the
prism at 12 s.

A [generated control](results/climb/cone-definition-controls.tsv)
adds eight layers to a banded cone program. Successive increments
cancel in pairs. Each new equation also includes a variable fixed
to zero. Prices on the new equations transmit the original cost.
The generator checks the original and augmented witnesses before
running the solver. At 1e-8 and 0.5 s, the integrated change raised
coverage from 86/120 to 120/120 across five rounds. Each order of
the 1,024-variable source models recovered 17 timeouts. The worst
new error was below 8.70e-9. A separate development run went from
89/120 to 120/120.

Build `cblib` with `direct,threads` as in the
[large sparse tests](#large-sparse-cone-systems). The isolated
versions are `terms` (through `b706446`) and `reduced` (with the
definitions from `2f1928e`). The integrated build includes the
overflow and deadline checks. The `copies`, `scale` and `links`
controls compare `9c4bca1` with that integrated build, using the
limits in the [scaling comparison](#scaling-cones-with-fixed-variables).
The seed on each `scale` row records the coefficient exponent.

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$terms" "$integrated" --definitions --rounds 5 --time-limit .5
mise exec -- uv run --no-project scripts/test_compare_affine_socp.py
```

## Choosing when to polish an HSD point

The [expanded proof search](hsd-exact.md#additional-archive-replays)
sometimes spent thousands of simplex pivots trying to establish
infeasibility on feasible LPs. Two changes keep the same objective,
residual and certificate checks. Both leave HSD opt-in.

* For problems with an unbounded variable range, delay phase I when
  polishing fits in the same pivot budget and at most half the
  columns are fixed. Require two primal misses above the global scale
  unless the homogeneous scale has fallen by a factor of ten. This
  [first change alone](results/climb/hsd-phase.tsv) saved 25,776 and 25,785 steps across the 77
  feasible LPs at 1e-4 and 1e-8. Each improved 41 models and held 36.
* Try a simplex basis sooner when global dual error meets the
  requested tolerance and the worst error is within 1%. A material
  primal residual must remain after at least as many HSD steps as
  rows. Preserve the pivot reserve in case polishing fails.

### Five alternating rounds

[All 2,500 answers](results/climb/hsd-basis.tsv) passed independent
checks on 125 LPs at both tolerances. The step count includes
auxiliary pivots. Steps below are sums over one round. The paired
instruction changes are medians across five rounds. Process counts
include parsing, setup, solve and export. The solver timer includes
construction and solve. The time limit was 60 s per model.

| LP family | Tolerance | Before, steps | After, steps | Models with fewer / more steps | Process instructions |
| --- | ---: | ---: | ---: | ---: | ---: |
| 77 Netlib | 1e-4 | 1,514,131 | 1,228,094 | 61 / 0 | −34.1% |
| 77 Netlib | 1e-8 | 1,787,728 | 1,558,830 | 58 / 0 | −35.6% |
| 24 triangular | 1e-4 | 33,938 | 28,872 | 18 / 0 | −8.1% |
| 24 triangular | 1e-8 | 48,795 | 44,092 | 20 / 0 | −4.3% |
| 24 flows | 1e-4 | 39,680 | 39,763 | 10 / 4 | −1.9% |
| 24 flows | 1e-8 | 55,464 | 52,260 | 20 / 4 | −17.4% |

On Netlib at 1e-4 the median total fell from 32.05 s (29.98–33.98)
to 20.70 s (18.96–21.67). At 1e-8 it fell from 45.48 s (41.98–46.66)
to 28.17 s (25.25–28.88). Median time rose on 10 and 17 individual
models respectively. Removing `fit2d`, the largest instruction
saving, still left 18.8% and 12.0% fewer instructions in the sums
of per-model medians. Removing the five largest gains at each target
left 11.0% and 5.8%. Other work shared this host.

No Netlib model gained a larger primal, dual, gap or reference error
at either target. At 1e-4 the worst primal error fell from 9.30e-5
or less to 1.93e-7 or less. Two loose and four tight objectives
improved. Compared with `1c9a633`, sum only the extra steps on
models that got slower, giving no credit for gains elsewhere.
This total fell from 36,342 to 1,869 and from 34,201 to 1,373.

The generated controls include bidiagonal equalities with a single
large pivot and networks with known complementary prices. HiGHS
independently reproduced all 48 planted optima to ten decimal places.
Four networks per tolerance took more combined steps but used fewer
instructions in every repeat and reached zero reference error.
At 1e-4, total network steps rose 0.21% and times overlapped.

### Proof checks and replay

[Fraction replay](results/climb/hsd-basis-proofs.tsv) verified
127/127 archive proofs with the new schedule. Of these, 105 finished
at three seconds and 22 needed a 30-second retry. The three
[input rounding disagreements](hsd-exact.md#additional-archive-replays)
remain. Strict matches were 102 at three seconds and 124 after retry.
Compared with the previous archive run, four needed longer and one
finished earlier. Repeating the four delayed cases on both builds
gave the same step count and budget outcome for each pair. The two
builds also held 28/29 Netlib proofs at three seconds, including
the `klein3` miss. Both verified it at the longer limit.

Save the one-thread release `trace` binaries with `direct,threads`
at `8f0e785` (build 0, same HSD source as `10d851f`) and with the HSD changes in `aa94df6`
and `e8c176f` (build 1). The [archive commands](hsd-exact.md#additional-archive-replays)
use the same workers. For the two generated panels the first
tolerance in each round was 1e-4.

```sh
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before" "$after" --rounds 5 --instructions
for panel in triangular flow; do
  mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
    "$before" "$after" --panel "$panel" --rounds 5 --instructions --tolerance 1e-4 1e-8
done
mise exec -- uv run --no-project scripts/test_replay_hsd_controls.py
```

### Starting a feasible basis and proving conflicts

A recession direction needs a feasible anchor. The direct build now
uses a triangular starting basis on wide, sparse equality systems
when the short columns fit. Each exchange consumes the existing
iteration budget. In [five alternating pairs](results/climb/hsd-starts.tsv)
at three seconds, `tbfp-network_ub` returned a checked proof 4/5
times before and 5/5 after. In the four completed pairs, steps fell
from 8,307 to 5,871 and median process instructions from 22.43 to
10.28 billion. The other ten pairs on `neos9_ub` and
`lr1dr04vc05v17a-t360_ub` all passed with unchanged steps.
The table keeps the interrupted pilot separate from those five
rounds. All 32 generated wide models have explicit feasible slacks
and one independent improving direction. Both builds proved all 32.

With zero objective a ray can keep the homogeneous scale at zero.
That leaves no candidate to test for the usual stagnation signal.
After two checks without a candidate, the solver can now try its
ordinary phase I search with the ray as a price hint. The three-second
Netlib replay improved from 28 to 29 checked proofs out of 29.
Both builds reached 29 after a 30-second retry.

| Model | Before, steps | After, steps | Fewer instructions |
| --- | ---: | ---: | ---: |
| `klein1` | 107,400 | 541 | 98.23% |
| `klein2` | 126,600 | 729 | 98.90% |
| `klein3` | 753,200 | 1,047 | 99.77% |

The instruction counts come from a separate 30-second pair for
each model. At three seconds `klein3` went from 0/3 to 3/3. Both
builds proved all 24 generated weighted contradictions. Six cycles
with geometric multipliers improved from zero proofs to four.
Two still timed out. The [feasible controls](results/climb/hsd-starts-controls.tsv)
passed 92/92 checks at 1e-4 and 1e-8.

Use release `trace` workers with `direct,threads`. For the wide tests
compare the parent of `90a24fb` with that commit. For the zero-cost
tests compare the parent of `40a42b6` with that commit. The
`--instructions` option requires macOS.

```sh
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --additional --only tbfp-network_ub neos9_ub --rounds 5 --instructions
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --netlib --seconds 3 30
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --netlib --only klein1 klein2 klein3 --seconds 30 --instructions
for panel in wide zero balanced; do
  mise exec -- uv run --no-project scripts/replay_infeas.py "$before" "$after" --generated "$panel"
done
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before" "$after" --panel balanced --seconds 3 --tolerance 1e-4 1e-8
```

## Projecting bounds in large cone systems

An upper bound on a nonnegative variable can be part of the variable
domain. Moving it there lets the solver eliminate more of the free
variables defined by equalities. The bounded projection expands only
short expressions, keeps the factor limit of 600,000 rows plus columns
and counts even the terms that cancel against the two-million product
limit. It lifts the point and the bound prices before testing the
original model.

The [five `joint_FC` cases](results/climb/cone-bounded.tsv)
still miss 0.5 seconds at 1e-6. Their first short calls returned
late in 0.612–0.634 seconds. At a diagnostic 15 seconds the initial
build verified all five in 8.539–10.062 seconds. Five alternating
pairs on `joint_FC_5` improved from zero verified solves to five,
median 8.395 seconds (7.983–9.505). A further integrated pair on
each case under concurrent load went from 0/5 to 3/5. The calls on
`joint_FC_5` and `joint_FC_7` returned late with relative gaps
of 2.0033e-6 and 0.04004. Neither counts as verified. All three
plate checks still passed at 12 seconds.

The [generated problems](results/climb/cone-bounded-generated.tsv)
minimize weighted radii with a fixed coordinate, a bounded coordinate
and a chain of averages. The closest point in the interval gives
the optimum. Each average passes half of its price to the previous
link. This gives independent primal and dual witnesses, including
cases with an inactive cone or a redundant upper bound. With 36
links and 8,192 radii the six systems exceed the original size
limit. In five alternating rounds at 1e-8 and 0.5 seconds the result
rose from 0/30 to 30/30, with a median of 217 ms (186–314).
All 60 smaller controls passed in both versions.

### Assembling projected rows

The solver now combines duplicate coefficients in one row at a
time. Two generated problems have 320,000 variables and 500,000
rows each. In each of 160,000 extra inequalities, five terms combine
into two. All 20 answers verified at 1e-8 and two seconds. Each of
the ten pairs took fewer instructions, less peak memory and less
elapsed time. The medians below use five rounds per order.

| Equality order | Time, ms | Instructions, billions | Peak RSS, MB |
| --- | ---: | ---: | ---: |
| Shuffled | 592 → 574 | 17.36 → 16.85 | 381.2 → 353.6 |
| Reversed | 642 → 622 | 19.21 → 18.70 | 381.1 → 353.6 |

[A single process pair](results/climb/cone-bounded-work.tsv) on
`joint_FC_5` also used less memory, 611.4 to 586.3 MB. The prism
timings overlapped, with medians of 1.340 and 1.343 seconds.
Shear-wall and qssp90 both held 5/5 at 0.5 seconds. All ten
`joint_FC_5` short solves missed. The late median rose from
523 to 547 ms and some unfinished iterates had worse residuals.

Build the [same release harness](#large-sparse-cone-systems) at
the parent of `228f477` (guarded), that commit (bounded) and
`e5d7186` (rowwise). The first two also correspond to the cone
sources in the integrated and final8 columns. Process counters
require macOS. Omit `--counters` for the numerical checks elsewhere.

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$guarded" "$bounded" --bounded --rounds 5 --time-limit .5
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$bounded" "$rowwise" --assembly --rounds 5 --time-limit 2 --counters
```

## The integral optimum of neos-3754480-nidda

The [MIPLIB entry](https://miplib.zib.de/instance_details_neos-3754480-nidda.html)
lists 12,939.7540104743. This number is about 1.984375 below the
minimum with integral switches. The strict comparison continues to
use the published number. The separate proof uses the pinned MPS,
the three points in the [solution archive](https://miplib.zib.de/download.html)
and rational arithmetic.

### Checking the switches

The [archived points](results/climb/nidda-points.tsv) all round to
the same 50 switches. The third point sets `C0205` to 0.999992983272607
and `C0240` to 0.00000701672722657362. Two sets of rows multiply
the switches by 10,000. Rounding just the switches breaks `R0254`
by 0.07016727727. Rebuilding the products and slacks at the same
two continuous factors raises the cost to 12,941.738402015855.
The second point already has integral switches. Its continuous
coordinates give a better starting point for exact reconstruction.

| Coefficients | Proven minimum, rounded | Difference from MIPLIB |
| --- | ---: | ---: |
| MPS decimals | 12,941.738385617777 | +1.984375143476 |
| Nearest binary64 inputs | 12,941.738385617775 | +1.984375143474 |

The audit keeps the coordinates as printed in the solution files
in both comparisons. It rounds just the MPS coefficients for the
second comparison. The `fixed` rows store the exact rational values.

### Checking the lower bound

For each binary switch $b_i$, the model has three constraints on
each product $z$ with a nonnegative shared variable $x$. Together
$z \le x$, $z \le 10000 b_i$ and $x-z \le 10000(1-b_i)$ imply
$z=b_i x$ and $0 \le x \le 10000$. Call the two shared variables
$u$ and $v$. Substitution leaves two binary budget rows and 100
loss rows. Each loss row requires a common threshold plus its own
slack to cover an affine loss. The threshold costs 20 per unit and
the slacks cost one. Minimizing this part of the cost gives the sum
of the 20 largest positive losses, padding with zeros when necessary.

1. With the rounded switches fixed, set $v=0$ and intersect the
   losses ranked 20 and 21 near the second point. Rebuild all 253
   coordinates and check all 402 rows. Weight the first 19 losses
   by one and the tied pair by complementary fractions that cancel
   the cost slope in $u$. The slope in $v$ is nonnegative. This
   proves optimality for that assignment.
2. To cover all assignments, split $u-v$ into 17 intervals. Within
   each interval choose one loss per switch for each possible value
   of that switch. Its weight is between zero and one and the total
   weight is at most 20. The weighted sum is a lower bound everywhere
   in that interval, including places where the loss order changes.
   For fixed switches the resulting objective is affine. It suffices
   to check the four vertices of the clipped box. No interval crosses
   zero, so these four vertices cover the entire region.
3. At each vertex, subtract the candidate optimum. Multiply each
   budget excess by a nonnegative price and add it to the difference.
   This can only decrease the difference on feasible assignments.
   The cheapest priced assignment sets every negative-cost switch to
   one. Flipping any subset incurs the sum of its absolute reduced
   costs. Prune when even the priced difference is nonnegative.
   Otherwise check the original budgets and unpriced cost exactly.

The [price table](results/climb/nidda-proof.tsv) covers 68 vertices
per input precision. Each replay visits 544 subsets explicitly.
The rest are covered by the price inequalities. The verifier checks
the interval endpoints, both price signs and the complete partition.
It uses no floating-point tolerance or solver output for pruning.
The tests compare pruning with exhaustive enumeration through eight
switches and reject incomplete or malformed proofs.

With the [pinned input](miplib.tsv) cached under
`.cache/benchmarks/miplib` and the downloaded `solutions.zip`,
the following commands reproduce both checks. Omit `--replay` to
regenerate the prices.

```sh
mise exec -- python3 scripts/check_shared_products.py --solutions "$solutions"
mise exec -- python3 scripts/prove_shared_products.py --solutions "$solutions" \
  --replay benchmarks/results/climb/nidda-proof.tsv
mise exec -- python3 scripts/test_check_shared_products.py
mise exec -- python3 scripts/test_prove_shared_products.py
```

For the optimum proof alone, the [saved jkopt point](results/milp/nidda.tsv)
can supply the switch assignment and an approximate intersection. The
verifier reconstructs the point and the global bound with rational arithmetic
for both coefficient interpretations. It needs the cached model and the
price table. The original catalogue comparison still uses 12,939.7540104743.
Only the [optional audited references](exact/miplib.tsv) use the binary64
minimum of 12,941.738385617775 for this archive.

```sh
mise exec -- python3 scripts/prove_shared_products.py \
  --hint benchmarks/results/milp/nidda.tsv \
  --replay benchmarks/results/climb/nidda-proof.tsv
```

### Solving shared products before the first LP

The [one-second replay](results/climb/nidda-search.tsv) repeated
`neos-3754480-nidda` five times in each of five orders. Build
`66dcbbc` timed out on all 25. With the new product bounds
(`d4b076d`), all 25 returned the integral optimum above before
the first LP. Every point had zero violation when checked by
rational dot products on the original binary64 rows. The strict
v38 score remains **0/25 for both builds**. The new lower bounds
exclude the published reference in all 25 calls.

| Measure | Before | With product bounds |
| --- | ---: | ---: |
| Median objective | 13,831.1 | 12,941.738385617775 |
| Median lower bound | −846,909 | 12,941.7383856170 |
| Median nodes | 4,509 | 0 |
| Median first feasible point | 6.580 ms | 0.129 ms |
| Solve time, minimum / median / maximum | 1,000.13 / 1,000.21 / 1,000.42 ms | 5.54 / 5.64 / 8.12 ms |
| Median process time including startup | 1,006.11 ms | 11.00 ms |
| Median peak RSS | 13.06 MiB | 4.67 MiB |

The detector checks the three inequalities for each binary
product, the bounds, the loss rows, the objective and up to two
budgets. Names and row order play no role. A candidate has to
satisfy the original rows after restoring all products and slacks.
These are numerical MILP gap closures. The rational proof above
checks this particular public input independently.

1. For a fixed switch pattern, each selected loss inequality
   spends one unit of the common threshold cost and at most one
   unit of its own slack cost. Adding at most the integer part of
   the threshold cost gives an affine lower bound. On a rectangle
   in `(u − v, v)` its minimum occurs at a corner. At each corner
   `4d1c7cb` prices the two budgets and checks switch changes in
   order of their extra cost. Subdividing the interval with the
   weakest bound sharpens this estimate. A work limit leaves the
   lower bound of every unresolved region in force.
2. With two count limits, `2037117` can instead split at `u = v`
   and bound the common part of the factors separately in each
   term. For fixed switches this leaves a piecewise linear
   objective in the absolute difference and the threshold. At
   each intersection, try every allowed count in the overlap of
   the two groups. Within a group the cheapest prefix gives the
   best cost for its count.
3. For at most eight switches and twelve losses, `28463c8`
   encloses the vertices in both factors and the threshold.
   It checks all feasible masks at each vertex. Floating-point
   error widens the enclosure. A development version that always
   rounded exact cancellations downward closed only 42 of 80
   overlapping orders, down from 46. Keeping exact sums and
   rounding only when needed recovered all 80.

### New shared-product models

[The transfer panel](results/climb/products-transfer.tsv) uses
119 new inputs, the original order, reversal and shuffle 712701,
five rounds and two node limits. All 10,260 calls used a one-second
budget and 1e-8 tolerance. The starting build rotates with the
seed and round. The first three rows compare the original build,
the count and interval bounds and then the full vertex method.
The larger grouped models exceed the eight-switch limit, so only
the first two builds ran there.

| Model family | Trials per build and limit | First-node points | First-node closures | Closures at 100,000 nodes |
| --- | ---: | ---: | ---: | ---: |
| Weighted budgets | 600 | 150 → 600 → 600 | 90 → 320 → 600 | 600 → 600 → 600 |
| Overlapping counts | 600 | 240 → 600 → 600 | 150 → 340 → 600 | 600 → 600 → 600 |
| Rescaled factors | 360 | 135 → 360 → 360 | 75 → 100 → 360 | 360 → 360 → 360 |
| Groups of 16 to 64 switches | 225 | 225 → 225 | 0 → 225 | 210 → 225 |

Every final call finished with zero search nodes and zero measured
point violation. All lower bounds were below the independently
computed optima, with maximum absolute objective error 9.10e-13.
The first-node controls hit the node limit on 1,470 calls. Of
those, 1,035 had no feasible point. At 100,000 nodes the 15
baseline misses were timeouts.

| Family | First-node solve time per round, ms | Full solve time per round, ms | First point at the larger limit, ms |
| --- | ---: | ---: | ---: |
| Weighted | 18.66 → 25.42 → 20.10 | 91.08 → 81.20 → 20.10 | 0.340 → 0.052 → 0.057 |
| Overlap | 18.73 → 28.77 → 26.43 | 65.94 → 62.59 → 26.35 | 0.254 → 0.058 → 0.065 |
| Rescaled | 112.65 → 22.43 → 51.91 | 164.98 → 74.47 → 52.09 | 0.335 → 0.052 → 0.062 |
| Grouped | 259.57 → 93.94 | 9,187.28 → 93.60 | 0.134 → 0.107 |

Solve times are medians of five sums over all inputs and orders in
a family. First points use the median of individual calls. Finding
the optimum up front cost more than stopping after one node on
weighted and overlapping cases. At the larger limit the first
point still arrived later in 190 of 1,785 final calls than in the
original build.

The small reference enumerates masks and intersects integer lines
where losses tie, hit zero or meet the box. It sums the largest
positive losses at each intersection. Powers of two change factor
units and cost scale in the rescaled trial. The grouped reference
uses exact intersections and sorted incremental costs in two
disjoint groups. The tests cross-check it against enumeration on
32 small inputs.

Build `jkopt` in release mode with `direct,threads` at `66dcbbc`,
`d4b076d` and `28463c8`. The measured vertex build used the
equivalent implementation before name and formatting edits.
In the data, builds 0, 1 and 2 follow this order. Rows with equal
outcomes store comma-separated rounds, positions, times and memory
in matching order. A dash denotes a missing field.

```sh
mise exec -- cargo build --locked --release -p jkopt --features direct,threads --bin jkopt
mise exec -- uv run --no-project scripts/test_check_product_bounds.py
for order in original reverse 608461 608462 608463
do
  set --
  if [ "$order" != original ]
  then
    set -- --row-order "$order" --column-order "$order"
  fi
  mise exec -- uv run --no-project scripts/compare_miplib.py "$counts" \
    --baseline "$before" --seconds 1 --rounds 5 --baseline-stats --search-stats \
    --exact-points --names neos-3754480-nidda "$@" > "nidda-$order.tsv"
done
for suite in small overlap dyadic grouped
do
  set -- "$before" "$counts" "$vertices"
  seed=479000
  n=40
  if [ "$suite" = dyadic ]
  then
    seed=479801
    n=24
  elif [ "$suite" = grouped ]
  then
    set -- "$before" "$counts"
    seed=479501
    n=15
  fi
  mise exec -- uv run --no-project scripts/check_product_bounds.py "$@" \
    --suite "$suite" --seed "$seed" --count "$n" --rounds 5 \
    --nodes 1 100000 --orders original reverse 712701 > "$suite.tsv"
done
```

## Third unit-commitment closure

Three of ten models now close in one second or less at 100,000
nodes. The same three closed in all five original trials and after
reversing the columns or shuffling with 317601 and 317602.
Only the first two pass the published reference test. The
[feasible decimal point](#exact-feasible-points-below-the-reference)
for `50_0_5_w` costs 143.85 less than the published value. Its
reference error still counts against the solver.

| Model | Median nodes | Median ms | Range ms | Strict passes |
| --- | ---: | ---: | ---: | ---: |
| `50_0_2_w` | 23,829 | 464.4 | 434.5–464.9 | 5/5 |
| `50_0_3_w` | 2,213 | 236.8 | 218.7–237.8 | 5/5 |
| `50_0_5_w` | 79,076 | 473.0 | 450.3–494.6 | 0/5 |

The remaining 35 calls reached 13 node limits and 22 time limits.
The largest median gap was 0.0274% on `50_0_1_w`. The timing ranges
above include the solver work for all five original trials per
model. The permutations each used a single trial.

### Which changes reduced the open cost

Each line compares two builds on all ten cases, with five pairs in
alternating order. The gap column takes the median for each model,
then the median across models, in parts per million. For each round,
sum objective minus lower bound over the ten models. The last column
gives the median decrease of this sum with its full range. The two
statistics can move in different directions.

| Change and paired rows | Median gap before → after | Median decrease in open cost (range) |
| --- | ---: | ---: |
| [Retry smaller mask lists](results/climb/commitment-retry.tsv), repeat | 143.75 → 143.75 | 587 (444 to 673) |
| [Exchange three units](results/climb/commitment-exchanges.tsv) | 143.75 → 109.30 | 4,549 (4,449 to 4,591) |
| [Omit unchanged prefixes](results/climb/commitment-exchanges.tsv) | 109.30 → 104.28 | 188 (176 to 282) |
| [Skip impossible startup periods](results/climb/commitment-transfers.tsv) | 104.28 → 104.28 | 183 (−20 to 369) |
| [Check the first complete mask](results/climb/commitment-eight.tsv) | 104.28 → 104.28 | 33 (25 to 36) |
| [Test an eighth demand](results/climb/commitment-eight.tsv) | 104.28 → 71.93 | 1,027 (861 to 1,129) |

Retrying with a tighter cost limit when too many schedules survived
raised the bound on `50_0_4_w` by 600.99 at 77,000 nodes. All other
costs and bounds held at that budget. The first timed trials lost two
points and the first two shuffles lost one each. In the repeated
one-second panel all costs held, ten bounds rose and nine fell.
An unsupported graph can stop immediately. Repeating the same graph
construction three times wasted 234 ms in the 256-unit control.

Three-unit exchanges improved 25 of 50 costs without a loss at
one second. At 50 ms three costs rose. On the reversed
`100_0_1_w` the first competitive point arrived too late in four
of five repeats. Reconstructing the first complete schedule and
checking production before the exchanges recovered the point.
At 6,000 nodes this cut the cost by 2,144.87 in original order and
4,212.63 in reverse in all five pairs.

With the cheaper storage for schedule prefixes, 25 of 50 bounds
rose and eight fell. At 100,000 nodes each of the five repeats on
three affected models gave the same total gain of 187.35. Next,
screening starts by ramp limits and skipping unreachable starts
preserved all costs and bounds in two sets of 50 pairs at 61,000
nodes. Median retired instructions for the ten cases fell from
129.49 to 123.57 billion, then from 123.66 to 122.21 billion.
The respective time ranges overlap (5.80–5.91 vs 5.68–5.82 s and
7.57–8.62 vs 7.42–8.46 s). At one second these two changes together
strengthened 13 bounds and weakened two.

The final pass checks one extra demand even if its price is zero.
An hour with no premium can still rule out a schedule for lack of
capacity. Earlier proposals keep seven demands. In 50 timed pairs
all costs held, 20 bounds rose and 15 fell, four by less than
1e-7. The largest loss was 215.55. Across the three permutations
all 30 costs held, 14 bounds rose and eight fell. The 50 ms gap
increased from 1,171 to 1,335 ppm in the first panel. A second
panel tied at 1,171 ppm. The two-node and 216-node controls matched.

Across the four files, all 3,214 calls returned a checked feasible
point within budget. There were 1,523 timeouts, 1,408 node limits,
283 numerical closures and 270 strict passes. The 13 reference
misses among closures all came from `50_0_5_w`.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
with the dispatch changes in `6444980`, `3fd8a35`, `ba158ab`,
`07a059b`, `8a602c8`, `df28f36`, `5d00238` and `dbc6435` applied
in that order after `ff7ff6b`. The fixed-work controls use
`--time-limit 5` and the node limit in the corresponding file.

### Checking the extra load and the reported prices

On a default-feature release build at `dbc6435`, all
[188 results](results/climb/dispatch-orders.tsv) on the 47 mixed
conic models and four column orders passed the original point
check in time. The largest linear and cone residuals were
1.46e-16 and 7.73e-17 or less. Each order closed 40 gaps and
passed 28 strict tests. Across orders there were 21 timeouts,
seven node limits and 48 reference disagreements on closed gaps.

A separate [rational check](results/climb/dispatch-arcs.tsv)
covered 47,650 operating intervals in the seven and eight hour
projections for the three closed commitment models. Given the unit
parameters, it reconstructs the physical output limits, checks all
357,375 capacity terms including 7,190 zero premiums, and minimizes
each priced quadratic over the relaxed interval. The smallest
difference between that cost and the reported lower bound was
2.27e-13. Replaying all 1,739 fixed schedules covered 96,758 runs
and 1,632,686 operating periods. The smallest schedule margin was
1.03e-7 to three significant figures. These checks cover the
emitted terms. They do not prove that the search visited or
correctly ruled out every schedule.

Run the four original-order and reordered tests as in
[the conic comparison](#conic-checks-in-original-coordinates).
For diagnostics only, start at `dbc6435` and apply the following
patches from this revision in a separate checkout. The patched
benchmark emits its intermediate values on standard error. Use a
30 s diagnostic allowance and keep its times out of the comparison.

```sh
git apply --unidiff-zero "$results/trace-dispatch.patch" "$results/trace-capacity.patch"
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project "$scripts/check_dispatch_arcs.py" "$instrumented"
```

Here `results` is the absolute path to `benchmarks/results/climb`,
`scripts` is the directory with both Python price checkers and
`instrumented` is the executable from the Cargo build.

### Reusing costs before shutdown

A later shutdown leaves the early production limits unchanged.
Cache the running price and last output through the final hour
whose upper limit is independent of shutdown. Keep the ramp check
on the boundary between the saved and recomputed periods. A
shorter interval discards any part of the prefix that could change.
The cached and direct computations agreed exactly on 1,797,864
generated prices covering 26,821,752 periods.

At 61,000 nodes, [five alternating pairs](results/climb/commitment-interval.tsv)
matched on all 50 objectives, bounds, statuses and node counts.
Median total solve time over the ten models fell from 5.677 s
(5.658–5.838) to 5.449 s (5.420–5.561). The paired reduction
was 4.09% (3.70–4.75%). Median process instructions fell from
123.53 to 116.54 billion.

At one second, 15 of 50 bounds rose and 35 tied. The three
column permutations gained ten bounds and held 20. Costs held
in all 80 pairs. At 50 ms, five costs improved and 45 tied.
The two-node results matched. Across all 460 calls, 68 closed
numerically, 52 passed the strict score, 161 timed out and 231
reached the node limit. All returned feasible points on time.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
with the dispatch code before and after `876d1c2`. For fixed work
use `--node-limit 61000 --time-limit 5 --instructions`.

### Sharing generator costs across hours

The eight hourly covers can choose different offers for the same
generator. At a given capacity, the least charge across all offers
is safe to use. That minimum can leave some of each offer's reduced
cost unused. In decreasing price order, raise each hourly charge
by at most the smallest amount still available in every offer
using that capacity. Keep the cheapest path's capacities free of
extra charges. A zero price also gets no charge.

[Five alternating pairs](results/climb/commitment-share.tsv) at one
second and 100,000 nodes increased 30 of 50 lower bounds and reduced
five costs. The other comparisons tied. The median of ten per-model
median gaps fell from 71.93 to 43.79 ppm. The median reduction in
total open cost was 3,276.22 per round (3,224.11–3,536.47). All
five cost gains were on `50_0_1_w`. Its new
[exact feasible point](#exact-feasible-points-below-the-reference)
costs 183.74 less than the published reference.

Both builds closed 15 of 50 gaps and passed ten strict checks.
Time limits fell from 21 to 17 and node limits rose from 14 to 18.
On the three column permutations 20 of 30 bounds rose, seven
costs fell and the rest tied. At 50 ms one cost improved. At two
nodes all values matched. All 360 calls returned feasible points
within budget.

### Tightening the limit for each generator

When the full list of commitments overflows, group offers with the
same capacity vector. For an offer of capacity $q$ and cheapest
capacity $b$, replace $q$ by $b$ and shift demand by $b-q$. The
surplus in that hour stays the same, and the replacement has no
surcharge. Minimize over the generator's offers to bound what
everyone else must pay. Subtract this lower bound from the target
before enumerating the original commitments again. If the retry
also overflows, the existing smaller-target search still applies.

In [five one-second pairs](results/climb/commitment-offset.tsv)
on `50_0_4_w`, the cost held at 8,391,124.70 and the lower bound
rose from 8,389,321.73 to 8,390,118.46. The gap fell from 214.87
to 119.92 ppm every time. The old search stopped at the time limit
after 17,773 nodes in a median 902 ms. The retry reached the 100,000
node cap in 478 ms (470–485). Five pairs at five seconds had the
same bound gain and different stopping reasons. These timings
include different amounts of work.

Across the ten original models all 50 costs held. Ten bounds rose,
35 held and five fell by up to 25.73 on `100_0_1_w` and
`100_0_4_w`. The median decrease in total open cost was 795.50
(771.61–800.02), while the median gap barely moved (42.739 to
42.733 ppm). Again, each build closed 15 gaps and passed ten
strict checks. Time limits fell from 15 to ten. Node limits rose
from 20 to 25. On three column permutations `50_0_4_w` gained
639.26 to 749.91. There were seven gains and three losses across
the 30 bounds, with the largest loss 29.35. Costs held. Both short
controls matched. All 370 calls returned feasible points on time.

### Checking the charges and limits

[Exact replay](results/climb/commitment-offers.tsv) used the five
50-generator instances plus three permutations of `50_0_4_w`.
It summed 1,888,000 binary64 terms as fractions to check 236,000
offer budgets. No baseline or unpriced capacity incurred a positive
charge. For the four overflows it checked all 200 tightened limits
by querying the original hourly curves with exact demand offsets.
Across 48,289 offers and 385,047 queries, the smallest exact bound
minus the solver's limit was 5.98e-9. This checks the allocation
and demand shifts given the curves. The
[operating interval check](#checking-the-extra-load-and-the-reported-prices)
tests the individual inputs to pricing separately.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
on the dispatch code before and after `c83719e` and `d4b076d`.
For the longer comparison use just `--case 50_0_4_w --time-limit 5
--node-limit 100000 --instructions`. For the diagnostic build apply
only the offer trace to `d4b076d` in a clean checkout. Use the latest
scripts with the resulting benchmark executable. The diagnostic
run allows 30 seconds for the trace and keeps the original node cap.

```sh
git apply --unidiff-zero "$results/trace-offers.patch"
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project "$scripts/check_dispatch_offers.py" "$instrumented"
mise exec -- uv run --no-project "$scripts/check_dispatch_offers.py" "$instrumented" \
  --case 50_0_4_w --order reverse --order 317601 --order 317602
mise exec -- python3 "$scripts/test_check_dispatch_offers.py"
```

## Deadlines during cone fallback

An unsuccessful direct solve can use most of the time budget.
The automatic cone fallback now checks the running clock between
scaling and norm passes. If setup ends early, it discards the
private matrix and retains the warm start. Its initial optimality
check also remains valid when that center has stayed unchanged.
The next solve can start with a fresh budget.

[Five alternating pairs per change and limit](results/climb/cone-deadlines.tsv)
on `joint_FC_5` measured excess time including setup. Each row uses
its own control. Both builds timed out in **every** pair, with equal
iterations, objective, primal, cone, dual and gap values within each
pair. The 500 ms check of the second change was mixed. Two pairs
started PDHG and returned a worst residual of about 2,490.

| Change | Limit | Median excess before | Median excess after | Earlier returns |
| --- | ---: | ---: | ---: | ---: |
| Check the clock during setup | 250 ms | 202.16 ms | 18.41 ms | 5/5 |
| Check the clock during setup | 500 ms | 75.21 ms | 16.65 ms | 5/5 |
| Reuse the center check | 250 ms | 16.78 ms | 5.18 ms | 5/5 |
| Reuse the center check | 500 ms | 18.14 ms | 10.17 ms | 3/5 |

The combined changes retained 5/5 verified answers each on
`db-shear-wall` and `qssp90` at 500 ms. The prism still missed
5/5 on both builds. Its median overrun fell from 26.72 to 5.05 ms.
The process was sharing the machine with other jobs. A long
individual pass can still overrun its deadline.

Save the release `cblib` worker with `direct,threads` using the cone
code at the parent of `344d895`, then that change, then `bf45604`.
The corresponding worker names are `rowwise`, `independent-setup`
and `independent-center`. Compare each consecutive pair, then run
the controls across the whole change.

```sh
for limit in 0.25 0.5; do
  mise exec -- uv run --no-project scripts/compare_cblib.py \
    --jkopt-pair "$before" "$after" --method auto --rounds 5 \
    --only joint_FC_5 --time-limit "$limit"
done
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --jkopt-pair "$rowwise" "$center" --method auto --rounds 5 \
  --only db-plane-strain-prism db-shear-wall qssp90 --time-limit 0.5
```

### Reusing sparse factor storage

[The public trials](results/climb/cone-workspace.tsv) separate
three changes in the sparse direct solver and one change to its
time allowance. They use automatic CPU selection and the original
CBF constraints at 1e-6. Across 236 solves, 158 passed and 78 hit
the time limit. Each timing comparison below uses five alternating
pairs. Percentages are medians of within-pair changes. Times include
solver setup. Counter measurements cover the process, including
input and output.

| Change | Model | Limit, s | Median time, s | Paired time | Instructions | Cycles | Peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pack indices | Prism | 12 | 1.550 → 1.556 | −0.60% | +2.60% | −0.35% | −3.30% |
| Pack indices | Shear-wall | 12 | 0.400 → 0.400 | −0.01% | +0.25% | −0.70% | −2.52% |
| Reuse workspace | `joint_FC_5` | 15 | 7.623 → 6.012 | −21.16% | −30.79% | −20.59% | +1.06% |
| Pair columns | Prism | 12 | 1.197 → 1.039 | −13.17% | −3.71% | −12.26% | +0.02% |
| Pair columns | Shear-wall | 12 | 0.300 → 0.293 | −2.81% | −1.22% | −2.65% | +0.09% |
| Pair columns | `joint_FC_5` | 10 | 6.085 → 5.454 | −10.47% | −1.17% | −10.03% | +0.003% |

All 60 solves in this table verified. Times for the packing change
overlap. Packing a column, position and input index into one word
reduced memory on both controls, at the cost of more instructions.
The second change keeps the workspace for triangular solves and
uses the space freed from numeric factorization to cache the rows
that feed each pivot. Both the factor and the additional storage
must still fit their limits.

On `joint_FC_5`, this plan reduced the step count from 88 to 85.
Times ranged from 7.499 to 7.697 s before and 5.913 to 6.086 s
after. The original gap rose from 4.922e-7 to 5.282e-7, linear
error from 6.08e-13 to 6.23e-13, and dual error fell from
2.757e-9 to 2.734e-9. Both cone errors were zero. A pilot under
load timed out on both builds at 15 s.

When two adjacent pivots touch exactly the same remaining rows,
the solver now loads each target once and applies the two updates
in their original order. This saved time and cycles in all 15
pairs with identical final residuals, objectives and counts. Times
on `joint_FC_5` ranged from 6.084 to 6.125 s before and 5.445 to
5.482 s after.

### How much time to leave for fallback

On a large projected problem, compare the full original error
every four Newton steps. When it at least halves, feasibility is
below 0.01 and full error below 0.1, the solver can use three
quarters of the time limit instead of half. Below 0.01 full error,
the allowance rises from three quarters to seven eighths while
the same progress continues. Cancellation and the iteration limit
still apply.

Before testing this change on the new factor plan, the protocol
selected a diagnostic limit midway between the two predicted
finishing limits, rounded up to the next half second. With a
6.012 s median, `6.012 × (4/3 + 8/7) / 2` gave a 7.5 s trial.
The previous setting timed out five times with a 0.01847 gap.
The new setting passed **5/5** at 6.145 to 6.177 s with a 5.282e-7
gap. The limit was chosen for this model.

Earlier tests on the original factor path at 12 s gained two
verified solves on `joint_FC_5` in one set of five pairs. Repeating
on `joint_FC_5` and `joint_FC_7` gave 10/10 on both builds.
In a separate `joint_FC_7` timeout the unfinished gap worsened
from 0.040 to 0.231. The data include the earlier failed trials.

At 0.5 s all 65 shear-wall and qssp90 calls verified. All 55
prism and `joint_FC_5` calls timed out. In a separate three-way
comparison on `joint_FC_5`, median overruns were 19.5 ms with
the cached rows, 21.0 ms with the longer allowance and 37.1 ms
with paired columns alone added to the cache. All used ten steps.
The paired updates reduced the unfinished linear error from
2,490 to 0.000608 and increased the dual error from 0.0645 to
0.260. These isolated builds predate the interruptible fallback.

### Generated sparse factors

Each block fixes its coordinates by an identity matrix plus four
signed permutations scaled by 1/16. Their summed infinity norm
is at most one quarter, hence the matrix is nonsingular. The
minimum epigraph value is the norm of the two outer coordinates.
The generator also solves the transposed block for prices and
checks the primal and dual witnesses before either timed solve.

[The initial tests](results/climb/cone-fill.tsv) passed 18/18.
[Five more pairs per width](results/climb/cone-fill-pairs.tsv)
passed 40/40 at 1e-8 and four seconds. Each model has close to
540,000 rows and columns combined. On width 32, reusing numeric
workspace reduced time in all five pairs and raised peak memory
by 1.93%. On larger blocks the timing ranges overlapped.

| Width | Median seconds | Paired time | Instructions | Peak RSS, MB |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 0.437 → 0.368 | −15.72% | −6.72% | 298.3 → 304.0 |
| 48 | 0.521 → 0.522 | +0.22% | −0.03% | 313.5 → 313.5 |
| 64 | 0.611 → 0.611 | −0.37% | −0.03% | 324.9 → 324.8 |
| 80 | 1.095 → 1.093 | −0.20% | +0.02% | 339.5 → 339.5 |

For isolated builds start from the `e5d7186` cone sources
(`rowwise`). Add `31728b5` for `packed-u64` and then `71d14b0`
for `replace-workspace-u64`. From the latter add `9c4920e` alone
for `paired-columns`, or `f5c11a4` alone for `progress-workspace`.
The earlier `progressing` build added only `f5c11a4` to `rowwise`.
These labels describe the changes to the measured solver. The
corresponding main-branch commits also include earlier work from
other comparisons. For public pairs use one case per invocation.
Omit `--counters` outside macOS.

```sh
mise exec -- cargo build --locked --release -p jkopt --features direct,threads --bench cblib
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$packed" "$workspace" --rounds 5 \
  --time-limit 15 --only joint_FC_5 --counters
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$workspace" "$progress" --rounds 5 \
  --time-limit 7.5 --only joint_FC_5 --counters
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$packed" "$workspace" --fill 32 48 64 80 --rounds 5 --time-limit 4 --counters
```

## HSD projection work and first differences

The implicit scale step solves a scalar equation. A coordinate with
zero cost and only zero or infinite bounds adds nothing to the value
or derivative during the search. Cache just the contributing indices
when at most half the columns or a quarter of the rows contribute.
Retain addition order and project every coordinate after the search.
For identical variable bounds in scaled coordinates, compute their
scaled endpoints only once per step.

[Four incremental comparisons](results/climb/hsd-sums.tsv) used
77 Netlib LPs, 24 triangular systems, 24 flows and 48 signed
first-difference systems at each tolerance. Each measurement used
one solver thread and a 60-second limit. Here each column compares
total process instructions with the immediately preceding build.
These counts include process startup. Individual trials shared the
machine with other jobs.

| Change to the Netlib run | 1e-4 | 1e-8 |
| --- | ---: | ---: |
| Skip empty column contributions | −3.85% | −3.88% |
| Skip empty row contributions | −0.55% | −0.52% |
| Try a basis on more converged candidates | +0.005% | +0.024% |
| Project one common pair of bounds | −4.59% | −5.42% |

All 1,232 Netlib checks passed. Every pair had the same iteration
count, objective and original-coordinate residuals. The common-bound
change saved over 1% on 43 of 77 models at each tolerance. None
regressed by 1%. All [232 Netlib proof calls](results/climb/hsd-sums-proofs.tsv)
also passed exact replay within three seconds. The row index step
raised instructions by over 1% at one tolerance each on `sc50b`
and `adlittle`. Neither median rose by 1% over
[seven further pairs](results/climb/hsd-sums-recheck.tsv).

### Cost errors that survive the KKT check

Each equation in the signed systems fixes one new variable from
the previous one. Many small errors can add up when the objective
has terms of opposite signs. At 1e-4 four of 48 signed cases passed
the KKT test but failed the objective check. The largest relative
error was 6.18e-4. With enough iterations for a basis attempt and a
second search, allow the same early polishing step for a converged
point with a material primal residual. The original checks still
apply. A last-step solution does not need spare iterations.

This raised reference passes to 48/48 at 1e-4 and retained 48/48
at 1e-8. Both runs now have zero residuals and reference errors on
these inputs. Instructions rose 1.70% and 0.67% respectively. On
the triangular controls the largest reference error fell from
7.78e-7 to 1.55e-9 and from 1.01e-10 to zero. Instructions rose
2.26% and 1.20% there. Flow accuracy held.

A [separate search](results/climb/hsd-prices.tsv) varied signed
coefficients, price spacing and scaling. It identified two more
misses at 1e-4. On 192 variables the reported cost was
−0.00045038238 with exact cost zero. On 256 variables it was
11.99678297 with exact cost 12. The two builds solved the same
528 LPs in separate runs. Reference passes rose from 526 to 528
and total steps from 647,909 to 648,933. The cases informed the
regression test. The tests read the generated matrices through
HiGHS and solve the triangular equalities by rational substitution.
They also verify each bound, the price and the number of active
terms. These models are separate from the missing historical reports.

Use `trace` workers built with `direct,threads` using the HSD sources
at `2229f02`, `f918fe1`, `bd58e84`, `0e816ef` and `bba2084`.
Compare consecutive pairs. For the 528-case search compare the two
sides of `0e816ef`. Earlier workers report failed checks and the
script exits nonzero after writing every trial. Omit `--instructions`
on platforms without the macOS counters.

```sh
mise exec -- uv run --no-project scripts/test_replay_hsd_controls.py
for panel in netlib triangular flow sparse; do
  mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
    "$before" "$after" --panel "$panel" --rounds 1 --instructions
done
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --netlib --seconds 3 30
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$quarter" "$polish" --panel prices --rounds 1 --tolerance 1e-4
```

### Combined HSD changes on new inputs

The [combined comparison](results/climb/hsd-cumulative.tsv) uses
the HSD sources at `2229f02` and `bba2084`. The 48 additional
signed difference systems use 96, 192, 384 or 768 rows and a
different price distribution, step sequence and random seed.
The inputs were fixed before this comparison. The `held` labels
refer to this first comparison only. Subsequent work prompted by
the failure below counts as development.

| Family | Rounds | Verified at 1e-4 | At 1e-8 | Instructions at 1e-4 | At 1e-8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Netlib | 5 | 77 → 77 | 77 → 77 | −8.77% | −9.56% |
| Original signed systems | 3 | 44 → 48 | 48 → 48 | −2.01% | −3.41% |
| New signed systems | 3 | 36 → 47 | 45 → 48 | −3.57% | −5.61% |
| Triangular | 5 | 24 → 24 | 24 → 24 | −4.31% | −6.46% |
| Flow | 5 | 24 → 24 | 24 → 24 | −5.22% | −4.78% |

Counts repeated in each round. Percentages use the median paired
change in the sum of process instructions. On the new systems,
steps rose by 15.17% at 1e-4 and 2.68% at 1e-8. At 1e-4 three
inputs used over 1% more instructions. The remaining miss,
`held-768-6-3`, stopped at 600 steps with primal error 4.85e-5,
dual error 1.75e-5 and gap 4.36e-5. Its cost was 0.03185497
against an exact 0.03125. The 6.05e-4 difference fails the
original check. At 1e-8 the later build took 2,126 steps and
returned the exact objective.

On Netlib, all 1,540 calls verified with identical step counts
and recorded numerical results. A [separate comparison](results/climb/hsd-coordinates.tsv)
of 308 exports matched all 266,104 primal and dual coordinates
byte for byte after excluding the elapsed time. At each tolerance
64 of 77 models used over 1% fewer instructions and none used over
1% more. Excluding the five largest savings still reduced aggregate
work by 4.64% and 4.78%. In the first three rounds, median time
over all 77 solves fell from 16.46 to 14.84 s and 22.03 to 19.63 s.
Concurrent builds during the last two rounds pushed one baseline
round to 55.76 s. Both rounds retained the instruction savings.

In the [archive recheck](results/climb/hsd-archive-recheck.tsv),
both builds returned 114 fraction-verified proofs in three seconds.
All 13 retries passed at 30 seconds. Of 127 verified proofs, 124
matched the archive, with the [same three input precision differences](hsd-exact.md#additional-archive-replays).
Steps on the 124 common matches rose from 1,070,795 to 1,070,829.
The `worker` column identifies the build across both budgets.
`build` is the argument position in the individual invocation.

Use the same release workers as above. The transfer command
returns a failure status after logging the reference misses.
The optional `--point-digest` records the number of coordinates
and a digest of their ordered names and values.

```sh
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before" "$after" --panel netlib --rounds 5 --instructions
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before" "$after" --panel netlib --point-digest
mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
  "$before" "$after" --panel transfer --rounds 3 --instructions
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --seconds 3 30
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --additional --seconds 3 30
```

## Repairing loads outside the projected hours

A schedule that supplies all selected peaks can fall short in other
hours. When that happens, try replacing each generator's operating
periods once and then allow up to four exchanges of two generators.
Keep the original dispatch, objective and feasibility checks. The
proposal consumes the same work budget as the other trial schedules.

In [five alternating rounds](results/climb/commitment-mend.tsv)
at one second, each round saved 913.79 on `100_0_3_w` and 1,410.93
on `100_0_4_w`. The 40 other costs held. Six bounds rose, 35 held
and nine fell by up to 7.20. The median of ten per-model median
gaps fell from 42.60 to 28.90 ppm. The median reduction in total
open cost was 2,524.27 per round (2,514.45–2,548.30).
[Exact decimal reconstruction](#exact-feasible-points-below-the-reference)
retained every switch on the two improved schedules.

On just those two models at 35,000 nodes with a five-second limit,
all 20 calls reached the node cap. In each of five pairs the combined
open cost fell from 4,193.86 to 1,863.29. The costs improved by
the same amounts as above and no lower bound fell. Total instructions
fell by a paired median 4.61%. Median summed solve time fell from
1.224 s (1.221–1.230) to 1.144 s (1.142–1.158), a median paired
reduction of 6.35%.

The cost gains did **not** repeat on the three column permutations.
All 30 costs tied. Three lower bounds rose and five fell by up to
10.56. At 50 ms one cost rose by 1,287.80 and another fell by the
same amount on the same model. The two-node controls matched.
All 380 calls returned feasible points on time. In the 50 original
one-second runs per build, both closed 15 gaps and passed ten strict
checks. Time limits fell from ten to five and node limits rose from
25 to 30. Seven of the ten models still have open gaps.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
with the dispatch code before and after `eb263df`. For the fixed
node comparison pass only `--case 100_0_3_w --case 100_0_4_w`
with `--node-limit 35000 --time-limit 5 --instructions`.

### Screening two additional hours

After the eight priced hours, the final search checks whether
the remaining generators can supply the next two selected loads.
These hours keep their original market prices. A shortfall in
either rules out that branch without evaluating a conditional
dispatch. The preliminary search still uses seven loads.

[Five alternating pairs](results/climb/commitment-support.tsv)
at one second on each of ten models reduced the median of the
model medians from 28.96 to 17.74 ppm. Total open cost fell by
423.18 to 430.94 per round, with a median reduction of 428.45.
The median of median times rose from 558 to 581 ms. Both builds
closed 15/50 gaps and passed 10/50 strict comparisons. Among the
50 bounds, 21 gained more than 1e-7 and four fell by up to 6.65.
Five other gains were at the last binary digit.

Every round saved 121.82790 on `100_0_3_w` and raised its bound
by 258.43239. Five pairs with the same 100,000 nodes and a
five-second limit repeated both gains. The open cost fell from
664.63 to 284.37. The additional work raised median time from
607.45 to 699.18 ms, with a paired increase of 15.35% and 12.90%
more instructions. The [new point](results/climb/commitment-points/support/100_0_3_w.point.gz)
is separate from the earlier repair. Its [exact decimal replay](results/climb/commitment-support-primal.tsv)
keeps all 2,400 switches and moves the remaining coordinates by
at most 3.48e-14. The cost of 16,139,865.74305644 is 6.83240
below the published reference. The optimality gap remains open.

The cost gain did not repeat after reordering. In the 30 permuted
pairs, all costs tied, ten bounds rose and seven fell. The median
gap for shuffle 317602 increased from 44.729 to 44.757 ppm even
though the sum of open costs fell by 167.63. At two nodes and
separately at 50 ms, costs and bounds matched. All 370 points
were feasible on time. The 198 node limits and 124 time limits
remain in the results.

Compare `489ba04` to its parent with the [seven-hour commands](#seven-peak-hours-in-unit-commitment).
For the fixed comparison select `--case 100_0_3_w --node-limit 100000
--time-limit 5 --instructions`. To rebuild and then independently
check the exact point, use the same cached CBF as the benchmark.

```sh
mise exec -- python3 scripts/check_commitment_points.py --case 100_0_3_w \
  --points benchmarks/results/climb/commitment-points/support --emit "$points"
mise exec -- python3 scripts/check_commitment_points.py --case 100_0_3_w \
  --replay "$points"
```

## Assigning jobs to proportional loads

On `mad` the [one-second comparison](results/climb/mad-search.tsv)
went from 25 timeouts to 25 checked optima. The assignments agree
with an [independent proof](results/climb/mad-proof.tsv) for both
the archive decimals and their binary64 values. The published
objective of 0.0268 passed the original check.

| Metric across five orders and five rounds | Before | With load covers |
| --- | ---: | ---: |
| Median first feasible point | 1.476 ms | 2.769 ms |
| Median objective | 0.3544 | 0.0268 |
| Median lower bound | 0 | 0.0268 |
| Median nodes | 20,235 | 0 |
| Median solve time | 1,000.66 ms | 3.600 ms |
| Median peak memory | 14.34 MiB | 7.27 MiB |
| Largest point violation | 6.35e-16 | 2.17e-19 |

The new calls took 3.235 to 8.267 ms with gaps of 1.04e-14.
The first point arrived later at the median. One other CPU
benchmark ran during this comparison. The timed-out baseline
solutions cost 0.2374 to 0.4268. All had a zero lower bound.

### Why there is exactly one best assignment

Each of 20 jobs goes to one of ten bins. Its load depends on the
chosen bin. In hundredths of load let `q[i]` be the amount sent to
bin `i`, `S` their sum and `k[i]` the desired percentage. The cost
in ten-thousandths is the sum of `abs(100 q[i] − k[i] S)`, up to
input rounding. The signed differences sum to zero. At total cost
at most 268 each magnitude is at most 134.

[The proof script](../scripts/prove_proportions.py) reads the pinned
archive directly. For each bin and load it tabulates possible job
counts under that bin's capacity. It first allows jobs to appear in
more than one bin, requiring only that both loads and counts add
up correctly. This leaves 75 possible totals and 223 load vectors.
Requiring disjoint subsets that cover all 20 jobs leaves one assignment.

All other assignments cost at least 269 on the integer scale. For
each job, take the largest sum of absolute coefficient discrepancies
over its possible destinations. The sum over jobs bounds the effect of
input rounding by 2.41e-15 in the original objective. This separates
the winner from every alternative on both sets of coefficients.
Evaluating the slacks as fractions gives 0.02680000000000018 for the
decimal model and 0.02680000000000016 for the binary64 model.
Separate exports at one and 100,000 nodes matched all 200 switches.
Their largest binary64 row error was 2⁻⁶².

### Generated proportional assignments

The solver infers the proportions and load unit from the assignment
and deviation rows. It charges the discrepancies of all coefficients
to the lower bound. For each candidate total it prices the remaining
number of jobs before testing disjoint sets. It checks every proposed
point against the original rows. When the number of placements is at
most 65,536, enumeration can finish even if the best load is far from
its target. An interruption of this enumeration leaves a zero lower
bound.

[The transfer panel](results/climb/proportions-transfer.tsv) used 48
new cases per family, three orders, five rotating rounds and a one-second
budget per call. The small panel has four to seven jobs and an exhaustive
oracle. For ten to twenty jobs, each total is odd by construction. The
checker minimizes the rounding loss over all odd residues and evaluates
a feasible assignment attaining that lower bound.

| Panel and node cap | Before | Load covers | With small enumeration |
| --- | ---: | ---: | ---: |
| Small, 1 | 90/720 | 330/720 | 720/720 |
| Small, 100,000 | 720/720 | 720/720 | 720/720 |
| Odd totals, 1 | 0/720 | — | 720/720 |

All 5,760 calls returned checked points. All final costs matched the
exact optima, with zero row violations. Small complete runs visited
61,640, 29,795 and zero nodes respectively. Median total solve time
per 144-call round fell from 528 to 355 to 37 ms. On odd totals it
fell from 343 to 149 ms at one node. First points there took longer
in 663/720 pairs, with the median rising from 0.312 to 0.680 ms.

For replay, build `jkopt` in release mode with `direct,threads`.
Set `before` to `d4b076d`, `covers` to `2ca6656` and `small` to
`1534beb`. The measured candidates used the corresponding search
patches on `1097f23` before formatting. The small panel numbers
builds 0, 1 and 2 in this order. The odd-total panel uses 0 and 1 for
the endpoints. Comma-separated rounds, positions, times and memory
retain their matching order when other fields repeat.

```sh
mise exec -- python3 scripts/prove_proportions.py
mise exec -- python3 scripts/test_prove_proportions.py
mise exec -- uv run --no-project scripts/test_check_proportions.py
for order in original reverse 591420 591421 591422
do
  set --
  if [ "$order" != original ]
  then
    set -- --row-order "$order" --column-order "$order"
  fi
  mise exec -- uv run --no-project scripts/compare_miplib.py "$small" \
    --baseline "$before" --seconds 1 --rounds 5 --baseline-stats --search-stats \
    --exact-points --names mad "$@" > "mad-$order.tsv"
done
mise exec -- uv run --no-project scripts/check_proportions.py \
  "$before" "$covers" "$small" --suite small --seed 914000 --count 48 \
  --rounds 5 --orders original reverse 721900 --nodes 1 100000 > small.tsv
mise exec -- uv run --no-project scripts/check_proportions.py \
  "$before" "$small" --suite rounding --seed 914100 --count 48 \
  --rounds 5 --orders original reverse 721900 --nodes 1 > rounding.tsv
```

## Fourth unit-commitment closure

`100_0_5_w` first reached the 1e-6 gap target with a change to the
price calculation. Five one-second calls closed at 100,000 nodes with
a gap of 0.859 parts per million. Checking individual capacity offers
then closed all five at 58,286 nodes with an absolute cost difference
of 0.00001402, in 577 ms at the median (570–616). A repeat with three
different column orders went from 10/15 closures to 15/15. All
15 still failed the published objective test.

The [point replay](results/climb/commitment-conditional-points.tsv)
uses exact fractions for the archived decimal data. It preserves all
2,400 switches in each of two new schedules and moves continuous
coordinates by at most 3.78e-14. Rechecking the two resulting vectors
without further repairs passed all 87,276 rows.

| Point | Exact replay cost, rounded for display | Cost minus reference |
| --- | ---: | ---: |
| [100_0_3_w](results/climb/commitment-points/conditional/100_0_3_w.point.gz) | 16,139,865.74083716 | −6.83461919 |
| [100_0_5_w](results/climb/commitment-points/conditional/100_0_5_w.point.gz) | 17,251,477.32484544 | −35.38337910 |

These are feasible costs. The solver bounds are separate. The first
case remains open. On the second the reference error exceeds 1e-6,
even though the reported gap meets 1e-6.

### Which change closed the gap

The [paired records](results/climb/commitment-conditional.tsv) cover
1,250 on-time feasible points. Each row below compares adjacent builds
in five alternating rounds on the ten original inputs, at one second
and 100,000 nodes. The gap is the median of the ten model medians in
parts per million. The cost reduction is the median change in the sum
of incumbent minus bound per round. Each comparison starts a new set
of runs. The previous row's final times and gaps need not repeat.

| Change | Gap before → after | Open cost removed | Closed before → after | Timeouts before → after |
| --- | ---: | ---: | ---: | ---: |
| Weight by capacity change | 21.41 → 17.74 | 700.77 | 15 → 15 | 14 → 18 |
| Price binding ramps together | 14.57 → 11.68 | 151.22 | 15 → 20 | 19 → 15 |
| Condition on each capacity vector | 9.58 → 8.75 | 919.55 | 20 → 20 | 5 → 7 |

- `2dc9eca` allocates a generator's surcharge in proportion to each
  hourly premium times the square root of the absolute change from
  its cheapest capacity. Only the complete search uses these weights.
  31 bounds rose and one fell by 14.71. The three column orders had
  21 stronger bounds and no losses across 30 pairs.
- `67f5a21` solves a damped Newton system to propose prices for fixed
  switches. When adjacent outputs are separated by a binding ramp,
  they move together. A block with a fixed output cannot move. Each
  free block contributes its supply slope divided by its length to
  the corresponding square in the response matrix. Only the original
  tangents certify a bound. All 50 costs fell. At changes above 1e-7,
  33 bounds rose and four fell by up to 17.28. One reordered cost rose
  by 0.002582. The two reordered bound losses reached 150.70.
- `6d150c4` keeps the [shifted demand bound](#tightening-the-limit-for-each-generator)
  for each capacity vector even when the complete search fits in
  memory. It drops a schedule if this bound plus that schedule's
  extra cost reaches the cutoff. All 50 costs held, 35 bounds rose
  and none fell. Among 30 reordered pairs, four costs fell, 18 bounds
  rose and three fell by up to 142.37.

All three one-second comparisons retained ten strict passes per 50
and six per 30 reordered calls. At two nodes the results were identical.
At 50 ms the three changes gave three, one and two cheaper schedules,
respectively, and two, zero and two dearer ones. No lower bound changed.
Matched node caps of 212 and 213 also retained all objectives and bounds.
They test startup work limits. A wall clock can interrupt a different step.

### Work needed for the two larger schedules

Five more pairs per stage used a five-second ceiling. `100_0_3_w` hit
100,000 nodes throughout. Its remaining cost was 284.37, 78.36, 72.63
and 49.86 in sequence. Paired instruction changes were +15.48%,
−5.83% and +0.65%. On `100_0_5_w` the differences were 156.59,
36.75, 14.81 and 0.00001402. Instruction changes were +2.02%,
−6.62% and −4.98%. The last comparison includes the earlier stop.
A separate CPU benchmark overlapped part of the first two comparisons.
The table retains all 595 node limits, 449 time limits and 206
closures. Across both sides and all budgets, 96 calls passed the
strict reference test.

Repeat the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
for each change against its parent. Select `--case 100_0_3_w --case
100_0_5_w --time-limit 5 --node-limit 100000 --instructions` for the
longer runs. Repeat just `100_0_5_w` at one second with each of
`--column-order reverse`, `--column-order 317601` and `--column-order
317602` for the last comparison. The additional startup studies
compare `2dc9eca` and `6d150c4` separately against `489ba04`.

```sh
mise exec -- python3 scripts/check_commitment_points.py \
  --case 100_0_3_w --case 100_0_5_w \
  --points benchmarks/results/climb/commitment-points/conditional --emit "$scratch"
mise exec -- python3 scripts/check_commitment_points.py \
  --case 100_0_3_w --case 100_0_5_w --replay "$scratch"
```

### Checking each conditional lower bound

The [capacity replay](results/climb/commitment-capacity-limits.tsv)
at `6d150c4` checks each offer before taking the minimum over a
generator. It recalculates the shifted demand and the lowest
permitted cost on each input curve using fractions. Both cost
bounds are capped at the search target since reaching it already
rules out the offer. Changing an active claim by one binary64
step above its exact value fails the small control.

| Input | Charge sums | Generator limits | Conditional bounds | Curve queries |
| --- | ---: | ---: | ---: | ---: |
| Six original schedules | 52,432 | 400 | 33,376 | 332,754 |
| Three further orders of `100_0_5_w` | 13,325 | 300 | 6,853 | 68,530 |

Every bound passed. The smallest margin on a generator limit was
6.32e-9. All nine points were feasible. Two matched the reference
and closed their gaps. The [fourth closure](#fourth-unit-commitment-closure)
has a lower cost than its reference in all four orders.

For this check apply only the conditional trace to `6d150c4`
in a clean checkout and use the updated scripts.

```sh
git apply --unidiff-zero "$results/trace-conditional.patch"
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project "$scripts/check_dispatch_offers.py" "$instrumented" \
  --conditional --case 100_0_5_w --case 100_0_3_w --case 50_0_4_w \
  --case 50_0_2_w --case 50_0_3_w --case 50_0_5_w
mise exec -- uv run --no-project "$scripts/check_dispatch_offers.py" "$instrumented" \
  --conditional --case 100_0_5_w --order reverse --order 317601 --order 317602
```

## Storing only the original sparse inputs

If the [packed rows](#reusing-sparse-factor-storage) exceed the available
workspace, `1cef4c6` tries four bytes per predecessor plus four per
original off-diagonal entry. A bit distinguishes original coefficients
from fill. Nine bits locate each update within its column. The plan
requires at most 512 off-diagonal positions in each column. If either
limit fails, the ordinary factorization remains available. The smaller
index can fit in the planned workspace while still using more physical
memory than the previous fallback.

[Generated inputs](results/climb/cone-compact-fill.tsv) used the
same block systems as the [previous study](#generated-sparse-factors).
All 40 calls at 1e-8 and four seconds verified. Widths 48 and 64
both needed 14 steps on each side. All ten of their paired times fell.

| Width | Median seconds | Paired time | Instructions | Median peak RSS, MB |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 0.423 → 0.418 | +1.05% | +0.24% | 304.1 → 304.1 |
| 48 | 0.602 → 0.505 | −16.13% | −8.09% | 313.5 → 347.8 |
| 64 | 0.703 → 0.558 | −20.64% | −9.96% | 324.9 → 335.8 |
| 80 | 1.301 → 1.294 | −0.43% | −0.01% | 339.5 → 339.5 |

The ratio of the two medians can differ from the median paired ratio.
At half a second and 1e-6 the checked count rose from 5/20 to 7/20.
Both extra answers came at width 48. At 1e-8, exploratory limits of
0.75 s for width 48 and 0.85 s for width 64 each gave two successes in
five attempts, up from zero. The median overrun for width 64 increased
from 2.19 to 22.09 ms. Neither change establishes reliable coverage at
those budgets. The table retains all 44 time limits across 128 calls.

[Public controls](results/climb/cone-compact-public.tsv) include
114 verified answers and 20 time limits. With 12 seconds, all 30
confirmation calls on the prism, shear wall and `joint_FC_5` passed.
The shared numerical code changed even where the original storage
still fit. Paired time on the prism and `joint_FC_5` fell 3.77% and
5.68% respectively. At half a second the shear wall and `qssp90`
still passed all five rounds and the prism and `joint_FC_5` passed
none. One unfinished prism gap rose from 0.288 to 0.618.

The shear wall slowed slightly. In 15 extra alternating pairs starting
in the opposite order, all 30 answers passed the half-second check.
Twelve pairs took longer. Median paired time rose 1.81% and instructions
0.71%. Five more pairs at 12 seconds also passed with a 2.09% median
paired time increase.

For isolated builds add `1cef4c6` to `paired-columns` from the
[earlier comparison](#generated-sparse-factors). The pilot and
confirmation records keep their separate series names. Use the same
case list and command with `--time-limit 12` for the longer public
controls, selecting only the prism, shear wall and `joint_FC_5`.

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$paired" "$compact" --fill 32 48 64 80 --rounds 5 --time-limit 4 --counters
mise exec -- uv run --no-project scripts/compare_affine_socp.py \
  "$paired" "$compact" --fill 32 48 64 80 --rounds 5 \
  --time-limit 0.5 --tolerance 1e-6 --counters
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$paired" "$compact" --rounds 5 --time-limit 0.5 \
  --only db-plane-strain-prism db-shear-wall qssp90 joint_FC_5 --counters
```

## Rechecking 41 cone models at half a second

The [five paired rounds](results/climb/cone-integration.tsv) used the
automatic CPU solver at 1e-6 with `direct,threads`. Each round verified
30/41 at `1c9a633` and 31/41 at `623553b`. All five additional passes
came from `db-shear-wall`, which finished in a median 298 ms. There
were no lost passes or rejected optimality claims. The 150 jointly
verified pairs had identical primal, cone, dual and gap scores.
On that subset the median paired change in total solve time was
+1.05% and instructions changed by +0.017%.

The median shifted geometric mean with a ten-second shift and
failures charged at the limit fell from 165.43 to 160.66 ms. The
prism, both yield-line models, all five `joint_FC` models, `nql180`
and `qssp180` still timed out every time. The 55 and 50 timeouts
on the two sides overran by a median 16.66 and 8.79 ms respectively.
Worst overruns were 86.91 and 48.61 ms. The largest peak RSS in
each panel rose from 495.1 MB on `joint_FC_5` to 668.4 MB on
`joint_FC_12`. In the 50 pairs that timed out on both sides, the
unfinished dual error increased 30 times and fell 15 times.
A zero gap alone cannot verify a partial point.

### Integrating the fallback changes

The other series use `d4b076d` as the earlier build. This comparison
includes multiple changes through `623553b`. The [compact map](#storing-only-the-original-sparse-inputs)
is a subsequent experiment. For `joint_FC_5` at 15 seconds, all
ten points verified. The median fell from 8.350 to 5.853 s.
The candidate took less time in every pair. Median paired changes
were −29.08% in time, −31.68% in instructions and +1.07% in
peak memory. It used 85 steps instead of 88. The gap increased
from 4.92e-7 to 5.28e-7 and the dual error fell from 2.76e-9 to
2.73e-9. At 7.5 seconds the result was zero passes versus five.
The candidate took 6.234–6.500 s.

One additional pair per `joint_FC` input at 15 seconds passed all
ten checks. The sum of times fell from 43.23 to 31.27 seconds.
Steps rose from 422 to 427. The gap increased on three of five
inputs, reaching 9.92e-7 on `joint_FC_8`. The prism and shear wall
each passed all five pairs at 12 seconds. The prism median fell
from 1.294 to 1.124 s, and the shear-wall median fell from 327
to 317 ms.

The `loaded-short` series ran under heavy contention. All 40
half-second calls timed out. On `joint_FC_5` the medians were
973 and 512 ms. With the other experiments paused, the `short`
series verified all 20 shear-wall and `qssp90` points. The prism
and `joint_FC_5` still missed every deadline. Median elapsed time
on `joint_FC_5` was then 541 and 505 ms. The data retains both
runs separately.

Build the CBLIB benchmark at each revision with the [earlier
commands](#generated-sparse-factors). The first command below
reproduces the full comparison. For `short` use `previous` as the
first binary, select the four named inputs and keep the half-second
limit. For `reserve` and `work` select `joint_FC_5` and use 7.5
and 15 seconds respectively. For `medium` select just the prism
and shear wall at 12 seconds.

```sh
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$start" "$integrated" --rounds 5 --time-limit .5 --counters
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$previous" "$integrated" --rounds 1 --time-limit 15 \
  --only joint_FC_5 joint_FC_7 joint_FC_8 joint_FC_9 joint_FC_12 --counters
```

## Row prices and early HSD refinement

The earlier `held-768-6-3` miss passed each KKT check at 1e-4.
Small row errors matter more when their dual prices are high.
At a converged point, `e650c33` sums the absolute price times the
violation of each original row. It divides by the larger of one
and the absolute primal objective. Before one iteration per row,
the threshold for trying a basis is the tolerance times the row
count divided by active iterations. The pivot reserve still applies.

[The paired runs](results/climb/hsd-priced-residuals.tsv) used the
HSD implementations at `bba2084` and `e650c33`. All 1,330 checks
passed after the change, up from 1,314. Eight distinct points
changed. The six that missed the reference and the two already
within tolerance all reached the exact objective. No reported
primal error, dual error, gap or objective discrepancy increased.
`held-768-6-3` took 1,326 steps instead of 600 and used 7.30%
more instructions. Netlib retained the same steps and scores at
both tolerances.

Two additional panels each covered 60 problems. In `assorted`,
extra columns supplement a signed chain. The `forest` panel uses
independent trees of 32 rows with up to 64 additional columns.
Back substitution gives the row prices. Each extra column has
a reduced cost of the sign required for its bound at zero.
Across three rounds at 1e-4, distinct reference matches rose
from 59 to 60 and from 56 to 60. Median paired changes in total
instructions were +0.16% and +1.19%. Both builds passed all
120 at 1e-8. These runs measure accuracy and work.

[The proof controls](results/climb/hsd-priced-proofs.tsv) retained
161 of 163 successes at three seconds. Both builds timed out on
`balanced-12` and `balanced-16`. During the
[separate archive replay](results/climb/hsd-priced-archive.tsv)
under mixed load, three-second exact checks fell from 113 to 111
and matching labels from 110 to 108. After 30-second retries both
had 127 fraction-verified proofs with identical witness digests
and 124 matching labels. Five more alternating pairs on each
split passed 20/20 at three seconds. `neos-1354092_if` always
took 77,804 steps and 2.790–2.808 s. `neos-4409277-trave_if`
took 4,096 steps and 1.145–1.158 s. The first attempts remain
in the archive table.

Use the same `direct,threads` workers and replay commands as
[above](#combined-hsd-changes-on-new-inputs). For the new panels
use the generator at `9fbbfef` or later.

```sh
for panel in assorted forest
do
  mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
    "$before" "$after" --panel "$panel" --rounds 3 --instructions
done
```

## Equipment renewal under a spending limit

Two classes of equipment meet a common load for 15 periods.
The first has its own minimum and the second has a maximum.
A unit can be kept for up to seven ages. Purchase, setup,
maintenance and resale affect that period's spending limit.
The objective charges for unmet demand. The second class
has the cheaper shortage price.

### An independent optimum check

[The checker](../scripts/prove_renewals.py) reads the original
MPS files from the `miplib` and `transfer` caches and verifies
their digests. For each [export](results/climb/renewal-points/)
it checks all 524 integer values, variable bounds and 342 rows
with fractions. It repeats the checks with the decimal tokens
converted to binary64 first, keeping the resulting fractions
exact. These are the [four results](results/climb/renewal-proof.tsv).

| Model | Decimal optimum | Binary64 input optimum |
| --- | ---: | ---: |
| `neos-2657525-crna` | 452687 / 250000 | 8350601234495355763 / 4611686018427387904 |
| `neos-2652786-brda` | 11981249 / 2500000 | 345335990603732023 / 72057594037927936 |

The decimal values are 1.810748 and 4.7924996. The catalog prints
4.792499599999999 for the second model. Both pass the original
reference check. The binary64 costs above use the rounded input
coefficients and an exact sum of products.

For the lower bound the checker converts each spending row to
integers using its own common denominator. It enumerates affordable
purchases and retirements, tests both allowed first-class shortages
and takes the smallest feasible second-class shortage. It drops
later upper bounds on retention and resale. Since costs are
nonnegative, it can discard partial plans that already cost as
much as the exported point.

For two surviving plans, count the units in each class up to
each age. If one plan has at least as many at every threshold,
each unit of the other plan can be paired with one as young or
younger. The checker verifies that older units never cost less
to maintain or earn more on resale. The younger inventory can
match the same future decisions and sell any surplus. If it
also costs no more so far, the other plan can be dropped.

The checker intersects sets of earlier plans that meet the age
thresholds. For each precision, it considered 1,714,676 transitions
on `crna` and 336,983 on `brda`. Neither final set contains a
cheaper plan. The columns `transitions`, `distinct` and `retained`
give counts by period before the cost check, after merging equal
stocks below the cutoff and after comparing ages. An initial
independent CP-SAT cutoff experiment was inconclusive on both
inputs at ten seconds and with linear relaxations at 30 seconds.

```sh
mise exec -- python3 scripts/prove_renewals.py
mise exec -- python3 scripts/test_prove_renewals.py
```

### When the first renewal plan arrives

The one-second [comparison](results/climb/renewal-search.tsv)
uses the original MPS order, its reverse and permutations 827601
through 827603 of both axes. Each order has five alternating pairs
on one thread at `1e-8` with release `direct,threads` workers.
Both public inputs guided development. `combined` starts at
`1c9a633` and ends with all four renewal changes on `1534beb`.
Missing points stay missing in the first-point medians.

| Input | Feasible by one second | Proved by one second | Median first point, ms | Final solve, ms, median [range] |
| --- | ---: | ---: | ---: | ---: |
| `neos-2657525-crna` | 10 → 25 | 0 → 25 | 3.712 → 0.697 | 5.365 [4.928, 6.533] |
| `neos-2652786-brda` | 20 → 25 | 0 → 25 | 2.872 → 0.462 | 1.769 [1.612, 2.029] |

All 50 baseline calls reached the time limit. Every comparable
cost improved. A point arrived later in five `brda` pairs.
At 40 ms (`short`), coverage rose from 25 to 50 points and from
zero to 50 proofs. Every exported point had zero violation when
checked on the original rows using exact binary64 values.

The individual rows below compare consecutive changes. Each cell
reports median solve time across 25 calls, in milliseconds.

| Series | Change | `crna` | `brda` |
| --- | --- | ---: | ---: |
| `initial` | Track stocks by class and age, discard dominated histories | limit → 20.013 | limit → 3.690 |
| `cached` | Reuse the highest remaining budget for the same retained units | 19.579 → 8.486 | 3.533 → 2.989 |
| `lazy` | Allocate the index for reachable inventories 32 entries at a time | 7.661 → 4.412 | 2.760 → 1.374 |
| `reserve` | Complete a small set of promising plans before finishing the proof | 4.453 → 5.010 | 1.396 → 1.656 |

Caching raised median peak memory from 5.22 to 6.02 MiB on
`crna` and 5.12 to 5.52 MiB on `brda`. Allocating on demand
won all 50 time pairs and lowered both memory medians. A dense
index needed about 58 MiB in a pilot. The last change buys an
earlier point at a cost of 12.4% and 18.2% more solve time in
the median pair. Median first point time fell from 4.318 to
0.667 ms and from 1.254 to 0.438 ms respectively.

When a period has at least 32 surviving inventories, the solver
tries finishing the plan once using at most 16 parents per
period. It ranks parents by cost so far, breaking ties by resale
value. Only a completion that passes the original constraints
counts. The full search resumes at the same period and uses only
complete levels to raise the lower bound. Keeping the original
quarter-budget limit (`early5`) lost all 18 previous `brda` proofs
at 5 ms. Allowing three quarters after validation gave these
separate repeats on the same models.

| Solver limit | Valid points before → after | Verified optima before → after |
| ---: | ---: | ---: |
| 5 ms | 11 → 50 | 6 → 25 |
| 10 ms | 25 → 50 | 25 → 50 |
| 20 ms | 49 → 50 | 48 → 50 |
| 40 ms | 50 → 50 | 50 → 50 |

### Renewals on fresh demand and price sequences

[Generated trials](results/climb/renewal-generated.tsv) use an
[exhaustive reference](../scripts/check_renewals.py) that merges
only identical inventories. The unseen split reserves 32 seeds
per family starting at 972300, 972400 and 972500 respectively.
Each seed has three orders and five rounds at each node limit.
Each build returned 1,440 feasible points at each limit, with no
timeouts, late answers or violations.

| Family | One-node proofs | Cheaper one-node points | Nodes at 100,000 | Median full solve, ms |
| --- | ---: | ---: | ---: | ---: |
| Small | 5 → 480 | 445 | 152,965 → 0 | 2.644 → 0.132 |
| Longer | 10 → 480 | 455 | 499,005 → 0 | 19.531 → 0.162 |
| Capped | 5 → 480 | 270 | 84,240 → 0 | 2.594 → 0.169 |

The remaining one-node costs tied. At 100,000 nodes, both builds
proved all 1,440 costs. The new build found the first point and
finished solving earlier in all 1,440 pairs. Some process times
rose. For example, 30 of the 480 capped one-node processes took
longer, including startup and export.

`train22` compares the pre-renewal worker (`1097f23` with the
proportional-assignment changes) with `5150cc4`. `train51` adds
`c09f846`. Each used seeds 971501 to 971512 and one round.
`train180` rotates the two renewal workers with `9461094`.
`train181` and `train182` compare that third worker with `early`
and `reserve` (`a29a3e3`), respectively. `unseen` compares the
pre-renewal worker with `reserve`. The last four series use five
rounds. Build indices start at zero. For identical answers the
last six columns group measurements in corresponding round order,
retaining 14,184 calls.

```sh
mise exec -- uv run --no-project scripts/compare_miplib.py "$after" \
  --baseline "$before" --manifest benchmarks/miplib.tsv \
  --names neos-2657525-crna --seconds 1 --rounds 5 \
  --search-stats --baseline-stats --exact-points
mise exec -- uv run --no-project scripts/check_renewals.py "$before" "$after" \
  --suite small --seed 972300 --count 32 --rounds 5 \
  --nodes 1 100000 --orders original reverse 811299
```

Repeat with `benchmarks/transfer.tsv` for `neos-2652786-brda`.
Set `--row-order` and `--column-order` to the same value to
repeat each permutation.

## Production with a setup charge

### Independent bound on 300 periods

On `supportcase20` the [exported schedule](results/climb/lot-point.tsv)
produces 15,107 units. The 66 starts cost 26,400 and storage costs
19,192, for a total of 45,592. The largest lot is 361 units and
the most stock carried is 261. [The checker](../scripts/prove_lots.py)
verifies the input digest, objective, 903 variables and 903 constraints
with integer arithmetic. The data and exported values are exactly
representable in binary64.

Dropping production and storage ceilings gives a lower bound. Keep
the requirement to open a period before producing in it. For fixed
opening dates each demand can be supplied on the last open date up
to that demand. Moving production later only saves storage, and
any terminal surplus can be removed. This argument also covers
continuous production. The best cost through period `t` is therefore
the minimum over starts `s` of the best cost through `s−1`, one
setup for positive demand in `s..t` and the sum of `(j−s) demand[j]`
over those periods. A range of zero demand can be skipped for free.

The [prefix bounds](results/climb/lot-proof.tsv) end at 45,592
after checking 45,150 intervals. `last_start` belongs to the
relaxed prefix. The remaining columns describe the actual
capacitated schedule, which attains the same final cost.
No reference objective enters the calculation.

```sh
mise exec -- python3 scripts/prove_lots.py
mise exec -- python3 scripts/test_prove_lots.py
```

### Inventory proofs before branching

In [100 public calls](results/climb/lot-search.tsv) the CPU used
the [production path](lots.md#path-solver-limits) after expanding
cumulative balances. This change closed `supportcase20` at 45,592
with zero original violation in all 25 pairs against `1c9a633`.
The baseline timed out 25 times with median cost 90,404, lower
bound 10,743.35 and gap 88.12%. The first point moved from 5.83
to 0.97 ms, median solve time from 1,000.83 to 0.97 ms, median
process time from 1,011.69 to 11.32 ms and median peak memory
from 30.03 to 7.03 MiB. The 25 development pairs against only the
wide-stock change also went from 25 timeouts to 25 proofs.

Each comparison alternated workers five times per order with a
one-second budget. Both axes used original order, reverse or seeds
619101 through 619103. The builds used `direct,threads`. For these
tests `lot0` uses `9461094`, `lot1` adds the wide moving minimum
(`ac2d113`), and `lot2` adds cumulative balances (`4d1c61c`).
The development series compares `lot1` with `lot2` and the
cumulative series compares the starting revision with `lot2`.

The [generated table](results/climb/lot-generated.tsv) includes
3,264 development calls and 8,640 validation calls. Validation
used 24 new seeds per family, three orders, five rotating rounds,
two node caps and three workers. The independent oracle prices
all pairs of adjacent stock levels. Each of the 8,640 points
passed the original checks. At the one-node cap the new path
proved all 1,440 optima, up from 375. At 100,000 nodes all three
workers proved every optimum. Total nodes fell from 25,545 to
zero. The narrow controls got slower in 349 of 360 full pairs.

| Fresh cases | One-node proofs before | Wide only | Both changes | Full median before | Full median after |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow | 360 | 360 | 360 | 18.73 µs | 23.52 µs |
| Wide | 0 | 360 | 360 | 799.50 µs | 35.31 µs |
| Cumulative | 15 | 15 | 360 | 3,170.98 µs | 27.15 µs |
| Cumulative and wide | 0 | 0 | 360 | 2,233.48 µs | 40.75 µs |

For `unseen` the three workers are `lot0`, `lot1` and `lot2`
with the four deadline fixes and the early renewal schedule.
The development series `train0` uses `lot0` alone, `train1` and
`sizes1` use `lot0` and `lot1`, and `train2` and `sizes2` use
`lot1` and `lot2`. Comma-separated timing fields follow the
round and position lists in each row. The compact table expands
back to all 11,904 original records. No GPU limits changed.

```sh
mise exec -- uv run --no-project scripts/compare_miplib.py "$lot2" \
  --baseline "$before" --manifest benchmarks/transfer.tsv --names supportcase20 \
  --seconds 1 --rounds 5 --baseline-stats --exact-points
mise exec -- uv run --no-project scripts/check_lot_flows.py "$lot0" "$lot1" "$after" \
  --suite narrow --seed 619500 --count 24 --orders original reverse 942311 \
  --nodes 1 100000 --rounds 5
```

Repeat with `wide`, `cumulative` and `combined` at seeds 619600,
619700 and 619800, respectively.

## Skipping equivalent capacity choices

When every remaining schedule of a generator offers the same
capacity in each projected hour, the projected cost split assigns
none of its extra fee to those hours. A change from the cheapest
schedule still has to pay at least the second offer's extra fee.
If every remaining generator has that property and even the
smallest such fee would reach the cutoff, only the cheapest
completion needs a dispatch check.

The [paired records](results/climb/commitment-uniform.tsv) include
430 calls for this change (`tail`, `6d150c4` to `328e086`) and
470 for a rejected follow-up (`grouped`). All 900 schedules passed
the point checks on time. There were 138 numerical closures, 74
strict matches, 465 node limits and 297 time limits.

On the original ten cases at one second, `tail` kept all 50 costs.
Of the lower bounds, 23 improved, 25 tied and two worsened on
`100_0_1_w` by 6.46 and 1.80. Four cases closed in each round and
two passed the reference test. The median of ten median gaps fell
from 8.200 to 7.145 parts per million. Median call time rose from
590 to 615 ms. In five pairs with a five-second ceiling and the
same 100,000 nodes, `100_0_3_w` had 17.27 open cost, down from
49.86. At 50 ms one cost improved. At two nodes all costs and
bounds tied.

The reverse order and permutations 317601 and 317602 gave 15
stronger bounds and two weaker ones in 30 one-second pairs. One
cost rose by 88.87 on `100_0_4_w` with 317602. At the five-second
ceiling that cost tied in all five pairs and its bound improved
by 1.90. Both measurements remain in the table.

### Why the fifth closure was rejected

Using capacity-sensitive weights for the earlier grouped filter
closed `100_0_3_w` in all five original trials at 93,121 nodes,
median 761 ms. All three reordered trials missed that limit. The
five-second controls also showed a repeatable loss at matched
work. The `100_0_2_w` bound weakened by 11.10 and on `50_0_4_w`
with 317602 the cost rose by 146.76 while the bound fell by
333.34 in all five pairs. The stronger median alone hid those
losses. The [experiment](results/climb/rejected-grouped.patch)
can be replayed with `git apply --unidiff-zero` at `328e086`.

Use the [seven-hour commands](#seven-peak-hours-in-unit-commitment)
for each pair. The fixed controls use `--time-limit 5 --node-limit
100000`. The `loss-seed` series also uses `--column-order 317602`.

## Proving conflicts with cancelling prices

A cycle of inequalities can have a positive weighted sum that
cancels every column and contradicts the right-hand sides. With
free columns even a tiny uncancelled coefficient makes that
combination insufficient as a proof. Two changes recovered all
78 [generated conflicts](results/climb/hsd-ratio-proofs.tsv) in
three seconds apiece.

| Independent exact replays | Before | Common scale | Later phase one |
| --- | ---: | ---: | ---: |
| Six weighted cycles | 4 | 6 | 6 |
| Other generated conflicts and unbounded LPs | 128 | 128 | 128 |
| Netlib conflicts | 29 | 29 | 29 |
| Dependency graphs | 8 | 38 | 42 |
| New graphs with different weights, sizes and edges | 13 | 31 | 36 |

The baseline includes the [earlier row price change](#row-prices-and-early-hsd-refinement).
After the 64 direct multipliers, `328aee4` tries one additional
scale computed from the component ratios, capped at 2²⁴.
The original model checks the resulting vector. In three pairs,
`balanced-12` went from a timeout after 29–31 million steps to
411 steps. `balanced-16` went from a timeout after 24–26 million
steps to 415 steps.

The remaining graph misses all had zero objective. A finite
candidate could precede a restart with zero homogeneous scale.
`1d0ca1a` permits the existing single feasibility search when
both the current and restart scales are zero and the certificate
signal is strong. The total step and time budgets still apply.

Across the two graph panels the first build also returned 37
timeouts and [20 numerical optima](results/climb/hsd-ratio-approx.tsv).
All 20 met the requested relative KKT tolerance of 1e-4. Their
unscaled primal norms, using exact binary64 products before
taking the norm, were 0.103 to 1.186. Only strictly separating
witnesses count in the table. To check for false positives, the
generator moves one row to equality or gives it 2⁻²² slack.
All 246 exported graph witnesses across both paired comparisons
failed on both feasible alternatives. All 1,248 runs on these
alternatives passed at 1e-4 or 1e-8 with identical paired points.

Across the other 953 feasible LPs, the [7,624 calls](results/climb/hsd-ratio-points.tsv)
matched on status, iterations, objective, residuals and every
exported coordinate at both targets. The two comparisons each
changed total retired instructions by less than 0.011% per target.
Repeating the middle worker changed them by over 0.06%. This
does not establish a timing improvement.

The separate 127-case archive gave the same 113 exact replays
and 110 reference matches at three seconds in each build.
After 14 retries at 30 seconds, all 127 exact witnesses matched
byte for byte across the cumulative pair, with 124 reference
matches. The [three input precision disagreements](hsd-exact.md#decimal-unboundedness)
remain. Counts here distinguish exact certificate validity,
elapsed time and agreement with the archive.

For `scaled` series the workers are `base` then `scaled`. For
`delayed` and `checked` they are `scaled` then `delayed`. For
`cumulative` they are `base` then `delayed`. The middle worker
appears twice on controls they share. The point table groups
identical metrics by model and target. Comma-separated counters,
times, positions and build indices follow `workers` in each row.
The three workers used the priced patch on `25b6e41` and then the
two Rust changes in sequence, with release `direct,threads`.

```sh
mise exec -- uv run --no-project scripts/replay_infeas.py "$before" "$after" \
  --generated graph-transfer --seconds 3 --instructions
mise exec -- uv run --no-project scripts/replay_hsd_controls.py "$before" "$after" \
  --panel graph-transfer --seconds 3 --tolerance 1e-4 1e-8 \
  --instructions --point-digest
```

Repeat with `graph` for the first 42 conflicts. To reproduce the
cycle repeats use `--generated balanced --seconds 3 --rounds 3
--instructions`. Run the [archive commands](hsd-exact.md) on
both workers with `--seconds 3 30`.

## Equality prices at a feasible origin

The [six chain controls](results/climb/cone-price-chains.tsv)
contain 8,192 independent chains of 40 variables. Adjacent variables
agree. A cone bounds the last value in each chain by a known
interval around zero. In three cases a final equality fixes it to
zero. In the others the cheapest endpoint has a negative objective
contribution whenever the first coordinate has a nonzero price.

Two pairs of controls also subtract a quarter of the preceding
equation cyclically, shuffle both axes and place costs on all
chains or just the first one. This invertible transformation
preserves the answer. The analytic equality prices increase by a
factor of 4/3. Both original points and prices are checked before
timing.

For a large model with a checked zero center and no direct point,
`5b87acc` tries to match the linear cost with prices on homogeneous
equality rows. A preconditioned conjugate gradient iteration
computes these prices without forming a new factor. The trial must
preserve primal feasibility and zero gap, improve the dual residual
and pass a fresh check in original coordinates to claim an optimum.
`5c94ec3` reserves time for this trial when projection setup has
already used a quarter of the deadline. Warm starts and checked
direct points retain precedence.

| Measured outcome at 0.5 s | Before | Prices | Prices with reserve |
| --- | ---: | ---: | ---: |
| Generated passes at 1e-8, out of 30 | 10 | 20 | 20 |
| Anchored mixed, median ms | timeout | 211.6 | 210.7 |
| Anchored mixed with one cost, median ms | timeout | 137.9 | 147.1 |
| Free mixed, both cost patterns, out of 10 | 0 | 0 | 0 |

The two right columns use separate five-pair runs against the same
baseline. Pricing can deliver a feasible point yet stall far from
the optimum. On the first free mixed case the objective error
rose from about 0.35 to nearly 1. On the localized free case the
median time over budget rose from 13.8 to 49.2 ms.

### Short and long public cone trials

[Public rows](results/climb/cone-price-public.tsv) keep all 270
timeouts and 50 passes. At 0.5 s and 1e-6 the combined changes held
10 of 60 passes across 12 models. `db-shear-wall` and `qssp90` each
passed five times. Among the 50 remaining pairs, 25 improved or
held all four residuals and 20 matched exactly. Four maximum
residuals and one further dual residual worsened on the two
180-size grids.

In a quieter repeat on the five `joint_FC` models, all 25 pairs
timed out again. The median primal residual, cone violation and
gap fell from 0.000600, 0.000325 and 0.99713 to zero. The dual
residual fell from 0.260294 to 0.018202. The prior median
objective of −0.113 came from infeasible points. Peak memory
fell from 683.49 to 590.51 MB. Median time over budget fell from
45.66 to 40.14 ms, but 25 calls finished over 20 ms late, up
from 23. Against prices alone, reserving time raised median
overrun from 3.77 to 5.47 ms in a separate run.

All 30 longer-budget calls passed with identical paired objectives,
steps and residuals. The five pairs on `joint_FC_5` took median
5.315 and 5.304 s under a 7.5 s ceiling, then 5.294 and 5.303 s
under 15 s. At 15 s one paired run on all five models retained
the largest gap of 9.92e-7. The timings give no clear speed gain.

`integrated-17` includes `1cef4c6`. `price-fallback` adds prices and
`price-reserved` adds the reserve. The release workers include
`direct,threads`. For the generated runs `--chains` reproduces the
six matrices, analytic witnesses and checks. The recorded series
constructed each input once and alternated the workers five times.
Construction is outside the solver clock.

```sh
mise exec -- uv run --no-project scripts/compare_affine_socp.py "$before" "$after" \
  --chains --rounds 5 --time-limit .5 --tolerance 1e-8 --counters
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$before" "$after" --rounds 5 --time-limit .5 \
  --only joint_FC_5 joint_FC_7 joint_FC_8 joint_FC_9 joint_FC_12 --counters
```

### Deadline checks inside cone batches

For CPU cones with a time limit or cancellation control, `104c72f`
checks before each step and exports the last completed iterate.
The clock used to advance by as much as a full batch between
checks. Each batch still measures movement at its usual endpoint
when it finishes.

The [70 public pairs](results/climb/cone-timed-price-public.tsv)
and [35 generated pairs](results/climb/cone-timed-price-chains.tsv)
each used five alternating rounds per setting. The workers used
the release build above with the price reserve, then added step
checks. Both passed the same 35 of 105 trials. All other calls
hit the time limit. Among these 70 pairs the median overrun went
from 9.24 to 8.97 ms, the maximum from 279.8 to 22.9 ms and the
count over 20 ms from 21 to seven. Total time over budget dropped
from 2.149 to 0.707 s. The deadline can still expire during a step,
scoring or cleanup.

Of the 70 interrupted pairs, 63 returned identical original scores
and seven returned a larger maximum residual. Those seven comprised
two prism trials, four fox trials and one `joint_FC_5` trial.
For fox the median dual residual rose from 72.3 to 82.1 while the
primal residual fell from 14.0 to 12.5. At five seconds the median
overrun on `joint_FC_5` fell from 245.74 to 20.95 ms. One of its five
gaps rose from 0.3393 to 0.3510. All five pairs remained open.

Use the commands above for chains and public inputs, changing the
case list and deadline as recorded. For the width control replace
`--chains` with `--fill 80` and use four seconds. All ten calls on
that control verified at 1e-8.

### Incomplete products and short deadlines

When many gates share an output `z` but the third inequality is
missing, trying every possible triple can take seconds before
the first deadline check. `bcd7fbd` indexes the two upper rows.
A lower row now identifies both lookups. The solver also checks
for cancellation before expensive candidate evaluations, during
stock reconstruction and on rejected purchases.

For each even test size `n` in 96, 192, 384, 768, 1536 and 2048, set
`m = floor(n/3)`. Minimize `−z + 0.125 x₀ + 0.25 b` with one binary
`b` and all continuous variables in [0, 8]. In the repeated case,
put `m` copies of `z ≤ b` first, then `n − m` copies of `z ≤ x₀`.
For the distinct variant use `z ≤ i b` for `i = 1, …, m`, then
`z ≤ xⱼ` for `j = 0, …, n − m − 1`. In both, `b = z = xⱼ = 1`
attains −0.625. The first gate and `x₀ ≥ z` prove the lower bound.
Use the column order `b, z, x₀, …` and run `jkopt solve` with
`--method milp --node-limit 1 --time-limit .005 --tolerance 1e-8 --search-stats`.

The [60 alternating pairs](results/climb/facet-deadlines.tsv)
used five rounds. `lot2` includes the cumulative flow algorithm.
`facets` adds the early renewal schedule and the four deadline
fixes through `b926396`. Both use `direct,threads`. The 2,048-row
repeated median fell from 2.908 s to 0.384 ms with five optima.
On 2,048 distinct rows both hit the limit five times. Median
time fell from 3.308 s to 5.135 ms. The longest call across all
sizes fell from 3.416 s to 5.513 ms. Finite bounds rose from
20/60 to 60/60 and on-time optima from 19 to 44. In the first
96-row repeated pair, the earlier worker finished late with an
optimum and the later worker timed out. Both passed all 20
[repeat trials](results/climb/facet-recheck.tsv) at 96 rows.

The [other 321 pairs](results/climb/facet-controls.tsv) matched
exactly on objective, bound, gap, node count and maximum violation.
The product and proportion generators used six seeds starting
at 593921, original order, reverse and 423715, one and 100,000
nodes. The other 105 pairs repeat five public models with the
orders shown. Build 0 uses `lot2` or, for the two renewal models,
the early schedule from `a29a3e3`. Build 1 uses `facets`. The
strict reference check rejected all 30 calls on
`neos-3754480-nidda` as before. All other checks passed.

## Pricing unmet hourly demand

Two changes to complete unit-commitment search closed two more
natural inputs within one second. The first, `bd4d9a1`, takes the
square root of the previous price weight before splitting the cost
of a joint startup. The initial cover keeps its earlier ordering.
The second, `f6537ca`, checks how much it would cost to meet the
actual load at hours where the cheaper offers underproduce or
overproduce.

For the second bound, keep the same ramp multipliers and change
the energy price independently in each hour. For each unassigned
generator, reserve the least possible change over all its remaining
schedules. Resolved generators contribute the change for their
chosen schedule. Add the load times the price change and take the
best of the six trials or zero per hour. This gain applies once
to the fresh projection. Use the maximum of that result and the
parent's lower bound, which can already include the same gain.

The [complete record](results/climb/commitment-balance.tsv) holds
560 pairs, including reordered inputs and extra work limits.
All 1,120 points passed the feasibility and deadline checks.
Of 202 numerical closures, 123 also matched the strict comparison.
There were 564 node limits and 354 time limits. Each one-second
series below used five alternating pairs per model at 100,000
nodes, a single CPU worker and tolerance 1e-6.

| Change | Closed out of 50 | Strict out of 50 | Stronger / tied / weaker lower bounds |
| --- | ---: | ---: | ---: |
| Temper prices (`smooth`) | 20 → 25 | 10 → 15 | 26 / 20 / 4 |
| Restore demand (`balance`) | 25 → 30 | 15 → 15 | 21 / 29 / 0 |

All 100 natural pairs tied on cost. Tempering prices closed
`100_0_3_w` in five of five trials at 74,250 nodes with median
0.738 s (0.730–0.755). It weakened four timed bounds on
`100_0_1_w`. At 42,000 nodes that bound rose by 16.59 in every
pair. Restoring demand cut `100_0_3_w` to 62,827 nodes and closed
`50_0_4_w` in five of five trials at 83,031 nodes with median
0.609 s (0.588–0.617). The latter took 6.46% more instructions
in the fixed-work comparison. Its cost was 89.254967 below the
reference, so none of those five closures counted as strict.

Both changes retained all two-node costs. At 50 ms one cost rose
by 4,147.30 and another by 1,287.80. Those losses disappeared at
equal work on both sides of each cutoff. Across 15 one-second
pairs of `100_0_3_w` with columns reversed or shuffled by seeds
317601 and 317602, strict passes rose from zero to five and then
14. The seed 317602 case of `100_0_4_w` still lost 1,354.28 on
cost in each of five repeats, then 1,443.14 at equal 100,000-node
limits. The higher fixed-work bound gained only 18.67.

The [four one-second exports](results/climb/commitment-points/balance/)
were separate from the timed pairs. [Exact reconstruction](results/climb/commitment-balance-points.tsv)
checked all 129,580 rows of the original decimal inputs, retaining
7,200 switch values. The maximum continuous-coordinate adjustment
was 4.41e-14. All four feasible costs were below the references.
This verifies the schedules. It provides no independent lower bound.

```sh
r=benchmarks/results/climb
mise exec -- python3 scripts/check_commitment_points.py \
  --points "$r/commitment-points/balance" \
  --case 100_0_3_w --case 50_0_4_w --case 50_0_1_w --case 100_0_1_w
mise exec -- uv run --no-project scripts/compare_misocp.py \
  --jkopt-pair "$before" "$after" --time-limit 1 --node-limit 100000 \
  --rounds 5 --case 100_0_3_w --case 50_0_4_w
```

Use the default-feature release `misocp` benchmark. The first
comparison starts at `328e086`. Repeat with the case, column
order, time and node limits recorded for each series.

### Independent checks of hourly prices

[These eight diagnostics](results/climb/commitment-balance-trace.tsv)
use `f6537ca` with a separate trace for the bound. The replay
independently minimizes each quadratic over its output interval.
It uses exact fractions for the binary64 coefficients, the
rounded cone coefficient and the outward ramp limits. It checks
the entire active mask, matching ramp endpoints, the interval
fee and each trial change against the same starting tangent.

All 12,053 masks, 26,020 runs and 206,532 active hours passed.
Of those runs 3,522 used ramp adjustments. The smallest margin
was 1.78e-14 on an interval and 1.33e-15 across 1,239,192 shifted
hourly bounds. A unit test increases a cost by one binary64 step
and checks that the replay rejects it. A separate two-order Rust
fixture (`bb87966`) prices a schedule costing 11.625. Adding a gain
to the inherited bound again fails that fixture.

Use the current scripts with a clean checkout of `f6537ca`.
The patch writes to standard error. These diagnostic calls use
30 s and 100,000 nodes with tracing enabled. Their elapsed times
do not enter the one-second comparisons.

```sh
git apply --unidiff-zero "$results/trace-balance.patch"
mise exec -- cargo build --locked --release --bench misocp --message-format=json
mise exec -- uv run --no-project "$scripts/check_dispatch_offers.py" "$instrumented" \
  --balance --case 100_0_5_w --case 100_0_3_w --case 50_0_4_w --case 50_0_2_w \
  --case 50_0_3_w --case 50_0_5_w --case 100_0_1_w --case 50_0_1_w
```

## Replaying all ten power schedules

[The 29 one-second exports](results/climb/commitment-stable-points.tsv)
are separate from the paired trials. Two passes cover all ten
original models and three column permutations each cover three
inputs. Reversing the column map for all nine permutations gave
the saved coordinates exactly. The full passes closed four and
six gaps, respectively. All other calls in those passes hit the
solver's internal time limit.

Reconstruction from the original decimal CBF checked 971,746
rows and 324,000 variables. Every one of the 54,000 binary
entries was preserved. The largest adjustment on a continuous
variable was 9.01e-10 on `100_0_2_w`. Its reconstructed objective
differs from the submitted floating point value by 1.08e-7.
Replaying the exact rational vectors without another repair gave
the same answers.

In the second pass six feasible costs fell below the reference,
including `100_0_1_w` by 435.15. The other four were higher.
Two open models, `100_0_2_w` and `100_0_4_w`, were above the
reference by 1,712.6942 and 0.06024. A feasible schedule establishes
an upper bound for these minimizations. It does not certify the
reported lower bound.

The [12 distinct vectors](results/climb/commitment-points/stable/)
include two extra outcomes on `100_0_3_w` and `100_0_4_w` under
higher host load. Each row links to the vector with its original
variable ordering. Identical coordinates share an archive.
Use `seconds` in the table for each run. The first number in a
shared archive belongs to the representative export. The checker
skips it.

```sh
r=benchmarks/results/climb/commitment-points/stable
mise exec -- python3 scripts/check_commitment_points.py --points "$r"
mise exec -- python3 scripts/check_commitment_points.py --points "$r" --case 100_0_2_w
mise exec -- python3 scripts/check_commitment_points.py --points "$r/loaded" \
  --case 100_0_3_w --case 100_0_4_w
```

## Consistent generator order

[The 640 paired trials](results/climb/commitment-stable.tsv)
test smaller price changes (`steps`, `f6537ca` to `ce3bf55`)
and ordering units by the constraint rows of their first startup
(`stable`, `ce3bf55` to `3026511`). All 1,280 calls returned
verified feasible points within their budgets. Of 401 numerical
closures, 159 passed the unchanged reference check. There were
524 time limits and 355 node limits.

The smaller steps use 75% of the previous price scale. On the ten
original cases at one second they closed 20 of 50 trials, up from
15, with ten strict matches on both builds. `50_0_1_w` closed five
times at 77,978 nodes. With a five-second ceiling and the same
100,000-node limit, `100_0_1_w` fell from 60,939 to 38,087 nodes
and used 23.44% fewer instructions in the median pair. It took
1.128 s at the median under load. `100_0_3_w` grew from 62,827 to
64,004 nodes and used 4.67% more instructions. A comparison from
another load period can give very different one-second counts.

Before sorting, renumbering columns could change the order of
repair moves and the result of a tie. The sort makes every
generator use the same place in the sum and repair sequence
across the four column layouts tested here. Row order is fixed.
The regression with identical units checks their individual
on/off decisions after mapping back to the original coordinates.

| Layout test | Numerical closures | Strict matches |
| --- | ---: | ---: |
| Five one-second pairs per model, original | 20 → 20 of 50 | 10 → 10 |
| Five one-second pairs per model, three other orders | 76 → 92 of 150 | 36 → 37 |
| One pair at 100,000 nodes, four orders | 29 → 32 of 40 | 12 → 12 |

With a five-second ceiling every order now takes 553,617 total
nodes, matches the original bounds and costs and closes eight of
ten cases. Only `50_0_2_w`, `50_0_3_w` and `100_0_3_w` also match
the strict reference. The other five numerical closures have
[checked schedules below the references](#replaying-all-ten-power-schedules).
`100_0_2_w` and `100_0_4_w` retain open costs of 3,526.52 and
380.38, respectively. All 80 calls finished within five seconds.
The reordered fixed-work controls overlapped builds, so use them
for nodes and scores.

Five additional fixed-work pairs per reordered model confirmed
all 15 new closures of `50_0_4_w`, each at 80,488 nodes. Seed 317602
used 26.23% more instructions for that case. The same seed gained
1,443.14 on cost and 62.12 on the bound for `100_0_4_w`. It lost
181.53 on cost and 156.17 on the bound for `100_0_2_w`. In all
three alternate orders the latter model lost between 143 and 157
on the bound. The sum of open costs over all ten cases fell by
6,873.24 in reverse, 6,360.91 for seed 317601 and 1,782.04 for
317602. At one second on 317602, `100_0_4_w` initially cost
2,033.94 more under load. The five repeats at lighter load all
recovered the fixed-work gain. Both sets remain in the table.

Use the [price comparison command](#pricing-unmet-hourly-demand)
with each series' recorded cases and limits, adding `--instructions`
for fixed-work comparisons on macOS and `--column-order` for
reorders. `normal` uses one second, `short` uses 50 ms, `two` caps
the search at two nodes, and `all-fixed` covers all ten cases.
The one-second comparisons exclude trace instrumentation.

## All 72 compact integer models

The [five paired rounds](results/climb/mip-cumulative.tsv) compared
`1c9a633` with `e0a0a96`. Both used `direct,threads` in release mode,
one solver thread, a one-second limit and tolerance 1e-8. Each pair
swapped order between rounds. All five rounds gave **26 → 30 accepted
results out of 72**. The four gains were `mad`, `neos-2657525-crna`,
`neos-2652786-brda` and `supportcase20`. No accepted case was lost.

| Across five rounds | Starting build | Final build |
| --- | ---: | ---: |
| Accepted optimum / infeasibility | 100 / 30 | 120 / 30 |
| Time limit / returned after 1 s | 220 / 220 | 195 / 195 |
| Rejected by the catalog | 10 | 15 |
| Exported points with a measured residual | 315 | 315 |
| Usable points / bounds | 305 / 320 | 300 / 315 |
| Median gap on 300 shared pairs | 1.8261% | 1.2624% |
| Median gap on all 320 known optima, missing last | 6.2022% | 1.5912% |
| Maximum input violation | 1.79e-9 | 1.79e-9 |
| Peak process memory | 126.34 MiB | 128.64 MiB |

The checker evaluated every exported point against the original model
with exact products of the binary64 inputs. Both builds lacked a point
on `pb-market-split8-70-4`. The strict check excludes both builds on
[`noswot`](solver-followup.md#independent-proof-of-the-optimum-on-noswot)
and [`supportcase26`](milp-23.md#why-the-official-audit-fails).
It also excludes the final build on
[`neos-3754480-nidda`](#the-integral-optimum-of-neos-3754480-nidda).
The earlier timeout on this model had a usable partial point. The
new integer optimum rules out the catalog value. This explains the
five fewer usable points and bounds. No corrected references were
used. No input failed to load.

### Root and search progress

The [family report](results/climb/mip-cumulative-summary.tsv) uses
one pair per model and round. The counts below favor the final build
on a win. The comparison uses 1e-8 absolute and relative tolerances.
Only finite, unflagged data enter each row.

| Measure | Pairs | Wins | Ties | Losses |
| --- | ---: | ---: | ---: | ---: |
| Incumbent | 300 | 38 | 253 | 9 |
| First root bound | 220 | 15 | 205 | 0 |
| Last root bound | 220 | 26 | 191 | 3 |
| Final bound | 315 | 54 | 218 | 43 |
| Final gap | 300 | 55 | 202 | 43 |

The two root rows cover searches that reported a root relaxation on
both builds. A model solved during presolve may have no root sample.
Across cases with five complete pairs, three median first bounds
and five median last root bounds improved. None weakened. Final
median bounds improved on eight models and weakened on eleven. Seven
median objectives improved and one worsened, `markshare2` from 28 to 41.
Nine median gaps improved and ten worsened. The remainder tied.

On 300 paired points, median first point time fell from 1.424 to
0.671 ms. The final build still arrived later in 174 pairs. For each
of the five rounds the median was between 1.305 and 1.747 ms before
and 0.649 and 0.891 ms after. The starting build did not record gap
times. The final build recorded 198, 135, 120 and 120 checked crossings
of 10%, 1%, 0.1% and 0.01% by one second. A crossing measures progress
during the solve. The strict acceptance count also requires an on-time
return. The largest overruns were 4.94 and 4.44 ms.

### Equal node counts on the 36 shared timeouts

All five one-second pairs timed out with checked gaps on 36 models.
For each model the [second comparison](results/climb/mip-nodes.tsv)
set the cap at 80% of the smallest node count seen in those ten
runs, rounded down. Caps ranged from 44 to 78,700. Every call reached
its cap within one second. Each build visited 424,680 nodes per round.
This controls the number of nodes. Time spent in repair, cuts and LP
solves can still differ. The solver also uses elapsed time to limit
some of those steps.

| Final build compared to the starting build | Wins | Ties | Losses | Missing pairs |
| --- | ---: | ---: | ---: | ---: |
| Cost at one second | 18 | 153 | 9 | 0 |
| Cost at the same cap | 16 | 152 | 11 | 1 |
| Bound at one second | 34 | 103 | 43 | 0 |
| Bound at the same cap | 29 | 138 | 13 | 0 |
| Gap at one second | 35 | 102 | 43 | 0 |
| Gap at the same cap | 29 | 138 | 12 | 1 |

Every exported point passed. The starting build returned a bound
without a point on `timtab1` in the fourth capped round. The shared
median gap was unchanged between builds in each comparison, 16.67%
at one second and 16.87% at equal caps.

Eleven median final bounds weakened at one second. At equal node
counts only `aligninq` and `mas74` of those eleven still had weaker
medians. `neos17` also lost ground at equal caps. Five median bounds
improved. Two median costs rose at equal caps, 28 to 41 on
`markshare2` and 11,801.19 to 11,978.80 on `mas74`. Among the 35
cases with five paired points, three median costs fell and 30 tied.

At one second, total nodes fell 3.80% at the median of five paired
rounds. At equal caps, the median paired total solve time rose 2.78%
with all five increases between 1.50% and 3.15%. The ranges overlapped,
26.70 to 28.10 s before and 27.10 to 28.97 s after. More time at
equal caps accompanied better gaps on both `timtab1` variants. On
`markshare2` the median paired time rose 16.0% and the gap remained
100% because the lower bound stayed at zero.

Recompute the caps from the saved one-second inputs. The worker order
alternates for every model. Use the same binaries and thread settings
as in the [full comparison](#repeating-the-compact-comparison).

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv > nodes.tsv
```

### When a better start leads to a worse incumbent

[Three adjacent build comparisons](results/climb/mixed-steps.tsv)
repeat the [first-node experiment](#repair-at-the-first-node)
on the two cost losses and `aligninq`. These use the earlier
`direct` binaries, one thread and a one-second ceiling. Each pair
ran five times at one node and five times at its larger cap.
All 180 points passed the independent check. All 90 one-node calls
and 73 of the 90 longer calls reached their caps. The other 17
timed out under load. Their points remain in the table. The values
below are constant among calls that reached the requested cap.

| Build | `markshare2` cost, 1 node | Cost, 78,700 nodes | `mas74` cost, 29,184 nodes | `aligninq` bound, 736 nodes |
| --- | ---: | ---: | ---: | ---: |
| `mixed0`, `5793580` | 10,512 | 28 | 11,801.19 | 2,700.399 |
| `mixed1`, `af6c785` | 10,512 | 32 | 11,801.19 | 2,700 |
| `mixed2`, `51461d9` | 10,512 | 32 | 11,801.19 | 2,700 |
| `mixed3`, `8cafcdd` | 169 | 41 | 11,978.80 | 2,700 |

On `markshare2` compression removes seven columns fixed at zero.
That leaves one continuous variable in each row. This enables
integral endpoint bounds and the ranked flips at the root. The
root cost fell from 10,512 to 169, but the eventual incumbent was
worse. On `aligninq` the first bound rose from 2,654.737 to 2,655
even as the terminal bound fell.

A [separate diagnostic](results/climb/mixed-repair-diagnostic.tsv)
at `bdbdc3e` disabled individual paths of the solver with
`direct,threads`. All 14 calls reached the same caps within a
five-second ceiling and passed the point check. `no_grid` disables
objective rounding, `skip_main` omits ranked flips in the main
search and `skip_rins` omits them in a relaxation-induced
neighborhood search (RINS). The diagnostic counts successful
proposals. It makes no timing claim.

On `mas74` the full root had 1,705 nonzeros and skipped the flips.
Fixing variables in RINS left a 26-column, 264-term problem. One
proposal improved the starting cost there from 15,005.91 to
13,270.18. Omitting that proposal restored the better final cost
11,801.19 and raised the final bound from 10,870.85 to 10,873.05.
On `markshare2` only the main root made a successful proposal.
Omitting nested flips did not change that result.

### Testing whether to skip nested repairs

The [candidate patch](results/climb/mixed-nested.patch) omitted
ranked flips only in the RINS subproblem. Both builds retained
the existing disjoint choice repair and the main root heuristic.
The [paired trials](results/climb/mixed-nested.tsv) use `baseline`
for `e0a0a96` and `jkopt` for the candidate built with the patch.
Both used `direct,threads` with one solver thread and 1e-8 tolerance.

The `shared` series used the 36 caps above with a three-second
ceiling for one pair each. All 72 calls reached their caps.
`mas74` gained on both cost and bound. The only other difference
was a weaker bound on `neos-3627168-kasai`. Its cap was 753 nodes.
RINS requires 50 nodes from a 1/20 share, so this run could not
exercise the changed code.

The `orders` series used `markshare2`, `mas74` and `mas76` with
each full cap and half that cap, rounded down. It used the original
layout, both axes reversed, and both axes shuffled with seed 475831.
All 180 calls reached their caps in three seconds. Five alternating
pairs per combination gave these counts for the candidate.

| At equal node counts | Wins | Ties | Losses |
| --- | ---: | ---: | ---: |
| Cost | 10 | 80 | 0 |
| Bound | 15 | 55 | 20 |
| Gap | 20 | 55 | 15 |

All ten cost gains came from the original layout of `mas74`.
The candidate lost bound quality on that model at 14,592 nodes and
on its shuffle at 29,184. Both caps lost on reversed `mas76`. Each
loss repeated five times.

The `time` series added `neos-3627168-kasai` and `pk1` to those three
models. It used the original layout and five alternating pairs per
model with a one-second limit. All 50 calls timed out, finishing
0.21 to 5.90 ms over the limit. The candidate improved one cost,
tied 21 and lost three. The five median costs tied. Median bounds
weakened on `mas74`, `mas76` and `pk1` and improved only on
`neos-3627168-kasai`. All 302 exported points across the three
series passed the original input checks.

The repeated bound losses at equal node counts outweighed the
cost gains on a single layout. The solver keeps ranked flips in
nested searches. The patch is included only to reproduce the trial.

### Repeating the compact comparison

Use the release CLI from each revision as `before` and `after`. The
[domain inventory](results/climb/mip-families.tsv) comes from checked
archive hashes and the MPS variable domains. A general integer
variable takes precedence over a binary variable in the family name.
The original selection comes from the earlier 72-model audit.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
work=$(mktemp -d)
for group in miplib holdout unseen transfer difficult; do
  awk -v g="$group" '$1==g {print $2}' benchmarks/results/solver-audit/mip-final.tsv |
    sort -u > "$work/$group.names"
  xargs mise exec -- uv run --no-project scripts/compare_miplib.py "$after" \
    --baseline "$before" --manifest "benchmarks/$group.tsv" --seconds 1 \
    --rounds 5 --baseline-stats --exact-points --names \
    < "$work/$group.names" > "$work/$group.tsv"
done
mise exec -- python3 scripts/report_miplib_progress.py compact "$work"/*.tsv \
  --combine > "$work/combined.txt"
mise exec -- python3 scripts/report_miplib_progress.py compact "$work/combined.txt"
```

## Final half-second cone comparison

The [410 calls](results/climb/cone-final.tsv) compare `1c9a633` with
`e0a0a96` on all [41 inputs](cblib.tsv). Both used the automatic CPU
method, one thread and the same 1e-6 checks on the original input.
Every round added `db-shear-wall` with no loss of a previous pass.
The five new passes took 311 to 344 ms, with a median of 334 ms.

| Five alternating rounds | Before | After |
| --- | ---: | ---: |
| Verified in each round | 30/41 | 31/41 |
| Timeouts | 55 | 50 |
| Returns more than 20 ms late | 18 | 0 |
| Median delay on timeouts | 10.394 ms | 6.113 ms |
| Worst delay | 78.613 ms | 17.800 ms |
| Sum of solver times per round, median | 7.227 s | 6.863 s |
| Sum of solver times per round, range | 7.041 to 7.292 s | 6.773 to 6.917 s |
| Median shifted geometric mean, 10 s shift | 0.1671 s | 0.1637 s |
| Highest resident memory | 497.2 MB | 578.4 MB |

The median total fell 5.0%. The common passes alone showed no
reliable speedup. The median paired change in total time for those
30 cases was −0.23%. The memory peak rose 16.3%, moving from
`joint_FC_7` to `db-plate-yield-line-fox`. Overruns can still happen.

Of 150 paired passes, 146 had identical primal, cone, dual and gap
scores. Four `strictmin_2D_43_primal` runs took different iteration
counts. Two had smaller worst scores and two larger ones. Across all
passes the largest dual residual rose from 4.07e-10 to 2.73e-8 and
the largest gap rose from 1.17e-7 to 8.53e-7. The largest linear and
cone violations stayed below 1.54e-9 and 2.55e-14.

Among the 50 shared timeouts, the largest of the four scores fell
in 45 pairs and tied in four. It increased on the second `qssp180`
pair, from 0.114 to 1.036. The prism, both yield-line models, both
180 grids and five `joint_FC` models missed the deadline in all
five rounds. The shifted mean charges the full limit for every miss.

Use the `cblib` release harness from each revision with
`--features direct,threads`. The [plate bounds](results/plates/bounds.tsv)
apply only to a matching binary64 input hash.

```sh
mise exec -- uv run --no-project scripts/compare_cblib.py \
  --method auto --jkopt-pair "$before" "$after" --time-limit .5 \
  --tolerance 1e-6 --rounds 5 --counters > paired-cones.tsv
mise exec -- python3 scripts/report_cblib.py paired-cones.tsv
```

## Final one-second mixed-integer cone comparison

On the [full set of 47 models](misocp.tsv), the strict count rose
from **26 to 29 in every round**. Five alternating pairs compared
`1c9a633` with `e0a0a96`. The [complete results](results/climb/misocp-final.tsv)
include a further three column orders on the ten power schedules.
Both workers used the default release build, automatic method, CPU
f64, one thread, one second, 100,000 nodes and 1e-6 tolerance.

| Original order, five rounds | Before | After |
| --- | ---: | ---: |
| On-time feasible points | 235/235 | 235/235 |
| Numerical closures | 185 | 224 |
| Closed outside the published objective tolerance | 55 | 79 |
| Strict passes | 130 | 145 |
| Time limit | 50 | 11 |
| Total solver time per round, median | 11.413 s | 8.302 s |
| Total solver time per round, range | 11.303 to 11.478 s | 8.072 to 8.656 s |
| Process instructions per round, median | 244.68 billion | 170.40 billion |

The median paired reduction was 27.3% in solver time and 30.5% in
instructions. All five totals fell on both measures. Instructions
cover the full process. The comparison re-evaluates the objective
and constraints in the original coordinates. The largest scaled
linear and cone violations were below 1.55e-16 and 7.68e-17.
All integer coordinates were integral. The largest relative objective
reconstruction error was below 2.21e-16.

Numerical closure requires a feasible point, optimal status, a
reconstructed objective and a small reported gap. Strict acceptance
also requires an on-time return and agreement with the published
objective. Neither check independently proves the lower bound.
The eleven earlier discrepancies on service and shipping models
repeated in all five rounds. Five more schedules closed at costs
below the published values in 24 calls. The [separate decimal
replay](#replaying-all-ten-power-schedules) checks feasibility and
cost for the saved schedules.

### The ten power schedules

Every original-order pair improved both the incumbent and the
bound. The median sum of the ten absolute gaps fell from 99,891.27
to 4,082.12. Across 50 trials the largest relative gap fell from
0.1588% to 0.0235%. `50_0_2_w`, `50_0_3_w` and `100_0_3_w` passed
the strict check five times each. `100_0_2_w` and `100_0_4_w` timed
out in all five trials. `100_0_1_w` missed once, in round three,
with a relative gap of 1.64e-6. All 185 paired objectives and bounds
outside this family tied within 1e-9 absolute or 1e-12 relative error.

| Column order, 50 calls per build | Closures before → after | Strict passes before → after | New time limits | New node limits |
| --- | ---: | ---: | ---: | ---: |
| Original | 0 → 39 | 0 → 15 | 11 | 0 |
| Reversed | 0 → 40 | 0 → 15 | 1 | 9 |
| Seed 317601 | 0 → 40 | 0 → 15 | 5 | 5 |
| Seed 317602 | 0 → 40 | 0 → 15 | 5 | 5 |

All 200 paired costs and all 200 paired lower bounds improved.
All 400 calls returned feasible points within the deadline. The
first build timed out 200 times. The final build closed 159 gaps,
of which 60 passed the strict comparison. It stopped 22 times at
the time limit and 19 times at the node limit. These counts apply
to the recorded machine load. The [earlier comparisons](#consistent-generator-order)
include slower runs and the separate five-second controls.

The two build labels retain their meaning when the execution order
rotates. The result table uses `original` for the unpermuted input.
The harness undoes each permutation before scoring the point.
To reproduce on macOS, use the `misocp` release harness from the
two revisions as `before` and `after`. Omit `--instructions` on
hosts without the macOS counters.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
for order in original reverse 317601 317602; do
  set --
  if test "$order" != original; then
    set -- --column-order "$order"
    for size in 50 100; do
      for index in 1 2 3 4 5; do
        set -- "$@" --case "${size}_0_${index}_w"
      done
    done
  fi
  mise exec -- uv run --no-project scripts/compare_misocp.py \
    --jkopt-pair "$before" "$after" --solver jkopt --time-limit 1 \
    --node-limit 100000 --rounds 5 --instructions "$@" > "$order.tsv"
done
```
