# Proving a schedule’s peak load

The [later scheduling study](milp-loads.md) adds lower bounds for
competing resources, interval ordering and placement tests on longer
schedules. This page describes the earlier solver and comparison.

At 2,528 nodes, `bppc4-08` took 5.6% longer in the [third replay](regressions.md#third-full-replay)
at the same cost and bound. There are 20 jobs, 1,454 possible
placements and 91 load rows. The [interval solver](../src/pdlp/milp/peak/interval.rs)
chooses one placement per job. Each adds the same integer load
throughout its interval. The peak over all rows is the objective.

For each job give every placement the length of its longest placement.
Choose nonnegative period prices such that the prices on each interval
sum to at least that length. To minimize total price, take a longest
path on the period boundaries. An edge across one period costs zero
and an edge across a placement costs the assigned length. Differences
of successive longest distances are the period prices.

Score an active job by its load divided by a positive integer, rounded
down. At least one period must reach the ceiling of the price-weighted
average score. A small subset calculation finds the lightest group of
jobs reaching that score. Adding the smallest fixed load gives a lower
bound on the peak. The solver tries up to 16 scales and keeps the larger
of this bound and the existing weighted average of loads.

On `bppc4-08` the prices sum to 100. At a scale of 10 the jobs require
a weighted score of at least 403. Some period must score at least five.
At a load of 52 the highest possible score is four. The lightest subset
scoring five has load 53. A schedule attaining 53 therefore closes the
problem if it passes the original rows and bounds.

In the [public comparisons](results/repair/period-peaks.tsv), `c64f722`
proved 53 with no violations before branching on all 30 calls in
original and reversed order. The earlier solver, `d474213`, closed none.
At one node the median time fell from 25.23 to 3.03 ms. At 2,528 nodes
it fell from 781.25 to 3.01 ms. With only a one-second limit the new
median was 2.99 ms.

Shuffling both axes hid the consecutive periods. When that check fails,
`3bb88fa` starts with the sparsest row, then repeatedly selects the next
row with the fewest changes in active columns. All interval and load
checks run again before the solver uses the proposed order.

The first version, `trial-order`, recovered the bound on 32 shuffles
but returned 54 four times. Trying jobs with fewer placements first
among equal loads (`trial-ties`) fixed those four but lost the reverse
order. Starting from the sparser endpoint even for an already ordered
input recovered all 37 layouts. With this version the first node proved
53 on 32 fresh shuffles (seeds 948176–948207), versus none before.
Every one of 50 repeated calls also closed across the original, reverse,
435511, 470194 and 470195 orders. The one-second runs had a median
time of 3.26 ms. The two intermediate trials were discarded.

## Short schedules

On small instances the extra pricing and the newly recovered interval
structure raised solve time. Some of these instances have fewer than
2,200 whole schedules, while the placement heuristic allows 16,384
attempts. At `be36917` the solver checks each plan once when all plans
fit that limit. It drops a plan as soon as its load reaches the best
peak. Only a complete scan certifies a lower bound. Testing the
winning point against every original row is still necessary.

An initial version covered only models with more than 64 periods.
Removing empty periods moved five models below that threshold and
left 27 first-node trials open. Running the same check before the
solver selects the short or long horizon method recovered all 27.

The [enumerated comparisons](results/repair/peak-loads.tsv) cover
192 models, each in three orders and at one and 500 nodes. The
[generator](../scripts/check_peak_loads.py) builds schedules with
three placement options per job and either zero or varying fixed
loads. A separate enumeration establishes the minimum peak. We
checked small samples of each suite independently with HiGHS.

| Build | First-node exact costs | First-node proofs | Total nodes at 500 | Median paired change at 500 |
| --- | ---: | ---: | ---: | ---: |
| 0, `d474213` | 648/864 | 214/864 | 24,289 | |
| 1, `c64f722` | 650/864 | 224/864 | 24,059 | +1.43% |
| 2, `3bb88fa` | 742/864 | 246/864 | 22,897 | +1.70% |
| 3, `be36917` | 864/864 | 864/864 | 0 | −93.82% |

Each timing compares adjacent builds on identical inputs. At 500
nodes every build proved all 864 results. At one node the last
change cut the median paired time by 91.21%. In the saved rows,
`objective0` through `objective3` and corresponding fields use
the indices in the table. The timing pair with suffix `i` compares
builds `i` and `i+1`. The field `p0` gives the position of build 0
in the first pair. We checked that shared builds gave identical
costs, bounds, statuses, violations and node counts in both comparisons.

## Fresh models and larger searches

The [additional comparisons](results/repair/peak-loads-fresh.tsv)
pair `d474213` (0) with `be36917` (1). Across 96 more small models
in three orders, first-node proofs rose from 97 to 288 of 288.
At 500 nodes every result passed on both builds, with median paired
time down 91.45%.

With nine jobs there are 19,683 plans, too many for the original scan.
On 36 such models in three orders and three rounds, the first-node
cost improved in 54 of 324 pairs and matched in the others. Proofs
rose from 45 to 51. At 500 nodes both builds proved every result.
Nodes fell from 18,042 to 17,079, but the median paired time increased
by 1.85%. Total time rose from 0.905 to 1.098 s. These results include
the cost of trying to recover the period order.

## Skipping plans with an unavoidable peak

The nine-job slowdown led to a change in `1356023`. For each period,
start with its fixed load plus the least amount each job can add in
that period. Each placement then adds only nonnegative increments.
Once a partial schedule reaches the best known peak, none of its
completions can improve the incumbent. Undo just those increments and
try the next placement.

The [scan](../src/pdlp/milp/peak.rs) can try one more group of choices
beyond the original exhaustive budget. It still stops at 16,384
complete or pruned branches. An incomplete scan supplies no bound.
A test forces 19,683 leaves by keeping every partial peak at zero
until the final choice. The scan correctly declines that input.

The [new comparisons](results/repair/peak-prefixes.tsv) pair `05dcd13`
(0) with `1356023` (1). The solver checked each returned plan against
the original model and the harness checked its cost against enumeration.
At 500 nodes both builds proved every result. The new build solved
all 1,692 before branching. The earlier solver used 28,193 nodes.

| Jobs and sample | Pairs per cap | Earlier first-node proofs | New first-node proofs | Median paired change at 500 |
| --- | ---: | ---: | ---: | ---: |
| Five to seven, original samples | 864 | 864 | 864 | −17.22% |
| Five to seven, fresh sample | 288 | 288 | 288 | −16.56% |
| Nine, original sample | 324 | 51 | 324 | −95.92% |
| Nine, 72 further models | 216 | 50 | 216 | −96.15% |

On the [20-job control](results/repair/preordered-peaks.tsv) the scan
declined and left the interval method in charge. All 50 pairs proved
53 with zero violations. Median time rose from 3.16 to 3.19 ms at
2,528 nodes and from 3.15 to 3.18 ms with a one-second limit.

## Repeating the checks

Use the release CLI with `direct,threads` on one CPU thread.
For the public runs set `before` and `after` to the CLI paths from
the [results](results/repair/period-peaks.tsv). Omit `--order` for
the original layout. Use `--node-limit 1` and `--seconds 1` for the
first node, or `--node-limit 1000000000` and `--seconds 1` for time.
The 32 shuffles starting at 693820 and the 32 starting at 948176
each used `--rounds 1`.

```sh
mise exec -- uv run --no-project scripts/check_miplib_nodes.py \
  "$before" "$after" benchmarks/results/climb/mip-cumulative.tsv \
  --names bppc4-08 --order reverse --seconds 3 --rounds 5
```

Run each adjacent pair for seeds 941650 and 307203. Seeds 602181 and 661832
compare the first and fourth builds directly.

```sh
for suite in flat fixed; do
  for sample in '941650 24 3 714365' '307203 72 1 332731' '602181 48 1 297253'; do
    set -- $sample
    mise exec -- uv run --no-project scripts/check_peak_loads.py \
      "$before" "$after" --suite "$suite" --seed "$1" --count "$2" \
      --rounds "$3" --orders original reverse "$4" --nodes 1 500
  done
done
mise exec -- uv run --no-project scripts/check_peak_loads.py \
  "$before" "$after" --suite wide --seed 661832 --count 36 \
  --rounds 3 --orders original reverse 892469 --nodes 1 500
```

To check pruning, repeat all four samples above with `05dcd13` and
`1356023`. For the last 72 nine-job models, use `--suite wide`,
`--seed 1087242 --count 72 --rounds 1 --orders original reverse 1204792`
and the same two node limits. The 20-job control used original and
reversed order plus shuffles 435511, 470194 and 470195.
