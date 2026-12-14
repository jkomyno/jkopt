# Milestone 18. Linked integer blocks

[Automatic block decomposition](../docs/architecture.md#linked-integer-blocks)
helped on both generated families. The number of proofs on the public
MIPLIB sweep stayed at 17. The 200× overall target remains open.

All runs used an Apple M1 Pro with 32 GiB RAM, one CPU thread,
tolerance 1e-8 and a 250 ms solve limit unless stated otherwise.
The generated cases allow 100,000 LP nodes per jkopt run.
The release builds are milestone 17 (`f4f7e07`) and milestone 18
(`a2fdf57`). The new method combines small integer tables in presolve.
The reported times include structure detection and reconstruction.

## Linked blocks

The [generator](../scripts/compare_blocks.py) constructs 24 problems
with shuffled columns and one to three shared budgets. Nine packing
cases have 4–64 blocks of five binary choices with local weight and
cardinality limits. Fifteen cases have 8–32 odd cycles, alternating
between length five and seven. These families deliberately exercise
the new algorithm. The [second run](results/milp-18-extra-m1-pro.tsv)
uses fresh packing weights and costs, and a new column permutation
for each model. The cycles have the same underlying problems in both
runs. The solver code was fixed before changing the seed.

Each run rotates milestone 17, milestone 18 and HiGHS 1.16.1 through
all three starting positions twice on every case. The runner checks
each jkopt export with a separate MPS reader. Both milestone 18 and
HiGHS proved all 144 optima per run. Milestone 17 proved 132 and
hit the deadline on the two largest one- and two-budget cycles in
all six trials. It found the optimal points on those cases but could
not close the bounds in time.

| Metric | [Original](results/milp-18-blocks-m1-pro.tsv) | [New seed](results/milp-18-extra-m1-pro.tsv) |
| --- | ---: | ---: |
| Median M17 / M18 solver time on 22 jointly solved cases | 21.8× | 19.4× |
| Median HiGHS / M18 solver time on all 24 | 88.4× | 93.9× |
| Median HiGHS / M18 process time on all 24 | 8.64× | 8.74× |
| M17 shifted geometric mean time to proof | 22.998 ms | 22.900 ms |
| M18 shifted geometric mean time to proof | 0.127 ms | 0.128 ms |
| HiGHS shifted geometric mean time to proof | 8.910 ms | 9.632 ms |

For each ratio, divide the solver medians within a case, then take
the median of those ratios. Process measurements include parsing
and startup of the Rust CLI or Python highspy worker. The independent
solution check runs separately. The shifted mean uses a one-second
shift over all trials and charges every timeout the full limit.

Milestone 18 beat HiGHS on solver time on all 24 cases in both runs.
Its largest advantage was on the second set's two-budget packing with
eight blocks, 0.050 ms against 27.036 ms (540× using unrounded times).
On the same dimensions with the first seed it was 90×. The 12-block
three-budget packing consistently regressed against M17. The initial
implementation took 1.77 ms on that model. Capping the table work
relative to input size lets it return to branch and bound, which
still pays the cost of detecting blocks and generating plans.

The table gives solver medians in milliseconds for the first seed.

| Family | Budgets | Blocks | M17 | M18 | HiGHS |
| --- | ---: | ---: | ---: | ---: | ---: |
| packing | 1 | 8 | 0.165 | 0.040 | 3.174 |
| packing | 1 | 32 | 0.586 | 0.099 | 5.013 |
| packing | 1 | 64 | 1.694 | 0.174 | 9.119 |
| packing | 2 | 8 | 1.655 | 0.047 | 4.220 |
| packing | 2 | 16 | 3.677 | 0.101 | 10.441 |
| packing | 2 | 32 | 10.069 | 0.313 | 13.138 |
| packing | 3 | 4 | 0.875 | 0.041 | 4.054 |
| packing | 3 | 8 | 2.913 | 0.131 | 25.279 |
| packing | 3 | 12 | 0.310 | 0.350 | 4.350 |
| cycles | 1 | 8 | 0.377 | 0.056 | 8.163 |
| cycles | 1 | 16 | 2.563 | 0.088 | 9.793 |
| cycles | 1 | 20 | 4.654 | 0.105 | 9.735 |
| cycles | 1 | 24 | 14.478 | 0.114 | 10.099 |
| cycles | 1 | 32 | Timeout | 0.141 | 11.751 |
| cycles | 2 | 8 | 2.532 | 0.062 | 8.366 |
| cycles | 2 | 16 | 4.942 | 0.100 | 10.619 |
| cycles | 2 | 20 | 10.344 | 0.110 | 11.287 |
| cycles | 2 | 24 | 34.874 | 0.122 | 11.806 |
| cycles | 2 | 32 | Timeout | 0.153 | 13.222 |
| cycles | 3 | 8 | 0.221 | 0.067 | 5.902 |
| cycles | 3 | 16 | 0.461 | 0.109 | 5.820 |
| cycles | 3 | 20 | 0.785 | 0.136 | 6.009 |
| cycles | 3 | 24 | 0.618 | 0.158 | 5.947 |
| cycles | 3 | 32 | 1.149 | 0.209 | 6.197 |

The [first five-second retry](results/milp-18-retry-m1-pro.tsv)
used the same 100,000-node limit. M17 reached that limit in every
trial. A [second retry](results/milp-18-long-m1-pro.tsv) raised
the limit to one billion for both jkopt builds. Each of the three
solvers ran first once per model.

On 32 cycles with one budget, M17 proved −816 in a median 2,919.570 ms.
M18 took 0.144 ms, a **20,316×** solver speedup using unrounded times.
Process time fell from 2,930.014 ms to 10.320 ms (284×).
HiGHS took 12.145 ms of solver time (84.5× the M18 median).
With two budgets M18 proved −820 in 0.150 ms and HiGHS in 14.015 ms.
M17 timed out in all three trials, leaving its time to proof unknown.

### Independent certificate for odd cycles

A cycle of length 2k+1 admits at most k nonadjacent vertices, worth
ten each. The first vertex in each cycle can earn one extra unit
subject to a shared budget. With two or three budgets the second and
third vertices respectively also earn a bonus and use their own budget.
Every budget has capacity `floor(blocks / (budgets + 1))`.

Spend each bonus on a distinct cycle. With one or two budgets a cycle
can still reach k vertices without a bonus. With three budgets the
remaining vertices form a path on 2k−2 vertices, so a cycle
without a bonus loses one selection. Choosing exactly one of the first
three always allows k selections. This gives a matching bound and
construction for every cycle case. For example, 24 cycles with two
budgets give 60 selections and 16 bonuses, hence a minimum of −616.
The runner checks this formula against both solvers.

## Public regression sweep

The [paired run](results/milp-18-paired-m1-pro.tsv) covers the same
178 cached MIPLIB models as [milestone 17](milp-17.md), excluding
the 62 largest compressed archives. Each build ran once per input.
Both proved the same 17 optima, returned verified points on the same
90 models and timed out on 161. All exported points passed the audit.

| Metric | M17 | M18 |
| --- | ---: | ---: |
| Shifted geometric mean time to proof | 226.110 ms | 226.065 ms |
| Total solver time | 40.720 s | 40.720 s |
| Median gap on shared points | 33.43% | 33.43% |
| Maximum peak RSS | 228.78 MiB | 233.33 MiB |
| Numerical stops | 0 | 0 |

Among the common points, 89 tied in objective and one improved.
Of 174 shared finite bounds, ten improved and six weakened at 1e-8
relative or absolute tolerance. Four gaps narrowed and three widened
at 1e-8 absolute tolerance. These runs compare progress at a deadline
and include variation in how much work fits in the time allowed.

In [five more pairs](results/milp-18-repeat-m1-pro.tsv) per wider
gap, the medians improved on `seymour1` and `trento1`. On
`neos-4738912-atrato` the median gap widened from 92.10% to 93.06%.
At [24,000 iterations](results/milp-18-fixed-m1-pro.tsv) both builds
returned the same objective and bound in every trial. Median solver
time increased from 226.3 to 233.3 ms (3.1%). This 6,216-column
model exceeds the new method's size limit. The cause of the timing
regression remains unresolved.

A separate experiment on `neos-1171737` split the model into 30
blocks by removing 39 shared rows. It mixes continuous quantities
and binary switches. A trial unit exchange heuristic was sensitive
to input order and did not reliably close its gap. It was excluded
from M18. The exact integer path currently handles up to three links.
These results establish no general speedup on MIPLIB or on GPUs.

## Reproduction

Use the [pinned cache instructions](milp-11.md#reproduction), build
each revision and save the binaries as `.cache/before` and
`.cache/after`. Use the final milestone 18 scripts below. The first retry used
`compare_blocks.py` at `2608fbb` with `--retry` and the default six
trials. That revision still capped the search at 100,000 nodes.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_blocks.py .cache/before .cache/after
uv run scripts/compare_blocks.py .cache/before .cache/after --seed-offset 10000
uv run scripts/compare_blocks.py .cache/before .cache/after --retry --trials 3
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
  --names neos-4738912-atrato seymour1 trento1
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 24000 --seconds 2 --repeat 5 \
  --names neos-4738912-atrato
```
