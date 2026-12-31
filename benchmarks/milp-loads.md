# Peak loads and recovery of large totals

The solver chose an optimal placement on **3,808 of 3,808 trials**
under a one-LP cap. The previous build passed 2,448. Only one new
solve used an LP, on a job with restricted start times. All 208
trials on public instances finished before the first LP.

The [run list](results/milp/loads/runs.tsv) compares [release
builds](results/milp/loads/binaries.sha256) `099fb01d` and `73335373`.
The CLI ran on an M5 Pro on December 31, 2026 with `direct`, one CPU
thread, a second per model, tolerance `1e-8` and the LP limits
listed for each table. Runs alternated build order. Solve time
excludes parsing and export. Instructions are for the whole process.
Other local checks ran during part of the study. Work counts,
repeated allocation measurements and accepted answers help separate
changes in the algorithm from variation in wall time.

## Scheduling with one LP available

| Panel | Pairs | Passed before → after | LPs | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Public schedules | 208 | 110 → 208 | 98 → 0 | 39,548 → 0 | 25.77 → 17.17 | 0.688 → 0.249 |
| Resource choices | 2,736 | 1,595 → 2,736 | 1,142 → 0 | 85,056 → 0 | 73.24 → 67.46 | 1.155 → 0.854 |
| Long intervals | 768 | 647 → 768 | 152 → 1 | 866,196 → 584 | 183.76 → 85.99 | 6.705 → 1.509 |
| Short intervals | 96 | 96 → 96 | 0 → 0 | 0 → 0 | 2.33 → 2.33 | 0.023 → 0.023 |
| **Total** | **3,808** | **2,448 → 3,808** | **1,392 → 1** | **990,800 → 584** | **285.09 → 172.94** | **8.571 → 2.635** |

All [previous passes](results/milp/loads/passes.tsv) held. One
baseline interval solve timed out. The remaining failed schedules
hit the LP cap. Instructions rose in 170 trials and solve time rose
in 525. The largest new residual in the original coordinates was
`9.32e-10` or less. Zero LPs still includes work to find and check
a placement.

### Choosing among competing resources

Suppose a job can go on either of two machines and always consumes
at least four units on one. Its contribution to the larger load is
indivisible. With jobs of sizes 4, 4 and 5, splitting half the total
would suggest a peak of seven after rounding. The lightest attainable
peak is eight.

The [pair calculation](../src/pdlp/milp/peak.rs) reserves unavoidable
work on each row. When a job can avoid each row separately but never
both, it contributes a weight that one side must bear. A bit set tracks
all reachable sums for combined weights through 4,096. Larger sums
retain the cheaper rounded average bound. Extra rows can make the
pair estimate too optimistic.

For jobs with a common load per active resource, the
[assignment search](../src/pdlp/milp/peak/assignment.rs) records
the resources needed for a choice in one word. It removes choices
that cannot fit and reserves the resources common to every surviving
choice of that job. If a surviving choice needs only those resources,
the relaxed problem can choose it immediately. New reservations can
force other jobs. Siblings share the fixed choices and keep their
own remaining capacities.

Searching for a plan at the pair bound gets 256 states. If that
fails, products of up to 1,048,576 combinations can use a separate
search with a shrinking upper bound and 16,384 states. Only a
completed search can justify a higher lower bound. The solver checks
the actual point against the full input, including rows omitted from
the relaxation. A first experiment that just preferred choices using
fewer periods lost eight previous passes on the development panel.

On `bppc8-02`, the count at peak 507 rose from 6 to 104 of 104.
On `bppc4-08`, all 104 checks at 53 held. Each used 26 permutations
in each of four forms, including prices, shifts and signed copies.

### Placing long jobs

The [interval calculation](../src/pdlp/milp/peak/interval.rs)
recovers a possible chronological order from the rows. A column
that has already appeared and must recur cannot disappear in the
next period. Intersections with a candidate endpoint must nest
as the other periods move away from it. These checks help choose
between equally sparse rows. The solver confirms contiguity before
using an interval.

A prefix of nonnegative period prices gives each possible span a
price at least the longest duration offered to that job. The sum
of demand times these durations, plus priced fixed load, bounds the
total priced work from below. Dividing by the sum of prices and
rounding up gives a lower bound on the peak. Job subsets also bound
how much load must coincide in some period. See the [earlier
calculation](peak-loads.md) for the subset argument.

The solver first tries to meet the bound. Jobs with unrestricted
starts and a flat fixed load can use
[rectangle packing](../src/pdlp/milp/peak/interval/pack.rs).
A join can put one block after another or stack them in the same
time span. The empty area inside a join consumes part of the
available slack. A separate scheduling pass gives priority to jobs
with high demand times duration. A [sweep](../src/pdlp/milp/peak/interval/sweep.rs)
can then start from either end. It checks which jobs could fill a
period and how much capacity it can afford to leave idle. Further
price refinement remains available. A failed placement attempt
cannot establish infeasibility.

### Independent checks and fresh inputs

- [Resource choices](../scripts/check_capacity_choices.py) use six
  families with pairs, contiguous bands, rotations, sparse or dense
  resource sets and large weights. There are 8 to 64 resources.
  The reference enumerates all 59,049 or 65,536 plans for each
  instance, combining two half tables by resource. All 912 inputs
  ran in three presentations. The first 432 comparisons rose from
  247 to 432 passes and the next 1,728 from 1,007 to 1,728.
- [Long intervals](../scripts/check_interval_tilings.py) span 76 to
  120 periods. Six families vary lanes, restricted starts, recursive
  rectangular splits, fixed load and unused capacity. The generator
  checks a planted schedule against the ceiling of minimum total
  work divided by the number of periods. The solver only gets the
  MPS model. These cases test finding a tight placement where one
  exists. They do not measure performance on arbitrary schedules
  with loose area bounds. On the two development panels, passes rose
  from 158/192 and 240/288 to all 480.
- After freezing the solver, 32 more seeds per resource family
  (`887411` onward) gave 341 → 576 of 576 and 16 more per long
  interval family (`903817` onward) gave 249 → 288 of 288. Only
  `interval_tilings-windows-903828` in the ordered presentation
  required the LP, with 584 pivots. The [short-interval
  controls](../scripts/check_peak_loads.py) also retained every pass.

## Heap use

The [allocation probe](milp-coordinates.md#allocation-counts) measures one solve
without a clock limit and includes the returned point. It excludes
parsing. Requested bytes include reallocations and peak live bytes
are the largest observed simultaneous total in any solve. The
[4,254 pairs](results/milp/loads/allocations.tsv) reproduced
byte for byte in a second run.

| Panel | Pairs | Allocation requests | Requested bytes | Peak live bytes |
| --- | ---: | ---: | ---: | ---: |
| Public schedules | 208 | 821,259 → 49,295 | 430,496,589 → 243,968,283 | 2,029,856 → 1,979,312 |
| Resource choices | 2,736 | 4,372,792 → 675,497 | 575,214,744 → 225,895,370 | 244,944 → 140,606 |
| Long intervals | 768 | 986,483 → 251,596 | 1,523,210,015 → 1,135,758,031 | 5,380,529 → 3,740,876 |
| Short intervals | 96 | 28,418 → 28,418 | 9,699,838 → 9,699,838 | 78,012 → 78,012 |
| Other controls | 432 | 2,093,817 → 2,080,192 | 3,448,771,100 → 3,444,539,909 | 18,171,044 → 18,171,044 |
| Replayed searches | 14 | 727,924 → 727,924 | 2,546,293,514 → 2,546,293,514 | 13,448,551 → 13,448,551 |

Across all six rows, 2,843 pairs used fewer requests and bytes,
2,591 reduced the peak and none increased any of the three. Among
the 432 controls all changes were on the two public schedules.
`bppc8-02` gained a proof with reversed order at a 32-LP cap.
Because the probe lets every LP finish, its baseline count on
the long intervals reached 1,756,006 pivots. The timed CLI stopped
one of those searches early.

## Recovering the full price equation

In some equivalent forms, one unrestricted variable carries the
entire objective. Its defining equation can involve signed copies
of other variables. Restoring that total in isolation can leave a
residual larger than the allowed tolerance, even when the remaining
coordinates can absorb it. Near 848 million, adjacent binary64
values are about `1.19e-7` apart.

For a total over bounded integer columns with potentially coarse
spacing, the solver can [project the total](../src/pdlp/milp/reduce/singletons.rs)
after resolving copies and reverse both maps before validating the
point. [Recovery](../src/pdlp/milp/repair/lift.rs) can try a change
within tolerance to an unpriced free continuous copy. The solver
checks the entire original point and price before publishing it.
It never changes an integer or widens the tolerance.

| `sp98ir` trials | Pairs | Numerical errors | Points with bounds | Optima |
| --- | ---: | ---: | ---: | ---: |
| Ten orders at one LP in two forms | 20 | 14 → 0 | 6 → 20 | 0 |
| Ten further orders at 64 LPs in two forms | 20 | 10 → 0 | 10 → 20 | 0 |
| Two wider comparisons at 64 LPs | 2 | 2 → 0 | 0 → 2 | 0 |

All 42 trials kept their original lower bounds, LP counts and pivots.
The largest residual after recovery was below `9.90e-9`. None closed
the gap. The generator made no price transfers on `sp98ir`, so the
two forms for the same order repeat the same cost structure. We
could not compare heap use on failed recoveries because the probe
rejects numerical errors.

## Controls and unfinished searches

Of the [6,896 paired CLI trials](results/milp/loads/runs.tsv),
audited matches rose from 5,350 to 6,710. Supplied matches rose
from 5,214 to 6,574. All gains came from the schedule comparisons.

| Other panels | Pairs | Supplied, both | Audited, both | Solve seconds |
| --- | ---: | ---: | ---: | ---: |
| Sample, 53 earlier presentations | 1,272 | 1,219 | 1,272 | 77.58 → 79.37 |
| Sample, 44 price rewrites | 1,056 | 1,012 | 1,056 | 64.35 → 66.20 |
| Compact, five rounds | 360 | 280 | 300 | 75.36 → 75.32 |
| Compact, shifted | 72 | 56 | 60 | 15.58 → 15.25 |
| Compact, signed copies | 72 | 55 | 59 | 17.13 → 16.37 |
| Compact, 64 LPs | 72 | 51 | 55 | 2.73 → 2.72 |
| Two further rewrites at 64 LPs | 144 | 93 | 100 | 8.01 → 8.01 |
| Large totals at 1 or 64 LPs | 40 | 0 | 0 | 8.64 → 8.62 |

All 97 sample presentations kept the same status, objective,
bound, residual, LP count and pivot count for each model.
The [reference discrepancy for `ic97_potential`](milp-sample.md)
accounts for 23/24 supplied against 24/24 audited. The
[transferred costs](milp-charges.md) leave feasible prices intact.
Across these presentations there were 915,755 LPs and 18,294,021
pivots. `timtab1` alone took 17,217,608 pivots. Its solve time rose
from 43.26 to 47.14 seconds. The other 23 together fell from
98.67 to 98.44 seconds. See the [follow-up](milp-pivots.md) for
a correction and repeated measurements.

The five compact rounds had 12 timeouts apiece. All incumbents
held. Seven bounds improved and 14 weakened beyond a relative
or absolute `1e-8`. The shifted run also had 12 timeouts with one
stronger and five weaker bounds. On signed copies the 12 common
timeouts kept their incumbents with three stronger and four
weaker bounds. `sp98ir` now also returned a point at timeout.
`bppc8-02` took 0.54 ms after 918 ms in that run. It had taken
a search to get the same optimum of 507.

At 64 LPs in the original order, work changed only on
`neos-1396125`, by two more pivots. Across the next two rewrites
six searches used fewer pivots and four used more. Both forms
of `ran14x18-disj-8` had weaker bounds. A repeat on seven models
in both forms with the allocation probe removed the clock limit.
All 14 pairs then matched on every result field, including the
759 LPs and 171,496 pivots. This test leaves the variation in
the timed runs visible.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/loads/runs.tsv`. Use the same
current scripts on both builds. The [binary hashes](results/milp/loads/binaries.sha256),
[solver counts](results/milp/loads/passes.tsv) and
[allocation changes](results/milp/loads/allocations.tsv)
identify the expected inputs and results.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_capacity_choices test_check_interval_tilings \
  test_check_milp_forms test_compare_known_milp
mise run bench-test
```
