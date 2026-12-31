# Bounded integer decisions with shared neighbors

On `flugplinf`, jkopt can now establish infeasibility before solving an
LP. Across [50 layouts](results/milp/elimination/runs.tsv), both builds
rejected all 50. Total solve time fell from 403.37 to 3.92 ms. The
change removed 81,132 LPs and 192,961 pivots. With a one-LP limit,
the earlier build stopped early on [all 11 additional trials](results/milp/elimination/passes.tsv).
The new build answered all 11.

The [release builds](results/milp/elimination/binaries.sha256) compare
`99393f81` and `da03a5fd` on December 31, 2026. Each of the 4,587 paired
trials used one CPU thread on an M5 Pro, `direct`, one second per
model, tolerance `1e-8` and any tighter LP limit in the run list.
The first solver alternates within tables. Solve time excludes parsing
and export. Retired instructions cover the whole process.

## Which models qualify

The solver [orders variables by the rows they share](../src/pdlp/milp/eliminate.rs).
It first removes nonfixed continuous variables, then integer variables.
Each removal requires at most two remaining neighbors. Removing a
variable joins its neighbors. This lets two triples share a decision
or even an edge. A long chain, a fan of triples and several disconnected
groups can all use the same search.

For fixed neighbor values, each local row cuts the current variable's
domain to an interval. A continuous variable qualifies when exact
division makes all its finite endpoints integral. For an integer row,
the solver rescales each term by a power of two and bounds the error
of rounding it over the whole variable domain. The resulting row can
admit extra points. It preserves every feasible integer assignment.
The solver checks a reconstructed point against the input rows with
zero tolerance and recomputes its objective. A failed check sends the
model back to the general solver.

At each step the search minimizes the variable cost plus conditional
minima from earlier steps. Those terms cover disjoint decisions.
The root minima therefore add up to a lower bound in minimization
units. A matching point establishes optimality. An empty component
or a bound above a verified budget proves infeasibility. A dense
budget must be exactly proportional to the objective. Any opposite
side still has to hold at the returned point.

There are at most 128 columns, 512 rows, 128 values per integer,
65,536 cached costs and 1,048,576 units of work for evaluating
rows and prior costs. At least one integer must have a declared
span from 2 through 127. The solver bounds signed prices and selected
coordinates by 2²⁰ in magnitude. The objective offset must be
integral with magnitude at most 2⁴⁷. Reaching a resource limit or finding
a wider intermediate group abandons this attempt. LP counters do
not count the work of evaluating these intervals.

## Independent references

The [stock cases](../scripts/check_stock_bands.py) have 4 to 15
periods. State changes can use different units, signed rates or
a band of allowed transitions. The reference enumerates consecutive
stock levels, then takes the cheapest admissible flow and extra capacity.
Increasing flow cannot reduce either cost. The [group cases](../scripts/check_local_costs.py)
enumerate every allocation on 4 to 7 decisions. Each surcharge is
the maximum of zero and two signed affine costs. Some instances in
each family impose a budget below the independently computed minimum.

The [generator tests](../scripts/test_check_stock_bands.py) check
32 written MPS inputs against HiGHS. The [Rust tests](../src/pdlp/milp/eliminate/tests.rs)
compare 384 signed objective and budget combinations to exhaustive
search and 512 finely spaced rows to integer arithmetic. The latter
check that rounding retains every feasible assignment, including
where distinct faces coincide after rescaling.

## Generated models

The trials include repeated rewrites of 1,862 distinct inputs. Each
exported answer is checked on the submitted model and the original.
The extra inputs use separate seeds. The first two rows include the
last two.

| Family | Inputs | Trials | Earlier passes | New optima | New infeasibility results |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stock balances | 1,230 | 1,830 | 72 | 915 | 915 |
| Overlapping cost groups | 632 | 1,016 | 614 | 680 | 336 |
| Extra stock balances | 700 | 940 | 9 | 470 | 470 |
| Extra cost groups | 560 | 752 | 454 | 504 | 248 |

At a one-LP limit, passes rose from 624 to 2,596 of 2,596. At 64 LPs
they rose from 62 to 250 of 250. All 2,846 trials finished before
the first LP. The earlier solver used 15,922 LPs and 1,492,790
pivots. The largest measured residual fell from `1.31e-10` to
`6.82e-13`.

Total solve time fell from 6.777 to 0.218 seconds. All 2,846 solves
were faster, though instruction counts rose in 840 processes. Total
instructions fell from 217.22 to 56.32 billion.

## Sample and wider controls

Across [49 trials per sample model](milp-sample.md), both builds
passed 1,127/1,176 supplied and 1,176/1,176 audited checks.
Only `flugplinf` changed the LP and pivot counts. The 49 trials on
that model saved 73,657 LPs and 175,009 pivots. Total sample solve
time moved from 70.20 to 69.89 seconds. The longest call rose from
496 to 503 ms.

On the [72-model panel](results/milp/elimination/compact.tsv), both
builds passed 55 supplied and 59 audited checks with 13 timeouts in
each of three rounds. In 20 comparisons across seven unfinished
models the new build left a weaker bound. At the [64-LP limit](results/milp/elimination/fixed.tsv),
the bounds matched. The [simplex follow-up](milp-throughput.md)
compares both builds with a third that reuses LP storage.

## Allocation counts

A [separate probe](milp-coordinates.md#allocation-counts) records
Rust allocation requests during each solve. Each of the 23 tables
repeated byte for byte. Of 2,986 pairs, 2,869 reduced allocation
count, requested bytes and peak live bytes. None increased. Peaks
below are the largest individual measurement in each group.

| Trials | Requests before | Requests after | Bytes before | Bytes after | Peak before | Peak after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Generated, 2,846 | 5,014,682 | 82,480 | 3,881,431,405 | 14,649,897 | 284,006 | 39,392 |
| `flugplinf`, 20 | 336,204 | 627 | 59,837,999 | 115,923 | 63,514 | 7,922 |

The probe excludes stack storage. Constructing the plan in place
and packing the row coefficients reduced the combined frame sizes
for setup and its caller on this release build from 100,912 bytes
in `e44cfcb8` to 29,104 bytes in `da03a5fd`. These numbers come from
the ARM64 prologues. They exclude recursive calls and the small cost
table used during the search.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/elimination/runs.tsv` and builds
`99393f81` and `da03a5fd`. Use this study's scripts for both solver builds.
The [passes](results/milp/elimination/passes.tsv) and
[allocation changes](results/milp/elimination/allocations.tsv) record
expected counts for every table. The tests recount the raw results,
match all tables to the run list and check the totals for the study.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_check_stock_bands test_check_milp_forms test_compare_known_milp
mise run bench-test
```
