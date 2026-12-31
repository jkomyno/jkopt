# Reusing the timetable direction vector

The [peak load comparison](milp-loads.md#controls-and-unfinished-searches)
found that `timtab1` spent 3.88 more seconds on 97 solves at identical
LP and pivot counts. This study checks the correction on the same
inputs and tests whether it transfers to new networks.

On each dual simplex pivot the solver multiplies the violated row
by the inverse basis. It then uses this vector to choose a leaving
row and changes it in place to update the basis. Passing a full
256-double vector by value let the cost of the same operations
vary with the calling context. In our development runs, some
transformed problems took about 19% more cycles than the original
presentation with the same pivots.

The [basis](../src/pdlp/milp/tension/circuit/proof/basis.rs)
now borrows one 128-byte aligned work vector in each pivot loop.
It clears only the padded row width. Tests start with NaNs and
exercise every width through 256 across repeated updates and
rollback. They check that the active slice always gets overwritten
and the unused tail remains untouched.

We tried borrowing the vector alone, returning an aligned vector
and reusing an aligned vector across pivots. The last used the
fewest instructions of those three in the pilot. Initializing it
directly from the first term of a nonempty row saved another
0.4% of instructions with little change in time. We kept the
simpler zero fill.

## Direct repeats against the earlier solver

The first four tables in the [run list](results/milp/steps/runs.tsv)
compare `099fb01d` with `ee42a6a1`. This includes the new scheduling
and recovery paths. The table shows medians per solve on `timtab1`.

| Presentation | Pairs | LPs | Pivots | Billion cycles | Milliseconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, reverse and permuted | 9 | 9,325 | 169,133 | 1.86 → 1.79 | 422.2 → 407.8 |
| Shifts and other changes | 15 | 9,325 | 169,133 | 1.85 → 1.78 | 419.5 → 403.8 |
| Price transfers and other changes | 15 | 9,325 | 169,133 | 1.85 → 1.79 | 428.0 → 414.7 |
| Signed copies and other changes | 5 | 9,286 | 189,946 | 2.00 → 1.92 | 456.6 → 439.3 |

All 44 pairs took fewer instructions, cycles and seconds. Pivots
matched on every pair. Total instructions fell 1.64%, cycles fell
3.69% and solve time fell 3.61%. The fixed 169,133 pivots on the
original model remain a target for search improvements.

The five [signed-copy repeats](results/milp/steps/repeat-load.tsv)
also included two other models.

- `bppc8-02` reached 507 every time. Median solve time fell
  from 923.56 ms to 0.51 ms, LPs from 10,628 to zero and
  pivots from 230,992 to zero. Median whole-process instruction
  counts fell from 18.27 billion to 41.37 million. Parsing
  and validation still take work.
- `sp98ir` returned a point at 245,321,632.80 and a lower
  bound at 216,772,045.55 in all five runs after five numerical
  errors. The residual was below `5.28e-11` each time. All
  five hit the one-second limit. Neither build scored a pass.

## Replaying the sample

The remaining tables compare `73335373` and `ee42a6a1` to isolate
the work vector change. Both builds passed **24/24 audited checks**
and **23/24 supplied checks** in each of 97 presentations. The
[difference on `ic97_potential`](milp-sample.md#why-the-scores-differ)
accounts for all 97 misses against the supplied references.

The 2,328 pairs matched on status, objective, lower or upper bound,
residual, LP count and pivot count. The largest residual was below
`2.49e-9`. Total solver work was 915,755 LPs and 18,294,021 pivots,
of which 17,217,608 came from `timtab1`.

| Group | Pairs | Billion instructions | Billion cycles | Solve seconds |
| --- | ---: | ---: | ---: | ---: |
| `timtab1` | 97 | 905.09 → 890.10 | 204.10 → 181.50 | 47.65 → 42.45 |
| All models including `timtab1` | 2,328 | 2,865.85 → 2,850.59 | 676.02 → 652.89 | 147.35 → 142.30 |

On `timtab1` all 97 comparisons used fewer instructions, 95 used
fewer cycles and 94 were faster. Over the whole sample, 847 took
more instructions and 874 took longer. Together the other 23
models took 99.69 → 99.85 seconds. These measurements give little
evidence of a speed change outside the timetable path.

The [allocation probe](milp-coordinates.md#allocation-counts)
compares `timtab1` and `timtab1CUTS` without a time limit, with
caps of 1, 6,400 or 10,000 LPs. The [34 pairs](results/milp/steps/allocations.tsv)
included shifts, signed copies and price transfers. Every field
matched across builds and on a second run. Totals were 243,283 LPs,
4,581,355 pivots, 4,857 allocation requests and 236,788,841 requested
bytes. The largest live heap measured in a solve was 4,137,756 bytes.

## New networks and fares

The [timetable driver](../scripts/check_timetables.py) enumerates
the optima on the tiny networks and phase grids. For the larger
networks and changes in fares, it checks the returned point and
requires the solver to close its gap within the limits to count
a pass. These larger trials have no independent optimum here.

| Panel | Pairs | Passed, both | Pivots | Billion instructions | Solve seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tiny | 96 | 96 | 8,631 | 3.78 → 3.78 | 0.113 → 0.113 |
| Phase grids | 96 | 96 | 18,648 | 5.865 → 5.864 | 0.231 → 0.229 |
| Fares, two rounds | 24 | 20 | 5,495,011 → 5,549,717 | 295.37 → 293.21 | 13.871 → 13.523 |
| Networks, two rounds | 60 | 50 | 7,844,194 → 8,022,775 | 363.53 → 365.11 | 18.066 → 17.745 |
| Networks at 4,096 LPs | 30 | 15 | 1,195,894 | 68.20 → 67.16 | 3.291 → 3.176 |
| Fares at 5,600 LPs | 12 | 1 | 1,384,780 | 89.69 → 88.49 | 4.127 → 3.999 |

Every pair returned verified points, with the same status and bound.
Across the 14 timeouts the solver did more work in the available second.
On [`fare-973197-10`](results/milp/steps/time-fares.tsv) the incumbent
improved from 780,674 to 775,306 in both rounds. The other objectives
held. The 26 runs that reached their LP cap and all 278 completed
solves used the same number of LPs and pivots as before.

## Reproduce the comparison

We used the [same machine and limits](milp-loads.md) on
December 31, 2026. Other local tests and builds overlapped part
of the run. Timings and cycles vary with machine load. The
[saved counts](results/milp/steps/passes.tsv) refer to the
same original and audited objectives as in the schedule study.

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
for the three [solver revisions](results/milp/steps/binaries.sha256).
Use `runs=benchmarks/results/milp/steps/runs.tsv` in the
[replay loop](milp-windings.md#reproduce-the-comparison).
The `check_timetables` rows use a separate driver. The following
tests regenerate the small exhaustive references, check the
measured results and compare every pair of heap records.

```sh
PYTHONPATH=scripts mise exec -- uv run --no-project --python 3.12 \
  --with highspy==1.16.1 --with numpy==2.5.5 python -m unittest \
  test_report_windings
mise run bench-test
```
