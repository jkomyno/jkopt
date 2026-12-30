# Periodic timetables under a search limit

On `timtab1` and `timtab1CUTS`, both builds passed all **60 trials**.
With the same 10,668,305 pivots, total solver time fell from 27.09 to
26.28 seconds. All 60 pairs used fewer CPU instructions. At 6,400
relaxations the incumbent stayed at 764,772 and its certified lower
bound rose from 677,044 to 682,938.33, rounded for display.

## Conditions

We compared `8c98e2e2` and `f31fae63` on one M5 Pro CPU thread on
December 30. Both release builds used `direct`, one second per
invocation and tolerance `1e-8`. The runs alternated which solver
went first. Neither used a GPU. The [run list](results/milp/windings/runs.tsv)
and [binary digests](results/milp/windings/binaries.sha256) identify
the commands and builds. Retired instructions cover the process
including parsing and export. Solver times exclude both.

The [12 paired public solves](results/milp/windings/duration.tsv)
used the original order, a reversal and a shuffle twice per input.
Another 48 pairs used 12 transformations with two seeds per model.
The [form generator](../scripts/mps_forms.py) varies signs, scales,
redundant rows, equality splits, slacks, objective equations and
integer coordinates where applicable. These are related inputs,
so the 60 results measure repeatability across representations.

| Both public schedules | Before | After |
| --- | ---: | ---: |
| Median solve time across 60 trials | 440.30 ms | 427.78 ms |
| Slowest solve | 474.40 ms | 461.02 ms |
| Total instructions | 581.31 billion | 563.88 billion |
| LP relaxations | 558,525 | 558,525 |
| Largest checked residual | 3.65e-11 | 3.65e-11 |

## Search and certificates

[Phase search](../src/pdlp/milp/tension/circuit/phases.rs) moves
groups of events together. Only links with one endpoint in the group
change cost. The solver stores those links by direction and shares
a circular price table across equal smoothing rates. Up to 64 shift
choices fit in one word. Visiting set bits in increasing order preserves
the random rank choice and the tie rule.

During the last three sweeps the solver minimizes the actual fare
with deterministic ties. A second visit to the same group cannot
improve its cost unless a crossing link changed. Two masks track events
that moved in the preceding and current sweeps. Together they cover
all changes since the last visit, even after reshuffling the groups.
[Tests](../src/pdlp/milp/tension/circuit/phases.rs) compare these sweeps
with full scans across periods from 2 to 64.

[The proof search](../src/pdlp/milp/tension/circuit/proof/search.rs)
branches when a circuit length lies between admissible multiples
of the period. On descent the parent has already passed the bound
and active cut checks. The new row gets the first pricing test.
On rollback, the sibling can have changed the active cuts, so the
solver scans them again. A dual step that reaches the cutoff needs
updated prices and row indices for the certificate. It can skip
the primal and inverse updates because that basis will be discarded
or restored immediately. Failure to certify abandons the proof.

### A bound for the unvisited side

Suppose the rows of `B` have dual prices `w` and the unvisited
branch adds `r x ≥ b`. For a proposed price `y ≥ 0`, set
`a = r B⁻¹` and replace the old prices with `w − y a`.
Adding the row at price `y` then preserves the column combination.
The simplex ratio suggests `y` without a second optimization.
[The checker](../src/pdlp/milp/tension/circuit/proof/basis.rs)
rounds multipliers to a common denominator of 2²⁰, discards
inadmissible negative prices and charges each remaining coefficient
error at its worst box endpoint. It uses integer arithmetic for this
bound on scaled costs. The [conversion to original units](../src/pdlp/milp/tension/circuit/proof.rs)
also accounts for input rounding.

The global bound is limited by the weakest open subtree and by the
cutoff. The stack stores the minimum over pending siblings. When an
earlier bound blocks further progress, the solver can skip pricing
the next alternative. The [three-link regression test](../src/pdlp/milp/tension/circuit/proof/tests.rs)
forces the first choice to cost 8 and the other to cost 6. With only
two LPs and one pivot, the solver reports 6. A separate test checks
7,680 interruptions against exhaustive optima.

## Allocations

Across ten [ordered](results/milp/windings/heap-duration.tsv) and
[rewritten](results/milp/windings/heap-shift.tsv) solves at the
10,000-LP cap, requests fell from 2,865 to 1,375 and cumulative
requested bytes from 115.41 to 81.99 MB. The largest peak live
allocation total fell from 4.35 to 4.05 MB. For `timtab1` in original
order, the count fell from 266 to 117, bytes from 11.47 to 8.12 MB
and peak live memory from 4.21 to 3.89 MB. These are decimal units
measured [inside the solve](milp-coordinates.md#allocation-counts).

The [cut generator](../src/pdlp/milp/tension/circuit/proof/closure.rs)
uses a contiguous adjacency list. The [projection](../src/pdlp/milp/tension/circuit/proof/project.rs)
compacts root cuts before allocating the smaller matrix. Undo records
use 16-bit indices within the bounded cut pool and omit the working
matrix's alignment padding. All 94 allocation pairs, including the
[compact controls](results/milp/windings/heap-compact.tsv), replayed
byte for byte. Allocation counts and requested bytes fell in 24 pairs
and peak live memory fell in 22. None of the three measures increased.

## Independent and generated schedules

The [small cases](results/milp/windings/time-tiny.tsv) use four free
phases. The [larger grids](results/milp/windings/time-grid.tsv)
have five to eight, with up to 32,768 assignments. For each of 48
new grids the runner also shifts variables, reverses signs, shuffles
columns and reflects rows. Fixed winding counts leave a network
matrix with integral endpoints. Enumerating all integer phases
therefore supplies an independent optimum. Both builds passed
**192/192**. Relaxations fell from 2,647 to 2,614 and pivots from
25,937 to 25,903.

We also ran two rounds on 12 [fare variations](results/milp/windings/time-prices.tsv)
and 30 [new networks](results/milp/windings/time-generated.tsv).
Fares vary by up to 1%, 4%, 12% or 25% before rounding. The generated
networks vary the topology, period, intervals and costs. The original
public price does not apply to a new fare schedule. The planted
solution on a new network gives an upper bound. These larger trials
require a checked point, numerical gap closure and an optimal status
within one second. Their exact optima are unknown.

| Two rounds | Before | After |
| --- | ---: | ---: |
| Accepted fare variations | 22/24 | 22/24 |
| Accepted networks | 50/60 | 50/60 |
| Pivots on the 72 completed pairs | 10,179,146 | 10,179,140 |
| CPU instructions on those pairs | 497.92 billion | 482.62 billion |
| Solve time on those pairs | 23.35 s | 22.60 s |

One fare variation and five networks timed out in both rounds with
verified feasible points. Every one of those 12 lower bounds improved.
The faster code also did more work before time ran out, increasing
pivots on those calls from 4,314,860 to 4,444,083.

At equal LP caps the [public inputs](results/milp/windings/time-limited.tsv),
[changed fares](results/milp/windings/time-pricing.tsv) and two sets
of [new](results/milp/windings/time-networks.tsv)
[networks](results/milp/windings/time-places.tsv) gave 77 pairs.
All 52 unfinished bounds improved. The other 25 bounds and all 77
objectives matched. Pivots fell by three in total. The [separate
6,400-LP check](results/milp/windings/limited.tsv) used 119,076
pivots per solve in both builds.

## Wider controls

[Three orders twice](results/milp/windings/sample.tsv) and
[three combined rewrites](results/milp/windings/sample-mixed.tsv)
retained **216/216 audited** and **207/216 supplied**. Every
disagreement concerned [`ic97_potential`](milp-sample.md#why-the-scores-differ).
Both builds used 94,204 relaxations and 1,713,116 pivots. Process
instructions fell from 283.63 to 280.96 billion and total solve
time from 14.06 to 13.94 seconds.

Each [wider round](results/milp/windings/compact.tsv) retained
53/72 supplied and 57/72 audited. Fifteen timed out. The median
bound on `mas76` was slightly weaker. The [combined rewrite](results/milp/windings/compact-mixed.tsv)
held at 41 supplied and 43 audited with 28 timeouts and a numerical
error on `glass4`. Four timed bounds weakened on that rewrite.
At [64 LPs](results/milp/windings/fixed.tsv) and in 19 larger matched
checks all objectives, bounds and residuals agreed. These comparisons
cover the 15 ordinary timeouts and the four weaker bounds under the
combined rewrite. Pivot counts varied on
[`neos-1396125`](results/milp/windings/repeat-routes.tsv) and
[`berlin_5_8_0`](results/milp/windings/repeat-stages.tsv). The timed
heuristics can stop within a node budget.

## Reproduce the comparison

Follow the [build instructions](milp-coordinates.md#reproduce-the-comparison)
for both revisions, with cached public inputs and absolute `BIN` and `OUT`
paths. On macOS, the timetable runner uses `/usr/bin/time -l` for counters.
The heap probe measures only the single-threaded solve.

```sh
set -ef
mkdir -p "$OUT"
runs=benchmarks/results/milp/windings/runs.tsv
tail -n +2 "$runs" | while IFS="$(printf '\t')" read -r name tool old new options
do
  set -- $options
  case "$tool" in
    check_timetables)
      driver=scripts/check_timetables.py
      set -- --binary "$BIN/$new/jkopt" --baseline "$BIN/$old/jkopt" "$@"
      ;;
    jkopt|jkopt-heap)
      driver=scripts/check_milp_forms.py
      if [ "$tool" = jkopt-heap ]
      then
        driver=scripts/compare_milp_heap.py
      fi
      set -- "$BIN/$new/$tool" --baseline "$BIN/$old/$tool" "$@"
      ;;
    *) exit 1 ;;
  esac
  mise exec -- uv run "$driver" "$@" > "$OUT/$name.tsv"
done
mise exec -- uv run scripts/test_check_timetables.py
mise run bench-test
```
