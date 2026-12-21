# Solver follow-up on Apple M5 Pro

This development study compares changes against `dcff39d` on the same host.
All comparisons use one solver thread. Some panels overlapped other CPU jobs.
Use counts and paired checks first. Small timing differences need isolated
repeats. Neither repeated trials nor reversing input order adds new models.

## Where the time went

The [balanced panel](results/balanced-panel.tsv) ran 180 trials across eight
models, with three trials per configuration. CPU auto passed 42/42 and had
the lowest checked median at 13 of the 14 model and tolerance combinations.
The clearest wins came from structure. At 1e-6 the two chainsing inputs took
0.65 and 0.52 ms against Clarabel's 33.5 and 54.5 ms. On the two lots models,
jkopt took 12 and 14 microseconds against HiGHS at 8.25 and 1.58 ms.
The QP timings overlap. PIQP beat auto on qpcboei1 at 1e-4 by about 0.19 ms.
These inputs were selected to exercise specific paths. The panel cannot
estimate an overall win rate.

```sh
mise run bench -- --cpu --balanced --suite netlib --suite maros --suite cblib --suite lots \
  --instance scsd6 --instance scsd8 --instance qpcboei1 --instance qpcboei2 \
  --instance chainsing-1000-1 --instance chainsing-1000-2 --instance lots-8 --instance lots-16 \
  --solver jkopt --solver clarabel --solver piqp --solver highs --trials 3
```

[Device calibration](results/device-calibration.tsv) ran CPU auto, CPU PDHG
in f32 and f64, and Metal PDHG in f32, including setup. On assignment-256
Metal beat f32 CPU PDHG by 2.11×, but CPU matching took 2.66 ms versus
275 ms on Metal. On assignment-64 Metal was slower even at matched precision.
[Fresh solves](results/device-replay.tsv) used the [measured routing option](../bench/README.md#reuse-a-measured-route)
and passed all four checks. Each chose CPU auto. This is a rule for repeats
on the same machine and revision. A decision for unseen inputs still needs
more data. CUDA was unavailable here.

## MILP search

[Profile enumeration](results/fleet-conflicts.tsv) prices exact unused
machine capacity in a dynamic program. The cheapest completion of a partial
choice gives a lower bound. If a set of packing rows has fewer slots than
the sum of each job's minimum occupancy there, no placement can work.
The solver tries intersections of the sets of rows occupied by pairs of
jobs. It may miss a conflict, which costs time. It can only advance to a
higher price after excluding every cheaper profile. A cutoff leaves the
current price possible. The final assignment must pass the original rows.

The panel used `fleet.generate(seed, 5, 24, 12)` for 2001–2006, 3001–3006,
4001–4006, 5001–5100 and 6001–6100. Each MPS was solved as written and after
reversing constraint rows and whole column groups. The gap was 1e-6 with
250 ms per solve. We recomputed costs and capacity, slot and assignment
feasibility with `fleet.audit`. A separate [HiGHS check](results/fleet-conflicts-highs.tsv)
solved all 218 original models at 1e-8 using the existing fleet checker.
Every reported optimum agrees and every bound contains that optimum.

| Budget | Previous | Current |
| --- | ---: | ---: |
| Closed before LP, both orders combined | 392/436 | 424/436 |
| Closed with at most one LP | 392/436 | 425/436 |
| Closed in full search on the 44 previous misses | 30/44 | 40/44 |
| Total solver seconds on those 44 | 5.87 | 1.42 |

The initial screen took 147 ms in aggregate, up from 112 ms. Each large
panel closed 97/100 before an LP in both orders. Seed 3004 closed at 327.
The 11 remaining node limits and four full-search timeouts are visible in
the table. Both orders of 5048, reversed 5078 and original 6031 timed out.

On the [38 compact MIPLIB inputs](results/branch-pricing.tsv), replacing
the current weighted score with the product of the two predicted gains
(each floored at 1e-9) improved bounds at the expense of incumbents.
Each build had one second. Both had six accepted optima, two infeasibility
claims consistent with the reference, 29 timeouts and the same rejected
bound on supportcase26. Reference agreement does not independently prove
infeasibility. Across 35 comparable rows the weighted rule won 12 objective
comparisons to five and 13 gap comparisons to ten. The product won 12 bound
comparisons to five. Ties use 1e-6 times the larger magnitude or one.
Keep the weighted rule and test switching only after an incumbent is found.

Only the weighted build recorded search timings. Of 28 measured initial
root bounds, 15 improved before branching. Main LP calls took 20.71 s in
aggregate and mixed-integer rounding separation took 0.64 s.
The [fixed-work replay](milp-reoptimization.md) found the largest savings
in feasibility pump projections outside those LP counters. Probes,
neighborhoods and specialized solvers also sit outside the counters.
The first root bound includes presolve.
Use `--search-stats` with `jkopt solve --method milp` or run the comparison
with `scripts/compare_miplib.py BINARY --gap 1e-6 --search-stats --seconds 1`.
Omitting the gap preserves legacy studies. The feasibility audit stays at 1e-8.

## HSD proof recovery and refinement

The [60 LP relaxations](results/hsd-anchor.tsv) used the release trace worker
with `direct`, a 30 s limit, tolerance 1e-4 and four concurrent processes.
The worker replays each certificate on the original LP outside the timer.
We checked the resulting claim against the pinned subset.

| Outcome | Previous | Current |
| --- | ---: | ---: |
| Verified infeasible | 34 | 34 |
| Verified unbounded | 4 | 7 |
| Time limit | 22 | 19 |
| SGM10 in seconds, charging misses 30 s | 9.63 | 8.79 |

All three additions were previous timeouts. For n2seq36q, nsrand-ipx and
s55 the reduced cone supplied a direction and a zero-cost feasibility
search recovered a starting point. Tightened inequalities serve only to
find interior points. A failure there cannot prove infeasibility. The
remaining six infeasible and thirteen unbounded cases reached the limit.
The three historical false optima on neos-1354092, satellites2-25 and
cplex2 returned verified infeasibility.

[Netlib](results/hsd-progress.tsv) passed all 77 models at both 1e-4 and
1e-8, including independent residual and objective checks. Total 1e-8
time fell from 110.9 to 44.1 s. The loose panel rose from 28.2 to 28.9 s.
The earlier bounded basis trial targets prolonged moderate residuals.
In [three alternating runs](results/hsd-tail.tsv) at 1e-8 the pilot4 median
fell from 47.34 to 0.84 s and bnl1 from 7.77 to 0.92 s. The trial build
predated a minimum two-check delay on very small models. The final build
passed the full panel. Keep HSD opt-in.

## Cone programs

A [later paired comparison](conic-assignments.md) on the same panel
raised automatic selection from 10 to 18 verified solves. All eight
schedules passed in both orders. The 23 remaining cases timed out.

The [original 41-case audit](results/cblib-routing.tsv) used 0.5 s and 1e-6.
Explicit PDHG verified four and automatic structural selection verified ten,
including nine chainsing models. Clarabel claimed 21 and verified nine.
One run is insufficient to rank the methods by a one-case difference.
The automatic path already existed in Rust. This change exposes it in the
comparison. The remaining 31 cases timed out.

[Exact recovery](results/socp-incidence.jsonl) is a separate Python
experiment. The reductions use matrix incidence and cone coordinates.
The verifier accumulates sparse products over integers before dividing by
a common denominator. All 25 bounds matched the slower fraction-by-fraction
replay. Reordering blocks and linear coordinates also passed. Corrupt
primal and dual witnesses were rejected. Median generation plus replay
times were 5 ms on sambal and 73, 406, 486 and 1,036 ms on the scaled
50×50, 100×50, 100×100 and 200×100 schedules. Only the largest missed
500 ms in these trials. The 100×100 margin is small.

```sh
mise exec -- uv run scripts/compare_cblib.py --solvers jkopt clarabel --method auto --time-limit 0.5
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 mise exec -- uv run scripts/exact_socp.py
```
