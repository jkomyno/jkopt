# Where fleet search loses time

The [pooled-load follow-up](fleet.md#pooling-fixed-charge-loads) tests the two losses together. The measurements below describe the earlier solver.

**Investigate bound progress on the older models and incumbent improvement
on the new models separately.** The first feasible schedule already arrives
in less than 0.21 ms in all 60 full jkopt searches. On three older models
the returned schedule matched the best cost in every trial while the bound
still excluded a conclusion at 250 ms. On three new models a separate
32-solve run already had the final bound but still needed a better schedule.
Keep solver policy unchanged until a change helps more than one model at
equal work and at equal time.

## Historical one-second results

The [72-model MIPLIB study](results/choices-four.tsv) has one return per
model and solver. Compare finite unflagged values with the same objective
sense and relative and absolute tie tolerances of 1e-8. Each field uses its
own overlap. Joint outcomes require both gaps and both fields.

| Opponent | Paired costs | Paired bounds | Joint | jkopt worse on both | Better cost, weaker bound | Joint on time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gurobi | 56 | 65 | 56 | 21 | 0 | 8 |
| HiGHS | 52 | 64 | 52 | 10 | 7 | 3 |
| SCIP | 51 | 63 | 51 | 4 | 12 | 6 |

Every joint pair returned on time tied on both fields. Including late
returns, jkopt had 60 usable points out of 72, Gurobi 57, HiGHS 53 and
SCIP 52. Requiring return within one second leaves 11, 16, 7 and 9.
The disputed bound on supportcase26 gives jkopt no paired credit.
The final returns say little about when any quality difference emerged.

## Fresh fleet results

Six evaluation seeds were fixed before measurement. Each model has five
vehicles, 24 jobs and 12 slots. The three solvers ran serially in five
rotations on one macOS arm64 host. Use one thread, the legacy 1e-8 target,
250 ms per solve, and separate runs capped at 1, 32 and 1,000,000 nodes.
The release CLI at revision `6850463` used default features and the default
iteration allowance. HiGHS used highspy 1.16.1 and SCIP used PySCIPOpt 6.3.0.
Keep this diagnostic separate from the 1e-6 comparison.

Each pair below gives jkopt cost / lower bound, rounded to the displayed
precision. Values and work repeated across all five rotations per model.
Times are full-search medians with the observed range in milliseconds.

| Seed | 1 LP | 32 LPs | Final cost and bound | LP solves | Iterations | jkopt ms | HiGHS ms | SCIP ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3001 | 429 / 400 | 414 / 400 | 403 | 1592 | 69207 | 184.7 (183.7–190.5) | 186.7 (186.2–187.9) | 252.0 (251.7–252.4) |
| 3002 | 344 / 326 | 344 / 328 | 328 | 54 | 5201 | 12.9 (12.8–13.0) | 72.3 (71.7–72.6) | 42.2 (41.0–42.6) |
| 3003 | 286 / 247 | 255 / 247 | 248 | 1235 | 100288 | 226.9 (226.4–228.1) | 91.8 (91.4–91.9) | 26.2 (25.9–27.1) |
| 3004 | 375 / 326 | 371 / 326 | 327 | 3455 | 56846 | 193.0 (191.9–195.8) | 117.7 (117.1–123.8) | 30.4 (29.9–31.3) |
| 3005 | 447 / 410 | 442 / 410 | 410 | 455 | 9583 | 31.5 (31.4–31.8) | 164.2 (163.2–166.9) | 250.1 (250.0–250.1) |
| 3006 | 381 / 351 | 381 / 354 | 354 | 3295 | 65326 | 235.7 (234.0–239.5) | 150.3 (149.8–154.5) | 250.1 (250.1–250.7) |

jkopt and HiGHS each returned 30/30 on-time optima. SCIP returned 15/30.
All 15 SCIP returns on 3001, 3005 and 3006 exceeded the deadline before
rounding. jkopt's range beat HiGHS on 3002 and 3005 and trailed on 3003,
3004 and 3006. The 3001 ranges overlap. The median jkopt gap fell from
8.08% at one LP solve to 5.87% at 32. The 32-solve cost exceeded the
eventual best cost by 7 to 44 units while the bounds were within three.

## Same-host control

Replaying the [old archive](results/fleet-larger.jsonl) gives 5, 17 and
24 on-time optima for jkopt, HiGHS and SCIP. Rerunning the same models
with the same binary and host as the new evaluation gives **5, 30 and 30**.
The old archive overlapped builds. These changes do not isolate a cause.

| Seed | Best checked cost | Final jkopt cost / bound | jkopt LP solves | On-time optima |
| --- | ---: | ---: | ---: | ---: |
| 2001 | 260 | 260 / 258 | 2094–2103 | 0/5 |
| 2002 | 405 | 412 / 404 | 2811–2905 | 0/5 |
| 2003 | 370 | 370 / 370 | 1249 | 5/5 |
| 2004 | 378 | 378 / 375 | 3191–3269 | 0/5 |
| 2005 | 315 | 315 / 313 | 1717–1727 | 0/5 |
| 2006 | 385 | 388 / 382.6 | 5020–5079 | 0/5 |

All 25 other jkopt returns exceeded 250 ms. Twenty returns matched the
best checked schedule, including 15 late ones. Study cut strength and bound
propagation on 2001, 2004 and 2005, then measure whether a bounded repair
step improves 2002 and 2006. Reserve new seeds for evaluation. Sample
relaxation and restoration time before assigning the slowdown to a phase.

For jkopt, nodes count LP starts including cut rounds. Iterations include
simplex, crossover, pricing and projection work. HiGHS reports its MIP
nodes and simplex iterations, SCIP its own nodes and LP iterations. Compare
work only within a solver. Independent capped solves give no trace of
incumbent updates in the full search. The checker recomputes feasible
schedules and rejects bounds exceeding any checked cost. Optimality counts
rely on solver status. No independent proof of a large optimum was replayed.

## Reproduction

Run from the repository root. Measurement files are local scratch data.

```sh
mise exec -- cargo build --release --locked --bin jkopt
mise exec -- uv run scripts/test_fleet.py
mise exec -- uv run scripts/fleet.py --larger --replay benchmarks/results/fleet-larger.jsonl
mise exec -- uv run scripts/fleet.py --smoke > /tmp/fleet-smoke.jsonl
mise exec -- uv run scripts/fleet.py --larger --seeds 3001 3002 3003 3004 3005 3006 --probe-nodes 32 > /tmp/fleet-fresh.jsonl
mise exec -- uv run scripts/fleet.py --larger --seeds 3001 3002 3003 3004 3005 3006 --probe-nodes 32 --replay /tmp/fleet-fresh.jsonl
mise exec -- uv run scripts/fleet.py --larger > /tmp/fleet-old-host.jsonl
mise exec -- uv run scripts/fleet.py --larger --replay /tmp/fleet-old-host.jsonl
```

The measured runs used `--binary .cache/jkopt-no-direct`, a saved copy of
the default release binary. The fresh replay covered 288 records and the
control 198. Both include 18 tiny controls at one second with only the root
and full budgets. Enumeration gave 120, 82 and 100. No schedule failed
replay and no bound crossed a checked cost.
