Archived from an untracked scratch note, `tri/qp.md` (2026-12-18).

## Sparse refinement, LP trials and integer costs

The candidate is `c737068` and the baseline is `131ca4f`. Both use
release builds with `direct` on a shared ten-core Apple Silicon host.
The three-round QP and LP runs alternate or rotate solver order and
use one thread. They started at one-minute load averages of 36.40
and 14.91 respectively. Lean checks overlapped both runs and the
second QP round overlapped a release build. All of these models were
available for development. The comparisons measure the combined changes.

### Maros refinement

In `ccd231a`, sparse QP trials with moderate Hessian entry counts
delay checking the unshifted Newton directions. The pilot showed that
early checks often produced no correction. Delaying all the way to
the square root of machine epsilon hurt `qrecipe` and `powell20`
in exploratory runs. The selected rule uses mean complementarity
below `1e-6` on [eligible trials](../../../architecture.md).
Acceptance still uses the original problem.

The [full QP sweep](../../../../benchmarks/results/pareto/maros-refinement.tsv) used 0.5 s
and `1e-6`. The timer includes solver setup, including PIQP setup and
Gurobi model construction after environment startup. The table counts
strict median wins among models that both solvers verified every round.
Disjoint wins require all candidate times to beat all peer times.
Joint wins require weak improvement on time, primal and dual residuals
and gap, with at least one strict improvement.

| Peer | Verified jkopt / peer | Shared | Faster / slower | Disjoint wins / losses | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 130 / 129 | 129 | 68 / 61 | 16 / 4 | 52 / 59 |
| PIQP 0.8.2 | 130 / 121 | 121 | 74 / 47 | 66 / 34 | 25 / 30 |
| Gurobi 14 | 130 / 30 | 30 | 30 / 0 | 30 / 0 | 7 / 0 |

The same eight cases as in the [earlier run](#full-comparison-at-584e196)
timed out. The baseline also exceeded the budget once on `cont-101`
at 543 ms. Gurobi had 102 license exclusions and six other misses.
Among the 129 cases both builds verified, 22 changed median objective
or residuals. Of those, 20 were faster and 17 increased at least one
residual. On `qscsd8` the primal residual increased from 2.50e-14 to
5.19e-14. The table shows medians and ranges in milliseconds.

| Model | Previous | jkopt | PIQP |
| --- | ---: | ---: | ---: |
| qsctap1 | 2.445 (2.388–2.462) | 2.060 (2.034–2.205) | 1.819 (1.738–1.904) |
| qsctap2 | 11.419 (11.001–11.637) | 9.549 (9.370–9.942) | 9.004 (8.808–9.079) |
| qsctap3 | 17.497 (17.275–18.078) | 14.454 (14.383–14.709) | 12.378 (12.318–12.966) |
| qscsd8 | 9.043 (8.998–9.319) | 8.005 (7.773–8.058) | 6.402 (6.249–6.453) |
| qgrow7 | 3.432 (3.386–3.476) | 3.429 (3.413–4.670) | 3.727 (3.699–3.850) |
| qgrow15 | 7.705 (7.424–7.738) | 7.312 (6.974–9.528) | 8.588 (8.195–9.930) |
| qgrow22 | 14.957 (14.661–15.802) | 13.352 (13.134–13.443) | 15.444 (13.798–16.159) |

The [nine-round retest](../../../../benchmarks/results/pareto/maros-refinement-focus.tsv)
included the four disjoint regressions from the full sweep and both
slower cases with changed scores. The candidate improved 15 of 18
medians. All four original timing losses now had overlapping ranges.
The medians on `lotschd` and `qrecipe` remained higher by 3 and 9
microseconds. The other loss was `cvxqp3_s`, up 37 microseconds.
Median times on the three `qsctap` cases and `qscsd8` fell 11–16%,
with overlapping ranges. PIQP remained faster on all four. On
`qgrow22`, jkopt took 13.106 ms against PIQP's 14.806 ms, also with
overlapping ranges. The retest ended at a one-minute load average
of 35.10. Small differences are inconclusive.

