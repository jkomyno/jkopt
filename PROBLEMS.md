# Open problems

See [benchmarks](benchmarks/README.md) for run history and
[embedded examples](embedded/README.md) for working demos.

## High priorities

The [M5 Pro follow-up](benchmarks/solver-follow-up.md) records the current
measurements and limitations. The balanced panel covers eight selected inputs.

1. **Reduce MILP search cost.** [Replaying the 29 timeouts](benchmarks/milp-reoptimization.md)
   cut the sum of median times from 36.27 s to 25.17 s at matching node
   and iteration counts. Four cases saved 9.82 s. First, trace incumbents
   and bounds on `neos-3754480-nidda` and `timtab1` as the feasibility
   pump budget changes. Compare a fixed number of projection iterations
   with the current time share while respecting the global deadline.
   Then profile sparse basis solves on `assign1-5-8` and rebuilds on
   `cod105` before changing pricing again.
   Keep the weighted branching rule until an alternative improves both
   incumbent and bound quality on unseen inputs.
2. **Recover more [HSD proofs](benchmarks/solver-follow-up.md#hsd-proof-recovery-and-refinement).**
   Original-model replay improved from 38 to 41 of 60 on this host.
   Six infeasible and thirteen unbounded cases still timed out.
   Separate direction recovery from failures to obtain a feasible start.
3. **Expand [SOCP coverage](benchmarks/solver-follow-up.md#cone-programs).**
   [Native assignments](benchmarks/conic-assignments.md) took automatic
   selection from 10/41 to 18/41 at 0.5 s. On the 23 timeouts, start with
   `nql30` and `nql60`. Trace primal feasibility and gap decay separately
   before changing scaling or restarts.
4. **Choose the [algorithm and device](#algorithm-and-device-selection) on unseen inputs.**
   Measured routes cover repeats. Test whether structure and setup costs
   predict the best checked configuration on new inputs and devices.
5. **Improve [fleet packing](benchmarks/solver-follow-up.md#milp-search).**
   The conflict check closed 424/436 ordered inputs before any LP and
   recovered the 327 optimum on seed 3004. Study the full-search timeouts
   on seeds 5048, 5078 and 6031. Reserve new seeds for confirmation.

## Algorithm and device selection

On Apple M1 Pro at `2d4951d`, all nine solves of the [501,264-variable
assignment LP](benchmarks/assignment.tsv) passed independent checks at
`1e-4`. Median times over three trials included session setup and solve.

| Device and method | Median time | Relative objective error |
| --- | ---: | ---: |
| CPU auto, minimum-cost matching, f64 | 30.7 ms | 0 |
| Metal PDHG, f32 | 4.30 s | 1.80e-6 |
| Single-threaded CPU PDHG, f32 | 15.01 s | 1.80e-6 |

- [ ] **Make automatic dispatch hardware-aware.** Recognize exploitable
  structure before choosing a device. Compare total time and accuracy across
  problem sizes while preserving explicit device requests.
- [ ] **Test parallel auction algorithms on GPU.** Compare against
  [CPU matching](src/pdlp/auto/assignment.rs) and GPU PDHG on the same
  assignments. Verify feasibility and objective error on the original LP.
- [ ] **Reuse GPU sessions.** Retain device state and buffers across solves.
  Measure first-solve latency and repeated solves separately.
- [x] **Report both comparisons in the [benchmark tables](bench/README.md#reuse-a-measured-route).**
  Show checked device times and matched PDHG ratios when measured.
  The local runner can reuse a validated route on the same input.

## MILP scorecard

- [ ] **Find feasible points earlier.** The [one-second study](benchmarks/choices.md)
  found points on 30 of 88 difficult development inputs and proved two
  results. All three gains came from one scheduling family. Test whether
  the repair generalizes to other mixed models on fresh inputs.
- [ ] **Improve incumbent quality and bounds.** On [72 compact models](benchmarks/choices.md#four-solvers-on-72-compact-models),
  Gurobi won 31 paired objective comparisons to jkopt's six and 35 bound
  comparisons to 11. HiGHS and SCIP each won 27 bound comparisons.
  Separate root relaxation quality from progress during search. Count
  failed solves and timeouts. The [60-model replay](benchmarks/holdout.md)
  now measures regressions because those models guided development.
- [ ] **Resolve the `supportcase26` audit discrepancy.** MIPLIB v38 gives
  1745.123813. The [independent checker](scripts/check_chain_schedule.py)
  gives about 1745.124182346033. Reconcile the input, reference solution
  and objective conventions. Keep the [rejected bound](benchmarks/milp-23.md#why-the-official-audit-fails)
  outside proof counts until the discrepancy is explained.

## Continuous solvers

- [ ] **Recover missing HSD certificates.** On the remaining timeouts
  distinguish slow convergence, rejected Farkas multipliers, inaccurate
  rays and infeasible starting points. Keep verification on original rows.
- [ ] **Measure the cost of HSD refinement on unseen LPs.** The
  [Netlib repeat](benchmarks/results/hsd-progress.tsv) verified 154/154.
  Tight-tolerance total time dropped from 110.9 to 44.1 s, while the
  loose run rose from 28.2 to 28.9 s. Check the loose-target regressions
  on an isolated machine and keep HSD opt-in.
- [ ] **Improve general SOCP coverage.** The [paired audit](benchmarks/results/conic-assignments.tsv)
  at 1e-6 and 0.5 s added eight schedules and retained nine chainsing
  models and sambal. Test assignment recovery on unseen inputs and
  investigate the remaining families without relaxing the original checks.
- [ ] **Reduce LP factorization cost.** Profile numerical factorization
  and Newton step counts on [dfl001](benchmarks/pareto.md#dfl001-factorization).
  Repeat the full Netlib comparison against HiGHS IPM. Use
  [reordered LPs](benchmarks/lp-balances.md#sensitivity-to-ordering) to
  check that speed and accuracy survive changes in row and column order.
- [ ] **Fix the [diagonal QP regression](benchmarks/qp-splitting.md#regressions-measured).**
  At `1e-6`, `qpcboei2` went from about 0.65 s to 2.7 s. Test the
  curvature cap and suspension rule separately. Preserve the iteration
  savings at `1e-4`.
- [ ] **Reduce [split PDHG](benchmarks/qp-splitting.md#open-decisions) setup and iteration costs.**
  At `1e-6`, verified nondiagonal Maros solves rose from 50/83 to 80/83.
  Test a cheaper initial δ search on small models. Count setup time.
  Measure the effects of including Q in Ruiz and L2 scaling and replacing
  PID with the paper's proportional weight rule and initial weight.
  Keep [automatic selection](benchmarks/qp-splitting.md#default-method-measured)
  unchanged unless a routing rule wins on unseen QPs including fallback time.
- [ ] **Recheck the QP gaps to PIQP.** PIQP won 28 of 121 shared
  timings in the [signed bound study](benchmarks/pareto.md#signed-bound-elimination).
  Repeat those comparisons after the [local feasibility changes](benchmarks/structured-solves.md#accuracy-controls)
  and [exact and split QP steps](benchmarks/qp-splitting.md).
  Compare time, objective error and all three residuals on the same inputs.
- [ ] **Recover two missing LP reproducers.** The original reports of
  wrong optimal objectives lack replayable inputs. Retrieve the models
  or seeds and exact oracle outputs before diagnosing them. The separate
  [two-million-case audit](benchmarks/lean-certificates.md) cannot resolve
  those reports.

## Further experiments

- **Test [MPC](benchmarks/robust-mpc.md) with noisy positions and unknown routes.**
  Hold preview at 100 ms and compare moving-horizon estimation with finite
  differences on noisy measurements. Measure tracking error, extreme gust
  failures and the time left for control.
- Tune controller weights with [differentiable QP layers](docs/research.md).
  Evaluate on held-out trajectories and check whether tuning increases
  constraint violations.
- Extend single-step guidance to a trajectory with velocity limits and
  obstacle clearance between samples. Check the entire path independently.

## Hardware-dependent work

Defer these until the relevant equipment or synthesis tools are available.

- Measure controller latency, jitter, stack usage and deadline misses on
  an MCU. Compare emitted Rust plans with fixed-point or C implementations
  using the same inputs and f64 reference solutions.
- Compare CUDA PDHG with cuPDLPx on large LPs and MIPLIB relaxations.
  Include transfers, setup, timeouts and independent accuracy checks.
- Synthesize an FPGA kernel for the MPC plan. Report clock, latency,
  resource use and error against f64. Label synthesis estimates separately
  from board measurements.
