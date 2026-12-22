# Open problems

See [benchmarks](benchmarks/README.md) for run history and
[embedded examples](embedded/README.md) for working demos.

## High priorities

The [packing, proofs and plate follow-up](benchmarks/packing-and-plates.md)
builds on the [plate study](benchmarks/plates.md),
[recovery replay](benchmarks/recovery.md),
[pivot and conic study](benchmarks/solver-progress.md),
[solver replay](benchmarks/solver-replay.md),
[M5 Pro speed and accuracy study](benchmarks/speed.md) and
[balanced panel](benchmarks/solver-follow-up.md).

1. **Improve MILP bounds beyond uniform packings.** A checked
   [distance bound](benchmarks/packing-and-plates.md#milp) closes
   `cod105` at −12 before simplex, including 12 permuted inputs.
   The [peak partition search](benchmarks/peak-and-grid.md#peak-assignments)
   proves 212 on `assign1-5-8` and 12 permutations. Median time
   rose from 349 to 428 ms. Test larger, asymmetric partitions
   and improve the residual load bound near the visit cap. Keep the
   [pump time share](benchmarks/speed.md#mixed-integer-programs)
   and weighted branching until a change improves both incumbent and
   bound quality on unseen inputs.
2. **Report [HSD input precision](benchmarks/hsd-exact.md#decimal-unboundedness) in comparisons.**
   All 60 binary64 LPs have replayed certificates. The 58 archive
   matches and two rounding disagreements are now explained.
   Exact decimal half-lines prove unboundedness on `dws012-02_ub`
   and `atlanta-ip_ub`. Binary64 inputs instead separate by 2⁻⁴⁹
   and 2⁻⁵³. The scorecard separates replay, agreement and input
   rounding. Test new witnesses on unseen archives and preserve the
   three-second `atlanta-ip_if` control.
3. **Expand [SOCP coverage](benchmarks/packing-and-plates.md#socp).**
   At 1e-6 and 0.5 seconds the final pair tied at 24/41. At 0.4 seconds
   `qssp90` improved from 0/5 to 5/5. Both 180 grids have independent
   objective bounds. Peak RSS on `qssp180` fell from 353 to 324 MB.
   [Fewer centering steps](benchmarks/peak-and-grid.md#grid-loads)
   cut median `qssp180` time from 2.01 to 1.43 seconds. Both 180
   grids still miss the short deadline. Profile linked NQL systems
   and test non-plate families. Preserve the rounded-coefficient
   controls, the zero loads on the three smaller NQL grids and
   the fixed-radius and weak-dependence tests.
4. **Choose the [algorithm and device](#algorithm-and-device-selection) on unseen inputs.**
   CPU matching won cold. With [changing costs](benchmarks/solver-progress.md#changing-assignment-batches),
   standalone Metal pulled ahead after six or seven solves at 708
   and two or three at 768. Validate library session reuse and repeat
   on another device before changing automatic selection.
5. **Improve [shared-slot fleet packing](benchmarks/peak-and-grid.md#fleet-scheduling).**
   Both orders of 9702, 9705 and 9902 close at the reference.
   [Two-job exchanges](benchmarks/peak-and-grid.md#two-job-exchanges)
   reduced total excess from 2,373 to 976 with 4,938/5,036 proofs
   on a paired replay. Improve reversed 8804 and the bound on 10110.
   Recheck 8824 and 10445 under load, keep the 10244 reference
   control and reserve seeds above 10550.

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
- [x] **Test parallel auction algorithms on GPU.** The [Metal experiment](benchmarks/speed.md#gpu-assignment)
  passed all 65 original-cost checks. On 708×708, the first checked
  solve took 33.2 ms and repeats took 10.3 ms including the host audit.
- [ ] **Reuse GPU sessions.** The standalone auction reuses its pipeline
  and buffers. Measure reuse in the library across changed models and
  preserve explicit device requests. Test larger assignments and batches.
- [x] **Report both comparisons in the [benchmark tables](bench/README.md#reuse-a-measured-route).**
  Show checked device times and matched PDHG ratios when measured.
  The local runner can reuse a validated route on the same input.

## MILP scorecard

- [ ] **Find feasible points earlier.** The [one-second study](benchmarks/choices.md)
  found points on 30 of 88 difficult development inputs and proved two
  results. All three gains came from one scheduling family. Test whether
  the repair generalizes to other mixed models on fresh inputs.
  [32 new signed assignments](benchmarks/results/speed/assign.tsv) passed
  on both builds. Include harder cases with nonconstant objectives.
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
  outside proof counts until the discrepancy is explained. The
  [decimal replay](benchmarks/speed.md#mixed-integer-programs) still differs.
  A matching reference point is missing.

## Continuous solvers

- [x] **Recover the missing HSD certificates.** The
  [60-case replay](benchmarks/hsd-exact.md) retained the earlier 56
  certificates. An independent fraction check confirmed the four
  new witnesses on the original binary64 models.
- [ ] **Measure the cost of HSD refinement on unseen LPs.** The
  [Netlib repeat](benchmarks/results/hsd-progress.tsv) verified 154/154.
  Tight-tolerance total time dropped from 110.9 to 44.1 s, while the
  loose run rose from 28.2 to 28.9 s. Check the loose-target regressions
  on an isolated machine and keep HSD opt-in. The [generated screen](benchmarks/speed.md#certificates-and-cones)
  also found four loose-target objective misses on unit-pair models.
- [ ] **Improve general SOCP coverage.** The [paired audit](benchmarks/results/conic-assignments.tsv)
  at 1e-6 and 0.5 s added eight schedules and retained nine chainsing
  models and sambal. Test assignment recovery on unseen inputs and
  investigate the remaining families without relaxing the original checks.
- [x] **Reduce LP factorization cost.** [Nested dissection](benchmarks/solver-replay.md#sparse-lps)
  took `dfl001` from 1.388 to 0.811 s and peak live solver heap from
  46.34 to 35.23 MB. All 91 Netlib cases and five permutations passed.
- [ ] **Reduce scratch allocations in dense block updates.** On
  `dfl001`, HiGHS-IPM still leads at 0.624 s. Track allocation volume
  inside numerical factorization separately from peak live storage.
- [x] **Fix the [diagonal QP regression](benchmarks/speed.md#quadratic-programs).**
  At 1e-6, `qpcboei2` took 18,509 iterations instead of 1,063,566.
  The 1e-4 iteration count held. The gap and reference error rose at
  1e-6, so keep tighter targets in the regression panel.
- [ ] **Reduce [split PDHG](benchmarks/speed.md#quadratic-programs) setup and iteration costs.**
  Workspace reuse lowered peak live bytes. Shorter δ search lost checked
  cases. Q-aware scaling, alternative initialization and proportional
  updates failed to improve coverage on the 83-case screen. Keep automatic
  selection unchanged until an unseen QP panel includes all fallback time.
- [x] **Recheck the [QP gaps to PIQP](benchmarks/speed.md#competitor-comparisons).**
  PIQP won 34 of 121 shared timings and 71 objective comparisons. The
  [per-model results](benchmarks/results/speed/piqp.tsv) include primal
  and dual residuals, gaps and failed attempts.
- [ ] **Recover two missing LP reproducers.** The original reports of
  wrong optimal objectives lack replayable inputs. Retrieve the models
  or seeds and exact oracle outputs before diagnosing them. The separate
  [two-million-case audit](benchmarks/lean-certificates.md) cannot resolve
  those reports. A further [50,000 fresh exact checks](benchmarks/speed.md#certificates-and-cones) passed.

## Further experiments

The [control experiments](benchmarks/speed.md#control) cover the three
host studies. The remaining work is to test their limits.

- With noisy positions and 100 ms preview, a nine-sample fit removed
  904 fallback frames in mild conditions. Reduce the extreme-gust speed
  violations that remained on six of sixteen flights per estimator.
- Differentiable tuning improved RMS error but produced five violating
  development steps before calibration. Test constrained closed-loop tuning
  on the actual embedded plan before changing controller weights.
- The [host route](embedded/examples/guidance/trajectory.rs) checks
  clearance over complete segments. Add finite acceleration at the turns
  and test multiple corridors.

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
