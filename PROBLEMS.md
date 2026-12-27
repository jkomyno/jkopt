# Open problems

See [benchmarks](benchmarks/README.md) for run history and
[embedded examples](embedded/README.md) for working demos.

## Scope and evidence

The [December 24 replay](benchmarks/problems.md) includes commands, limits,
[raw measurements](benchmarks/results/problems/) and rejected changes.
Use the [solver audit](benchmarks/solver-audit.md), [regression cases](benchmarks/solver-regressions.md)
and [minimax study](benchmarks/minimax.md) for the larger baselines.
The [December 26 summary](benchmarks/hillclimb.md#results-by-problem)
links each comparison to its inputs, limits, gains and regressions.
The earlier timings below are historical controls. A checked box records a
specific result for its stated panel. Preserve failures, independent checks
and original tolerances when extending a panel.

## Trajectories and games

- [x] Share [single and multiple shooting](docs/trajectory.md) between
  flight and user models, with Rust and Python interfaces. Both SQP and
  sequential convex programming have tests on the same cart model.
- [x] Solve [simultaneous team games](docs/games.md) in Rust, Python and C.
  Check the two-corridor example in [Lean](verification/Games.lean).
- [x] Check [20 simultaneous route games](benchmarks/problems.md#games-and-trajectories)
  against analytic values up to four agents per side and five lanes.
  Both strategy bounds passed at 1e-8. Feedback play needs a separate model.
- [x] Compare [216 cold and shifted solves](benchmarks/results/problems/trajectory.tsv)
  with one to four agents and scenarios. All were accepted. After the
  first tick, shifting increased total SQP iterations from 398 to 410
  and SCP iterations from 388 to 550.
- [x] [Compare seeds under the same checks and 250 ms budget](benchmarks/trajectory-seeds.md).
  The opt-in gate replays each candidate and checks guarded row violations
  before comparing cost. The panel includes forecast changes and horizons
  of 3, 10 and 20 steps.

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
   rose from 349 to 428 ms. The [heavy-job bound](benchmarks/problems.md#mixed-integer-search)
   now accounts for mandatory companions even on interruption, including
   a 32-job asymmetric test. Test residual bounds after partial assignments
   on fresh partitions near the visit cap. [Repeated exchanges](benchmarks/hillclimb.md#repeated-exchanges)
   proved 125/125 fresh planted trials by 40 ms. On 45 random load
   matrices the median incumbent improved on 16 and worsened on one.
   [Partial group bounds](benchmarks/hillclimb.md#bounding-incomplete-groups)
   cut instructions on `assign1-5-8` by 34.9%. On another 45 random
   cases they improved five median costs and one bound. Of 225 calls,
   145 still timed out. [Successive objective bounds](benchmarks/hillclimb.md#testing-successive-objective-bounds)
   tightened 24 of 45 median bounds on new inputs and held all median
   costs. Both builds timed out on 150/225 random calls. Keep the
   [pump time share](benchmarks/speed.md#mixed-integer-programs)
   and weighted branching until a change improves both incumbent and
   bound quality on unseen inputs.
2. **Report [HSD input precision](benchmarks/hsd-exact.md#decimal-unboundedness) in comparisons.**
   All 60 binary64 LPs have replayed certificates. The 58 archive
   matches and two rounding disagreements are now explained.
   Exact decimal half-lines prove unboundedness on `dws012-02_ub`
   and `atlanta-ip_ub`. Binary64 inputs instead separate by 2⁻⁴⁹
   and 2⁻⁵³. The scorecard separates replay, agreement and input
   rounding. [Replays](benchmarks/problems.md#certificates-and-continuous-solvers)
   confirmed both disagreements and the three-second `atlanta-ip_if`
   control. [An additional 67 archives](benchmarks/hsd-exact.md#additional-archive-replays)
   raised the total to 127/127 fraction-checked binary64 proofs, with
   108 at three seconds and 19 on a 30-second retry. Only 124 match
   the archive. The third discrepancy, `dws008-03_ub`, separates by
   2⁻⁵¹ after rounding. Keep replay, reference agreement and timing
   separate when extending the panel.
3. **Expand [SOCP coverage](benchmarks/packing-and-plates.md#socp).**
   The [sparse minimax study](benchmarks/minimax.md) reached 30/41
   at 1e-6 and 0.5 seconds. The remaining cases include four `db`,
   five `joint_FC` and two 180 grids. The earlier pair tied at 24/41.
   At 0.4 seconds
   `qssp90` improved from 0/5 to 5/5. Both 180 grids have independent
   objective bounds. Peak RSS on `qssp180` fell from 353 to 324 MB.
   [Fewer centering steps](benchmarks/peak-and-grid.md#grid-loads)
   cut median `qssp180` time from 2.01 to 1.43 seconds. Both 180
   grids still miss the short deadline. The [NQL profile](benchmarks/problems.md#cones)
   points to numeric refactorization. Test symbolic reuse and non-plate
   families. Preserve the rounded-coefficient
   controls, the zero loads on the three smaller NQL grids and
   the fixed-radius and weak-dependence tests.
   [Reusing sparse factors](benchmarks/hillclimb.md#sparse-cone-factorization)
   raised coverage to 31/41. `db-shear-wall` went from 0/5 to 5/5.
   The NQL180 median fell from 4.095 to 2.664 s at a diagnostic limit
   of 12 s. Both 180 grids still miss 0.5 s. The next cases are the
   prism, the two yield-line models and the five `joint_FC` models.
4. **Choose the [algorithm and device](#algorithm-and-device-selection) on unseen inputs.**
   CPU matching won cold. With [changing costs](benchmarks/solver-progress.md#changing-assignment-batches),
   standalone Metal pulled ahead after six or seven solves at 708
   and two or three at 768. The [PDHG replay](benchmarks/problems.md#follow-up-on-december-25)
   passed 70/70 on Metal after stricter unit-sum checks. Repeat with
   another GPU and less structured costs before changing dispatch.
5. **Improve [shared-slot fleet packing](benchmarks/peak-and-grid.md#fleet-scheduling).**
   Both orders of 9702, 9705 and 9902 close at the reference.
   [Two-job exchanges](benchmarks/peak-and-grid.md#two-job-exchanges)
   reduced total excess from 2,373 to 976 with 4,938/5,036 proofs
   on a paired replay. [Pricing shared slots](benchmarks/hillclimb.md#shared-slot-fleet-packing)
   proved both orders of 8804 at 528 and 10110 at 689. On eight cases
   with five repeats, on-time optima rose from 57/80 to 80/80.
   [Fresh schedules](benchmarks/hillclimb.md#larger-fleet-replay)
   improved from 566/600 to 574/600 orders proved. Nine-vehicle cost
   excess rose from 153 to 165. [Reassigning conflicting jobs](benchmarks/hillclimb.md#repairing-shared-fleet-schedules)
   now proves both orders of 10554, 10559 and 10631. The 200
   nine-vehicle orders all closed. On 300 new nine-vehicle seeds,
   on-time optima rose from 571 to 583 of 600. Seventeen timeouts
   remain. In [15 more pairs per order](benchmarks/hillclimb.md#replaying-both-orders-on-fresh-schedules),
   median costs tied on 10727 and 10942 in both orders. All 120
   calls timed out. Reserve seeds above 10950.
6. **Close the remaining [unit-commitment gaps](#mixed-integer-conic-programs).**
   On [four column layouts](benchmarks/hillclimb.md#consistent-generator-order)
   eight of ten models closed at 100,000 nodes with a five-second
   ceiling. Three passed the strict comparison. Tighten the bounds
   on `100_0_2_w` and `100_0_4_w`. Retain the checked schedules
   and test the one-second limit separately.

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
  [Calibration on one GPU](benchmarks/assignment-sessions.md#fresh-device-test)
  passed all 1,600 held-out assignments on each backend. Over five
  rounds of 16-call batches, median paired process time fell 18.0%
  against CPU. The standalone auction won 49/50 process comparisons
  where selected. Repeat on another GPU before changing defaults.
- [x] **Test parallel auction algorithms on GPU.** The [Metal experiment](benchmarks/speed.md#gpu-assignment)
  passed all 65 original-cost checks. On 708×708, the first checked
  solve took 33.2 ms and repeats took 10.3 ms including the host audit.
- [x] **Measure sessions across cost changes.** The [library experiment](benchmarks/problems.md#changing-assignment-costs)
  covers up to 768×768. CPU passed 70/70 checks. Metal PDHG initially
  passed 25/35 cold and 11/35 with a persistent session.
  The [buffer and pipeline trace](benchmarks/assignment-sessions.md#gpu-buffer-and-pipeline-reuse)
  covered 16 solves without cones. Matrix uploads fell from 96 to six.
  [Resetting the step ratio](benchmarks/assignment-sessions.md#reusing-a-pdhg-session-when-costs-change)
  raised coverage on two large random streams from 25/64 to 64/64
  in a quiet replay. At 256 workers median paired time for eight
  updates fell 57.8%. Maximum violation rose to 9.76e-5 at 1e-4.
  The loaded replay still missed 17 of 288 persistent deadlines.
  Explicit device choices are unchanged.
- [x] **Check unit sums and costs before accepting PDHG assignments.**
  [Metal replay](benchmarks/problems.md#follow-up-on-december-25) passed
  35/35 cold and 35/35 persistent calls. Total iterations rose by 7.7%.
  All [100 additional cases](benchmarks/results/problems/assignment-extra.tsv)
  passed on each device.
- [ ] **Improve GPU reuse.** Trace buffer and pipeline lifetimes and repeat
  with larger batches. Preserve explicit device requests and accuracy.
- [x] **Report both comparisons in the [benchmark tables](bench/README.md#reuse-a-measured-route).**
  Show checked device times and matched PDHG ratios when measured.
  The local runner can reuse a validated route on the same input.

## MILP scorecard

- [ ] **Compare against Orion on unseen inputs.** The [public pilot](benchmarks/orion.md)
  covers three development models. Freeze a separate manifest before
  tuning, match hardware and time limits and check the returned points.
  Compare time to first feasible point, time to 10%, 1%, 0.1% and 0.01%
  gaps, maximum violation, peak memory and failure counts by family.
  Treat absent bounds as missing evidence. Report unsupported models
  and timeouts in the denominator. A lead requires matched measurements
  on every metric, including comparisons under row and column permutations.
  On [12 frozen inputs](benchmarks/orion.md#local-check-on-the-frozen-inputs)
  two local builds tied at 20/60 accepted in each of three layouts.
  Bound comparisons favored the starting build ten to one. The
  same-host Orion comparison is still open.
- [ ] **Improve short integer searches.** Limiting the impact of tiny
  fractional steps improved all five [100,000-node gaps](benchmarks/orion.md#branch-selection-experiment).
  Two gaps increased at 10,000 nodes and three bounds weakened at
  100,000 nodes. Test other general integer families before expanding
  the change to mixed models.
  [General integer trials](benchmarks/hillclimb.md#short-general-integer-searches)
  found first-node points on 178/179 models, up from 54. At 10,000
  nodes, 17 bounds improved and none weakened. All 14 new proofs came
  from exact quarter prices. Both `gen-ip` controls still hit the cap.
  Test other price distributions and keep mixed-model rounding separate.
- [ ] **Find feasible points earlier.** The [one-second study](benchmarks/choices.md)
  found points on 30 of 88 difficult development inputs and proved two
  results. All three gains came from one scheduling family. Test whether
  the repair generalizes to other mixed models on fresh inputs.
  [32 new signed assignments](benchmarks/results/speed/assign.tsv) passed
  on both builds. On [16 mixed models](benchmarks/results/problems/mixed.tsv)
  with nonconstant objectives the first node found 16 feasible points,
  eight optimal by enumeration and zero proved. Test larger cases
  where an empty assignment is infeasible. A [32-model extension](benchmarks/hillclimb.md#repair-at-the-first-node)
  now requires at least ten selections. On the combined 48, the first
  node reached 48 optimal objectives, up from 26, with 16 proofs.
  Both versions found 48 feasible points. [Periodic timetables](benchmarks/hillclimb.md#periodic-timetables)
  gained five points on `timtab2` in five one-second trials, up from zero.
  All 30 fresh schedule pairs found points on both builds, with median
  first point time down from 37.50 to 6.42 ms. On development seed 829
  it rose from 42.9 to 72.4 ms. On two [equipment renewal models](benchmarks/hillclimb.md#when-the-first-renewal-plan-arrives),
  one-second coverage rose from 30 to 50 points with 50 proofs.
  Five comparable points arrived later. On 96 fresh renewal models
  the first node proved 1,440 of 1,440 costs, up from 20 across
  three orders and five rounds. Test other mixed families.
- [ ] **Improve incumbent quality and bounds.** On [72 compact models](benchmarks/choices.md#four-solvers-on-72-compact-models),
  Gurobi won 31 paired objective comparisons to jkopt's six and 35 bound
  comparisons to 11. HiGHS and SCIP each won 27 bound comparisons.
  Separate root relaxation quality from progress during search. Count
  failed solves and timeouts. The [60-model replay](benchmarks/holdout.md)
  now measures regressions because those models guided development.
  The newer [72-model audit](benchmarks/solver-audit.md#mixed-integer-results)
  accepted 25 results with 60 finite gaps. Twelve gaps improved and
  fourteen worsened relative to the release. On the mixed panel, the
  first node left 22 total objective excess and 75.57 total bound
  shortfall. All 16 closed within 2,500 nodes. The [extended trial](benchmarks/hillclimb.md#integral-overtime-costs)
  cut the shortfall across 48 cases from 136.59 to 118.64 and
  total nodes from 877 to 618. [Periodic cuts and joint shifts](benchmarks/hillclimb.md#public-schedules-and-transfer)
  reduced the mean of six fresh median gaps from 54.69% to 18.25%.
  All 30 pairs have stronger bounds. All 60 calls still timed out.
  Test the remaining families separately.
  On `neos-3754480-nidda`, the [exact integral optimum](benchmarks/hillclimb.md#the-integral-optimum-of-neos-3754480-nidda)
  exceeds the published objective by 1.984375. The archived point
  has two fractional switches. Preserve the published score and
  report the integer proof separately.
  [Shared-product bounds](benchmarks/hillclimb.md#solving-shared-products-before-the-first-lp)
  reached that integer optimum on 25/25 runs, up from zero. The
  unchanged catalog check rejects all 25. On 119 new inputs with
  three orders and five rounds, first-node closures rose from
  315 to 1,785. One-node costs rose on two small families.
  [Proportional assignments](benchmarks/hillclimb.md#assigning-jobs-to-proportional-loads)
  closed `mad` in 25/25 runs, up from zero. The first point took
  longer. On 96 new cases across three orders and five rounds,
  one-node proofs rose from 90 to 1,440.
  [Cumulative production](benchmarks/hillclimb.md#inventory-proofs-before-branching)
  closed `supportcase20` in every one of 25 trials, up from zero.
  The independent interval bound matches its 45,592 cost. On 96
  fresh inventory cases, one-node proofs rose from 375 to 1,440.
  The narrow controls gained no proofs and took 4.8 µs longer
  at the median.
  [One moving minimum for all CPU widths](benchmarks/regressions.md#one-inventory-update-for-all-cpu-widths)
  cut the narrow median from 18.00 to 15.13 µs in a new comparison.
  Both builds solved all 2,880 calls exactly before branching.
  In [five paired rounds on all 72](benchmarks/hillclimb.md#all-72-compact-integer-models)
  strict acceptances rose from 26 to 30 in every round. No accepted
  case was lost. Median gap on 300 comparable pairs fell from 1.83%
  to 1.26%. Eleven median final bounds weakened despite no median
  root loss. The median objective rose from 28 to 41 on `markshare2`.
  At [matched node limits](benchmarks/hillclimb.md#equal-node-counts-on-the-36-shared-timeouts)
  on the 36 shared timeouts, three median bounds weakened and five
  improved. Median paired total time rose 2.78%.
  [Two neighborhood changes](benchmarks/regressions.md#recovering-the-two-higher-costs)
  cut `markshare2` from 41 to 25 and restored `mas74` to 11,801.19
  at equal caps. The bound on reversed `mas76` weakened by up to
  0.29. Test both costs and bounds at shorter deadlines and on new
  orderings.
  [Ordered assignment presolve](benchmarks/regressions.md#ordered-assignments)
  closed `neos-5140963-mincio` at 14,393 on all 30 calls after its
  one-second cost had risen to 14,412. On 40 generated cases,
  one-node closures rose from 330 to 600 of 600. Controls allowing
  a cheaper separate cycle held at 195/300.
- [x] **Resolve the `supportcase26` audit discrepancy.** The
  [archived solution replay](benchmarks/milp-23.md#why-the-official-audit-fails)
  found a fractional switch. Rounding it leaves row `c477` short by
  1.54e-5. The earliest feasible starts in the same order cost
  1745.12418234603249688, matching the archive's exact objective and
  the independent decimal optimum. Keep the strict v38 comparison
  against 1745.123813 outside proof counts.

## Mixed-integer conic programs

The [December 26 comparison](benchmarks/misocp-search.md) uses the same
47 models, one CPU thread, one second per solve, 100,000 nodes and 1e-6
tolerance. Keep numerical gap closure, agreement with published objectives
and feasibility within the deadline separate. The mixed-integer conic
bounds have no Lean optimality proof.

- [x] Close all ten shortfall portfolios and all eight service assignments.
  Numerical closures rose from 19 to 37 and timeouts fell from 28 to 10.
  The unchanged reference check accepted 26 models, up from 12.
- [x] Check [service assignments](benchmarks/misocp-search.md#independent-service-check)
  independently from the decimal CBF inputs. Strong and weak formulations
  have matching optimum intervals at each size. Four service and seven
  [shipping](benchmarks/misocp.md#independent-shipping-check) results still
  fail the published objective check. Keep all eleven rejections visible.
- [x] Repeat the [28 former timeouts with reordered rows](benchmarks/misocp-search.md#short-limits-and-ordering-controls).
  All 28 points remained feasible on time with the same 18 closed gaps.
  At 50 ms and separately at two nodes, all ten unit-commitment models
  returned feasible schedules.
- [ ] Close the remaining gaps in the [ten original unit-commitment cases](benchmarks/misocp-search.md#remaining-unit-commitment-gaps).
  Across the first three rounds the median gap fell from 24.18% to
  0.0732% and the median difference from the reference fell from
  11.11% to 0.0126%. All ten timed out in that study. The widest
  gap was 0.1588% on `50_0_1_w`.
  [Initial capacity and ramp pricing](benchmarks/hillclimb.md#five-paired-commitment-trials)
  reduced the median gap to 0.0430% and the widest to 0.0935% over
  five pairs. All ten median bounds and costs improved. The 50 ms
  and two-node controls retained 50/50 on-time points each. All ten
  one-second cases still need stronger bounds and feasible schedules.
  [Joint capacity bounds](benchmarks/hillclimb.md#joint-capacity-bounds-for-unit-commitment)
  reduced the median gap to 0.0375%, with all 50 paired lower bounds
  stronger. Reoptimizing production after fixing the switches recovered
  0.42% of the open cost. [Seven peak hours](benchmarks/hillclimb.md#seven-peak-hours-in-unit-commitment)
  cut the median gap to 0.020875%. All 50 paired lower bounds
  improved, with 22 gains and eight ties under column permutations.
  The original costs held. [Pricing surviving schedules](benchmarks/hillclimb.md#first-checked-unit-commitment-closure)
  closed `50_0_3_w` in five original trials and three permutations.
  [Hourly feasibility and the queue bound](benchmarks/hillclimb.md#second-checked-unit-commitment-closure)
  closed `50_0_2_w` as well. Eight models still timed out.
  [Exact decimal replay](benchmarks/hillclimb.md#exact-feasible-points-below-the-reference)
  found checked feasible costs below the archive on three of those eight.
  [Reusing ramp limits](benchmarks/hillclimb.md#reusing-generator-limits-across-pricing-passes)
  reduced fixed-work time by 5.2% and improved 28 of 50 costs at
  50 ms. Five one-second bounds fell across the four column orders.
  [An eighth demand](benchmarks/hillclimb.md#third-unit-commitment-closure)
  closed `50_0_5_w` in five trials and three permutations, with a
  feasible cost 143.85 below the reference. The strict test still
  accepts only two cases. [Sharing generator costs](benchmarks/hillclimb.md#sharing-generator-costs-across-hours)
  reduced the median gap from 0.00719% to 0.00438% across all ten.
  [Tighter generator limits](benchmarks/hillclimb.md#tightening-the-limit-for-each-generator)
  cut the gap on `50_0_4_w` from 0.02149% to 0.01199%.
  Five other timed bounds weakened. Seven gaps remain open.
  [Repairing uncovered hours](benchmarks/hillclimb.md#repairing-loads-outside-the-projected-hours)
  reduced the median gap to 0.00289%. Two schedules cost less in all
  five original pairs. On three permutations all 30 costs tied.
  [Two additional capacity checks](benchmarks/hillclimb.md#screening-two-additional-hours)
  reduced the median gap to 0.00177%. On `100_0_3_w` the checked
  cost is now 6.83 below the reference. At fixed work the open
  cost fell from 664.63 to 284.37, with 15.35% more time.
  [Pricing binding ramps](benchmarks/hillclimb.md#fourth-unit-commitment-closure)
  closed `100_0_5_w`. Per-capacity bounds retained all five
  closures and 15/15 reordered repeats. The checked cost is 35.38
  below the reference. Four of ten gaps closed and two passed
  the strict comparison. Six gaps remained open at that stage.
  [Hourly imbalance prices](benchmarks/hillclimb.md#pricing-unmet-hourly-demand)
  and [consistent column ordering](benchmarks/hillclimb.md#consistent-generator-order)
  now close eight gaps on each of four column layouts at 100,000
  nodes with a five-second ceiling. Three pass the strict comparison.
  On `100_0_2_w` and `100_0_4_w` the remaining cost intervals are
  3,526.52 and 380.38 wide. Sorting weakened the first model's bound
  under all three reordered layouts. At one second the four layouts
  together improved from 96/200 to 112/200 numerical closures.
  The [full one-second comparison](benchmarks/hillclimb.md#final-one-second-mixed-integer-cone-comparison)
  raised strict passes from 26 to 29 of 47 in every round.
  Numerical closures rose from 185 to 224 of 235. All points
  were feasible and on time. Median total solve time fell from
  11.41 to 8.30 s. Seventy-nine closures missed the published
  objective tolerance.
  [Retrying an incomplete schedule](benchmarks/regressions.md#retrying-an-unfinished-generator-schedule)
  cut the open cost on `100_0_2_w` from 3,526.52 to 2,420.67 at
  100,000 nodes, taking 9.66% longer. At one second the new
  median was 2,435.35. The other nine costs and bounds held.
  [Reserving the retry for larger budgets](benchmarks/regressions.md#preserving-short-schedule-searches)
  reduced the first interval to 2,319.18 on all four layouts.
  The other remains 380.38. Against the build before the retry,
  all 120 comparisons at twelve smaller node limits matched or
  improved both cost and bound. Three individual costs rose at 50 ms.
- [x] Test these reductions on unseen models and permuted columns. Include
  non-dominant service tiers, correlated risk columns and varying ramp
  limits. Check small cases by enumeration and preserve the general
  outer-approximation fallback for unsupported structure.
  [Small enumeration and four column orders](benchmarks/hillclimb.md#conic-checks-in-original-coordinates)
  retained 188/188 feasible points. Both shuffles lost one numerical
  closure on `shortfall_100_2`.
  [Repeated pricing checks](benchmarks/hillclimb.md#shortfall-portfolio-pricing)
  on the ten portfolios passed 200/200 on each build and cut median
  total solve time by 17.2%. Three new shuffles passed 30/30.
- [x] Investigate forced outer approximation on single-job service
  models with several tiers. At 1e-9 [bounded prices and a tighter master](benchmarks/hillclimb.md#tiered-service-with-outer-approximation)
  resolved 12/12 numerical errors. Both methods also closed all 48
  scaled cases each. Independent decimal checks accepted all bounds.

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
  On [fresh chains](benchmarks/results/problems/continuous.tsv) HSD
  passed 24/24 but trailed automatic LP. At three seconds HSD replayed
  26/29 Netlib infeasibilities. Automatic LP replayed 29/29.
  [HSD workspace reuse](benchmarks/hillclimb.md#hsd-allocation-and-accuracy-on-lps)
  cut cumulative allocation by 49.9% across ten Netlib solves.
  [Fresh LP networks](benchmarks/hillclimb.md#fresh-lp-networks)
  passed all 960 checks. Automatic won all 24 median comparisons
  at both targets. [Five alternating Netlib rounds](benchmarks/hillclimb.md#repeating-the-loose-hsd-refinement-comparison)
  verified all 770 points at 1e-4. The historical refinement reduced
  instructions by 15.7% and median paired time by 14.2%. The three
  largest previous slowdowns did not repeat clearly. The isolated
  loose-target test is still open.
  [Changing when to polish](benchmarks/hillclimb.md#choosing-when-to-polish-an-hsd-point)
  passed 2,500/2,500 controls. Five Netlib pairs cut median total
  time from 32.05 to 20.70 s at 1e-4 and from 45.48 to 28.17 s
  at 1e-8. On fresh flows the loose step count rose 0.21%.
  All 127 archive proofs still verified, 105 at the first limit.
  [Testing zero objectives](benchmarks/hillclimb.md#starting-a-feasible-basis-and-proving-conflicts)
  raised the three-second Netlib result from 28/29 to 29/29.
  On six additional cycles four proofs finished, up from zero.
  Both versions passed all feasible controls.
  [Starting phase one near the HSD point](benchmarks/hsd-exact.md#choosing-a-starting-bound-in-phase-one)
  recovered `piperout-d27_if` at three seconds in three pairs. A
  fresh paired replay gained two proofs at three seconds (104 to
  106). All 21 retries verified. [Comparing scaled row errors](benchmarks/regressions.md#starting-phase-one-with-smaller-row-errors)
  restored `neos-950242_if` from 5,730 to 5,062 steps while keeping
  both `piperout` improvements. In a new replay both builds returned
  114 proofs at three seconds. The same 111 agreed with the archive.
  All 13 retries supplied verified proofs within 30 seconds.
  [Sparse scale sums and shared bounds](benchmarks/hillclimb.md#hsd-projection-work-and-first-differences)
  reduced Netlib instruction counts at both targets. Polishing
  converged points with spare iterations raised reference passes
  from 44 to 48 on signed differences and from 526 to 528 on a
  separate price sweep at 1e-4. On signed cases this used 1.70%
  more instructions. Automatic LP selection is unchanged.
  [Combining these changes](benchmarks/hillclimb.md#combined-hsd-changes-on-new-inputs)
  cut aggregate Netlib instructions by 8.77% and 9.56% at 1e-4
  and 1e-8. On 48 new signed systems the reference checks rose
  from 36 to 47 and 45 to 48. At 1e-4 `held-768-6-3` still misses
  its exact objective by 6.05e-4.
  [One more common multiplier and a delayed phase one](benchmarks/hillclimb.md#proving-conflicts-with-cancelling-prices)
  recovered both remaining cycles and raised three-second proofs
  from 21 to 78 on 78 weighted graphs. All 953 other feasible
  LPs retained their solutions at both targets. The same 14 of
  127 archive proofs needed the longer budget on both builds.
- [ ] **Improve general SOCP coverage.** The [paired audit](benchmarks/results/conic-assignments.tsv)
  at 1e-6 and 0.5 s added eight schedules and retained nine chainsing
  models and sambal. Test assignment recovery on unseen inputs and
  investigate the remaining families without relaxing the original checks.
  [New assignments](benchmarks/hillclimb.md#new-assignments-and-exact-schedule-intervals)
  passed 1,020/1,020 before and after the factor changes. All 16
  schedule intervals replayed in the original and reordered forms.
  [Large sparse cone systems](benchmarks/hillclimb.md#large-sparse-cone-systems)
  now include five checked yield-line solves in five 12 s trials,
  up from zero. [Fox](benchmarks/hillclimb.md#reducing-fill-on-the-fox-plate)
  also rose from 0/5 to 5/5 at 12 s within the same storage cap.
  The prism and both yield-line models still miss 0.5 s.
  [Eliminating short definitions](benchmarks/hillclimb.md#eliminating-short-cone-definitions)
  cut the prism median from 2.023 to 1.441 s and raised generated
  coverage from 86/120 to 120/120. The full set of changes slowed
  shear-wall from 307 to 322 ms. It still passed 5/5.
  [Projected bounds](benchmarks/hillclimb.md#projecting-bounds-in-large-cone-systems)
  let all five `joint_FC` cases pass at 15 s once. A second run
  under load passed 3/5. All five still miss 0.5 s. Six generated
  systems with known prices rose from 0/30 to 30/30 at 0.5 s.
  [Interruptible fallback](benchmarks/hillclimb.md#deadlines-during-cone-fallback)
  cut median overrun on `joint_FC_5` at 250 ms from 202 to 18 ms.
  Reusing the center check reduced it from 17 to 5 ms in a second
  comparison. All 40 short runs on this model timed out.
  [Reusing factor storage](benchmarks/hillclimb.md#reusing-sparse-factor-storage)
  cut the `joint_FC_5` median from 7.623 to 6.012 s and increased
  peak memory by 1.06%. Pairing columns reduced it from 6.085 to
  5.454 s in a second comparison. Allowing more time during rapid
  convergence gained five passes at 7.5 s. All new half-second
  prism and `joint_FC_5` trials still timed out.
  [Five complete rounds](benchmarks/hillclimb.md#rechecking-41-cone-models-at-half-a-second)
  verified 31/41 each time, up from 30. All five gains were on
  `db-shear-wall`. The 150 common passes retained every residual.
  Peak RSS across the panel rose from 495 to 668 MB.
  [Equality prices at a feasible origin](benchmarks/hillclimb.md#equality-prices-at-a-feasible-origin)
  raised generated passes from 10 to 20 of 30. All five `joint_FC`
  models still timed out at half a second. Their median dual residual
  fell from 0.260 to 0.0182. The two 180-size grids had some worse
  residuals. All 30 longer calls on `joint_FC` kept their scores.
  The [final comparison](benchmarks/hillclimb.md#final-half-second-cone-comparison)
  retained 31/41 in every round. Returns more than 20 ms late
  fell from 18 to zero. Peak RSS rose from 497 to 578 MB. Of
  50 shared timeouts, 45 had a lower worst residual or gap and
  one `qssp180` run got worse.
  [Reusing buffers](benchmarks/regressions.md#separating-setup-from-solver-progress)
  reduced peak RSS over five inputs at 32 steps from 403.3 to
  382.9 MB. Full exports matched across nine revisions at both
  precisions. [More equality pricing](benchmarks/regressions.md#spending-the-remaining-time-on-equality-prices)
  lowered median dual error from 0.0182 to 0.0152 across 25 pairs at
  half a second on the five `joint_FC` models. All still timed out.
  Both builds verified all five at 15 seconds.
  [Giving projected Newton steps time to finish](benchmarks/regressions.md#keeping-a-checked-point-on-large-projections)
  reduced the worst error on both yield-line models in 18 of 22
  short pairs. Four tied. All 44 calls timed out. The half-second
  median gaps still exceed 85%. Both plates verified in under
  four seconds at the longer limit.
  [Earlier grid checks](benchmarks/regressions.md#checking-early-grid-steps)
  lowered the largest error on `qssp180` from 0.11407 to 0.05971
  at 0.4 s. Fewer centering steps cut its median verified time
  from 1.455 to 1.361 s at 1e-6. Both 180 grids still time out
  at half a second.
- [x] **Reduce LP factorization cost.** [Nested dissection](benchmarks/solver-replay.md#sparse-lps)
  took `dfl001` from 1.388 to 0.811 s and peak live solver heap from
  46.34 to 35.23 MB. All 91 Netlib cases and five permutations passed.
- [x] **Reduce scratch allocations in dense block updates.** On
  `dfl001`, HiGHS-IPM still leads at 0.624 s. Track allocation volume
  inside numerical factorization separately from peak live storage.
  [Two profiles](benchmarks/results/problems/dfl001.tsv) each attributed
  2.685 GB allocated and 4.85 MB peak live to refactorization.
  [Packed block updates](benchmarks/hillclimb.md#dense-lp-block-updates)
  eliminated those allocations. Total solve allocation fell 98.64%
  and peak storage fell 22.91%. Times overlapped. Rechecking prices
  after rounding raised coverage from 42/55 to 55/55 reordered
  models, with all 91 original LPs still verified at 1e-8.
- [x] **Fix the [diagonal QP regression](benchmarks/speed.md#quadratic-programs).**
  At 1e-6, `qpcboei2` took 18,509 iterations instead of 1,063,566.
  The 1e-4 iteration count held. The gap and reference error rose at
  1e-6, so keep tighter targets in the regression panel.
- [ ] **Reduce [split PDHG](benchmarks/speed.md#quadratic-programs) setup and iteration costs.**
  Workspace reuse lowered peak live bytes. Shorter δ search lost checked
  cases. Q-aware scaling, alternative initialization and proportional
  updates failed to improve coverage on the 83-case screen. Keep automatic
  selection unchanged pending evidence across more structures.
  [The new split measurements](benchmarks/hillclimb.md#split-pdhg-on-quadratic-programs)
  cut total solve allocations from 123 to 52 and 139 to 56 on two QPs
  at 1e-6. Six models retained their KKT values at 1e-6 and 1e-8.
  [Fresh networks](benchmarks/hillclimb.md#full-panels-and-fresh-networks)
  passed 960/960 checks including construction and fallback time. Split
  won at 512 nodes and lost at 32 and 128. Automatic Maros retained
  138/138. Explicit split at 0.5 s went from 330/415 to 331/415.
- [x] **Reuse centered bounds and prices.** The [two split QPs](benchmarks/results/problems/split-heap.tsv)
  kept their iteration counts and used 96 and 112 allocations, down from
  168 and 196. [Automatic replay](benchmarks/results/problems/maros.tsv)
  retained 138/138 KKT checks at 1e-8.
- [x] **Recheck the [QP gaps to PIQP](benchmarks/speed.md#competitor-comparisons).**
  PIQP won 34 of 121 shared timings and 71 objective comparisons. The
  [per-model results](benchmarks/results/speed/piqp.tsv) include primal
  and dual residuals, gaps and failed attempts.
- [ ] **Recover two missing LP reproducers.** The original reports of
  wrong optimal objectives lack replayable inputs. Retrieve the models
  or seeds and exact oracle outputs before diagnosing them. The separate
  [two-million-case audit](benchmarks/lean-certificates.md) cannot resolve
  those reports. A further [50,000 fresh exact checks](benchmarks/speed.md#certificates-and-cones)
  and [1,500 more](benchmarks/results/problems/lp.tsv) passed. The
  [December 26 replay](benchmarks/hillclimb.md#simplex-replay) verified
  the separate review corpus and 50,000 new cases. The original
  models and oracle outputs are still missing.

## Further experiments

The [control experiments](benchmarks/speed.md#control) cover the three
host studies. The remaining work is to test their limits.

- [x] Tune the embedded plan's preview in [closed-loop simulation](benchmarks/problems.md#embedded-control).
  A 0.7 m/s per-axis limit reduced violating flights from 15/144 to
  0/144 on held-out routes. Mean RMS error rose from 0.529 to 0.734 m.
- [ ] Reduce this tracking penalty under gusts and measurement noise.
  Test on further routes with a real clock before changing defaults.
- [x] Check [both corridors](benchmarks/results/problems/guidance.jsonl)
  with continuous velocity, bounded acceleration and clearance over
  the complete path, including the turns.

## Hardware-dependent work

The December 24 host had Metal. The MCU, CUDA and synthesis measurements
below remain open.

On December 26 the [pi3 lab](https://ps1.fpgas.online/fpgas/pi3.html)
accepted a password-authenticated WebSSH session. JTAG detected an
Artix-7 35T (`0x0362d093`). The lab's LED counter loaded into SRAM with
`openFPGALoader -b arty -m ~/Demos/counter_test/top.bit` (version
0.13.1-1, exit 0, `init 1` and `done 1`). The camera returned HTTP 404,
so the LED pattern was unverified. This checks the programming path
only. No jkopt kernel ran on the board.

- Measure controller latency, jitter, stack usage and deadline misses on
  an MCU. Compare emitted Rust plans with fixed-point or C implementations
  using the same inputs and f64 reference solutions.
- Compare CUDA PDHG with cuPDLPx on large LPs and MIPLIB relaxations.
  Include transfers, setup, timeouts and independent accuracy checks.
- Synthesize an FPGA kernel for the MPC plan. Report clock, latency,
  resource use and error against f64. Label synthesis estimates separately
  from board measurements.
