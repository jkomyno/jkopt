# Open problems

See [benchmarks](benchmarks/README.md) for run history and
[embedded examples](embedded/README.md) for working demos.

## Scope and evidence

The [December 24 replay](benchmarks/problems.md) includes commands, limits,
[raw measurements](benchmarks/results/problems/) and rejected changes.
Use the [solver audit](benchmarks/solver-audit.md), [regression cases](benchmarks/solver-regressions.md)
and [minimax study](benchmarks/minimax.md) for the larger baselines.
The [December 26 comparison](benchmarks/hillclimb.md#results-by-problem)
identified losses in cost, bounds and memory. In the [December 28 replay](benchmarks/regressions.md#results-after-the-repairs)
strict passes rose from 410 to 465 across 800 pairs, with no lost
passes. Compare fixed node limits as well as deadlines. Keep
numerical gap closure separate from reference agreement.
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
3. **Expand [SOCP coverage](#continuous-solvers).**
   The [sparse minimax study](benchmarks/minimax.md) reached 30/41
   at 1e-6 and 0.5 s. [Reusing sparse factors](benchmarks/hillclimb.md#sparse-cone-factorization)
   added `db-shear-wall`. The next ten cases are a prism, two yield-line
   plates, five `joint_FC` models and two 180 grids. Test factorization
   time, peak memory and the point retained on timeout.
   Both 180 grids have [independent objective bounds](benchmarks/plates.md).
   Preserve the zero loads on the three smaller NQL grids. Include
   [row scalings and radius changes](benchmarks/plates.md#replay) at
   both short and long limits.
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

- [x] **Finish the 24 sample MILPs at one second.** Across three input
  orders and three rounds, [all 216 trials](benchmarks/milp-sample.md)
  finished on time. The supplied references accepted 207. A
  [replayable integer proof](benchmarks/milp-sample.md#why-the-scores-differ) confirms
  the remaining objective of 3,942. Keep the two scores separate.
  The combined formulation changes passed 120/120 audited checks.
  The solver matched all 512 independently enumerated trials within
  one LP relaxation. On six [equal-work controls](benchmarks/milp-coordinates.md#allocation-counts),
  Rust allocation requests fell 81.3% with identical pivot counts.
- [x] **Recognize shifted binary domains and shared production limits.**
  [Three sample rewrites](benchmarks/milp-coordinates.md) improved
  from 11 to 72 audited passes in 72 trials. Five further rewrites
  passed 120/120 audited and 115/120 supplied checks. At the one-LP
  cap, 1,504 independently enumerated trials improved from 399 to
  1,504 optima with zero simplex pivots.
- [x] **Resolve fixed-charge deliveries with small stock ranges.**
  [Eight independent families](benchmarks/milp-delivery.md) passed
  1,200/1,200 trials before the first LP, up from 25 at the one-LP
  cap. On eight memory controls, allocations fell from 2,052 to 136.
- [x] **Resolve shared-vehicle deliveries and divisible loads.**
  [Eighteen families](benchmarks/milp-fleet.md) passed 1,800/1,800
  trials at the one-LP cap, up from 160. On `neos-4954672-berkel`,
  the solver closed the 20.60% gap at 2,612,710 in three ordinary
  runs and five rewrites. A [follow-up](benchmarks/milp-calendars.md)
  cut relaxations from 2,909 to 206. The [allocation counter](benchmarks/milp-coordinates.md#allocation-counts)
  measured 655,552 requests before and 424 after at 4,096 nodes.
  All 784 longer or rescaled trials finished before the first LP.
- [x] **Price fixed-charge shipments before branching.** The
  [transport study](benchmarks/milp-transport.md) matched 2,816
  generated optima under a one-LP cap. On `ran14x18-disj-8` all ten
  runs matched 3,712 within the original tolerance. The [row audit](benchmarks/milp-transport.md#what-3712-means)
  found no exactly feasible plan through 3,776. Nine of 36 rewrites
  still exceeded the one-LP budget after scaling.
- [x] **Recover inventory after changes of formulation.** The
  [inventory study](benchmarks/milp-inventory.md) reached 45,592
  in 39/39 trials on `supportcase20`, up from 12. On the combined
  rewrite at 320 LPs, requested bytes fell from 39.72 GB to 2.91 MB.
  All 1,536 generated trials matched the reference before the first LP.
  Short schedules still cost slightly more time in one comparison.
- [x] **Keep useful bounds during periodic scheduling.** In the
  [timetable study](benchmarks/milp-windings.md) the bounds on all 52
  unfinished schedules improved at equal LP limits. All 60 completed
  public trials used fewer instructions at unchanged pivot counts.
  The original `timtab1` solve needed 117 allocations, down from 266.
- [x] **Recover a decision split across columns.** Across six
  [sets of signed copies](benchmarks/milp-copies.md) audited passes
  rose from 19 to 144 of 144. All 3,904 generated trials matched
  independent optima without an LP.
- [x] **Recover route costs after reformulation.** On
  [`misc07` and `sp150x300d`](benchmarks/milp-routes.md), 196 of 196
  trials passed, up from 110. All 3,868 generated trials matched
  independent optima before the first LP.
- [x] **Check the scheduling reductions across resource scales.**
  On [three public models](benchmarks/milp-shifts.md#public-schedules)
  all 198 trials ran faster and used fewer instructions. Across
  2,808 generated scheduling trials, passes rose from 1,560 to 2,808
  at a cap of one LP.
- [x] **Recover grouping and job costs under changed formulations.**
  Across [seven public models](benchmarks/milp-groups.md#public-models)
  audited passes rose from 101 to 329 of 329. The solver matched
  all 2,812 independent checks on 518 generated inputs without an LP.
- [x] **Improve partial searches at fixed LP limits.** The
  [64-LP comparison](benchmarks/milp-choices.md#progress-at-fixed-limits)
  now proves 21,477 on both rewrites of `22433`. The untimed probe
  on `tr12-30` improved the incumbent from 175,319 to 130,967.
- [x] **Strengthen shared production schedules.** The
  [setup and pricing searches](benchmarks/milp-lines.md#public-model)
  reached 130,596 on `tr12-30` in all 116 trials without an LP.
  At one LP, [7,905 of 7,906 generated trials](benchmarks/milp-lines.md#generated-models)
  passed. The one miss found the optimum and left a 0.12% gap.
- [x] **Tighten bounds on competing orders.** On
  [ten long schedules](benchmarks/milp-orders.md#where-the-proofs-improved)
  the solver closed all 50 trials without an LP, up from zero.
  The 29-date gap closed at 1,727,002. Across 8,246 generated
  models, passes rose from 10,684 to 10,912 of 10,912 at one LP.
- [x] **Eliminate bounded integer decisions with shared neighbors.**
  [Stock balances and overlapping cost groups](benchmarks/milp-elimination.md#generated-models)
  rose from 686 to 2,846 passes on 1,862 distinct inputs.
  All finished before the first LP, including 1,692 extra trials.
  On `flugplinf` all 50 layouts now prove infeasibility without an LP.
- [x] **Reuse simplex work across branch relaxations.**
  [Six rounds on 14 controls](benchmarks/milp-throughput.md#fixed-work)
  kept every bound, objective, residual and pivot count. Retired
  instructions fell 1.90% on the sum of per-model medians.
  [Allocation requests](benchmarks/milp-throughput.md#allocation-counts)
  fell from 901,429 to 771,772 on one pass through these controls.
- [x] **Recover the explicit simplex slowdown.** After a 0.67% loss in
  the first comparison, [four rounds on 91 LPs](benchmarks/milp-throughput.md#continuous-results)
  used 13.68% fewer instructions and 9.68% less total time than `99393f81`.
  Every LP required fewer allocations and a lower peak with the same
  objectives, residuals and pivot counts. Median time rose on 53 smaller
  LPs, most on `degen3` by 2.75 ms.
- [x] **Close the ten remaining cover trials.** Across
  [2,736 checks on 1,014 models](benchmarks/milp-frontiers.md#generated-models),
  passes rose from 2,069 to 2,736. All finished without an LP,
  including the 480 checks on fresh chains and trees.
- [x] **Restore six passes under combined rewrites.** The
  [six public models](benchmarks/milp-restored.md#public-models)
  passed all 396 checks, up from 96. Across 351 generated inputs,
  passes rose from 1,063 to 3,678 of 3,678. All finished without an LP.
- [x] **Bound alternative placements in continuous coordinates.**
  [Three generated families](benchmarks/milp-placements.md#generated-models)
  rose from 684 to 4,310 verified optima on 1,010 models. All finished
  without an LP. Allocation requests fell 82.15%. On the five public
  rounds `glass4` now finishes in 25–26 ms with zero residual.
- [x] **Recover the 24-model sample after moving costs across balances.**
  [1,056 paired trials](benchmarks/milp-charges.md) rose from 519 to
  1,056 audited matches. Earlier presentations kept 1,272 of 1,272.
  A size check before allocating placement state also reversed the
  previous [11 increases](benchmarks/milp-charges.md#allocation-counts).
- [x] **Keep partial bounds without an incumbent.** On
  [six orderings](benchmarks/milp-charges.md#keeping-a-bound-before-the-first-point)
  of `aligninq` the number of available bounds rose from three to six
  at 64 LPs. None of the six searches closed the gap.
- [x] **Resolve peak schedules across resource choices and long intervals.**
  [3,808 paired trials](benchmarks/milp-loads.md) reached every
  optimum with a combined one LP and 584 pivots. There were 1,360
  new passes. Peak memory and requested bytes never increased in
  4,254 paired heap measurements.
- [x] **Recover points across signed copies of large price equations.**
  [42 trials](benchmarks/milp-loads.md#recovering-the-full-price-equation)
  eliminated 26 numerical errors on `sp98ir`. Every run now has a
  point and bound. None of the gaps closed.
- [x] **Fix the timetable slowdown after changing peak scheduling.**
  [44 repeated pairs](benchmarks/milp-pivots.md) used fewer cycles,
  instructions and seconds at unchanged LP and pivot counts.
- [x] **Generalize price recovery across model families.** All 603
  earlier misses now pass without an LP. Across the
  [wider comparison](benchmarks/milp-balances.md), passes rose
  from 9,532 to 17,832 of 17,832. None of the 18,264 main heap
  pairs increased requests, bytes or peak live memory. All 113
  trials per sample model passed 24/24 audited and 23/24 supplied
  checks.
- [x] **Price whole lots across shared resources and signed choices.**
  [19,344 purchase trials](benchmarks/milp-purchases.md#generated-orders)
  reached every optimum without an LP. Of these, 15,167 had
  previously missed at a one-LP limit. The coupled network
  `qnet1` closed on all 72 rewrites at 32 LPs. None of the
  19,752 paired heap measurements increased requests, bytes or
  peak live memory. All 185 trials per sample model held 24/24
  audited and 23/24 supplied checks.
- [ ] **Recover more points after introducing slacks.** The
  [645 targeted trials](benchmarks/milp-placements.md#rewriting-glass4)
  on `glass4` reached 509 passes with 136 numerical errors. Keep the
  original row tolerance and distinguish failures to reconstruct a
  binary64 point from infeasibility.
- [x] **Resolve the remaining setup prices before the first LP.**
  The last 32 LPs and 1,274 pivots disappeared on the
  [17,832 earlier cases](benchmarks/milp-horizons.md#one-lp-per-solve).
  On 10,702 new trials, passes rose from 6,807 to 10,702 with no
  LPs, including all 680 trials on 170 fresh holdout models.
  No allocation metric increased across 28,798 pairs. All 201
  trials per sample model held 24/24 audited and 23/24 supplied.
- [x] **Recover large private slacks at a proven objective bound.**
  With a one-LP limit, [10,152 generated trials](benchmarks/milp-slacks.md)
  rose from 314 passes to 10,152 without an LP. That includes all
  2,376 trials on 297 holdout models. Allocation requests fell
  98.05%. The 217 trials per sample model held 24/24 audited and
  23/24 supplied checks. The `glass4` rewrites remain separate.
- [x] **Resolve switches shared across inventory, paths and covers.**
  At one LP, [15,888 generated trials](benchmarks/milp-branches.md)
  rose from 8,030 passes to 15,888, including 5,792 fresh holdout
  trials. None needed an LP. Allocation requests fell 82.78%.
  The public sample held 24/24 audited and 23/24 supplied across
  225 trials per model. The solver eliminated both LPs on
  `neos-3610040-iskar` in every trial.
- [x] **Check both timetable branches before solving another LP.**
  Across [225 trials of `timtab1`](benchmarks/milp-dual-checks.md),
  the solver needed 10.05% fewer LPs and 9.53% less time. The
  original went from 169,133 to 168,142 pivots and from 117 to
  102 allocation requests. At one second on 42 fresh inputs,
  completions rose from 114 to 120 in 126 trials.
- [x] **Resolve optional reservations and split inventory bills.**
  On [21,700 generated trials](benchmarks/milp-optional-paths.md),
  3,804 passes rose to 21,700 with no LP relaxations. Requests
  fell 85.74% on 4,704 matched generated pairs. The sample passed
  24/24 audited and 23/24 supplied across 297 trials per model.
  Two price transfers on `neos-3627168-kasai` stopped timing out.
- [x] **Recover shifted clocks and binary charges.** Across
  [471 trials per sample model](benchmarks/milp-origins.md),
  10,236 audited passes rose to 11,304. The supplied checks
  accepted 10,833. LPs fell 76.77% and pivots fell 55.13%.
  On 2,016 generated binary cost trials, 671 passes rose to
  2,016 without LPs. The largest peak allocation stayed unchanged
  across 1,671 separate measurements.
- [ ] **Reduce the remaining translation costs.** The
  [large slack study](benchmarks/milp-origins.md#large-floating-point-spacings)
  still has 34 numerical errors on 1,133 layouts of `glass4`.
  Distinguish representable points from incompatible binary64
  spacings. Check original rows after repair. Instructions rose
  1.34% on the 10,152 private-slack controls.
- [x] **Price split shipments over shared vehicle paths.** On
  [2,064 networks in four forms](benchmarks/milp-shipments.md#split-loads)
  1,050 passes rose to 8,256. LPs fell from 975,519 to 910 and
  pivots fell from 53,463,880 to 6,779. All 4,639 allocation
  comparisons used fewer requests, bytes and peak live bytes.
  With one LP, 55 still stopped early.
- [x] **Price fixed fees with competing usage charges.** On
  [5,120 networks](benchmarks/milp-recourse.md#paired-results)
  all 17,920 trials passed at 128 LPs, up from 17,886.
  Pivots fell from 808,995 to 82,783. On the 800 fresh networks
  in two forms, 1,574 passes rose to 1,600. The one-LP comparison
  still stopped early 48 times. The final build requested 29.76%
  fewer bytes in total, with 1,050 individual increases in peak
  live bytes.
- [x] **Use shared cells to solve rectangle schedules.** All
  [4,368 development trials](benchmarks/milp-schedules.md#paired-results)
  finished at zero LPs, up from 150 passes at one LP. After
  accounting for reversed positions, the solver passed 1,024
  trials on fresh schedules and 2,184 extra changes of origin.
  The compact reader used fewer requests and bytes on each of
  2,567 paired solves. On 63 layouts of `neos-4338804-snowy`
  instructions fell 76.58%. These reductions require a common
  grid or a separate placement proof.
- [x] **Reduce the cost of each timetable pivot and fork.** All
  [246 public trials](benchmarks/milp-durations.md) used fewer CPU
  instructions with identical answers, bounds, LPs and pivots. On
  52 heap checks the total bytes requested fell 4.28%. Both builds
  passed 768 of 888 generated trials. Two deadline bounds differed
  and both matched at the same pivot counts.
- [x] **Strengthen timetable bounds without another LP.** Pricing
  [two rows together](benchmarks/milp-durations.md#stronger-bounds-before-a-pivot)
  strengthened 251 of 252 open bounds at fixed LP or pivot limits.
  At one second 27 bounds improved and one weakened. All 56
  matched-pivot replays improved. Both builds closed 860 of 1,140
  trials, with 0.60% fewer instructions and 0.32% more solve time.
- [x] **Count switches shared by overlapping requirements.** All
  [16,427 cover trials](benchmarks/milp-memberships.md#paired-results)
  passed without an LP, up from 16,207 passes with one LP allowed.
  Of the 220 gains, 207 came from varying the order of two inputs.
  A further 1,200 models in 4,320 of those trials accounted for
  five gains and used 9.69% fewer instructions. Across all covers
  allocation requests fell 58.08% and bytes requested fell 47.09%.
- [x] **Trace conflicts among paid and required rows.** On
  [12,480 structured trials](benchmarks/milp-penalties.md#one-lp-per-solve)
  at one LP, passes rose from 342 to 12,480 with zero LPs used.
  On [3,000 new random models](benchmarks/milp-penalties.md#new-random-models)
  in three orders, both builds passed all 9,000 checks against HiGHS.
  The new build used 288 LPs and 1,803 pivots, down from 58,030
  and 369,699. No individual trial used more pivots, allocations
  or peak live memory. Six models still needed LPs on 15 trials.
- [x] **Reuse branch and simplex storage.** On
  [373 matched public solves](benchmarks/milp-buffers.md#allocation-measurements),
  allocations fell 35.67% and requested bytes fell 16.60%. No
  individual count or peak increased. All 6,000 random trials
  passed independent checks. All 91 Netlib LPs used less peak
  memory in explicit simplex. Grouping four loads recovered an
  initial timing loss. Median instructions still rose on 67 LPs.
- [x] **Skip pivots with a checked timetable bound.** Across
  [1,362 generated trials](benchmarks/milp-cutoffs.md#timetables),
  passes rose from 1,049 to 1,053. The two gains at a pivot
  limit came from one network and the two deadline gains from
  another. All six matched LP replays agreed, including the
  one weaker deadline bound. The 126 pivot-limited trials
  used 0.62% more instructions.
- [x] **Keep large individual loads in exact shift scheduling.**
  All [1,656 checks](benchmarks/milp-cutoffs.md#long-jobs-and-large-loads)
  passed without LPs after fixing a numerical failure under
  price transfers. On 792 fresh cases the solver avoided 39,483
  pivots. At 64 LPs the full set used 47.50% fewer requests and
  24.65% fewer bytes. In two sample comparisons, the solver held
  24/24 audited and 23/24 supplied in each of 60 passes.
- [x] **Price production decisions across periods.** The
  [two production models](benchmarks/milp-production.md#public-models)
  finished in one LP in all 18 deadline trials. Median times were
  9.70 and 23.44 ms. Recovering a rejected pivot on the same
  basis brought 183/184 trials up to 184/184. All 336 fresh
  trials also finished in one LP. On 1,344 generated trials,
  the solver matched every optimum without an LP and used 80.02%
  fewer allocation requests. Across 60 sample passes, it held
  24/24 audited and 23/24 supplied.
- [x] **Restore shared LP performance after pivot recovery.**
  [Grouping sparse price updates](benchmarks/milp-production.md#grouping-sparse-prices)
  kept every LP and QP answer and reduced explicit simplex time in
  all eight paired rounds. The next 30 sample passes kept every
  pivot count, 24/24 audited results and 23/24 supplied results.
- [x] **Combine prices and balances expressed in different units.**
  [Proportional copies](benchmarks/milp-conversions.md) raised the
  audited score from 58/480 to 480/480 on two new layouts. All
  50 sample passes held 24/24 audited and 23/24 supplied. On 144
  allocation pairs, requested bytes fell 98.65%. Three missed
  proofs in 944 generated trials led to a change in the order of
  operations for private charges. A rerun including fresh models
  matched 1,568/1,568 purchase optima without an LP.
- [x] **Restore coverage on the two converted compact layouts.**
  [Independent budgets and private slacks](benchmarks/milp-conversions.md#two-budgets-and-large-private-slacks)
  recovered `neos-3754480-nidda` and `glass4` in the mixed layout.
  All 50 repeated sample passes held 24/24 audited and 23/24
  supplied with identical LP and pivot counts.
- [x] **Combine prices, conversions and shifts in one sample test.**
  [All 27 passes](benchmarks/milp-combined.md) reached 24/24 audited
  and 23/24 supplied. They include 12 new orders. LPs fell 3.29%,
  pivots 7.27% and instructions 22.91% across the 648 trials.
- [x] **Recover the prices of shared flows and signed totals.**
  [All 113 passes](benchmarks/milp-price-shifts.md) across 106
  layouts held 24/24 audited and 23/24 supplied. All three
  [previous pivot increases](benchmarks/milp-combined.md#sample-with-a-one-second-limit)
  fell. The 63 combined orders needed 4.03% fewer instructions
  and 1.70% fewer pivots. The last 12 held all 288 audited checks.
- [x] **Propagate whole lots before solving an LP.** All
  [700 production trials](benchmarks/milp-lot-network.md) closed
  at the root with zero pivots. This also removed all 16,486 pivots
  on 63 orders of `dell` including `65534886`. A separate probe at
  `977450117` went from 271 to zero. No pair among 1,607 probes
  increased requests, bytes or peak live memory.
- [x] **Recover a split balance with fine decimal prices.** Across
  [140 sample passes](benchmarks/milp-decimal-balances.md) all
  3,360 audited checks and 3,220 supplied checks passed.
  `neos-3627168-kasai` at `472176381` went from a timeout to
  4.57 ms at zero LPs. Both fixed-budget replays also closed.
- [x] **Resolve the numerical error on the delivery model at 64 LPs.**
  [All 16 rewrites](benchmarks/milp-fleet-tariffs.md) of
  `neos-4954672-berkel` closed at 59 LPs, including `337918289`.
  Over 25 complete solves, CPU instructions fell 24.98%.
  No pair among 1,359 probes needed more heap memory.
- [x] **Prove the delivery optimum within 48 LPs.**
  [All 19 layouts](benchmarks/milp-fleet-inventory.md) closed in
  43 LPs and 9,036 iterations. All 1,854 generated trials on
  1,272 models closed without an LP, up from 390 completed solves.
  None of 2,856 paired probes used more heap memory.
- [x] **Reuse the winning shipment quantities.**
  [All 19 layouts](benchmarks/milp-fleet-pools.md#recovering-the-actual-loads)
  closed in 41 LPs and 9,000 iterations. All 1,603 new inventory
  trials closed without an LP, up from 331 completed solves.
  The sample held 24/24 audited and 23/24 supplied over 90 passes.
- [x] **Check the two regular trucks before solving a flow.**
  [All 19 layouts](benchmarks/milp-fleet-busy.md#pricing-the-regular-trucks)
  closed in 28 LPs and 8,767 iterations. All 1,910 new schedules
  closed without an LP, up from 819 completed solves. The sample
  held 24/24 audited and 23/24 supplied over 96 passes.
- [ ] **Reduce the cost of early delivery bounds.** At 16 LPs,
  the bound improved by 7,334.34 and each layout kept its cost,
  but each solve needed 2,619 more iterations and 225,184 more
  requested bytes. Keep the 28-LP proof on new layouts while
  reducing the size of the first restricted pricing problems.
- [ ] **Reduce extra work on the combined layouts.** Of
  [528 sample probes](benchmarks/milp-price-shifts.md#heap-measurements)
  at 128 LPs, 77 requested more bytes and 22 had higher peaks.
  `glass4` still reported numerical errors on two of 512 conversions
  and 34 of 1,133 [earlier stress trials](benchmarks/milp-conversions.md#two-budgets-and-large-private-slacks).
- [ ] **Close more of the compact panel.** The
  [latest three rounds](benchmarks/milp-price-shifts.md#compact-panel)
  matched the [previous three](benchmarks/milp-combined.md#compact-panel)
  at 61/72 supplied and 65/72 audited. Seven models still timed
  out each round. They were `gen-ip002`, `gen-ip021`, `gen-ip054`,
  `mas74`, `mas76`, `pk1` and `sp98ir`. Across three combined rewrites,
  audited results rose from 168 to 193 out of 216. Two layouts
  also timed out on [`ran14x18-disj-8`](benchmarks/milp-transport.md).
  At 64 LPs, 12 rewrites improved from 617 to 702 out of 864.
  Both builds agreed on results and work at all 86 LP limits from
  paired timeouts.
  The [11 earlier rounds](benchmarks/milp-penalties.md#public-controls)
  reached 59/72 supplied and 63/72 audited. `neos17` closed on
  all 84 transformed trials. Its median time to the first point
  rose from 0.73 to 3.03 ms.
  Earlier mixed copies reached 61 audited. Transferred costs reached
  56/72 audited or 53/72 with other changes.
  Two [new timetable networks](benchmarks/milp-dual-checks.md#fresh-networks-and-fares)
  still time out. At 120,000 pivots 46 of 84 trials stopped
  early, including all 24 trials with changed fares.
- [ ] **Compare against Orion on unseen inputs.** The [public pilot](benchmarks/orion.md)
  covers three development models. Freeze a separate manifest before
  tuning, match hardware and time limits and check the returned points.
  Compare time to first feasible point, time to 10%, 1%, 0.1% and 0.01%
  gaps, maximum violation, peak memory and failure counts by family.
  Treat absent bounds as missing evidence. Report unsupported models
  and timeouts in the denominator. A lead requires matched measurements
  on every metric, including comparisons under row and column permutations.
  On [12 frozen inputs](benchmarks/orion.md#local-check-on-the-frozen-inputs)
  the first two local builds tied at 20/60 passes per order. The
  [latest local comparison](benchmarks/results/repair/orion-local.tsv)
  reached 25/60 in all three orders after solving [the freight case](benchmarks/freight.md).
  That case and [`iis-glass-cov`](benchmarks/covers.md) now inform
  development. Freeze new cases for a same-host comparison. Recheck [sensitive bounds at matched node counts](benchmarks/orion.md#matched-node-limits-for-the-two-weaker-bounds).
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
  found a point on only 30 of 88 difficult inputs and proved two.
  Compare time to the first checked point on new mixed models.
  Count how often the first node reaches the known cost and how often
  the bound proves it. Keep the [32 signed assignments](benchmarks/results/speed/assign.tsv)
  as a control.

  | Family | Progress | Remaining issue |
  | --- | --- | --- |
  | [Mixed assignments](benchmarks/hillclimb.md#repair-at-the-first-node) | The first node reached 48 of 48 optimal costs, up from 26. | Only 16 had matching bounds. |
  | [Timetables](benchmarks/hillclimb.md#periodic-timetables) | First points on 30 fresh pairs arrived in 6.42 ms at the median, down from 37.50 ms. | Seed 829 took 72.4 ms, up from 42.9 ms. |
  | [Equipment renewal](benchmarks/hillclimb.md#when-the-first-renewal-plan-arrives) | The first node proved all 1,440 costs across 96 fresh models, up from 20. | Five comparable points arrived later on public inputs. |
  | [Fixed-charge shipping](benchmarks/freight.md#orienting-supply-and-demand-rows) | First-node proofs rose from 27 to 648 of 648 on the earlier inputs. All 864 fresh trials closed, up from 30. | Test more than ten sites and shipments with additional side constraints. |
  | [Peak loads](benchmarks/peak-loads.md#skipping-plans-with-an-unavoidable-peak) | Pruning closed 1,692/1,692 first-node trials, up from 1,253. The 20-job `bppc4-08` closed at 53. | Test larger schedules where the scan exhausts its 16,384 branches. |
  | [Freight](benchmarks/freight.md#split-deliveries-at-binding-capacities) | Split deliveries closed all 39 earlier first-node gaps. Fresh trials rose from 814 to 864 proofs out of 864. | The forest handles at most 16 sites. The capacity check requires a connected network, at most 32 arcs and at most 16,384 flow combinations. |
  | [Set covers](benchmarks/covers.md#one-bit-per-selection) | First-node proofs on 162 fresh wide cases rose from 66 to 162. The `iis-glass-cov` cost reached 21 with a bound of 16 at one second in three layouts. | The subset table stops at 25 sets. Prove the remaining gap on the 214-set input. |

- [ ] **Improve incumbent quality and bounds.** Compare first feasible
  points, final costs and bounds at the same deadline and at the same
  node count. Keep the [72-model panel](benchmarks/choices.md#four-solvers-on-72-compact-models)
  as a regression suite. In the original study Gurobi won 31 paired
  cost comparisons to six and 35 bound comparisons to 11. The
  [earlier holdout](benchmarks/holdout.md) also informed development.
  Test new inputs and permutations before generalizing.

  The [latest replay](benchmarks/regressions.md#integer-costs-and-bounds-at-one-second)
  verified 33 of 72 within one second, up from 26. Keep all 36 timeouts
  and three reference rejections in the denominator. At the [36 fixed
  node limits](benchmarks/results/repair/mip-nodes.tsv), costs improved
  in 60 of 180 pairs, bounds and gaps in 80, with all other values tied.
  Three proofs finished before branching. Compare the other 33
  separately. At one second, the latest five pairs on `neos17`
  kept or improved each comparable bound. The previous run had
  [two weaker bounds](benchmarks/regressions.md#sixth-full-replay).

  [Neighborhood fixes](benchmarks/regressions.md#recovering-the-two-higher-costs)
  cut the cost on `markshare2` from 41 to 25 against an earlier 28,
  and restored `mas74` to 11,801.19. On [three input orders](benchmarks/regressions.md#rechecking-both-orders-and-the-shuffle)
  both `mas74` and `mas76` kept or improved all 60 bounds against
  the original baseline. The [ordered assignment check](benchmarks/regressions.md#ordered-assignments)
  closed `neos-5140963-mincio` at 14,393 on all 30 calls.

  [Cyclic inventory pricing](benchmarks/regressions.md#cyclic-inventories-with-shared-suppliers)
  closed `neos-3627168-kasai` in 50/50 calls. [Adjacent demand bounds](benchmarks/regressions.md#covering-demand-over-several-periods)
  cut the one-second median gap on `neos-4954672-berkel` from 51.83%
  to 33.56% across five orders. All 25 timed calls expired. At 772
  nodes every cost fell, but paired time rose 19.27%. Compared with
  route pricing alone, 15 of those costs rose. Compare against both builds.

  [Signed network bounds](benchmarks/regressions.md#reversed-balances-and-the-last-allowed-node)
  strengthened 1,278 of 1,512 first-node bounds on the delivery samples.
  At 16 nodes four more proofs raised the count to 1,433. All 1,512
  closed by 500 nodes. Target the 79 remaining gaps at 16 nodes.

  The [earlier exchange search](benchmarks/regressions.md#trading-start-times-between-jobs)
  weakened ten bounds. The [new scheduling controls](benchmarks/starts.md)
  cover three public models in five orders. At 100 ms the number
  of checked points rose from zero to 75. On 486 fresh generated
  layouts, first-node proofs rose from eight to 486. Large connected
  groups still require search. Keep both costs and bounds in view
  at matched work and tight deadlines.
  [Repricing continuous delays](benchmarks/regressions.md#pricing-the-continuous-part-of-a-feasible-projection)
  recovered the optimum of 35 on a schedule previously priced above
  190,000. Of 432 fresh controls, only two had first-node proofs.

  [Checking all eight packing capacities together](benchmarks/regressions.md#checking-capacity-in-both-halves-of-a-packing)
  saved 11.15% at 78,700 nodes on `markshare2`. At one second extra
  nodes left the gap unchanged on all five orders. Try improving the
  lower bound with the same node limits.

  | Unfinished work | Evidence to preserve |
  | --- | --- |
  | Tighten first-node bounds on mixed models | [48 enumerated inputs](benchmarks/hillclimb.md#integral-overtime-costs) have 16 proofs at the first node and 48 by 2,500 nodes. |
  | Close gaps on periodic schedules | [All 30 new pairs](benchmarks/hillclimb.md#public-schedules-and-transfer) gained stronger bounds. All 60 calls still timed out. |
  | Recover earlier feasible points | [Proportional assignments](benchmarks/hillclimb.md#assigning-jobs-to-proportional-loads) proved `mad` in 25/25 trials but the first point took longer. |
  | Retain exact production costs | [Inventory checks](benchmarks/regressions.md#one-inventory-update-for-all-cpu-widths) proved all 2,880 costs per build before branching. Narrow cases fell from 18.00 to 15.13 µs. |

  On `neos-3754480-nidda`, the [integer optimum](benchmarks/hillclimb.md#the-integral-optimum-of-neos-3754480-nidda)
  exceeds the published objective by 1.984375. The archived point has
  two fractional switches. [Shared-product bounds](benchmarks/hillclimb.md#solving-shared-products-before-the-first-lp)
  reached that integer optimum in all 25 calls. Keep all 25 catalog
  rejections separate from the proof.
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
- [ ] **Close the two remaining unit-commitment gaps.** Across the
  [ten original schedules](benchmarks/misocp-search.md#remaining-unit-commitment-gaps),
  [hourly prices](benchmarks/hillclimb.md#pricing-unmet-hourly-demand)
  and [consistent ordering](benchmarks/hillclimb.md#consistent-generator-order)
  raised numerical closures from zero to eight at 100,000 nodes with
  a five-second ceiling. Three of the eight closures match the published
  cost within tolerance. The cost on `100_0_4_w` also matches, but its
  bound leaves a gap. [Independent decimal checks](benchmarks/hillclimb.md#exact-feasible-points-below-the-reference)
  found feasible schedules below several published costs.
  Keep both scores and test the one-second deadline separately.

  | Unfinished case | Checked cost | Lower bound | Remaining cost interval |
  | --- | ---: | ---: | ---: |
  | `100_0_2_w` | 16,092,396.20 | 16,090,077.02 | 2,319.18 |
  | `100_0_4_w` | 15,751,370.61 | 15,750,990.22 | 380.38 |

  [Retrying an incomplete search on fewer hours](benchmarks/regressions.md#preserving-short-schedule-searches)
  narrowed the first interval by 34.24% across four column orders.
  All 120 pairs at twelve smaller node limits matched or improved
  both cost and bound. Three individual costs rose at 50 ms.
  Test earlier schedule recovery at short deadlines and preserve
  feasible points on every order.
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
  passed all 1,020 checks and all 16 schedule intervals replayed in both
  orders. [Eliminating short definitions](benchmarks/hillclimb.md#eliminating-short-cone-definitions)
  raised coverage on generated inputs from 86 to 120 of 120.

  The [December 28 replay](benchmarks/regressions.md#cone-checks-and-peak-memory)
  still leaves ten problems open at 0.5 s. Preserve the 31 verified
  solves per round and test both accuracy and peak memory.
  [Reusing buffers](benchmarks/regressions.md#separating-setup-from-solver-progress)
  kept full point exports identical across nine revisions in both precisions.

  [Linked cone coordinates](benchmarks/regressions.md#derivatives-of-linked-cone-coordinates)
  now use less temporary storage on chains with trailing auxiliary
  variables. All nine binary64 time medians fell against both controls.
  [Single-precision Newton steps](benchmarks/regressions.md#single-precision-on-linked-square-losses)
  raised binary32 passes from 5 to 45 of 45 at 1e-6 and 0.5 s.
  All 180 generated cases passed at both 1e-6 and 1e-8. Test
  overlapping residuals and active limits on the loss variables.
  A rejected reduction must still leave time for PDHG.

  | Unfinished family | Next check |
  | --- | --- |
  | Five `joint_FC` models | [Equality pricing](benchmarks/regressions.md#spending-the-remaining-time-on-equality-prices) lowered median dual error from 0.0182 to 0.0152. Repeat the 15 s checks under load. |
  | Two yield-line plates | [Earlier Newton steps](benchmarks/regressions.md#keeping-a-checked-point-on-large-projections) improved 18 of 22 short pairs. Both plates verified in under 4 s with a longer limit. Reduce the short gaps above 85%. |
  | Plane-strain prism | [Definition removal](benchmarks/hillclimb.md#eliminating-short-cone-definitions) cut its median from 2.023 to 1.441 s. Check factorization time and memory together. |
  | `qssp180` and `nql180` | At 0.4 s, the [earlier checks](benchmarks/regressions.md#checking-early-grid-steps) cut the largest error on `qssp180` from 0.11407 to 0.05971. [Expanding the load](benchmarks/regressions.md#scaling-a-partial-load-inside-its-disks) reduced the half-second `nql180` gap from 22.26% to 21.56%. Both grids still timed out. |

  [Checking both units](benchmarks/regressions.md#checking-linked-disk-loads-in-both-units)
  raised coverage of the four linked transformations from two to four at
  1e-8 and 35 s. [Three row scaling seeds](benchmarks/regressions.md#repeating-the-checks-on-new-row-scalings)
  gave 87/87 passes, up from 81. Keep both residual checks when
  testing a shorter budget.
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
  [Earlier trials](benchmarks/hillclimb.md#split-pdhg-on-quadratic-programs)
  cut total allocations from 123 to 52 and 139 to 56 on two QPs.
  A shorter δ search lost checked cases. Alternative scaling,
  initialization and weight updates did not improve coverage.
  [Fresh networks](benchmarks/hillclimb.md#full-panels-and-fresh-networks)
  favored split at 512 nodes and automatic selection at 32 and 128.
  [Two split changes](benchmarks/quadratic-setup.md#split-pdhg)
  cut total time on six models by 3.59% at 1e-6 and 3.67% at 1e-8.
  [Buffer reuse](benchmarks/quadratic-setup.md#reusing-pdhg-buffers)
  removed two more allocations per solve on the profiled QPs.
  [Checking restart prices](benchmarks/quadratic-setup.md#prices-at-a-limit)
  improved 24 of 192 matched stops, with all primal vectors unchanged.
  Explicit split still passed 340/415 at 0.5 s. Fifteen models timed
  out in every round. Compare new sparse families before changing
  automatic selection.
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

The [December 28 controls](benchmarks/regressions.md#precision-and-metal-controls)
verified all 80 Metal cone solves and all 480 CPU precision trials.
The MCU, CUDA and synthesis measurements below remain open.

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
