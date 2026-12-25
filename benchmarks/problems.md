# Open problems replay, 2026-12-24

This is the evidence behind [PROBLEMS.md](../PROBLEMS.md). Runs used a
local Apple M5 Pro, release or bench builds based on `f4df85d` with the
working tree's games and trajectory changes. The paired MILP and split QP
runs compare builds before and after the respective solver edits. Other
repeats use the same build unless specified. Each [raw row](results/problems/)
records one attempt or a labeled aggregate. The host was shared and most
cases ran once per setting. Use the timings as diagnostics.

## Games and trajectories

Run the generated panels from the repository root. The
[known optima harness](harnesses/known_optima.rs) requests a one-second
solver budget. Its three modes need no downloads.

```sh
mise exec -- cargo bench --locked --bench known_optima --features direct -- games
mise exec -- cargo bench --locked --bench known_optima --features direct -- continuous
mise exec -- cargo bench --locked --bench known_optima --features direct -- mixed
mise exec -- cargo bench --locked --bench trajectory
```

In each [route game](results/problems/games.tsv), the teams choose routes
simultaneously. Each runner passes through one of L lanes before reaching
safety. A uniformly chosen subset of min(n,L) lanes guarantees the n
taggers an expected m × min(n,L) / L distinct contacts against m runners.
Uniform lane marginals for the runners give the same upper bound because
the taggers cover at most min(n,L) lanes. This also covers correlated team
choices. Both computed bounds matched within 1e-8 on all 20 games, across
2–5 lanes and team sizes 1×3, 3×1, 2×3, 3×3 and 4×4. The largest case had
390,625 joint route pairs and took 22.267 ms. Feedback play would change
the information available to the players.

The [trajectory harness](harnesses/trajectory.rs) supplies identical
observations to both controllers over six ticks with a three-step horizon,
250 ms per solve, and 1, 2 or 4 agents crossed with 1, 2 or 4 scenarios.
All [216 calls](results/problems/trajectory.tsv) were accepted. The first
tick has no previous plan. The table excludes that tick, leaving 45 calls
per row.

| Method | Start | Total iterations | Median µs | Max KKT residual | Max violation |
| --- | --- | ---: | ---: | ---: | ---: |
| SQP | Cold | 398 | 70 | 9.15e-7 | 1.75e-10 |
| SQP | Shifted | 410 | 98 | 9.81e-7 | 6.36e-10 |
| SCP, CPU | Cold | 388 | 900 | 4.88e-7 | 6.06e-11 |
| SCP, CPU | Shifted | 550 | 4,541 | 9.56e-7 | 1.84e-9 |

Paired costs differed by at most 9.05e-13 for SQP and 7.99e-11 for SCP.
Shifting took more iterations here. These short, translated forecasts are
a useful control for testing when to reset a seed.

## Changing assignment costs

```sh
mise exec -- cargo bench --locked --bench assignment --features wgpu,threads -- \
  --updates --size 128 --devices cpu,wgpu --pairs 5 --tolerance 1e-4
```

Repeat for the sizes and tolerances below. Each round plants a different
cyclic permutation with unit costs. All other costs are at least 1.25,
so the exact minimum is the size of the assignment. Seed 8129 fixes
the draws. The [harness](harnesses/assignment.rs) alternates order and
times construction or objective update plus solve with a three-second
solve limit. A session constructs once on round zero and then calls
`set_objective`. The external check recomputes nonnegativity, maximum
absolute row and column errors, and relative objective error from the
returned point in f64. Each must meet the requested tolerance.

| Tolerance | Sizes | CPU auto f64 cold | CPU session | Metal PDHG f32 cold | Metal session |
| --- | --- | ---: | ---: | ---: | ---: |
| 1e-4 | 32, 128, 256 | 15/15 | 15/15 | 10/15 | 5/15 |
| 1e-6 | 32, 128, 256, 768 | 20/20 | 20/20 | 15/20 | 6/20 |

All [140 calls](results/problems/assignment.tsv) reported `Optimal`.
The original-unit checks rejected 34 Metal results. At 768, four of
five session results missed 1e-6, with a worst violation of 2.79e-6.
Investigate how the scaled stopping test translates to row accuracy
after updates. This measures library sessions and leaves the standalone
[auction comparison](speed.md#gpu-assignment) separate. Keep dispatch
unchanged pending accuracy work and measurements on another GPU.

### Follow-up on December 25

The unmodified [assignment harness](harnesses/assignment.rs) reproduced
the 34 misses on `ece0fa2` with the same iteration counts, constraint
violations and objective errors. The hardware probe reported Metal on
an Apple M5 Pro. A CPU control with two threads and f32 PDHG reproduced
the first miss at iteration 239. Both devices had a worst row error near
1.099e-4 at tolerance 1e-4. The f64 CPU comparison above uses matching.

The relative row test divides an error by
`1 + |bound| + Σ |aⱼ xⱼ|`. For a sum near one with nonnegative terms,
the divisor is close to three. An error of 2.98e-6 can therefore pass
that test at 1e-6. All 34 misses exceeded the absolute row threshold.
One also missed the objective threshold. This explains why a cold solve
could fail just like a session after a cost change.

[PDHG](../src/pdlp/mod.rs) now requires an additional check when every
variable is nonnegative and every LP row reduces to a sum equal to one.
The solver recognizes rescaled rows again after edits. It checks each
sum directly using compensated f64 arithmetic, including at the initial
point and after refinement. A failed check continues the iteration within
the existing limits. No CPU matching pass, rounding to a permutation or
change in device selection is involved.

For primal and dual objective estimates P and D, the extra check starts
with |P − D|. It adds each absolute mass error times the absolute price
of a unit of that row. A negative reduced cost at a missing upper bound
does not contribute to D. Each feasible row carries one unit, so the
largest such deficit in the row bounds its contribution. The check adds
these maxima, conservatively counting overlaps, and compares the total
with `tolerance × max(1, min(|P|, |D|))`. This is a stopping safeguard.
The public residuals keep their relative definitions and the estimates
remain subject to floating-point error.

The [regression tests](../tests/solver.rs) also compare 1,000 successive
signed 3×3 maximizations on each device against all six permutations.
Their row scales include negative and fractional values. Without a floor
on the adaptive weight, CPU round 10 exhausted 20,000 iterations after
the previous solve left the weight at 0.00082. The existing PDHG safeguard
now also protects unit-sum systems on solves that inherit a previous
restart. Once the residuals have been balanced within a factor of two,
it keeps at least one quarter of the best balanced weight while the primal
residual dominates. Both devices completed the sequence. Other tests
cover exact fractional solutions, changed bounds, zero iteration budgets
and an overpriced feasible warm start.

| Metal f32 | Cold | Session including initialization | Worst mass error | Worst relative cost error |
| --- | ---: | ---: | ---: | ---: |
| 1e-4, before | 10/15 | 5/15 | 2.273e-4 | 1.059e-4 |
| 1e-4, after | 15/15 | 15/15 | 9.795e-5 | 7.780e-5 |
| 1e-6, before | 15/20 | 6/20 | 2.981e-6 | 8.717e-7 |
| 1e-6, after | 20/20 | 20/20 | 9.867e-7 | 5.294e-7 |

The [paired measurements](results/problems/assignment-replay.tsv) use the
same five rounds, costs, three-second budget and independent checks as
above. All three post-fix runs matched on status, iteration counts,
violations and objective errors. Metal took 42,355 iterations per run,
up from 39,337. CPU matching passed 70/70 in every run. These shared-host
timings do not establish a speed comparison.
An [additional panel](results/problems/assignment-extra.tsv)
uses sizes 7, 31, 65, 191 and 513 at 1e-5 and 1e-7. All 100 Metal
and 100 CPU matching calls passed. These checks cover one GPU.

For a separate control, the [random-cost assignments](assignment.tsv) have
no planted minimum. I verified the input hashes and checked the exported
points against the reference objectives, nonnegativity and all row and
column sums. [All six solves](results/problems/assignment-random.tsv)
passed at sizes 64, 256 and 708, with 15 s per solve and tolerances
1e-4 and 1e-6. Applying the weight floor on cold starts as well increased
the iteration count on the 708 case at 1e-4 from 4,791 to 44,948.
Restricting the floor to reused sessions restored 4,791. The additional
accuracy checks still apply to every start.

To reproduce the random-cost control, build the `trace` harness with
`wgpu,threads` and set `TRACE` to its executable. For example, with the
cached 708 model and a fresh output path, run

```sh
JKOPT_DEVICE=wgpu JKOPT_PRECISION=f32 JKOPT_METHOD=pdhg "$TRACE" lp \
  .cache/benchmarks/assignment/assignment-708.mps 15 1e-4 0 "$POINT"
```

The first line of the output file gives elapsed seconds. Reshape the
following 501,264 named primal values in row-major order. Compare the
original objective with 1.5371899801168762 using relative error.

## Mixed integer search

For each resource, sort weights from heaviest to lightest. Among the
first m(k−1)+1 jobs at least one of m groups takes k or more. Sum the
lightest k in that prefix and add the globally lightest max(0,s−k)
weights, where s is the minimum group size. The latter sum bounds the
cost of filling mandatory slots even if the group has extra heavy jobs.
Take the maximum over k, the ceiling average and the allowance. The
[peak partition search](../src/pdlp/milp/peak_partition.rs) uses this
floor at the root and on interruption.

With five weights of 25 and nineteen of 1 in four groups of six, the
resource floor rises from 36 to 54 before subtracting the allowance.
A 32-job test with group sizes 7,7,4,7,7 catches overcharging companions
in the small group. For three [paired trials](results/problems/assign.tsv)
per case, both builds returned matched incumbents and bounds of 212 for
`assign1-5-8` and −12 for `cod105`. Limits were 10 s, 2,500 nodes,
10 million iterations and 1e-6 gap.

The [mixed panel](results/problems/mixed.tsv) uses seeds 24901–24916,
16 binary jobs, two continuous overtime variables and tolerance 1e-8.
For each subset, optimal overtime is the positive part of each capacity
excess. Enumerating all 65,536 subsets gives an independent optimum.
Every incumbent passed integrality, capacity and cost checks. Every
reported bound was valid against enumeration.

| Node cap | Feasible | At optimum | Proved | Total incumbent excess | Total bound shortfall |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 8 | 0 | 22 | 75.573 |
| 2,500 | 16 | 16 | 16 | <1e-8 | <1e-8 |

All one-node runs returned `NodeLimit`. The empty assignment is feasible
on this family, so early feasibility on harder mixed models remains open.

The [fleet replay](results/problems/fleet.tsv) used the listed vehicle
counts, five jobs per vehicle, 12 slots, a shared first pair and both column
orders from the [exchange study](peak-and-grid.md#two-job-exchanges).
[Replay settings](../scripts/replay_fleet.py) were 250 ms, one million
nodes and 1e-6. Both builds proved 12/16 including both orders of 8824,
10445 and the 721 control on 10244. The trial restored the cheapest
state seen after every full cycle of ordered pairs. Reversed 8804 improved
from 538 to 536, but forward 8804 rose from 531 to 536. Forward 10110
rose from 690 to 698 and its bound fell from 677 to 676.77. We dropped
the trial and left seeds above 10550 unused.

On `supportcase26`, the [chain checker](../scripts/check_chain_schedule.py)
gave 1745.1241823460325 on decimal data and 1745.124182346033 on binary64
data. The [MIPLIB instance](https://miplib.zib.de/instance_details_supportcase26.html)
lists 1745.123813. The [solution status file](https://miplib.zib.de/download.html)
provides the objective but lacks the variable values needed for a row-wise
comparison. Keep this case outside proof counts.

## Certificates and continuous solvers

The [generated chains](results/problems/continuous.tsv) use 32, 128 and
512 variables, seeds 24901–24904 and dyadic data. Choose an interior x
in the box [−2,2], set b = Ax and c = Aᵀy − Qx. For Q = 0 or I + DᵀD
with first differences D, the minimum over Az = b is bᵀy − xᵀQx/2.
The harness checks status, solver primal and dual residuals, gap and
absolute objective error divided by max(1, |optimum|). All 96 passed.

| Method | Median total µs at 1e-4 | Median total µs at 1e-6 |
| --- | ---: | ---: |
| HSD LP | 2,395.5 | 2,685.5 |
| Automatic LP | 159.5 | 113 |
| Explicit PDHG QP | 681 | 927.5 |
| Automatic QP with direct enabled | 93 | 65.5 |

Each median covers 12 constructions and solves, including any fallback.
There is no forced fallback. The LP objective is constant on the equality
set. These runs exercise feasibility and accuracy on one structure.
HSD stays opt-in.

* [HSD](results/problems/hsd.tsv) at 1e-4 produced fraction-verified
  infeasibility witnesses for 26/29 Netlib cases within three seconds.
  With 30 seconds, `klein3` passed in 11.55 s and `gosh` and `pang` still
  timed out. [Automatic LP](results/problems/netlib-auto.tsv) passed
  29/29 at the original budget with independent ray checks.
* The [decimal and binary64 replays](hsd-exact.md) again gave unbounded
  decimal rays and binary64 infeasibility margins of 2⁻⁴⁹ on
  `dws012-02_ub` and 2⁻⁵³ on `atlanta-ip_ub`. The separate
  `atlanta-ip_if` control passed fraction replay in a 1.743 s solve.
* [Exact LP checks](results/problems/lp.tsv) passed for seeds
  5200000–5201499 using `scripts/check_small_lp.py` with `--batch --point`.
  The two older objective reports still lack replayable inputs and oracle
  outputs. Fresh seeds cannot adjudicate those reports.

### Allocation profiles and QP checks

On macOS, use [netlib_heap.py](../scripts/netlib_heap.py) with the
corresponding release harness binaries. The new `refactor` scope counts
allocations whose recorded stack contains that frame. Inlining can hide
frames. Peak live storage counts outstanding allocations in that scope.

```sh
mise exec -- python3 scripts/netlib_heap.py "$NETLIB" "$NETLIB" --only dfl001 --scope refactor
mise exec -- python3 scripts/netlib_heap.py "$BEFORE" "$AFTER" --maros --method pdhg --only cvxqp1_s cvxqp2_m
```

Both [dfl001 trials](results/problems/dfl001.tsv) took 35 iterations
with automatic LP, 1e-8 and a five-second limit. Of 110,468 allocations
totaling 2,724,418,617 bytes, 89,137 totaling 2,685,182,655 bytes passed
through refactorization. Peak live bytes were 31,025,327 for the solve
and 4,845,939 in the narrower profile. Matrix multiplication scratch
storage remains a candidate for reuse.

[Split PDHG](../src/pdlp/split.rs) now refills six vectors when recentering.
The [heap profiles](results/problems/split-heap.tsv) use explicit f64 PDHG
at 1e-6.

| QP | Iterations on both | Allocation count | Bytes allocated |
| --- | ---: | ---: | ---: |
| cvxqp1_s | 844 | 168 → 96 | 101,532 → 58,332 |
| cvxqp2_m | 830 | 196 → 112 | 959,840 → 539,840 |

In [separate two-second runs](results/problems/split.tsv), both builds
solved three of four with equal iteration counts on those three. The new
build was slower in those single samples. Both timed out on `qgrow22`.
The improvement demonstrated here is lower allocation volume.

[Automatic QP](results/problems/maros-auto.tsv) with `direct,threads`,
f64, 1e-8 and a two-second limit passed [independent KKT checks](results/problems/maros.tsv)
on 138/138 models. Only `liswet8` differed from the published objective
by more than 1%. Keep this discrepancy separate from KKT verification.

## Cones

The [CBLIB comparison](../scripts/compare_cblib.py) ran the same
`direct,threads` binary in both positions with `--method auto`,
`--tolerance 1e-6` and `--time-limit .5`. Both [trials](results/problems/cone.tsv)
verified 30/41. Four `db`, five `joint_FC`, `nql180` and `qssp180` missed
both times. With a 12 s budget `nql180` reported `Optimal` in 65 iterations
and 3.303 s. This diagnostic is outside the checked score. During a
three-second macOS sample at 2 ms intervals, one call path from
`balls::Newton::assemble` into `Factorization::refactor` accounted for
716 of 1,150 samples. Profile numeric updates before changing the model.

## Embedded control

Run the [host examples](../embedded/README.md#host-trajectory-and-control-experiments)
with `--tune` and `--trajectory`. The [tuning sweep](results/problems/tune.tsv)
uses the actual f32 robust plan for 2,400 frames per flight, a nine-sample
estimator and 100 ms preview. It crosses noise amplitudes 0, 0.001 and
0.003 m with gust settings 0, 0.35 and 3. For seeds 8121–8128, test
unlimited preview motion and limits from 0.5 to 1 m/s in 0.1 steps per
axis. Select the lowest mean RMS position error against the original route
among settings with no observed position, speed, thrust or tilt violations.
The selected 0.7 m/s setting had one fallback in training.

| Preview on seeds 8129–8144 | Violating flights | Mean RMS m | Worst speed excess m/s | Fallback frames | Capped frames |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 15/144 | 0.529 | 0.346 | 1,518 | 1,385 |
| 0.7 m/s per axis | 0/144 | 0.734 | 0 | 0 | 0 |

The repeat produced identical rows with a deterministic clock. The
tracking penalty keeps this setting opt-in. The experiment gives no
deadline or general safety guarantee.

For [both disk corridors](results/problems/guidance.jsonl), trim h = 0.4 s
from each side of a corner and join endpoints a and b through knot k with
a quadratic Bézier over 2h. Velocity interpolates linearly between the
adjacent velocities. Acceleration magnitude is ‖a − 2k + b‖ / (2h²).
Subtracting ‖a − 2k + b‖ / 4 from the chord clearance bounds clearance
over the curve. Both four-second paths stayed below 1.5 m/s and 1.5 m/s²
with at least 0.129 m clearance. The joins allow acceleration jumps.

Only host CPU and Metal measurements were available. MCU timing, CUDA
comparison and FPGA synthesis remain unmeasured.
