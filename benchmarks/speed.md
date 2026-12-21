# Solver speed, precision and memory on M5 Pro

This follow-up starts from `6f85ce6`. The [open problems](../PROBLEMS.md)
track what still needs work. These are local macOS measurements with
Rust 1.100, release builds and one solver thread unless indicated. Times
include solver setup except where split out. File parsing and independent
checks are outside the timer. Short wall-clock screens can move with load.
The panels differ in their targets, so compare builds within each panel.

## Quadratic programs

The exact diagonal step can drive stationarity close to zero long before
the rows are feasible. The old PID safeguard repeatedly restored an
earlier weight when primal and dual residuals differed by eight orders of
magnitude. The CPU diagonal step now uses the two measured movements if
both pass the existing magnitude checks. LP, split, conic and accelerator
steps retain the residual balance guard. Termination thresholds are unchanged.

[Three alternating trials per build](results/speed/diagonal.tsv) on
`qpcboei2`, CPU PDHG with a 3 s limit, gave these median setup plus solve
times. All points passed independent primal, dual and gap checks.

| Target | Iterations before → after | Median ms before → after | Relative objective error before → after |
|---|---:|---:|---:|
| 1e-4 | 5,061 → 5,061 | 6.445 → 6.408 | 1.01e-4 → 1.01e-4 |
| 1e-6 | 1,063,566 → 18,509 | 1,276.147 → 22.481 | 1.15e-7 → 4.39e-7 |
| 1e-8 | 1,067,506 → 23,082 | 1,277.786 → 28.146 | 7.74e-9 → 7.40e-9 |

At 1e-6 the speedup is 56.8×. The independently computed gap increased
from 8.17e-7 to 9.46e-7. The 1e-8 run gives a useful alternative for
accuracy-sensitive work. It was 45× faster than the old 1e-6 run with
about 16× lower reference error. Objective error is reported separately
from KKT acceptance. The other control, `qpcboei1`, kept 7,220 steps at 1e-6.

The [curvature cap](results/speed/qp-1e-6.tsv) helped `qpcboei2` but
timed out on `qpcboei1`. Suspending repeated weight moves with poor
residual progress left the first case at 1,063,566 iterations. The
[cuPDQPx weight and scaling rules](https://arxiv.org/pdf/2610.38706#page=11)
informed these experiments. On the 55 diagonal cases with 1.8 s budgets,
the retained rule (`free`) preserved all 27 checks at [1e-4](results/speed/diag-1e-4.tsv)
and all 25 at [1e-6](results/speed/diag-1e-6.tsv). No shared pass needed
more iterations. These counts are for forced PDHG.

For the other 83 Hessians, a [shorter δ search](results/speed/non.tsv)
reduced setup from 326 ms to 170 ms over the 66 common successes, but
lost `qsierra` and `tame`. Eight sections and 64 power passes lost
`qsierra` alone. Retain the existing search. The production change reuses
the power iteration buffers, accumulates Qv directly into the output and
evaluates the fallback bound only on nonconvergence.

A separate [five-way screen](results/speed/abl.tsv) used two concurrent
workers, 0.5 s per case and 1e-6. Each variant changed one part of the
current method. Keep the existing scaling and PID. All five settings
passed the same 62 cases used for the time columns.

| Setting | Checked / 83 | Setup s | Total s |
|---|---:|---:|---:|
| Current split method (`old` in this table) | 70 | 0.187 | 3.406 |
| Include Q in Ruiz and add joint L2 scaling | 65 | 0.241 | 3.691 |
| Initial weight from scaled costs and finite row bounds | 68 | 0.186 | 3.613 |
| Proportional gain 0.5, no integral term | 66 | 0.186 | 4.094 |
| Proportional gain 1, no integral term | 69 | 0.186 | 3.622 |

### Allocation replay

Immutable constraint and Hessian storage is shared across cloned
problems. Bounds and costs remain independent. [Heap traces](results/speed/heap.tsv)
count allocations with a `pdlp` frame, including setup, and match frees
by address. Peak is live bytes within that scope. It excludes unrelated
memory, allocator overhead and resident pages outside the trace.

| PDHG at 1e-8 | Allocations | Cumulative bytes | Peak live bytes |
|---|---:|---:|---:|
| qgrow22 | 768 → 625 | 4,624,440 → 3,734,644 | 869,564 → 757,628 |
| qpcboei2 | 510 → 408 | 661,228 → 525,260 | 99,052 → 81,740 |

`qgrow22` took 145,384 iterations in both builds, isolating the storage
change from iteration count. The diagonal case also benefits from fewer
restarts. Repeat with saved, unstripped Maros workers built from each revision.

```sh
mise exec -- python3 scripts/netlib_heap.py "$before" "$after" --maros --method pdhg --tolerance 1e-8 --scope pdlp --only qgrow22 qpcboei2
mise exec -- uv run scripts/compare_qp_splitting.py before="$before" after="$after" --only qpcboei2 qpcboei1 --rounds 3 --jobs 1 --time-limit 3 --tolerance 1e-6
```

## Competitor comparisons

One round each. Compare timings and accuracy only on shared checked
results. A lower error counts as a win even if both are near roundoff.

| Suite | Checked jkopt / competitor | Common | Faster jkopt / peer | Median paired peer time ÷ jkopt |
|---|---:|---:|---:|---:|
| [91 Netlib LPs](results/speed/net.tsv), HiGHS IPM, 3 s, 1e-8 | 91 / 89 | 89 | 86 / 3 | 4.15× |
| [138 Maros QPs](results/speed/piqp.tsv), PIQP, 1.8 s, 1e-6 | 133 / 121 | 121 | 87 / 34 | 2.01× |

| Lower error on shared cases, jkopt / peer | Objective | Primal | Dual | Gap |
|---|---:|---:|---:|---:|
| Netlib | 20 / 41 | 33 / 53 | 52 / 31 | 29 / 39 |
| Maros | 50 / 71 | 45 / 60 | 49 / 43 | 59 / 62 |

Ties account for the remainder. HiGHS reported optimal on `grow22` and
`greenbea` but missed the independent checks. It was faster on `greenbeb`,
`maros-r7` and `dfl001`. The last took 1.365 s against 0.618 s. Sampling
a separate instrumented run of `dfl001` showed the NEON GEMM microkernel
at the top of 297 stacks. [Three instrumented reruns](results/speed/dfl.tsv)
each completed 32 Newton steps. Timing the factorization branch in
`NewtonSystem::step` gave a median 1.021 s of 1.370 s (75%). The next
experiment should compare fill and update cost for the same Newton steps
before changing stopping rules or scaling.
[Six fresh row and column permutations](results/speed/order.jsonl) of
`woodw` and `greenbeb` from seeds 300–302 all passed with worst reported
error below 3.1e-12. These vary order within two models.

Automatic QP selection timed out on `boyd2`, `cont-201`, `cont-300`,
`cvxqp1_l` and `cvxqp3_l`. The forced PDHG improvements above do not
establish an automatic dispatch rule. PIQP retained an objective accuracy
advantage on 71 of the 121 shared passes.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mise exec -- uv run scripts/compare_netlib.py --tier 2 --solvers auto highs-ipm --auto-binary "$netlib" --time-limit 3 --tolerance 1e-8
mise exec -- uv run scripts/compare_maros.py --solvers jkopt piqp --time-limit 1.8 --tolerance 1e-6
```

## GPU assignment

The [Metal experiment](metal_auction.swift) handles dense, square assignments
with 2–768 workers and finite costs in [0,1]. It is a standalone host
benchmark. The Rust library's automatic routes and explicit device
requests are unchanged.

One threadgroup owns prices, bids, owners and the matching. Each SIMD
group reduces a worker's row to the two lowest adjusted costs. Atomic
maxima pick prices, then atomic minima break bidder ties. Barrier-separated
rounds keep all workers on the same price snapshot. The host now waits
once per solve. Repeated calls reuse the pipeline, buffers and queue and
start the auction from zero prices. The initial prototype required 130
readbacks and about 36 ms on the 708 case.

Bids use units of 2⁻²⁸. The maximum stored price plus a cost and the
largest increment fits in 32 bits. Saturation or 8,192 rounds rejects a
solve. The host checks a permutation, recomputes its cost on the input
doubles and compares against the lower bound
`sum_i min_j(c[i,j] + p[j]) - sum_j p[j]`. This floating-point audit
requires an absolute gap at most 1e-4. Across [65 attempts](results/speed/auction.tsv),
including size 257, all ties, all workers preferring one column and
near-tied cycles, every objective agreed with SciPy's independent matching
solver to within 3.2e-15. The largest observed dual gap was 1.36e-6.

| Size | CPU matching ms | wgpu PDHG ms | First Metal ms | Reused Metal ms with audit |
|---|---:|---:|---:|---:|
| 64 | 0.153 | 33.35 | 26.09 | 0.672 |
| 256 | 2.48 | 209.34¹ | 28.99 | 2.461 |
| 708 | 18.13 | 1,353.00 | 33.17 | 10.280 |

[CPU f64 and wgpu f32](results/speed/devices.tsv) use three fresh trace
processes per size on seed 1. The timer includes solver construction and
excludes export and audit. [Metal](results/speed/cold.tsv) has three fresh
processes per size, each followed by four repeats. First latency includes
device acquisition, pipeline and buffer setup, conversion, solve and
audit. Driver caches may persist. Repeats include input conversion, one
dispatch, synchronization and the same audit. Model generation is excluded.
At 708, the repeated solve alone took 9.81 ms. The fresh-to-fresh GPU ratio
is approximately 41×. The ratio between fresh PDHG and repeated auction
includes both the algorithm change and session reuse.

¹ Seed 1 at 256 missed the absolute unit-row check (1.33e-4). The
[six-seed replay](results/speed/peers.tsv) used the same f64 generator and
an independent maximum absolute violation and relative objective limit
of 1e-4. CPU passed 18/18. GPU PDHG reported optimal throughout and passed
8/18 against these external limits. An internal scaled residual can pass
while an absolute error exceeds the target. On the five additional 708
inputs, warm auction plus audit beat CPU matching on all five, with a
narrow margin on seed 30831.

Keep CPU matching for one-shot jobs. On seed 1 at 708, the three-solve
estimate is 33.17 + 2 × 10.28 = 53.73 ms versus 54.39 ms on CPU. The
crossover is sensitive to seed, setup and caching. For repeated large
batches, test one independent assignment per workgroup to use more cores.
Larger individual assignments require a separate tiled design and
global synchronization. A 100,000× speedup over 1.353 s would require
13.53 µs including setup. The current host audit alone takes about 459 µs.
There is no evidence for that end-to-end target.

```sh
mise exec -- swiftc -O benchmarks/metal_auction.swift -o .cache/auction
.cache/auction | mise exec -- uv run scripts/check_metal_auction.py
.cache/auction 708
# Use a trace worker built with the direct,wgpu features.
mise exec -- uv run scripts/check_metal_auction.py --trace "$trace"
```

## Mixed integer programs

[Paired fleet replay](results/speed/pack.tsv) uses 250 ms, a relative
gap target of 1e-6 and both input orders. The before build includes the
QP and storage changes. The after build adds integer slot pricing.
HiGHS solved all 318 underlying inputs. The checker recomputed every
schedule's cost and feasibility, checked that each lower bound contains
the reference optimum and required every optimal cost to agree.

| Ordered inputs | Zero nodes before → after | Optimal before → after | Total s before → after |
|---|---:|---:|---:|
| Historical 436 | 424 → 428 | 432 → 434 | 1.540 → 1.005 |
| Fresh 200, seeds 7401–7500 | 196 → 196 | 199 → 199 | 0.403 → 0.406 |

After a failed placement probe and pairwise occupancy checks, price each
unit slot with a nonnegative integer. A feasible placement uses each
slot at most once. If the sum of the cheapest possible placement price
for each selected job exceeds the sum of slot prices, the entire load
profile is impossible. Dividing demand among tied options only guides
the next trial. Rejection uses exact integer sums. With 64 jobs, 128
slots, 64 rounds and 256 demand units per job, even the sum of all prices
is at most 134,217,728. Interruption leaves the price possible.

Seed 5048 previously timed out with bounds of 347. Both orders now close
at 350 before LP search, in 3.47 and 0.49 ms. Seed 6100 also closed before
LP search. The remaining misses are reversed 5078 (296 vs 294), original
6031 (364 vs 362), and original 7427 (295 vs 294). On 5078 and 7427 the
lower bound already equals the reference. Improving feasible placements
is the priority. On 6031 the lower bound is still 361. Rotation, favoring
long jobs and least-conflicting placement did not close the development
misses. Keep the existing branching rule.

```sh
mise exec -- uv run scripts/replay_fleet.py "$before_cli" "$after_cli"
mise exec -- uv run scripts/compare_assignment.py "$baseline_cli" "$after_cli" --start 124 --count 8 --gap 1e-6
```

The [pump screen](results/speed/pump-short.tsv) rotated the existing
10% time share with fixed 250, 750 and 1,500 LP iteration budgets over
five trials per model, preserving the global 0.5 s deadline. All 40
attempts timed out. These are diagnostic solver-reported incumbents,
excluded from independent proof counts.

| Model | Root | Median incumbent, share → 1,500 | Median final lower bound, share → 1,500 |
|---|---:|---:|---:|
| timtab1 | 28,694 | 1,204,228 → 1,171,455 (4/5 found) | 460,359 → 391,989 |
| neos-3754480-nidda | −1,216,923 | 14,064.96 → 14,047.25 | −861,600 → −886,754 |

The fixed budget weakened both final bounds. Retain the time share.
One-second stack samples on the baseline put 179 top frames in
`Factor::solve` and 164 in `PackedEtas::solve` on `assign1-5-8`.
On `cod105`, 493 were in `Factor::rebuild`. Measure update density and
rebuild fill separately. A common pricing change would miss that difference.

Both builds found checked solutions on [32 planted signed assignments](results/speed/assign.tsv)
using `compare_assignment.py` with seeds 124–131 and slacks 3–6. They
have zero objectives. They establish feasibility on a second family,
with no measured improvement or evidence of better bounds on general MILPs.

The [supportcase26 checker](../scripts/check_chain_schedule.py) still
gives 1745.1241823460325 in decimal arithmetic and 1745.124182346033
in binary64. The [MIPLIB instance page](https://miplib.zib.de/instance_details_supportcase26.html)
lists 1745.123813. The [v38 reference list](https://miplib.zib.de/download)
supplies status and objective. No matching primal witness was recovered
to reconcile the difference. Keep the rejected bound outside proof counts.

## Certificates and cones

[Short diagnostic replays](results/speed/hsd.tsv) gave each of the 19
previous HSD timeouts 3 s, with two workers. All timed out again. On the
13 unbounded models, seven reduced solves recovered a verified direction.
Six of those phase-I solves reported optimal but yielded no accepted
original-model witness. The seventh hit its anchor deadline. On the
remaining six models the reduced problem produced five numerical errors
and one optimal result. Pursue exact feasible point recovery on the first
six before spending more time refining their directions. A direction
alone cannot certify unboundedness. The six infeasible models yielded no
accepted Farkas proof. This trace cannot separate slow convergence from
rejected multipliers on those inputs.

[Generated LPs](results/speed/genlp.jsonl) used seed 48321, tier 1 of
`generated_lps.py`, including small mixed, chain and narrow variants.
With 1.5 s per case, auto passed 32/32 at 1e-4. HSD passed 28/32 at
1e-4 and 32/32 at 1e-8. Both 128 and 192 unit-pair models and their
scaled copies missed the loose external objective target despite small
internal residuals. Median times were 0.078, 2.22 and 2.57 ms respectively.
This shared host cannot settle isolated timing regressions. Keep HSD opt-in.

A fresh rational simplex audit verified all 50,000 exported points and
objectives at 1e-8 with zero unresolved cases. The historical handoff
described two remaining errors without providing their corpus or oracle.
Searching the tracked history back through `b8a9279` and the parent of
`6f5bb87` did not recover them. New seeds cannot resolve these reports.

```sh
mise exec -- cargo build --locked --release --example audit_simplex
mise exec -- python3 scripts/check_small_lp.py target/release/examples/audit_simplex --batch --point --start 2000000 --seeds 50000
```

[SOCP traces](results/speed/nql.tsv) use fresh automatic solves at each
deadline with original CBLIB checks at 1e-6. On `nql30`, at 0.5 s primal
error was 3.20e-5, dual error 2.50e-9 and gap 2.11e-6. At 1.5 s the gap
passed while primal error was still 1.56e-5. The 4 s trial passed after
3.125 s. On `nql60`, at 4 s primal error was 1.06e-5 and gap 1.29e-5
despite dual error 4.73e-10. The larger two models also timed out.
Prioritize primal feasibility on `nql30` and measure both feasibility
and gap on `nql60`. Keep the [assignment-specific checks](conic-assignments.md)
separate from these general cones.

## Control

The [host experiments](../embedded/README.md#host-trajectory-and-control-experiments)
include three independent tasks. These measurements give no MCU guarantees.

[Position-only MPC](results/speed/noise.tsv) paired both estimators with
the same random waypoints, 100 ms preview and uniform noise of ±1 or
±3 mm on each axis. Each gust row includes 16 noisy flights per estimator
of 2,400 frames each. Noise-free controls are also recorded. RMS is the
mean of per-flight Euclidean RMS tracking errors.

| Gust m/s² | RMS m, difference → fit | Fallback frames | Flights over speed limit | Worst per-flight p99 µs |
|---|---:|---:|---:|---:|
| 0 | 0.4521 → 0.4380 | 444 → 0 | 0 → 0 | 48 → 19 |
| 0.35 | 0.4522 → 0.4381 | 460 → 0 | 0 → 0 | 49 → 19 |
| 3 | 0.4825 → 0.4700 | 872 → 368 | 6 → 6 | 48 → 42 |

No noisy flight missed a 5 ms deadline. The longest measured frame was
67 µs. At 3 m/s² the peak speed excess worsened from 0.338 to 0.349 m/s.
The fit reduces noise sensitivity. A stronger gust model or more braking
reserve is needed before using it under those disturbances.

[Weight tuning](../examples/tune_tracking.rs) used training indices 0–15,
development 16–63 and held-out 64–95. The open-loop QP uses soft tracking
and a differentiable penalty on acceleration above 1.8 m/s² in the training
loss. The first run with the loss threshold at 2 m/s² violated the limit
on development data. The 1.8 threshold still left five violating steps.
Calibrating on the extreme amplitude and frequency together (index 98)
raised the weight. The final held-out set contained 640 steps.

| Acceleration weight | Held-out RMS m | Peak speed m/s | Peak acceleration m/s² | Violating steps, development / held-out |
|---|---:|---:|---:|---:|
| 1 | 0.30391 | 0.729 | 1.069 | 0 / 0 |
| 0.010416 | 0.01551 | 1.288 | 1.952 | 5 / 0 |
| 0.296029 | 0.16738 | 0.970 | 1.582 | 0 / 0 |

The [four-segment host route](results/speed/trajectory.jsonl) stayed
0.150 m outside the disk with peak speed 1.49999 m/s. The independent
segment check detects crossings between safe endpoints. It assumes
piecewise constant velocity, a fixed corridor and instantaneous turns.

## Cargo

[Build the optional speed profile](../CONTRIBUTING.md#build-for-the-local-cpu)
with whole-program LTO and one code generation unit. The CLI panel uses
`direct`, five rotating rounds and a 4 s limit. The `seconds` column is
solver time. Peak RSS from macOS `time -l` includes parsing. Several
models intentionally hit iteration or node caps. Compare medians only
when status, iteration count, objective and residuals agree. This
excludes `timtab1` because its pump depends on elapsed time.

Over the eight remaining workloads, [thin and fat LTO](results/speed/verified.tsv)
gave geometric mean speed ratios of 1.005× and 1.007× against release
at the starting revision. With native CPU instructions and fat LTO, the
[initial comparison](results/speed/native.tsv) was 1.000× and the
[final comparison](results/speed/latest.tsv) was 0.996×. The final
`fit2p` solve improved from 63.43 to 61.76 ms while `ship12l` went
from 21.46 to 22.23 ms. The speed profile also happened to produce
a smaller CLI (4,588,544 vs 6,318,464 bytes). No portable default change
is justified by these timings.

Repeat the [CLI panel](../scripts/compare_cpu_profiles.py) on macOS
after fetching the inputs and building the release and speed CLIs.

```sh
mise exec -- python3 scripts/compare_cpu_profiles.py final=target/release/jkopt native=target/speed/jkopt --rounds 5
```

## Hardware limits

The host exposed Metal. No NVIDIA device or CUDA toolchain, connected MCU
target or FPGA synthesis toolchain was available. The [hardware tasks](../PROBLEMS.md#hardware-dependent-work)
remain open. CUDA comparisons need matched precision and original-model
checks with transfers included. MCU measurements require board timers and
stack instrumentation. FPGA estimates require synthesis against a named
target and separate validation of the fixed-point outputs.
