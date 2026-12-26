# Assignments with changing costs

These experiments use square assignments on one Apple M5 Pro.
They separate three implementations. The Rust library can use a
specialized CPU matching algorithm or PDHG on Metal. A separate
Swift benchmark runs a parallel auction on Metal. An explicit device
request stays on that device.

Each batch contains 16 objectives. The first call creates the solver.
Subsequent calls in a session replace the objective, keeping the
constraints. The cold control constructs a new solver for each
objective. For random costs, each integer in the matrix is drawn
uniformly from 1 through 32 or 65,536, then divided by the same upper
limit. These dyadic costs are exact in both binary32 and binary64.
SciPy computes a reference assignment on the integers. The harness
checks nonnegativity, all row and column sums and the cost against
that independent reference.

## CPU matching

The bipartite graph depends on the constraints and bounds. Cache
it after matching is recognized. Updating the costs can then skip
the graph construction and coloring. Changing either kind of bound
invalidates the cache. Storing checked 32-bit row indices halves the
edge storage on this machine.

[Five alternating pairs per change](results/climb/assignment-matching.tsv)
covered 128, 256, 512 and 708 workers, with planted prices and both
random distributions at each size. Each build passed all 960
cold and 960 session checks per comparison. Each round took
153,984 matching steps across both modes on each build.

| Change | Median session time, seconds | Median paired change | Process instructions, billions | Peak RSS, MB |
| --- | ---: | ---: | ---: | ---: |
| Cache the graph | 1.957 → 1.622 | −16.8% | 72.112 → 67.590 | 107.4 → 115.8 |
| Use 32-bit endpoints | 1.810 → 1.801 | −0.1% | 67.657 → 67.487 | 117.3 → 108.3 |
| Both changes in the integrated solver | 2.063 → 1.665 | −16.6% | 72.183 → 67.474 | 107.1 → 109.5 |

Session times include construction, objective updates and solves.
They exclude generating inputs, reading files and the independent
audit. Each round sums the 12 session times. Process counters cover
both modes in the same process, repeated on the two rows of the file.
Sum instructions once per process and take the maximum resident size
over the 12 processes. The table gives medians over rounds.

All 60 integrated session comparisons were faster. The round totals
ranged from 1.900 to 2.169 s before and 1.604 to 1.766 s after. Cold
times overlapped at 1.942–2.217 s and 1.862–2.049 s. The smaller
endpoints alone reduced peak RSS by 7.6% with overlapping times.
Peak RSS for the combined change was slightly higher than the original.

### Repeating the matching tests

Save the `assignment` executable from the Cargo build events. For the
integrated pair use `e37dcb6` and `b706446`. To isolate the graph and
endpoint changes, apply `c3e57b8` and `7ad1ad9` to the assignment
implementation in order. The development builds preceded the final
budget check. Build with the same features on both sides.

```sh
mise exec -- cargo build --locked --release --features wgpu,threads \
  --bench assignment --message-format=json
mise exec -- uv run --no-project scripts/assignment_updates.py \
  --size 708 --pairs 16 --seed 765417 --levels 65536 > "$costs"
/usr/bin/time -l "$binary" --size 708 --pairs 16 --updates \
  --devices cpu --tolerance 1e-4 --cost-file "$costs"
```

Omit `--cost-file` for planted objectives. The file records the integer
scale, reference sum and row-major matrix, one record per objective.
The three-second limit applies per call. Swap build order on each
round, size and cost distribution.

## GPU buffer and pipeline reuse

[Instrumented WGPU runs](results/climb/assignment-buffers.tsv)
tracked host requests on changing costs without cone constraints.
On both 64 and 128 workers, 16 cold calls created 16 engines and
uploaded the sparse matrix buffers 96 times in total. A 16-call
session created one engine and uploaded six buffers. Every process
recorded the expected 17 engine drops. At 128 workers the session
requested 590,856 bytes of matrix data and 467,016 bytes of working
buffers. The corresponding cold totals were 9,453,696 and 7,472,256.
The counts measure buffer requests. The driver can reuse allocations.

The first primal step starts with zero corrections. A dedicated
kernel can initialize them without sending two extra zero arrays
from the host. The 128-worker session recentered 230 times. That
took 920 writes and 61,235,200 bytes before the change, then 460
writes and 45,926,400 bytes. The two builds agreed on status,
iterations, violation and objective error on all 64 pairs. All 128
calls passed. CUDA grid exchanges still initialize both vectors
explicitly because they enter the primal step separately.

A [separate compilation trace](results/climb/assignment-pipelines.tsv)
on 64 workers recorded the same eight kernels with one and four
pairs in a process. Adding `StartEpoch` made that nine in both runs.
CubeCL WGPU 0.11.4 looks up the kernel identifier in its server's
pipeline cache on launch. Cold solver instances shared this cache
within a process. The count cannot measure driver compilation time
or prove reuse across processes. None of the instrumented times enter
the device comparison.

### Repeating the buffer trace

In a separate checkout apply the [instrumentation](results/climb/trace-assignment.patch)
at `fb66829` and with the initial-step change from `3ba500b`.
Rebuild the assignment harness with the matching test flags above
and generate the 65,536-level costs at the chosen size. Collect
the two streams separately. Use the same binary for every call
in a process.

```sh
git apply "$instrumentation"
"$binary" --size 64 --pairs 16 --updates --devices wgpu \
  --tolerance 1e-4 --cost-file "$costs" > "$answers" 2> "$events"
mise exec -- python3 scripts/trace_assignment.py "$events" "$answers"
mise exec -- python3 scripts/test_trace_assignment.py
```

With a fresh log path for each process, set `CUBECL_DEBUG_LOG`
to its absolute path and repeat with one and four pairs, counting
`START_KERNEL_COMPILATION` records and kernel names.

### Reusing a PDHG session when costs change

A point that worked for one cost vector can be useful on the next
solve. Its final ratio of primal to dual step sizes can be a poor
fit. For GPU linear programs whose nonnegative variables sum to
one in each row, `Solver::set_objective` keeps the point. After a
restart, it resets the step ratio when the objective changes and
the cosine between the costs is at most 0.8 or undefined. The
setting has no effect on a fresh session. Explicit device choices
still select the requested device.

The [cost replay](results/climb/assignment-reuse.tsv) includes
planted permutations and independent 32-level and 65,536-level
random costs. The independent assignment optimum comes from
SciPy for the random matrices. A pass requires an optimal status
within three seconds including setup or replacement, and an
independent check of nonnegativity, row sums, column sums and
relative objective error at 1e-4. The check runs after the timer.
Use the separate [device study](#fresh-device-test) for comparisons
including the audit and process startup.

In the first sweep of 16 solves per size and distribution, the
prototype raised persistent Metal coverage from 261/288 to 288/288.
Cold coverage moved from 288/288 to 287/288. One 708-worker cold
call timed out. A full rerun of the integrated build during heavy
system load passed 269/288 cold and 271/288 persistent calls. All
misses in these sweeps were on the two largest sizes at 65,536
levels. The CPU matching controls passed all 576 calls in each
sweep. The GPU timings below use separate paired replays.

I repeated the most difficult streams after pausing other builds
and benchmarks. The second seed had already been used to check
the prototype. The order of the two executables alternated. Each
line is one batch per build, so the table reports coverage only.

| Workers | Seed | Old cold | New cold | Old session | New session |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 708 | 765417 | 15/16 | 16/16 | 1/16 | 16/16 |
| 708 | 765493 | 16/16 | 16/16 | 2/16 | 16/16 |
| 512 | 765417 | 16/16 | 16/16 | 7/16 | 16/16 |
| 512 | 765493 | 16/16 | 16/16 | 15/16 | 16/16 |
| Total | | 63/64 | 64/64 | 25/64 | 64/64 |

At 256 workers, five alternating pairs used the first eight
objectives of seed 765417. All 160 calls passed. Per session,
iterations fell from 53,895 to 18,538 in every pair. Median
time for the eight calls fell from 3.880 s (3.826–3.946) to
1.636 s (1.622–1.666). Median paired time fell 57.8%.
Maximum violation rose from 9.40e-5 to 9.76e-5 and maximum
relative objective error rose from 8.66e-6 to 8.79e-6. Cold
iterations held at 21,088 and the time ranges overlapped.

The full log retains 1,984 CPU passes and 2,600 Metal calls
including the short batches and single-objective retries. Of
those Metal calls, 2,348 passed, 246 timed out and six reported
optimal after the deadline. The runs have different loads, cost
distributions and sample counts. The totals describe the log.
Use the paired batches for comparisons. Neither the CPU nor the
device selection rule uses this GPU weight change.

Use the [matching build and input commands](#repeating-the-matching-tests)
with `--devices wgpu`. Build the old assignment harness at
`fb66829` and the integrated harness at `b706446`. The prototype
(`opt3`) tested the weight change in `366f309` before its final
input-length guard. The `matrix` rows used `--devices cpu,wgpu` at
32, 64, 128, 256, 512 and 708 workers. For `repeat-hard` and
`recheck-hard` use line 13 of the original 708-worker random input
with `--pairs 1`. For `repeat-mid` and `quiet-mid` use `--pairs 8`.
The other `quiet` runs used 16 calls per mode and seed.

## Exact prices in the Metal auction

The [standalone auction](metal_auction.swift) uses an integer scale
of 2²⁸. With input levels 32 or 65,536, every scaled cost is a multiple
of the spacing `U = 2²⁸ / levels`. A full assignment after an auction
pass with bid increment ε has row regrets at most ε. Stop at the
largest scheduled increment with `n ε < U`. A cheaper assignment would
have to save at least U. The following construction gives a separate
dual check at the original costs.

For a row, let A be its chosen cost plus its column price. Let B be
the smallest cost plus price in the row. Rounding prices down to
multiples of U after adding one common integer shift preserves
optimality in the row if `floor((A + shift)/U) = floor((B + shift)/U)`.
The forbidden shifts start at `−A mod U` and occupy A − B consecutive
integers modulo U. Their total length over all rows is below U.
A sweep finds an uncovered shift. After rounding, the host rechecks
a bijection and recomputes both objective sums. It requires zero
duality gap and exact agreement with the independent assignment cost.
The arbitrary-cost benchmark retains its original fine passes and
error check.

The first changing-cost run hit the 8,192-round cap 10 times in 1,920
calls. All failures were on 32-level costs. Across the nine affected
batches, the earlier code completed 134/144 calls. The new auction
completed 144/144 with zero gap, retaining the cap. The 65 original
outputs still matched in assignment cost, dual gap and rounds.
Tests include exhaustive 2×2 cost combinations, independent permutation
optima up to size seven, repeated changes of scale, sizes on both sides
of 512, a wrong reference and malformed inputs.

### Time outside the GPU solver

The first fresh comparison favored Metal for long sessions when
counting solver initialization, all solves and host audits. Across
60 test batches, that choice took 6.879 s against 9.652 s for CPU.
Measuring the entire process reversed the result at 12.715 s against
12.013 s, including input parsing. These are historical measurements
from panel 3 below.

[Five alternating parser trials](results/climb/assignment-parser.tsv)
used eight 16-call batches per round with the same integer files as
the CPU matching test. Each call retained its status, objective,
duality gap and number of bids. Both trials include peak process
RSS and macOS instructions retired.

| Parser experiment | Median process sum, seconds | Median paired change | Peak RSS, MB |
| --- | ---: | ---: | ---: |
| Copy into a byte array | 2.082 → 1.589 | −23.7% | 64.6 → 111.2 |
| Borrow the mapped bytes | 1.952 → 1.449 | −27.5% | 64.5 → 64.4 |

Keep the borrowed input. It reduced process instructions from 18.89
to 6.64 billion and won 37/40 paired process times. Total audited
solve times overlapped. Each version passed all 640 calls in each
comparison.

## Choosing a device before seeing the costs

The [calibration runner](../scripts/compare_assignment_sessions.py)
compares the Rust CPU matcher with the standalone Metal auction.
Each trial starts a fresh process for each device, alternating order
by trial. For each size and price distribution, train on five batches
at sizes 64, 128, 256, 512, 708 and 768. Choose a device for each
unseen size before generating its costs or checking any of its
answers. Both devices still solve every batch for comparison.

* `choice` counts first use, updates, solves and independent host audits
  on the first 1, 4 or 16 calls. Data generation, file I/O, preparation
  of the original LP and process startup are outside that timer.
* `process_choice` uses whole-process time for a complete batch. It
  includes file reads and parsing. A shorter prefix shares the same
  process and has no separate process measurement.
* For a given number of calls and price levels, require five or more
  paired timings at both sizes bracketing the new size. Metal must
  pass every check at both sizes. Where CPU passes all trials,
  require Metal to win a majority of pairs with a median more than
  10% below the CPU median. Use CPU outside the calibrated range.
  Explicit device requests skip calibration.

[Seven panels](results/climb/assignment-calibration.tsv) retain all
measured results, including the 11 failed calls. Each row for a shorter
prefix repeats the full process time. Count the longest prefix once.
The test sizes for panels 1–4 were 96, 192, 320, 480, 640 and 736.
Panels 5–6 used 80, 160, 368, 448, 560, 680 and 744. The last panel
used ten new sizes and fresh costs.

| Panel | Seed | Version | Metal checks, train | Metal checks, test |
| --- | ---: | --- | ---: | ---: |
| 1 | 540124 | Full bid schedule | 957/960 | 953/960 |
| 2 | 540124 | Exact dual prices | 960/960 | 960/960 |
| 3 | 645921 | Fresh costs | 960/960 | 960/960 |
| 4 | 645921 | Mapped input | 960/960 | 960/960 |
| 5 | 732687 | New sizes | 960/960 | 1,119/1,120 |
| 6 | 732687 | Final increment and two neighbors | 960/960 | 1,120/1,120 |
| 7 | 807871 | Fresh sizes and costs | 960/960 | 1,600/1,600 |

CPU passed every call. Earlier panels chose the nearest measured
size on a logarithmic scale. Panel 4 improved whole-process time
from 11.948 to 9.101 s on the same inputs as panel 3. Panel 5
selected Metal too early on some sizes. One selected 448-worker
call with 32 price levels hit the cap on three further replays
(seed 741664, zero-based index 3). The final bid schedule permits
any power of two satisfying the exact regret condition on its last
pass. Previously its exponent had to be divisible by three.
This solved that case in 6,347 rounds. Requiring both neighboring
calibrations to agree also kept CPU on that size. The failed
batch has no valid total time.

### Fresh device test

Panel 7 chose CPU for all one- and four-call prefixes. For 16
calls it chose CPU at 112, 208, 304, 400 and 472 workers and
Metal at 520, 608, 664, 728 and 752. Across five rounds each of
the 20 combinations of size and distribution contributed one
batch per round. Each process paid for initialization.

| Time per round | CPU median, seconds (range) | Selected median, seconds (range) | Median paired change | Metal wins among selections |
| --- | ---: | ---: | ---: | ---: |
| Setup through audit | 3.453 (3.399–3.467) | 2.696 (2.642–2.729) | −21.3% | 47/50 |
| Entire process | 4.343 (4.296–4.383) | 3.550 (3.505–3.613) | −18.0% | 49/50 |

These figures exclude calibration time. They apply to one shared
machine and the stated input distribution. The benchmark leaves the
library device policy unchanged. Another GPU still needs a matched
comparison.

Build the Rust assignment harness with default features and save
the executable as `$cpu`. Use the optimized Swift binary for `$metal`.
The original auction is at `6228c91`, the exact price audit at
`cb03644`, mapped input at `daf7c68` and the final pass at `06b93bf`.
Panels 1–3 used the runner from `b1c0323`, panels 4–5 from `ca9f580`
and panels 6–7 from `66dcbbc`.

```sh
mise exec -- cargo build --locked --release --bench assignment --message-format=json
xcrun swiftc -O benchmarks/metal_auction.swift -o "$metal"
mise exec -- python3 scripts/test_metal_auction.py "$metal"
mise exec -- uv run --no-project scripts/test_assignment_sessions.py
mise exec -- uv run --no-project scripts/compare_assignment_sessions.py \
  --cpu "$cpu" --metal "$metal" --seed 807871 \
  --test 112 208 304 400 472 520 608 664 728 752
```
