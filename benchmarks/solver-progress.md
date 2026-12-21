# Pivot selection, LP proofs and conic convergence on Apple M5 Pro

Release builds used Rust 1.100 on macOS, one solver thread and f64.
The starting point was `a47a7c8`. Comparisons isolate changes within
each solver. The MILP CLI used `direct`. The `trace` and `cblib`
harnesses used default features. These development panels do not
establish a performance ranking against other solvers.
The relevant commits are `bf45fc1` for row order, `497b62b` for HSD,
`1cef0ab` for conic weights and `ab2b003` for fleet retries.

## Pivot selection

The first divergence on `cod105` is the leaving row at pivot one. All
three traces priced `x1` first. The Harris ratio test found 56 eligible
rows at step one with equal pivot magnitude. The first stored candidate
won. It was `c1` in the original order, `c56` in reverse and `c50` for
shuffle 81. The next entering variable changed from `x57` to `x2`.

Breaking only the ratio tie by column list still gave 11,435 iterations
in reverse and 13,917 on shuffle 81. Ordering the full rows by column
list before pricing also stabilizes later factorization and summation.
This applies only to original, indicator-free binary packing models
with identical rewarding costs, equal-width rows of unit coefficients
and upper bounds of one. Sorted rows skip the copy. The heuristic skips
matrices below 128 rows or above two million entries.

[Seven paired runs](results/solver-progress/packing.tsv) at two nodes
each used a gap target of 1e-6 and independent point checks at 1e-8.
Every incumbent was −12 with bound −18 and status `NodeLimit`.
The four additional shuffles were held out of the ordering experiment.
Each timing is a single sample with the old build first.

| Row order | Iterations before | After | Seconds before | After |
| --- | ---: | ---: | ---: | ---: |
| Original | 11,033 | 11,033 | 3.489 | 3.498 |
| Reverse | 15,684 | 11,033 | 5.221 | 3.504 |
| 81 | 13,764 | 11,033 | 3.707 | 3.489 |
| 12 | 11,223 | 11,033 | 3.700 | 3.514 |
| 54 | 11,931 | 11,033 | 3.768 | 3.513 |
| 170 | 11,876 | 11,033 | 3.683 | 3.536 |
| 455 | 11,794 | 11,033 | 3.807 | 3.513 |

[Heap traces](results/solver-progress/heap.tsv) use the
[earlier allocation scope](pivots.md#memory). Original order stayed at
171,413 allocations and 37.69 MB peak. In reverse, allocations fell from
220,026 to 171,423, cumulative bytes from 202.13 to 187.13 MB and peak
from 38.51 to 38.43 MB. The ordered copy costs about 0.73 MB of live
storage relative to sorted input.

[Separate diagnostic timers](results/solver-progress/factor.tsv) split
each forward and transpose call at the boundary between the triangular
factors and the update chain. They exclude rebuilds. Instrumentation
overhead makes these unsuitable for end-to-end comparisons.

| Original input | Nodes | Triangular ms | Update ms |
| --- | ---: | ---: | ---: |
| assign1-5-8 | 2,500 | 119.68 | 103.31 |
| cod105 | 2 | 988.93 | 249.86 |

The forward solve alone spent 698.49 ms on triangular factors in
`cod105`. On `assign1-5-8`, updates took 56.01 ms in forward solves and
43.02 ms in unit transpose solves. Those two inputs favor different
optimization targets.

## LP certificates

[Replay on 60 relaxations](results/solver-progress/hsd.tsv) retained
all 43 [previous proofs](solver-replay.md#unbounded-lps) and recovered
seven more. The 38 infeasibility and 12 unboundedness certificates
passed the Rust verifier on the original LP and matched the dataset
labels. Ten timed out. The same 41 cases had 30 seconds and the other
19 had three seconds. Two workers ran with tolerance 1e-4. The Lean
suite checks separate examples.

* A disjoint cover of unit equalities gave an exact feasible starting
  point on `t1722_ub` in a 6 ms solve.
* On `neos-662469_ub` and `neos-5266653-tugela_ub`, rounding after
  tightening left 75 and 35 equality misses. A joint correction uses
  grid spacing 2⁻³² and solves for moves of at most one grid unit per
  variable. For each original row side b the new side is 2³²(b − Ap)
  at the rounded point p. A move cannot exceed the sum of absolute
  row coefficients in grid units. The correction gets at most 8,192
  extra iterations inside the existing recovery budget. Both solves
  finished in about 0.32 s. The original feasible point and improving
  ray must both pass replay.
* [Six infeasible timeouts](results/solver-progress/margins.tsv) had
  zero positive support margins in 650 calls to the Farkas screen.
  For finite boxes with persistent primal violations and small
  κ/(τ + κ), the solver tries a zero-cost simplex solve after 400
  embedding iterations. Only an original-model separating multiplier
  counts. It recovered `atlanta-ip_if`, `piperout-d20_if`,
  `ns1456591_if` and `neos-662469_if`. The attempt is capped at half
  the remaining iterations or 32,768, whichever is smaller. With a
  deadline it takes at most two thirds of the time left or two seconds.

The [feasible Netlib panel](results/solver-progress/netlib.tsv) passed
all 154 independent KKT and reference objective checks with a 30 s
limit. Relative to the [archived runs](results/hsd-progress.tsv),
152 iteration counts matched. `sierra` needed 430 additional iterations
at both tolerances. An earlier prototype tried the extra simplex solve
on unboxed LPs too, changing 105 iteration counts. This check ran
alongside other jobs and is unsuitable for a timing comparison.

## Conic convergence

In a diagnostic `nql30` trace the primal weight fell from 0.479 at
iteration 2,771 to 0.0000293 at 13,801. The primal residual was still
2.88e-5 while the dual residual was 1.37e-9. A smaller weight shrinks
the dual step. For linear objectives with cones, after seeing residuals
within a factor of two, the restart now keeps at least a quarter of
the best-balanced weight when primal error dominates. On `nql30` the
iteration count fell from 76,671 to 9,534.

[All 41 CBLIB models](results/solver-progress/cones.tsv) at 0.5 s
retained 18 passes and added `nql30`. The shifted geometric mean with
a ten-second shift and misses charged at the limit went from 0.2812
to 0.2778 s in one round. The gain is concentrated in one family.

[Two alternating rounds](results/solver-progress/nql.tsv) at four
seconds gave the following results. The audit requires primal, cone,
dual and gap errors at most 1e-6. Reference error is reported separately.

| Model | Before | After | Reference error after |
| --- | ---: | ---: | ---: |
| nql30 | 2.761, 2.765 s | 0.348, 0.351 s | 8.61e-7 |
| nql60 | Two timeouts | 2.708, 2.728 s | 8.07e-6 |

A [scaling check](results/solver-progress/scaled.tsv) used six models
and four transformations with a one-second limit. Scale either (A, b)
or the cost by 0.01 or 100. Map row multipliers back by multiplying by
row scale divided by cost scale, then call the original CBF checker.
All 15 previous passes remained and one more passed. Two scaled
`nql30` claims still missed original-unit tolerances, as did one
`sambal` claim on both builds. Those misses count as failures.

At [12 seconds](results/solver-progress/wide.tsv) the new build also
passed `nql90` in 9.21 s and `qssp30` in 11.19 s. Both previously timed
out. Both builds still missed `qssp60`, with a gap around 0.00285.
At [1e-7](results/solver-progress/tight.tsv) and
[1e-8](results/solver-progress/peers.tsv), `nql30` and `nql60` passed
again but diverged further from the archived objectives.

At 1e-8 the two jkopt objectives differed from the archived values
by 4.46e-6 and 1.10e-5, yet differed from the
[tightest Clarabel runs](results/solver-progress/strict.tsv) by only
5.14e-9 and 1.81e-8. Clarabel 0.11.1 reported `AlmostSolved` at 1e-11
on both. Its dual residuals missed that target, as they did in the
[1e-9 check](results/solver-progress/oracle.tsv). This agreement is
reason to investigate reference quality. It does not certify the
objectives. Retain the original references and failed audits.

## Changing assignment batches

[64 paired trials](results/solver-progress/devices.tsv) compared
fresh CPU matching with the [standalone Metal auction](speed.md#gpu-assignment)
on the same dense costs. CPU won each first solve. The first cumulative
Metal win includes device acquisition, setup and all solves so far. The
warm columns compare the other seven solves in each order. Times in ms.

| Size | CPU median | Metal median and range | Warm Metal wins | First cumulative win, forward / reverse |
| --- | ---: | ---: | ---: | ---: |
| 256 | 2.62 | 3.60 (1.44–10.04) | 5/14 | Neither by eight |
| 512 | 11.95 | 7.13 (6.12–8.91) | 14/14 | 8 / 7 |
| 708 | 19.23 | 13.38 (8.89–18.28) | 13/14 | 7 / 6 |
| 768 | 27.16 | 13.67 (10.02–17.32) | 14/14 | 3 / 2 |

CPU time includes solver construction from parsed MPS, excluding export.
Metal uses one pipeline and buffer set per batch, converts each f64 input,
starts prices at zero, waits for completion once and audits the permutation
and dual gap on the host. Timings exclude model generation and SciPy.
Driver caches can persist between processes. The first 256 setup alone
took 77.9 ms. All CPU points passed the 1e-4 independent checks. The
largest Metal absolute objective error against SciPy was 3.56e-15 after
rounding up and the largest floating-point gap was 1.33e-6.

At 708, the [earlier estimate](speed.md#gpu-assignment) of three solves
used repeats of one input. These changing costs needed six or seven.
This is one M5 Pro, two orders and a standalone implementation. Keep
CPU selection and explicit device requests unchanged.

For reproduction use Apple Swift 6.4.4 with `swiftc -O` and the
`metal_auction.swift` source from `a47a7c8`. Replace only the label array
just before `.enumerated()` with `CommandLine.arguments.dropFirst(2)`.
The resulting source SHA-256 was
`b7fe8d7c2dab65c026871c783cd79506d1d5727f5099817f0b98c43c297385f2`.
Pass size followed by seeds 9401 through 9408 in one process. Use
[check_metal_auction.py](../scripts/check_metal_auction.py) with the
same sizes and seeds, CPU only, `trace` in automatic mode, one fresh
process per matrix, 12 s limit. Check auction costs against its
`optimum` function. Run CPU first in ascending size and seed order,
then Metal first with both orders reversed.

## Fleet scheduling

Regular placement rotations always started at the same column when
the option count divided the remaining depth. After all regular probes
and the 16,384-visit search hit their limits, the solver now mixes the
depth and retry number to pick starting columns. Up to 128 extra probes
each have 64 visits, enough for a path through 64 jobs. They consume the
same global work and time allowances. Exhausting them leaves the current
price band open. Only an exhaustive rejection can eliminate a profile.

The [replay](../scripts/replay_fleet.py) scheduled five jobs per vehicle
over 12 slots. The first two vehicles have distinct batteries and share
a single slot resource. Each seed has two orders, so a pair of rows
represents one scheduling problem. The limit was 250 ms, the gap target
1e-6 and the binary check 1e-8. Each returned point passed physical
checks and cost recomputation. Bounds and optimal values were compared
with HiGHS. These are reference comparisons without independent replay
of a MILP optimality proof. HiGHS needed a longer reference attempt on
9069. The solver limits stayed fixed.

| Vehicles | Development seeds | On-time optima / 400 | Fresh seeds | On-time optima / 100 |
| --- | --- | ---: | --- | ---: |
| 7 | 8501–8600, 8801–8900 | [350 → 370](results/solver-progress/fleet7.tsv) | 9101–9150 | [86 → 90](results/solver-progress/hold7.tsv) |
| 8 | 8601–8700, 8901–9000 | [330 → 353](results/solver-progress/fleet8.tsv) | 9201–9250 | [83 → 89](results/solver-progress/hold8.tsv) |
| 9 | 8701–8800, 9001–9100 | [332 → 358](results/solver-progress/fleet9.tsv) | 9301–9350 | [90 → 94](results/solver-progress/hold9.tsv) |

The final 300 runs alternated builds on each input. On-time optima rose
from 259 to 273 while total solver time fell from 12.85 s to 9.12 s. The sum
of incumbent minus bound fell from 739 to 475 cost units. On the 26
common misses it fell from 472 to 456. Six incumbents improved, five
worsened and the bounds tied. Reversed 9243 regressed in all three
[retests](results/solver-progress/retest.tsv) with the same bound of
571 and a returned cost of 590. On development seed 8562 the old pass
failed to repeat in three attempts. Time-sensitive runs can change
search paths even with deterministic probe order.

A [longer trial on seven](results/solver-progress/long7.tsv),
[eight](results/solver-progress/long8.tsv) and
[nine vehicles](results/solver-progress/long9.tsv) allowed 512 retries.
It reached 1,106/1,200 but repeated losses on 8740 and 8990. With
128 retries both orders passed all three repeats on those seeds.
The shorter run reused the longer trial's baseline and HiGHS results.
Its 1,081/1,200 included one loss from the baseline's 1,012. On common
misses the sum of absolute gaps rose by 22 compared with 232 in the
longer trial. The [four](results/solver-progress/fleet4.tsv),
[five](results/solver-progress/fleet5.tsv) and
[six-vehicle](results/solver-progress/fleet6.tsv) regression panels
retained all 2,636 passes without shared slots.

In [13 diagnostic pairs](results/solver-progress/capshort.tsv) the
subset enumeration ran out of visits in both machine orders. Median
time to leave structured search rose from 28.64 to 35.83 ms. Median
time spent in general search when invoked fell from 221.40 to
212.57 ms. With [512 retries](results/solver-progress/captimes.tsv)
only 187.97 ms remained at the median. These separate runs recorded
elapsed time on return from the load solver and the subset count at
each cutoff. They were selected for hitting a cap and do not estimate
its frequency.

[Halving the deep search](results/solver-progress/split.tsv) to pay
for the extra visits lost 8236 in the old panel and five baseline
passes in the development panel. It also missed reversed 9243 in
[all three repeats](results/solver-progress/split-retest.tsv).
The table includes all shared-slot development rows and the earlier
panel's one failure. Retain the full deep search.

## Reproduction

Use the repository's cached inputs and save each release executable
before building the next revision. The two CLI paths below refer to
the initial and final builds. The conic paths refer to the `cblib`
harness before and after the weight change.

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
mise exec -- cargo build --locked --release --bench trace --bench cblib
compare_packing() {
  mise exec -- uv run scripts/compare_miplib_root.py "$old_cli" "$cli" \
    --gap 1e-6 --iterations 10000000 --names cod105 --nodes 2 --seconds 60 "$@"
}
compare_packing
for order in reverse 81 12 54 170 455
do
  compare_packing --row-order "$order"
done
mise exec -- python3 scripts/netlib_heap.py "$old_cli" "$cli" --milp-nodes 2 --only orig.mps reverse.mps

compare_cones() {
  mise exec -- uv run scripts/compare_cblib.py --method auto \
    --jkopt-pair "$old_cblib" "$cblib" "$@"
}
compare_cones --tolerance 1e-6 --time-limit .5
compare_cones --tolerance 1e-6 --time-limit 4 --rounds 2 --only nql30 nql60
compare_cones --tolerance 1e-6 --time-limit 12 --only nql90 qssp30 qssp60
compare_cones --tolerance 1e-7 --time-limit 12 --only nql30 nql60
mise exec -- uv run scripts/compare_cblib.py --method auto --tolerance 1e-8 \
  --solvers jkopt clarabel --time-limit 20 --only nql30 nql60
for tol in 1e-9 1e-11
do
  mise exec -- uv run scripts/compare_cblib.py --solvers clarabel \
    --time-limit 15 --tolerance "$tol" --only nql30 nql60 nql90 qssp30
done

for v in 7 8 9
do
  replay_pair() {
    mise exec -- uv run scripts/replay_fleet.py "$old_cli" "$cli" \
      --fresh-only --shape "$v" "$((5*v))" 12 --share-first-pair "$@"
  }
  replay_pair --fresh "$((7801+100*v))" "$((8101+100*v))"
  replay_pair --fresh "$((8401+100*v))" --count 50
done
```

For each HSD row use `JKOPT_METHOD=hsd` with the `trace` executable
and arguments `relaxation input.mps limit_s 1e-4 0 proof_path`. Use a
fresh output path. For each Netlib row use `lp input.mps 30 tolerance
0 point_path` and the same environment. Load the original MPS and
check the exported point with `read_point` and `score` from
[compare_netlib.py](../scripts/compare_netlib.py). The archived
[timing study](solver-replay.md#reproduction) gives the smaller fleet
commands. The diagnostic counters were temporary instrumentation.
