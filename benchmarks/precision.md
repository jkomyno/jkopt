# PDHG precision and capped solves

[Device benchmarks](devices.md) · [LP solver](../src/pdlp/mod.rs) · [Permutation harness](harnesses/precision.rs)

When a time or iteration budget expires, single-precision PDHG returns the
checked point with the lowest maximum relative primal, dual and gap residual.
The comparison includes the starting point. The solver checks the original
model in double precision. A lower residual alone never promotes a limit
to `Optimal`. The counters include all work. A repeated solve resumes at
the last check so a short budget can move past a temporary increase.
Use `Solver::warm_start` to continue from the reported point explicitly.

On a single CUDA or wgpu adapter with native double precision, choose
`Precision::Mixed` to store the scaled constraint matrix and its transpose
in `f32`. The kernels widen before multiplying. The iterates, split-row
partial sums, quadratic term and reductions use `f64`. A device without
the required arithmetic returns `SettingsError::PrecisionUnsupported`.
A build without the requested backend returns `DeviceUnavailable`.

The [source hashes](results/precision/sources.sha256) identify the measured
implementation and harnesses. The host ran macOS 27.3 on an Apple M5 Pro.

## Accuracy

The [permutation records](results/precision/scores.tsv) cover Netlib
`afiro`, `sc50a`, `sc50b` and assignment size 64. I checked the input
hashes against [Netlib](netlib.tsv) and [assignment](assignment.tsv).
The protocol follows [Mukherjee's permutation study](https://optimization-online.org/wp-content/uploads/2026/12/Mukherjee_fp32_mixed_precision_PDHG.pdf)
with different models and jkopt's own stopping checks. Seeds 1 through 20
shuffle columns and shuffle rows within equalities and inequalities.
Each fresh solve uses `check_every = 64` after the shorter early checks.
The harness recomputes the residuals and assignment errors in
original units. A pass requires finite values, `Optimal`, the target
tolerance and the assignment checks wherever applicable.

Each recorded mode verified 80/80 cases at `1e-6` and 80/80 at `1e-8`.
The comparison revision `5df1b92` also passed all these cases in `f32`.
On the Apple M5 Pro, Metal ran only `f32`. Its worst passing residual at
`1e-8` was 6.71e-09. [Larger assignments](results/precision/larger.tsv)
at sizes 256 and 708 passed both tolerances in their original order with
a 16,384-step cap. Both native double-precision modes were unavailable.
The CPU comparison used one thread and a 300,000-step cap.
`reference` rounds the scaled matrix once to `f32`, widens it and uses
the CPU double-precision iteration. The `kernel-*` rows run the actual
CubeCL kernels on CubeCL's host runtime. Both that runtime and Metal had
an 8,192-step cap. The worst mixed host-kernel residual at `1e-8` was
6.71e-09. The host checks give no CUDA or Vulkan performance estimate.

### Drift at shorter limits

I instrumented the original solver to record the minimum finite
`kkt.worst()` at the loop's acceptance check. Its terminal values matched
the uninstrumented baseline. The [480 comparisons](results/precision/limits.tsv)
use the same 20 permutations at `1e-8` with CPU limits 16, 32, 64, 128 and
256 and a Metal limit of 128. All reports matched the recorded minima.
In 220 solves the last point was already as good as the best. The other
260 improved. All remained
`IterationLimit` with identical iteration and restart counts.

I also tried a [five-by-five assignment](results/precision/assignment-symmetric.mps)
with cost `(i + 1) / 10 + abs(i - j)` for zero-based worker and job indices.
All four CPU modes passed at `1e-6`. At `1e-8`, all had
[failures at 300,000 iterations](results/precision/stress.tsv).
The seven limited `f32` calls improved their reported residuals.
Their assignment checks still failed.

| CPU mode | Pass at 1e-6 | Median residual | Pass at 1e-8 | Median residual |
| --- | ---: | ---: | ---: | ---: |
| f32-old | 20/20 | 3.18e-07 | 13/20 | 3.62e-09 |
| f32 | 20/20 | 3.18e-07 | 13/20 | 3.62e-09 |
| f64 | 20/20 | 3.61e-07 | 15/20 | 3.43e-09 |
| reference | 20/20 | 3.52e-07 | 17/20 | 3.28e-09 |

## Metal throughput and memory

The [five paired trials](results/precision/metal.tsv) alternate the order of
`5df1b92` and the new solver. Each process warms up once per shape, then
solves the unpermuted input at `1e-8` with 16,384 steps available. Timings
include readbacks and termination checks, with device synchronization at
both ends. Setup and parsing are separate. All 60 reports verified.
The table gives medians with full ranges. Both versions use the same
iteration counts. These timings include the kernel changes and best-point
tracking together. Use the paired timing rows for comparisons. The accuracy
sweeps shared the host with other checks.

| Input | Steps | Previous ms | Current ms | Current steps/s | Sampled peak bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| afiro | 332 | 14.322 (11.976 to 18.487) | 13.768 (11.718 to 13.851) | 24114 | 26768 |
| sc50a | 2025 | 48.985 (48.085 to 49.420) | 49.892 (49.098 to 50.469) | 40588 | 28560 |
| sc50b | 972 | 25.116 (24.248 to 30.426) | 25.363 (25.156 to 25.754) | 38324 | 27520 |
| assignment-64 | 506 | 19.312 (18.953 to 44.755) | 18.871 (18.820 to 18.978) | 26814 | 288624 |
| assignment-256 | 2082 | 211.299 (210.533 to 213.806) | 205.276 (204.675 to 207.495) | 10142 | 4305216 |
| assignment-708 | 5659 | 1901.077 (1894.333 to 1905.935) | 1833.749 (1818.505 to 1837.020) | 3086 | 32494608 |

The [allocator trial](results/precision/allocator.tsv) samples CubeCL's
current stream after setup, at each batch callback and after the solve,
with a separate 512-step cap. Peak bytes count allocations in use and
include pre-existing buffers. The log also records idle and reserved bytes.
Samples can miss transient peaks inside a batch and exclude host memory.

## Host kernel throughput

A separate [host run](results/precision/host.tsv) exercises each mode
through CubeCL on the CPU. I warmed up once per method and input, reversed
the order between trials, and verified all 54 solves at `1e-8`. The table
gives median iterations per second with the full range over three trials.
Each solve starts cold. Setup includes constructing a CPU session before
substituting the test engine and is excluded here.

| Input | f64 | Mixed | f32 |
| --- | ---: | ---: | ---: |
| afiro | 7457 (1370 to 12974) | 15754 (9031 to 16837) | 10699 (8771 to 14967) |
| sc50a | 5703 (5219 to 5873) | 5140 (4999 to 5291) | 5802 (5118 to 5871) |
| sc50b | 6102 (5651 to 6204) | 6051 (5568 to 6108) | 6599 (6099 to 7567) |
| assignment-64 | 3782 (3554 to 4222) | 3805 (2929 to 4585) | 4284 (4174 to 4565) |
| assignment-256 | 1273 (1162 to 1382) | 1316 (952 to 1362) | 1139 (1115 to 1354) |
| assignment-708 | 451 (432 to 465) | 422 (415 to 453) | 452 (410 to 463) |

## Matrix products

The [product harness](harnesses/precision_spmv.rs) uploads each scaled
matrix and a deterministic input. It warms up each orientation and times
128 consecutive products between synchronizations. It checks every output
row against a compensated host product using the stored coefficients.
The [six rotating trials](results/precision/spmv.tsv) retain errors,
unsupported requests, value-buffer sizes and nanoseconds. Rates below are
median millions of nonzeros processed per second across both orientations.

| Input | Host kernel f64 | Host kernel mixed | Host kernel f32 | Metal f32 |
| --- | ---: | ---: | ---: | ---: |
| afiro | 1.0 | 1.4 | 1.1 | 7.3 |
| sc50a | 2.8 | 1.9 | 3.3 | 32.5 |
| sc50b | 1.7 | 1.4 | 1.3 | 29.8 |
| assignment-64 | 65.5 | 57.8 | 62.0 | 1075.4 |
| assignment-256 | 417.8 | 430.9 | 403.4 | 11970.6 |
| assignment-708 | 1601.2 | 1523.7 | 1491.8 | 23350.4 |

For assignment 708, the two coefficient buffers together occupy 16,040,448
bytes in double precision and 8,020,224 in mixed precision. Indices,
vectors, split-row storage and cache behavior also affect traffic.
The measured buffer sizes establish a storage reduction. Native mixed
device bandwidth and performance remain unmeasured.

## Reproduce

Run from the repository root using Rust 1.100.0 and the locked CubeCL
0.11.4. The first two commands prepare the six inputs. The last two
require `f32` support on wgpu.

```sh
mise exec -- uv run bench/solve.py fetch --suite netlib afiro sc50a sc50b
mise exec -- uv run bench/solve.py fetch --suite assignment assignment-64 assignment-256 assignment-708
JKOPT_PANEL_REQUIRE=true mise exec -- cargo test --release --locked -p jkopt --lib pdlp::precision::panel -- --exact --ignored --nocapture
JKOPT_PANEL_DEVICE=wgpu JKOPT_PANEL_MODES=f32 JKOPT_PANEL_LIMIT=8192 JKOPT_PANEL_REQUIRE=true mise exec -- cargo test --release --locked -p jkopt --features wgpu,hooks --lib pdlp::precision::panel -- --exact --ignored --nocapture
JKOPT_PANEL_DEVICE=wgpu mise exec -- cargo test --release --locked -p jkopt --features wgpu,hooks --lib pdlp::precision::memory -- --exact --ignored --nocapture
```

On an adapter with native double precision, use
`JKOPT_PANEL_MODES=f32,f64,mixed`. For CUDA change both `wgpu` settings
to `cuda`. For the host kernel run, use `--features wgpu,hooks,cubecl/cpu`,
`JKOPT_PANEL_DEVICE=cpu` and `JKOPT_PANEL_MODES=kernel-mixed,kernel-f32,kernel-f64`.
The host runtime may need the local zstd library on the linker search path.
For the six-model throughput run use
`JKOPT_PANEL_INPUTS=afiro,sc50a,sc50b,assignment-64,assignment-256,assignment-708`,
`JKOPT_PANEL_SEEDS=0 JKOPT_PANEL_TRIALS=3 JKOPT_PANEL_LIMIT=16384`,
`JKOPT_PANEL_TOLERANCES=1e-8` and
`JKOPT_PANEL_MODES=kernel-f64,kernel-f32,kernel-mixed`.
For products, use the test name `pdlp::gpu::precision_spmv::products` and
set `JKOPT_PANEL_TRIALS=6 JKOPT_PANEL_REPEATS=128`.

Set `JKOPT_PANEL_INPUTS` to comma-separated names and
`JKOPT_PANEL_TOLERANCES` to a comma-separated list. Use
`JKOPT_PANEL_SEEDS=0` for the original order. For deliberate cap tests,
leave `JKOPT_PANEL_REQUIRE` unset so the harness records failures.
To run the stress input, copy it into `.cache/benchmarks/assignment/`
and set `JKOPT_PANEL_INPUTS=assignment-symmetric`.
