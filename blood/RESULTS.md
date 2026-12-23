# jkopt 0.1.3 and the Blood port

**Use the [matched CPU study](reference/README.md) to evaluate Blood.**
The figures below compare two implementations with different algorithms
and feature coverage. They cannot establish a language speedup or a binary
size advantage at parity.

On an Apple M5 Pro running macOS 27.3 arm64, the median paired CPU speedup
was **1.06×** across 200 problems. Blood reached 2× on 33 problems. Median
paired peak RSS fell **9.5%**. The build remains experimental. Full feature
parity and an equal-feature binary size ratio have not been established.

## Correctness and coverage

- All 200 generated problems passed independent checks in all five pairs of
  trials, for 2,000 successful CPU processes. The [generator](cases.py)
  constructs 80 LPs with complementary prices, 48 MILPs with optima from
  enumeration or dynamic programming, and 72 convex QPs with planted optima.
  The inputs reach 2,304 columns. The runner rejects duplicate problem bodies.
- [Python and Wasm](check_clients.py) each solved the same 200 problems.
  The replay checked the input hashes against the measured CLI suite and
  validated the full named point and cost through each public client.
- The [29 CLI checks](parity.py) passed for both builds. They include all
  six method names, validation errors, certificates, stopping limits, CPU
  grids, threads, f32, search statistics and initial-point diagnostics.
- The Blood build passed 122 guarded tests. The release C and C++ smoke
  programs and a client of the compiler-generated header passed. The Python
  suite found all 28 release C symbols. It ran 83 tests including adapter
  regressions, with 75 passing and eight CUDA skips. Node tested the Wasm
  interface. Chrome 159 ran WebGPU on Apple hardware and tested CPU workers.
  Lean replayed four Blood answers for an LP, two QPs and a MILP.
- The macOS leaks tool reported zero leaked bytes over 200 repetitions of
  the C scenarios with explicit thread cleanup. Peak physical footprint was
  3,328 KiB in this test. Repeated-session tests check reuse of direct and
  simplex factors. Other patterns of use may have different memory costs.
- The CUDA sources passed offline Clang host and device checks, including
  the optional NCCL branch. LLVM emitted five sm_80 PTX kernels. Clang
  warned that the CUDA 12.9 headers exceed its fully supported version.
  No NVIDIA runtime, multi-GPU or microcontroller result is available.
- Blood linked the native arm64 macOS CLI and [cross-builds](bindings/cross.py)
  for Intel macOS, arm64 and x86-64 Linux and arm64 and x86-64 Windows.
  Both [Linux CLIs](check_linux.py) passed the same 29 CLI checks and
  all 200 generated problems in local Debian Bookworm containers. OrbStack
  ran arm64 in a VM and translated x86-64 with Rosetta. These runs check
  correctness only. The Linux bindings and GPU drivers were not tested.
  Windows was link-tested only. The host rejected the Intel Mac binary
  with `bad CPU type in executable`. Blood 0.0.19 could not resolve native
  inputs for `thumbv7em-none-eabihf`, including for a minimal program.
  The allocation-free embedded solver tests ran on the host.

## Certificate and regression checks

The [wide-integer test](hsd_tests.blood) reconstructs an exact LP witness
with denominator 10000004400000259. Its least significant bit is lost in
a binary64 conversion. The [Python](bindings/test_python.py) and
[Wasm](bindings/test.mjs) tests read the full integer through the array ABI.
The Python test also corrupts a numerator and checks that verification fails.

The [independent ray check](check_rays.py) reads all 29 infeasible Netlib
LPs through HiGHS and uses the repository's [rational checker](../scripts/verify_rays.py).
All 58 certificates gave strictly positive separation margins. The
[results](../benchmarks/results/blood-rays-0.1.3-m5-pro.jsonl) record the
number of bound propagation passes needed for each proof.

The [curve check](check_curves.py) runs the Python binding on all 12
LISWET problems. It forms an exact lower convex envelope of each returned
curve and checks it against the returned dual prices using the repository's
[objective bounds](../scripts/bound_liswet.py). Each interval is at most
0.000004 wide after outward rounding. On `liswet8` the interval is
[714.470059, 714.470060]. The published manifest says 7144.7006.
The public surveys below preserve that value and count the discrepancy.

## Public problems

The [public survey](public_cases.py) verifies the Netlib archives and Maros
files against the repository manifests. The checker uses simplex for LPs
and PDHG for QPs, a 100,000-iteration budget, tolerance 1e-6 and a three-second
wall limit per process. Passing requires optimal status and a reference
objective match within 1e-5 absolute or relative error. Unlike the generated
suite these checks do not independently recompute the full primal point.

[All 229 outcomes](../benchmarks/results/blood-public-0.1.3-m5-pro.jsonl)
are retained. Two workers ran cases concurrently, reversing the order of
the two executables on alternate cases. Several of these models informed
development. This is a regression survey. Timeout counts depend on host load.

| Suite | Both passed | Rust only | Blood only | Neither passed |
| --- | ---: | ---: | ---: | ---: |
| Netlib LPs | 89 | 0 | 0 | 2 |
| Maros QPs | 100 | 0 | 18 | 20 |
| Total | 189 | 0 | 18 | 22 |

Rust passed 189 of 229 and Blood passed 207. The
[15-second rerun](../benchmarks/results/blood-recheck-0.1.3-m5-pro.jsonl)
keeps the original tolerance and iteration budget on the 18 cases that
passed on Blood alone. All 18 reached the reference objective on Blood.
Rust reached its iteration limit on all 18. The [two additional retries](../benchmarks/results/blood-long-0.1.3-m5-pro.jsonl)
cover `pilot87` and `cvxqp3_l`, where both programs timed out.
Both solvers passed both problems at 15 seconds. Retry outcomes are
separate from the table.

### Automatic selection

The [second survey](../benchmarks/results/blood-auto-0.1.3-m5-pro.jsonl)
uses `--method auto`, a ten-second process limit, tolerance 1e-4 and the
same 100,000-iteration budget. It keeps the 1e-5 objective check, which
is stricter than the requested solver tolerance. The programs can select
different algorithms. As in the first survey, two workers alternate order.

| Suite | Both passed | Rust only | Blood only | Neither passed |
| --- | ---: | ---: | ---: | ---: |
| Netlib LPs | 90 | 1 | 0 | 0 |
| Maros QPs | 132 | 2 | 1 | 3 |
| Total | 222 | 3 | 1 | 3 |

Rust passed 225 of 229 and Blood passed 223. Blood timed out on
`dfl001`, `cont-300` and `cvxqp1_l`. Rust returned an optimal status
on `cvxqp3_l` with an objective outside the survey tolerance.
Both timed out on `boyd2` and `cont-201`. Both returned 714.470059
on `liswet8`, consistent with the independently bounded objective above.

In the [120-second retries](../benchmarks/results/blood-retry-0.1.3-m5-pro.jsonl),
Blood matched the reference objective on all three cases where only Rust
had passed. On `cvxqp3_l`, Rust again reported optimal at 115,708,973.12,
outside the objective check around 115,711,100. The table shows solver
times. Other checks ran concurrently, so use these times only to interpret
the timeouts.

| Model | Rust | Blood | Original ten-second outcome |
| --- | ---: | ---: | --- |
| `dfl001` | 0.93 s | 39.36 s | Blood timed out |
| `cont-300` | 6.57 s | 73.68 s | Blood timed out |
| `cvxqp1_l` | 2.49 s | 12.18 s | Blood timed out |
| `cvxqp3_l` | 2.09 s | 5.56 s | Rust missed the reference objective |

The [40-second retries](../benchmarks/results/blood-shared-0.1.3-m5-pro.jsonl)
cover the three cases where neither solver passed. Both timed out on
`boyd2`. Blood matched the reference on `cont-201` and Rust timed out.
Both returned the independently checked cost on `liswet8` again. The
original survey counts above exclude all retries.

## CPU results

[Raw measurements](../benchmarks/results/blood-0.1.3-m5-pro.jsonl) include
executable and input hashes. The [driver](compare.py) alternates which
program runs first in each pair. The two processes read the same file with
the same method, 1e-6 tolerance, one million iterations and ten-second timeout.
The driver checks status, column names, finite values, bounds, integrality, row
feasibility, objective recomputation and the independent optimum.

CPU time is process user plus system time from wait4. It includes startup,
parsing and writing a new solution TSV. For each case, divide Rust's median
of five trials by Blood's median of five trials. The median of those ratios
was 1.0583×. The five individual rounds had median ratios of 1.060 to 1.081×.
Blood used less median CPU time on 128 cases. The sum of per-case median
CPU times was 674.222 ms for Rust and 428.236 ms for Blood. The longer QP
solves carry more weight in that sum.

| Family | Method | Cases | Median Rust / Blood CPU | At least 2× |
| --- | --- | ---: | ---: | ---: |
| Assignment | Simplex | 16 | 0.958× | 0 |
| Packing | Simplex | 16 | 1.009× | 0 |
| Narrow rows | Simplex | 16 | 0.999× | 0 |
| Balances | Simplex | 16 | 0.920× | 0 |
| Chains | Simplex | 16 | 1.038× | 0 |
| Knapsack | MILP | 16 | 0.989× | 0 |
| Vertex cover | MILP | 16 | 1.106× | 0 |
| Fixed charge | MILP | 16 | 1.117× | 0 |
| Box | PDHG | 18 | 4.006× | 15 |
| Budget | PDHG | 18 | 0.925× | 0 |
| Smoothing | PDHG | 18 | 2.399× | 15 |
| Covariance | PDHG | 18 | 1.462× | 3 |

Blood had lower median peak process RSS on 193 cases. Its largest peak was
4,374,528 bytes, compared with 4,997,120 bytes for Rust. For most cases
reported solve time was a small fraction of process time. Different
algorithms and iteration counts also affect these measurements.

## GPU results

[Native wgpu](../benchmarks/results/blood-gpu-0.1.3-m5-pro.jsonl) and a
[separate Metal run](../benchmarks/results/blood-metal-0.1.3-m5-pro.jsonl)
cover one family of cyclic LPs with 32 entries per row. All 80 processes
passed independent checks against the unique all-ones solution. The
[runner](compare_gpu.py) checks device, precision, objective, point error
and three residuals. Both use f32 PDHG with tolerance 1e-6. Each entry is
the median of five trials. Rust uses wgpu in both comparisons.

| Variables | Rust wgpu solve | Blood wgpu solve | Rust / Blood wgpu process wall | Blood Metal solve |
| ---: | ---: | ---: | ---: | ---: |
| 257 | 28.45 ms | 24.40 ms | 1.66× | 35.69 ms |
| 1,027 | 21.41 ms | 25.44 ms | 2.35× | 26.46 ms |
| 4,099 | 24.05 ms | 29.22 ms | 6.22× | 30.79 ms |
| 16,387 | 30.36 ms | 31.30 ms | 1.98× | 40.31 ms |

Blood's wgpu process finished sooner at every size. Blood reported a shorter
solve at 257 variables and Rust at the three larger sizes.
Process times include device startup,
MPS parsing and TSV output. The programs start their solve timers at different
points. Neither measurement isolates GPU kernels. Separate GPU correctness
tests cover a quadratic objective, cones, updates and fixed-charge paths.

## Build sizes

| Artifact | Bytes |
| --- | ---: |
| Default Rust CPU CLI | 5,631,744 |
| Rust CLI with wgpu | 49,901,152 |
| Blood CLI | 1,131,538 |
| Optional Blood wgpu driver | 37,104 |
| Required runtime for native wgpu | 6,933,424 |
| Optional Metal driver | 53,696 |
| Blood CLI with both drivers and native runtime | 8,155,762 |
| Wasm module | 833,073 |
| Python wheel with wgpu | 3,365,801 |
| Compressed macOS arm64 archive | 5,889,858 |

The CPU comparison uses the unstripped release files as built. A standalone
CLI, a linked GPU executable, a compressed package and a shared runtime have
different contents. The native solver is implemented in Blood. It reuses
the release Python front end. Blood generates the low-level Python and
JavaScript functions and compiles the C header. The adapters, device
drivers and packaging scripts also contribute to the distributions.
See [the implementation limits](README.md#implementation-and-limits).

## Reproduction

The Rust solver sources, manifest and lockfile at
`1c711f9f0e70834b671155b81f54997c963f6409` match v0.1.3 at
`3d36484194948a87a15cf5006ed9a8645bc3b1e2`. The timing baseline uses the
default CPU release features. The CLI and public checks additionally enable
direct and threads. The GPU baseline enables wgpu. Use a fresh results path
when binaries, inputs or scripts change.

```sh
git diff --exit-code v0.1.3 -- Cargo.toml Cargo.lock src
mise run check-blood-targets
mise exec -- uv run --python 3.12 blood/check_linux.py "$HOME/.orbstack/run/docker.sock"
mise run check-blood-clients
mise run package-blood-macos ::: check-blood-cli ::: check-blood-bindings ::: check-blood-lean ::: check-blood-wgpu ::: check-blood-web
out=.cache/blood-port
cp target/release/jkopt "$out/rust-checks"
mise exec -- cargo build --locked --release --bin jkopt
cp target/release/jkopt "$out/rust-cpu"
mise exec -- uv run --no-project --python 3.12 python blood/compare.py \
    "$out/rust-cpu" blood/jkopt "$out/cpu-reproduction.jsonl"
mise exec -- cargo build --locked --release --features wgpu --bin jkopt
mise exec -- uv run --no-project --python 3.12 python blood/compare_gpu.py \
    target/release/jkopt blood/jkopt "$out/gpu-reproduction.jsonl"
mise exec -- uv run --no-project --python 3.12 python blood/compare_gpu.py \
    target/release/jkopt blood/jkopt "$out/metal-reproduction.jsonl" --blood-device metal
leaks --atExit -- "$out/dist/repeat"
mise run bench-fetch
mise exec -- uv run --no-project --python 3.12 python scripts/fetch_benchmarks.py --suite infeasible
mise exec -- uv run --python 3.12 blood/check_rays.py "$out/rust-checks" blood/jkopt "$out/rays.jsonl"
PYTHONPATH="$PWD/$out/dist/python" mise exec -- uv run --no-project --python 3.12 --with numpy python blood/check_curves.py
mise exec -- uv run --no-project --python 3.12 python blood/public_cases.py \
    "$out/rust-checks" blood/jkopt "$out/public-reproduction.jsonl"
mise exec -- uv run --no-project --python 3.12 python blood/recheck.py \
    "$out/rust-checks" blood/jkopt "$out/public-reproduction.jsonl" "$out/recheck.jsonl"
mise exec -- uv run --no-project --python 3.12 python blood/recheck.py \
    "$out/rust-checks" blood/jkopt "$out/public-reproduction.jsonl" "$out/long.jsonl" --only pilot87.mps cvxqp3_l.qps
# The automatic survey exits nonzero when Blood misses a Rust success. Keep its file.
mise exec -- uv run --no-project --python 3.12 python blood/public_cases.py \
    "$out/rust-checks" blood/jkopt "$out/auto.jsonl" --auto --timeout 10
mise exec -- uv run --no-project --python 3.12 python blood/recheck.py \
    "$out/rust-checks" blood/jkopt "$out/auto.jsonl" "$out/retry.jsonl" --timeout 120
# This diagnostic exits nonzero with the uncorrected liswet8 manifest.
mise exec -- uv run --no-project --python 3.12 python blood/recheck.py \
    "$out/rust-checks" blood/jkopt "$out/auto.jsonl" "$out/shared.jsonl" --timeout 40 --only boyd2.qps cont-201.qps liswet8.qps
```
