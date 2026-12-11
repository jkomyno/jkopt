# Benchmarks

Programs here use only the public interface of the crate. Inputs are downloaded
into `.cache/`, which is not tracked.

## Netlib

[`netlib.tsv`](netlib.tsv) lists the 91 feasible Netlib linear programs with
their size, a tier, a reference objective from HiGHS, and the SHA-256 of the
compressed file. Tier 0 holds 10 tiny instances, tier 1 adds 32 small ones,
tier 2 adds the remaining 49.

```sh
python3 -I scripts/fetch_benchmarks.py --tier 2
mise exec -- cargo bench --bench netlib -- --tier 2 --precision f32 --tolerance 1e-8 --time-limit 10
```

The harness prints one TSV row per instance to standard output and a summary
to standard error. Options: `--tier`, `--device`, `--threads`, `--precision`,
`--tolerance`, `--time-limit`, `--check-every`, `--only <name>`. A device other
than one CPU thread needs its feature, for example
`cargo bench --bench netlib --features wgpu -- --device wgpu --precision f32`.

What the summary reports:

- **Solved.** The solver returned `Optimal`, which means the relative primal
  residual, dual residual and objective gap, measured in `f64` on the original
  problem, are all at or below the tolerance.
- **SGM10 time.** Shifted geometric mean of wall-clock seconds with a shift of
  10 s. An unsolved instance counts as the time limit.
- **SGM10 iterations.** The same mean over iteration counts.
- **Worst objective error.** The largest relative difference from the HiGHS
  objective among solved instances. It can exceed the tolerance, because the
  tolerance bounds residuals and not the distance to the optimum.

### Recorded results

Apple M1 Pro, one thread, 10 s limit per instance, one run each, commit
`353a1d7`. Solved counts and iteration counts are deterministic. Times were
taken on a machine with other load and are indicative only.

| Tolerance | Precision | Solved | SGM10 time | SGM10 iterations | Worst objective error |
| --- | --- | --- | --- | --- | --- |
| `1e-4` | `f64` | 87 / 91 | 0.86 s | 9467 | 2.0e-3 |
| `1e-4` | `f32` | 86 / 91 | 0.88 s | 9533 | 2.0e-3 |
| `1e-8` | `f64` | 82 / 91 | 1.50 s | 21030 | 1.1e-7 |
| `1e-8` | `f32` | 82 / 91 | 1.50 s | 20986 | 8.5e-8 |

Unsolved at `1e-4` in `f64`: `fit2d`, `pilot`, `greenbea`, `greenbeb`. The
`f32` run also misses `tuff`. With a 60 s limit `fit2d` and `pilot` solve, in
11 s and 28 s, and the two `greenbe` instances do not: 89 of 91.

Of the 86 instances that both precisions solve at `1e-4`, 83 take iteration
counts within 10 percent of each other.

Geometric-mean scaling, added in `353a1d7`, moved single instances a long way
in both directions. `perold` went from unsolved to 45 thousand iterations.
`ganges` went from 1.3 thousand to 63 thousand, and `tuff` from 130 thousand
to 1.03 million. Before it the counts were 85 and 85 at `1e-4` and 79 and 80
at `1e-8`.

For orientation, OR-Tools PDLP on the same files solved 87 at `1e-4` and 80 at
`1e-8`, with one thread and a 30 s limit. The limits differ, so the counts are
not a like-for-like comparison.

### Recorded results on a GPU

Same machine, wgpu on Metal, `f32`, one run each, commit `57c6c75`. The limit
is longer than on the CPU because these problems are small for a GPU: a step
costs about 45 microseconds on the smallest instances, against half a
microsecond on one CPU thread.

| Tolerance | Instances | Limit | Solved | SGM10 time | SGM10 iterations | Worst objective error |
| --- | --- | --- | --- | --- | --- | --- |
| `1e-4` | all 91 | 60 s | 89 / 91 | 2.31 s | 10260 | 2.0e-3 |
| `1e-8` | tiers 0 and 1, 42 | 120 s | 41 / 42 | 2.05 s | 10360 | 2.1e-8 |

- **Same limit on the CPU.** One CPU thread in `f32` with the same 60 s limit
  also solves 89 of 91, with an SGM10 time of 1.84 s (one run, commit
  `bf8e273`). The solved sets differ by one instance each way: the CPU solves
  `tuff` in 50 s and the GPU does not, and the GPU solves `greenbeb` in 52 s
  and the CPU does not. Both miss `greenbea`. Over the whole set one CPU
  thread is still the faster device.
- **The arithmetic agrees.** Of the 88 instances that both solve, 71 take
  exactly the same number of iterations and 83 are within 10 percent.
- **Unsolved at `1e-8`**: `tuff`, which the CPU also misses. This run is the
  check that the device's arithmetic does not break the correction scheme.
- **Where the GPU already wins.** `dfl001` (36 thousand nonzeros) is 2.1 times
  faster than one CPU thread, `maros-r7` (145 thousand) 1.5 times, `pilot87`
  1.2 times. Everything smaller is slower.
- **Long rows.** Before rows were split (commit `968de0a`) the same run solved
  86 with an SGM10 time of 3.29 s. Splitting made `d6cube` 12 times faster and
  `fit2p` 8 times. A threshold of 48 nonzeros instead of 128 was 6 percent
  slower over the set.

**Check cadence on the GPU**, measured at commit `968de0a`, one run each. A
check costs one synchronization, so fewer checks pay more than on the CPU.

| `--check-every` | Tiers 0 and 1, SGM10 time | Assignment of 708, solve time |
| --- | --- | --- |
| 32 | 1.84 s | |
| 64 | 1.65 s | 4.97 s |
| 128 | 1.29 s | 4.56 s |
| 256 | 1.29 s | 4.71 s |
| 512 | | 5.52 s |

The default stays at 64, which is the best value on the CPU. Pass
`--check-every 128` on a GPU.

## Assignment

[`harnesses/assignment.rs`](harnesses/assignment.rs) builds a dense assignment
problem of `n` workers and jobs with seeded costs: `n²` variables, `2n` rows
and `2n²` nonzeros. It is the benchmark that is large enough to compare
devices. They take turns on the same problem, so drift in machine load hits
them alike.

```sh
mise exec -- cargo bench --bench assignment --features wgpu,threads -- --size 708 --pairs 3 --devices cpu,cpu:8,wgpu
```

### Recorded results

Same machine, `n = 708` (501 thousand variables, 1.0 million nonzeros), `f32`,
tolerance `1e-4`, three rounds, commit `57c6c75`. Every run took 4734
iterations and reached the same objective.

| Device | Median solve time | Per iteration | Against one thread |
| --- | --- | --- | --- |
| CPU, one thread | 13.69 s | 2.89 ms | 1.0 |
| CPU, eight threads | 3.76 s | 0.79 ms | 3.6 times faster |
| GPU, wgpu on Metal | 3.54 s | 0.75 ms | 3.9 times faster |

The GPU beats one thread clearly and eight threads barely. On this machine the
GPU and the CPU share one memory system, and the dual pass, a million gathers
from a 2 MB vector, takes most of the GPU step.

## Browser

[`examples/web.rs`](../examples/web.rs) is the solver behind one exported
function, built for `wasm32`, with a page that feeds it an MPS model.

```sh
scripts/build_web.sh
cp .cache/benchmarks/netlib/afiro.mps examples/web/
python3 -m http.server --directory examples/web
```

Then open `http://localhost:8000/?device=wgpu`, or `?device=cpu`.

Recorded in headless Chrome 158 on the same machine, commit `57c6c75`:
`afiro` solves on WebGPU in 175 iterations, the same count as natively, with
the same objective. The first solve takes 2.4 to 3.5 s, mostly shader
compilation. Repeated solves take 1.0 s, about 50 ms per readback. The same
page solves it on the CPU in under a millisecond.

## When the GPU wins

Taken from the results above, all on one M1 Pro in `f32` at `1e-4`:

- **Under about 30 thousand nonzeros** one CPU thread wins every Netlib
  instance. A GPU step has a floor of about 45 µs; one thread needs about 3 ns
  per nonzero, so the step costs meet near 15 thousand nonzeros, and the
  1.5 ms readback per check pushes the crossover higher.
- **From about 30 thousand nonzeros** the GPU beats one thread: `dfl001`
  (36 thousand) 2.1 times, `pilot87` (73 thousand) 1.2 times, `maros-r7`
  (145 thousand) 1.5 times.
- **At 1 million nonzeros** the GPU is 3.9 times faster than one thread and
  6 percent faster than eight threads. Below that, eight threads match or
  beat it.

Larger problems and discrete GPUs were not measured.

## Receding-horizon control

[`harnesses/mpc.rs`](harnesses/mpc.rs) controls a 3D double integrator with an
ℓ1 tracking objective. Each closed-loop step solves a linear program over a
horizon of `N` stages, applies the first input with a small seeded
disturbance, and moves on. Only the initial-state bounds change between steps.

```sh
mise exec -- cargo bench --bench mpc -- --horizons 10,20,50 --steps 40
```

Three modes are compared:

- `cold` builds a new solver at every step.
- `warm` keeps one session and continues from the previous solution.
- `shifted` also advances the previous solution by one stage first.

### Recorded results

Same machine, `f64`, tolerance `1e-4`, 40 steps, one run, commit `353a1d7`.

| Horizon | Variables | Mode | Iterations p50 | Solve p50 | Solve p95 |
| --- | --- | --- | --- | --- | --- |
| 10 | 186 | cold | 2334 | 4.2 ms | 7.7 ms |
| 10 | 186 | warm | 2060 | 3.7 ms | 7.8 ms |
| 10 | 186 | shifted | 1747 | 3.1 ms | 6.5 ms |
| 20 | 366 | cold | 1733 | 6.2 ms | 18.6 ms |
| 20 | 366 | warm | 1392 | 5.1 ms | 14.2 ms |
| 20 | 366 | shifted | 1043 | 3.8 ms | 10.0 ms |
| 50 | 906 | cold | 1694 | 15.3 ms | 40.4 ms |
| 50 | 906 | warm | 1363 | 12.4 ms | 32.4 ms |
| 50 | 906 | shifted | 1057 | 9.6 ms | 17.4 ms |

In `f32` the median iteration counts are within 15 percent of these.

Two things to read from this table. A shifted warm start cuts the median
iteration count by 25 to 40 percent, and a plain warm start by 12 to 20
percent. And each solve still takes one to two thousand iterations. On this
machine the median stays under 10 ms at all three horizons, but the 95th
percentile does not beyond the shortest one, and a small ARM core is several
times slower. A direct method remains the likely engine for this tier.

## Maros–Mészáros quadratic programs

The [manifest](maros.tsv) pins the 138 QPS files from the
[original distribution](https://www.doc.ic.ac.uk/~im/#DATA) and records the
reference objectives. The default solve sweep uses the 116 problems with
fewer than 50,000 nonzeros in the constraint matrix and full Hessian combined.
It allows 10 seconds per solve at `1e-4` and reports setup time, solve time,
original-unit residuals, and relative objective error separately.

```sh
python3 -I scripts/fetch_benchmarks.py --suite maros
mise exec -- cargo bench --locked --bench maros -- --parse-only
mise exec -- cargo bench --locked --bench maros --features direct -- --method direct
mise exec -- cargo bench --locked --bench maros --features direct -- --method hybrid
```

The hybrid run gives direct ADMM one tenth of the solve budget and starts
PDHG on any miss with the remaining budget. Both attempts count toward the
reported time. Both use the same `f64` optimality checks, with the quadratic
dual residual normalized by the largest stationarity term. Objective errors
use the original published BPMPD values. [High-precision follow-up work](https://arxiv.org/html/1803.07178)
documents discrepancies in some of those reference objectives.

On the M1 Pro, one `f64` sweep solved **96 of 116 (82.8%)** to `1e-4`.
The direct attempt solved 75 and the PDHG fallback solved 21. Twenty reached
the 10 s limit. The shifted geometric mean solve time was 1.78 s. Of the
96 residual passes, 91 were within 1% of the published objective. The other
five were `liswet7`, `liswet8`, `liswet10`, `liswet11`, and `primalc5`.
The parse-only sweep verified the dimensions and nonzero counts of all 138
instances.

## Control QP and clearance SOCP

The [conic harness](harnesses/conic.rs) replays a fixed 200-variable hover
tracking QP across 1,000 state updates. It times the bounds update and solve
together, excluding initial setup. The clearance SOCP checks the solver's
residuals and the objective against an analytic optimum with 5,000 variables.

```sh
mise exec -- cargo bench --locked --bench conic --features direct -- mpc --gate-ms 2
mise exec -- cargo bench --locked --bench conic -- keep-out
```

Recorded on the M1 Pro with `f64` and a `1e-4` tolerance. The ARM64 container
ran natively on the same host with two CPUs and 2 GiB of memory.

| Workload | Samples | Result |
| --- | --- | --- |
| Hover QP, macOS | 5 rounds of 200 warm solves | 1,000 / 1,000 optimal, 0.45 ms p99 |
| Hover QP, Linux ARM64 | 5 rounds of 200 warm solves | 1,000 / 1,000 optimal, 0.51 ms p99 |
| Clearance SOCP, macOS | 1 solve | Optimal in 68 steps, `6.74e-5` relative objective error, zero measured clearance violation |

The direct engine uses cached sparse LDLᵀ with ADMM. On the same exported
control trace, tuned OSQP and Clarabel's interior-point method both solved
all 800 holdout updates. Their median per-round p99 times were 0.91 ms and
1.95 ms, respectively. The comparison alternates the solvers within each
round and verifies all returned solutions at a shared tolerance. Host load
varied and the per-round ranges overlapped.

```sh
mise exec -- cargo bench --locked --bench conic -- export-mpc > .cache/mpc.tsv
OPENBLAS_NUM_THREADS=1 uv run --python 3.12 --script scripts/compare_mpc.py .cache/mpc.tsv --skip 40
```

To repeat the Linux run from macOS, build the `conic` benchmark with
`--no-run --target aarch64-unknown-linux-musl --message-format=json`. Select
the executable from the `conic` compiler artifact. On macOS set
`CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUSTFLAGS` to
`-C linker=rust-lld -C linker-flavor=ld.lld`. Mount the resulting binary in
a Linux ARM64 container with `--cpus=2 --memory=2g --memory-swap=2g` and run
`conic mpc --gate-ms 10`.

## Conventions

- Compare solved counts and iteration counts before timing anything. They do
  not depend on machine load.
- Record the commit, the machine, the limit, and the number of runs next to
  every number.
- Keep raw outputs under `.cache/runs/`.
