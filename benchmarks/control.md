# Control benchmarks

[All benchmarks](README.md)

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

[CBLIB second-order cone programs](conic.md) compares jkopt with Clarabel, SCS and
ECOS on 41 public instances under one independent check.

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
