# Stress results on Apple M1 Pro

For current integer results see [the new MILP comparison](milp.md).
This page records the initial baseline at `1c0579e`.

The [124 native runs](results/stress-m1-pro.tsv) cover a sample of six
[Mittelmann LPs and ten MIPLIB models](stress-sources.md),
[22 continuous QPs](convex.md), [six production planning MILPs](lots.md)
and two Netlib controls. Tier numbers are cumulative within a suite.
The LP runs request optimality. They do not reproduce the official
Mittelmann feasibility or optimal-basis rankings.

## One-second solve budget

| Inputs | Method | Accepted | Shifted mean (s) | Max process RSS (MiB) |
| --- | --- | ---: | ---: | ---: |
| Netlib controls | PDHG CPU f64 | 2/2 | 0.00749 | 13 |
| LP and relaxed MIP through tier 3 | PDHG CPU f64 | 9/16 | 0.44621 | 2,934 |
| LP and relaxed MIP through tier 2 | PDHG CPU f32 | 8/13 | 0.34414 | 379 |
| LP and relaxed MIP through tier 2 | PDHG Metal f32 | 8/13 | 0.35155 | 492 |
| LP and relaxed MIP tier 1 | Simplex CPU f64 | 6/8 | 0.18924 | 233 |
| MIPLIB integer | Branch and bound | 3/10 | 0.64280 | 395 |
| Production LP relaxations | Simplex CPU f64 | 6/6 | 0.00027 | 9 |
| Production integer | Branch and bound | 5/6 | 0.22808 | 10 |
| All convex QPs | Direct CPU f64 | 10/22 | 0.47765 | 233 |
| All convex QPs | Auto CPU f64 | 15/22 | 0.30999 | 269 |
| Six convex QPs | PDHG Metal f32 | 0/6 | 1.00000 | 55 |

Each row summarizes one fresh process per case. These are diagnostic
runs on a shared machine. Several builds and tests ran concurrently.
Compare only like selections and tolerances. The GPU rows use native wgpu.
All residuals use f64. There is no separately selected mixed precision
mode here. Auto can select an interior-point solve, so its aggregate
cannot isolate the contribution of that algorithm.

- The integer solver closed `flugpl` at 1,201,500 and `gr4x6` at
  202.35. It proved `enlight4` infeasible. The other seven MIPLIB
  searches stopped at node or time limits. None of the hard or open
  integer models closed. On `lots-128` the incumbent cost 11,812 versus
  the independent optimum of 11,748. The solver's own remaining gap
  was 5.69% because its dual bound was weaker.
- A [separate check](results/milp-points-m1-pro.tsv) reloaded the seven
  optimal integer solutions by column name using HiGHS 1.16.1. The
  objectives agreed with MIPLIB or dynamic programming, all required
  coordinates were integral and the largest absolute row or bound
  violation was below 1.8e-15. The infeasible case was checked by status
  against MIPLIB. The checker does not independently certify the tree.
- `graph40-40` passed on all three PDHG configurations. The open
  `supportcase22` passed as a relaxation on CPU f64. `a2864` took
  11.14 seconds end to end, peaked at 2,934 MiB and stopped after nine
  iterations. Time spent loading and scaling can dominate the solve.
- The [paired MPC experiment](convex.md) measured a cold-to-warm ratio of
  0.83× for direct solves. All 72 measured updates finished within 50 ms.
  The [browser replay](stress-browser.md) recorded 14 WASM CPU reports
  and two WebGPU timeouts on a software adapter.

## Scoring

The solver gets one second and each process gets 20 seconds. Setup
and parsing count toward the process limit. MILP setup also counts
toward the search limit. The solver checks its budget periodically.
An overrun fails the time criterion even if the solver returns optimal.
The shifted geometric mean is `exp(mean(log(1 + seconds))) - 1`.
Failures cost the full solve limit. `wall_s` includes process startup,
parsing and preparation. RSS comes from the OS time utility and does
not isolate GPU allocations.

The runner requires optimal status, finite objective and the reported
residuals and gap within tolerance. It accepts reference-confirmed
integer infeasibility. MILP also requires a maximum violation at most
1e-8 and agreement with a known optimum where available. Netlib uses
its own objective references. The continuous results otherwise use
jkopt's own residuals. A timed-out LP's displayed objective and dual
estimate can be infeasible. Only the integer search reports a global
tree bound. Blank fields mean the measurement was unavailable.

## Reproduce

Use Python 3.11+ and macOS or Linux with the external `/usr/bin/time`.
Start with tier 1 when resources are tight. The largest MPS expands to
939 MiB. The fetchers check pinned hashes, and the runner checks cached
bytes before launching each case.

```sh
mise exec -- cargo build --locked --release --features direct,wgpu
python3 scripts/fetch_stress.py --tier 3
python3 scripts/generate_lots.py
uv run scripts/fetch_convex.py --tier 3
python3 scripts/fetch_benchmarks.py --suite netlib --tier 0

python3 scripts/run_stress.py netlib --names afiro fit1d
python3 scripts/run_stress.py stress --tier 3
python3 scripts/run_stress.py stress --tier 2 --precision f32
python3 scripts/run_stress.py stress --tier 2 --precision f32 --device wgpu
python3 scripts/run_stress.py stress --method simplex --tolerance 1e-8
python3 scripts/run_stress.py stress --tier 3 --method milp --tolerance 1e-8
python3 scripts/run_stress.py lots --tier 3 --method simplex --tolerance 1e-8
python3 scripts/run_stress.py lots --tier 3 --method milp --tolerance 1e-8
uv run scripts/check_milp.py
python3 scripts/run_stress.py convex --tier 3 --method direct
python3 scripts/run_stress.py convex --tier 3 --method auto
python3 scripts/run_stress.py convex --precision f32 --device wgpu \
  --names lipmwalk0 whlipbal0 quadcmpc3 qplib_9002 cvxqp1_l cont-100
```

Redirect stdout to a TSV file per run. The summary goes to stderr. For
CUDA on a suitable host, build with `--features direct,cuda` and use
`--device cuda --precision f32` for PDHG. No CUDA run was made here.

## Large LP setup

The [five paired launches](results/stress-setup-m1-pro.tsv) alternate
the order of the baseline at `6b1f65c` and the bounded norm estimate
at `73cb242`. Build each with the release flags above and run
`target/release/jkopt solve .cache/benchmarks/stress/16_n14.mps --iteration-limit 64`.
The median process time including preparation dropped from 6.008 s to
0.636 s. Both methods hit the iteration limit. The primal residual rose
from 0.0580 to 0.0696, and both gaps were 1.0. This experiment measures
startup and a fixed iteration count. It establishes no speedup to optimality.

## Resource limits

The [one-core Docker runs](results/stress-cgroup-m1-pro.tsv) use an arm64
Linux binary, a local Debian 12 slim image, no network and no swap.
The kernel killed `16_n14` at 64 MiB. It survived at 128 and 512 MiB
and reached the solve time limit. Both small integer problems completed
at 128 MiB. The peak is for the whole cgroup, including page cache.
These limits do not emulate a particular physical board.

```sh
rustup target add aarch64-unknown-linux-musl --toolchain 1.100.0
CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_LINKER=rust-lld \
  mise exec -- cargo build --locked --release --target aarch64-unknown-linux-musl
scripts/stress_cgroup.sh
```
