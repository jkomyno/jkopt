# Threaded PDHG reductions

The CPU engine now enters its Rayon pool once per batch. Within the batch,
every step updates the primal and dual vectors. Only a recorded step collects
movement contributions, in fixed block order, into two reusable vectors.
A hook still observes a projected primal after both passes on the calling thread.

## Reproduce

Build the CLI before and after the change with
`mise exec -- cargo build --locked --release --features threads --bin jkopt`.
Save each binary separately. With the three Netlib MPS files under
`.cache/benchmarks/netlib`, run the following from the repository root.

```sh
mise exec -- python3 scripts/compare_threaded_reductions.py /path/to/before /path/to/after
mise exec -- cargo test --locked --features threads,hooks --test solver
mise exec -- cargo test --locked --features threads --lib pdlp::engine
```

Apple M1 Pro, Rust 1.100, hooks disabled. Both builds include the same
local solver work. The baseline predates the CLI dual label correction,
so the runner normalizes that label. Each process runs one solve with a
512-step cap, checks every 64 steps and tolerance 1e-10. This measures a
fixed amount of work. All runs reached the cap with identical printed
objectives, residuals and restart counts within each configuration.

Discard one warmup per binary and alternate execution order for ten pairs.
The table reports median solver time in milliseconds, before → after.
The [samples](results/threaded-reductions.jsonl) include file hashes,
CLI output and nearest-rank p95 (the maximum of ten measurements).
Startup and MPS parsing are outside the CLI timer.

| Model | Precision | 1 worker | 2 workers | 4 workers |
| --- | --- | ---: | ---: | ---: |
| ADLITTLE | f64 | 0.582 → 0.581 | 6.095 → 1.273 | 12.388 → 2.801 |
| ADLITTLE | f32 | 0.587 → 0.583 | 7.124 → 1.207 | 11.384 → 2.324 |
| 25FV47 | f64 | 14.201 → 14.434 | 17.031 → 10.409 | 18.824 → 9.015 |
| 25FV47 | f32 | 14.765 → 14.777 | 17.311 → 10.544 | 19.831 → 9.630 |
| DFL001 | f64 | 120.182 → 120.322 | 84.288 → 80.591 | 73.911 → 55.316 |
| DFL001 | f32 | 120.535 → 121.148 | 83.175 → 82.838 | 74.482 → 56.962 |

Across these cases four-worker medians improved by 1.31–4.90× against
the previous four-worker build. ADLITTLE was still fastest with one worker.
Two-worker DFL001 f32 was nearly unchanged. One-worker medians varied by
up to 1.7% in either direction, including a slowdown on 25FV47 f64.
Tail time also increased on ADLITTLE f32 with four workers (16.30 to
23.83 ms) and DFL001 f32 with two (90.39 to 91.46 ms). Ten trials give
little precision for tail comparisons.

## Allocation check

A separate macOS run counted calls to `malloc` across each CLI process
using a temporary dyld interposer with a relaxed atomic counter. The
numbers include parsing and worker startup and exclude other allocation
entry points. Ten ADLITTLE f64 solves per configuration gave these medians.

| Workers | Before | After |
| ---: | ---: | ---: |
| 1 | 1,030 | 1,030 |
| 2 | 2,096 | 1,075 |
| 4 | 2,129 | 1,104 |

The decrease is consistent with replacing 1,024 block result collections
with two reusable buffers. The engine regression test also checks that
unrecorded steps leave both vectors empty and recorded batches retain
their storage, including zero-length inputs.
