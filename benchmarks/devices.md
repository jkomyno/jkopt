# GPU, assignment and browser benchmarks

[All benchmarks](README.md)

[PDHG precision and capped solves](precision.md) compares `f32`, `f64` and
mixed constraint storage on Netlib and assignment LPs. It includes a
20-permutation test, measured Metal limits and a CubeCL host replay.

## Single-device CUDA quadratics and cones

```sh
mise exec -- cargo test --release --locked --features cuda --test conic -- --ignored --exact cuda_quadratics_and_mixed_cone_batches
```

[The release test](results/conic-h200.json) ran on one NVIDIA H200 with
`f32` and `f64` iterations. It checked a coupled quadratic of both objective
senses and 137 affine cones interleaved with scalar bounds, with and without
quadratic curvature. The session changes costs four times. At the tight
tolerance, `f32` cone solves may finish on the CPU in `f64`. This is a
correctness check. It gives no kernel speedup estimate. A debug build
on H100 aborted in `buildid` 1.1.0 while CubeCL initialized the device
on Linux. The release test used the same sources.

## One versus two CUDA devices

The [Mittelmann LP collection](https://plato.asu.edu/ftp/lpfeas.html) includes
`a2864`, with 22,117 rows, 200,787 columns and 20,078,717 nonzeros. Download
the compressed file and verify it before expanding it.

```sh
mkdir -p .cache/benchmarks
curl -fsSL https://plato.asu.edu/ftp/lptestset/a2864.mps.bz2 -o .cache/benchmarks/a2864.mps.bz2
echo 'f97c2bbf584347f14a4ac6986c88475ea664fbd077aee99a5be9c35f21fad41a  .cache/benchmarks/a2864.mps.bz2' | shasum -a 256 -c - && bzcat .cache/benchmarks/a2864.mps.bz2 > .cache/benchmarks/a2864.mps
mise exec -- cargo test --locked --release --features cuda --test partition -- --include-ignored
mise exec -- cargo bench --locked --features cuda --bench cuda_grid -- .cache/benchmarks/a2864.mps
```

On one host with two NVIDIA H100 80 GB GPUs and NCCL, the harness compared
one GPU with a 1×2 column partition. It used `f64`, tolerance `1e-4` and
`check_every = 512`. Each trial built a fresh session. After a warmup pair,
five pairs alternated run order. All solves reached `Optimal` after 8,117
iterations with objective −282.96047792.

| GPUs | Median setup | Median solve | Solve range | Median setup + solve |
| --- | --- | --- | --- | --- |
| 1 | 5.731 s | 11.379 s | 11.367–11.418 s | 17.128 s |
| 2 | 5.869 s | 6.567 s | 6.534–6.642 s | 12.436 s |

The median solve speedup was 1.73×. Including session setup gave 1.38×.
Both measurements exclude file parsing. The last column takes the median
of each trial's total time.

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

[`examples/web.rs`](../examples/web.rs) exports `solve` and a persistent
`prepare` session for MPS or QPS files. The default model is a two-variable
allocation problem.

```sh
scripts/build_web.sh
cp .cache/benchmarks/netlib/afiro.mps examples/web/
python3 -m http.server --directory examples/web
```

Then open `http://localhost:8000/?model=afiro.mps&device=wgpu` or select `device=cpu`.

Recorded in headless Chrome 158 on the same machine, commit `57c6c75`:
`afiro` solves on WebGPU in 175 iterations, the same count as natively, with
the same objective. The first solve takes 2.4 to 3.5 s, mostly shader
compilation. Repeated solves take 1.0 s, about 50 ms per readback. The same
page solves it on the CPU in under a millisecond.

## Repeated solves

Run the native example on the same input as [the browser
page](../examples/web/bench.html). Each session solves once, then updates
linear costs six times with `c[j] * (1 + 0.01 sin(i (j+1)))` for `i = 1…6`.
The examples use `f32` at tolerance `1e-4`. Timers include setting costs and
returning results. Preparation includes parsing. Browser initialization
measures WASM loading and instantiation after the input download. The first
solve includes any deferred kernel compilation. Timings do not isolate
the cost of shader compilation.

```sh
mise exec -- cargo run --locked --release --features wgpu --example updates -- cpu .cache/benchmarks/maros/aug2d.qps
/usr/bin/time -l target/release/examples/updates wgpu .cache/benchmarks/maros/aug2d.qps
scripts/build_web.sh
# Alternative WASM build with SIMD
CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUSTFLAGS='-C target-feature=+simd128' scripts/build_web.sh
```

Serve the model next to `bench.html` and open
`/bench.html?model=aug2d.qps&device=cpu&device=wgpu`. Run each build
before replacing the generated package. For the measurements below each
device had its own page. Each native process handled one model and device.

Apple M1 Pro, headless Chromium 159. The entries are milliseconds for
the first solve and the median of the next six. The WebGPU adapter
reported vendor `google`. Treat that column as a browser compatibility
measurement. Native wgpu used Metal. [All 105 results](results/updates-m1-pro.tsv)
passed the residual threshold and matched iteration counts across devices
for each update. The objectives matched within `1e-6` relative to the
native CPU value.

| Model | Variables | Native CPU | Metal | WASM | WASM SIMD | WebGPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| afiro | 32 | 0.13 / 0.04 | 196 / 7.94 | 5.6 / 2.60 | 5.5 / 2.50 | 3340 / 402 |
| aug3d | 3,873 | 14.7 / 3.50 | 200 / 14.0 | 24.5 / 7.15 | 24.0 / 6.70 | 2886 / 631 |
| aug2d | 20,200 | 1210 / 18.8 | 659 / 16.6 | 1531 / 25.3 | 1464 / 25.2 | 32129 / 652 |

For `aug2d`, native peak RSS was 23.5 MiB on CPU and 56.2 MiB on Metal.
The final WASM linear memory sizes were 15.25 MiB on CPU and 16.13 MiB
with WebGPU. Browser and driver allocations are outside this measurement.
The native executable was 45,055,792 bytes. The WASM files were 29,809,762
bytes and 29,446,543 bytes with SIMD. Browser initialization took 35–58 ms
in this sequence and may reflect caching. The small SIMD deltas do not
establish a general speedup.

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
