# Single-thread PDHG engine comparison

This isolates the cost of advancing the same numerical iteration on both
implementations. It does not time a solver reaching an optimum. There is
no adaptive restart, termination check, tree search or simplex pivot in
the measured interval. The 48 integer models contribute their continuous
relaxations. Together with 80 LPs and 72 convex QPs they exercise the
linear, exact diagonal and split quadratic paths.

Run from the repository root with the pinned tools. Choose a fresh results
path. The short run selects the first model of each of the 12 families.

```sh
bench=blood/reference/engine_bench
out=.cache/blood-port/engine-bench
mise exec github:anomalyco/blood@0.0.19 -- sh "$bench/build.sh"
mise exec -- uv run --no-project --python 3.12 python "$bench/measure.py" --check-only
mise exec -- uv run --no-project --python 3.12 python "$bench/measure.py" --short --trials 2 "$out/short.jsonl"
mise exec -- uv run --no-project --python 3.12 python "$bench/measure.py" "$out/results.jsonl"
mise exec -- uv run --no-project --python 3.12 python "$bench/measure.py" --batches 256 "$out/extended.jsonl"
```

[The Rust runner](runner.rs) includes the release's [engine](../../../src/pdlp/engine.rs),
[split](../../../src/pdlp/split.rs), [scaling](../../../src/pdlp/scaling.rs)
and [CSR](../../../src/sparse.rs) modules directly. It uses the release
library parser and copies the inputs into the private CSR type during
setup. [The Blood runner](runner.blood) uses the [ported engine](../ref_engine.blood)
and [quadratic split](../ref_split.blood). Both use 32-bit sparse indices,
binary64 values, the original scaling procedure, a zero center and primal
weight 1. The initial step sizes stay fixed throughout the run.

## Checks and timings

The [driver](measure.py) requires exactly the 200 input digests from
the [earlier CLI suite](../../../benchmarks/results/blood-0.1.3-m5-pro.jsonl).
Before collecting any timings, it requires byte-identical trace output
for every selected case. Each trace records the input coefficients,
bounds and indices, scaled matrices, centered vectors, step sizes and
all five movement fields. It also records both candidate vectors and
auxiliary drift after each batch, including warmup. The runners print
binary64 values as unsigned bit patterns. A mismatch fails the run.

Each timed child starts from scratch and advances 64 warmup steps. The
timed interval covers 32 further calls of 64 steps each. Both runners
append the movement from each call to a preallocated vector. After
timing, the driver checks every movement and the last candidate and
drift against the validated trace. The default six pairs alternate
which implementation runs first. The JSONL header records source and
executable hashes, all input hashes, host and schedule. Each case row
records the input and trace hashes, trial order and two distinct times.

* `engine_ns` measures wall time inside the process with Rust
  `Instant` and Blood `std.perf.now_ns`. This includes the call interface.
  Rust resolves a ready future through the production engine trait.
  Blood calls its synchronous function. Both collect the same movement
  fields. The reported ratio is the median across models of each
  model's median Rust time divided by its median Blood time.
* `process_cpu_ns` measures child user plus system CPU time via the
  operating system. It also includes process startup, parsing, scaling,
  setup, warmup, serialization and shutdown. It cannot isolate CPU time
  spent in the numerical loop.

## What can still differ

The measured loop uses each implementation's normal batch interface.
Rust selects a concrete engine behind a trait object and returns a boxed
ready future for each call. One executor surrounds warmup and the whole
loop. Blood uses a single engine record with separate linear and split
branches and returns the movement directly. The capture and four-lane
options are const generics in Rust and boolean controls in Blood. Both
use a 32-bit epoch counter and convert the
counter to binary64 before computing the Halpern weight. The longest
schedule allowed here is 262,208 steps, within the integer range.

The local arm64 builds target `apple-m1` at optimization level 3 and
force inlining of the CSR row product. Rust 1.100.0 uses LLVM 23.1.5.
Blood 0.0.19 emits LLVM IR compiled here by Apple Clang 21.0.0 with
`-ffp-contract=off`. Bounds checks, optimization, allocation and dispatch
costs can differ even when every checkpoint matches. The full-process
times also include different parser and setup costs. Blood converts
64-bit model indices to 32 bits for the engine. Rust copies the parsed
32-bit CSR into the private type used by the source modules. Both
conversions occur before the measured loop.

## Regression fixtures

The bit patterns in the [diagonal engine test](../ref_engine_tests.blood)
come from `CpuEngine::<f64>::new(&a, 1).unwrap().with_curvature(...)`
in Rust 0.1.3 at
`3d36484194948a87a15cf5006ed9a8645bc3b1e2`. Start with the matrix,
diagonal and six centered vectors in the test. Compute the step as
`0.998 / power_iteration(&a, 200).unwrap()` and use primal weight 1.3.
Call `advance` with 1, 7 and 64 iterations on the same engine. Record
`to_bits()` on the step, the last candidate vectors and the three
non-auxiliary movement fields. The separate split test checks the
stored offsets after a restart.
