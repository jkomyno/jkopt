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
