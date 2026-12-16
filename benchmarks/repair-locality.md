# Sparse feasibility checks on an Apple M1 Pro

## CPU repair

A move in one column visits scattered rows. Grouping each row's
activity, weight and two bounds together reduced median repair time
on [all 12 measured models](results/repair-layout.tsv). The median
of the 12 after/before ratios was 0.912. Copying both bounds costs
another 16 bytes per row.

The machine reports a 128-byte cache line. Performance cores have
128 KiB L1 data and 12 MiB L2, efficiency cores 64 KiB and 4 MiB.
Four 32-byte records fit in 128 bytes, with no alignment requirement
in the solver. At 4,096 rows the records alone occupy 128 KiB.
The timings include the cost of constructing the records. We did
not pin cores or measure hardware cache misses.

We measured the release build of `jump::start` from `de624de` and
`9b4d7ba` with the original variable bounds, no hint and no timeout.
At these revisions the call includes the column index build and
the repair walk. We parsed each MPS once outside the timer and
passed each result through `std::hint::black_box`. Each number is
the median of six medians of 15 calls, alternating build order
between runs. Both builds returned the same success flags.
The flag describes walk completion. Incumbent validation runs later.

## Metal screening experiment

The [standalone probe](metal/feasibility.swift) computes the positive
part of each signed row residual for a batch of binary assignments.
The matrix and both input layouts start in shared memory. The packed
layout puts candidates for variable j next to one another. A group
of 32 lanes working on the same row reads the same coefficient and
128 contiguous bytes of candidates. Strided indexing puts each
candidate's variables together. Row-parallel indexing uses the same
strided storage and assigns consecutive rows to adjacent lanes.

The table reports host time in microseconds, including command
encoding, dispatch and synchronization. Ratios divide the alternative
median by the packed median. [Raw trials](results/metal-feasibility.tsv)
also include GPU command times.

| Rows × columns × entries per row | Batch | Packed median | Range | Strided / packed | Row-parallel / packed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 512 × 1024 × 8 | 31 | 263 | 224–761 | 1.03 | 1.17 |
| | 32 | 255 | 212–324 | 1.34 | 1.19 |
| | 128 | 294 | 231–350 | 1.57 | 2.05 |
| 4096 × 4096 × 16 | 31 | 482 | 403–960 | 2.32 | 4.65 |
| | 32 | 424 | 366–917 | 2.98 | 5.38 |
| | 128 | 663 | 487–1266 | 3.93 | 10.18 |
| 8192 × 16384 × 48 | 31 | 1138 | 656–1562 | 4.46 | 9.35 |
| | 32 | 862 | 716–997 | 5.04 | 11.01 |
| | 128 | 1740 | 1208–2233 | 4.63 | 16.54 |

The probe used 128 threads per threadgroup, one warmup and nine
measured trials per shape and layout. Each trial changed the input
and rotated layout order. All results matched the CPU oracle exactly.
The generated integer sums are exactly representable in float32.
Compilation, packing, uploads and validation are outside the timer.
Other tasks ran on this machine during the benchmark.

The production repair walk runs on the CPU. Its decisions depend
on the previous move. These timings apply only to screening batches
of independent candidates on Metal. They do not measure solver
speedup, CUDA, or accuracy on general floating-point inputs.

Run on a Mac with Metal and the Xcode command line tools.

```sh
xcrun swiftc -O benchmarks/metal/feasibility.swift -o .cache/feasibility
.cache/feasibility
```
