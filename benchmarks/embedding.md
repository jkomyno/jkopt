# Embedding review and CPU measurements

Reviewed the Rust 2024 libraries and C interface in `4694fdb` against
`cd18588`. The isolated C package keeps unsafe code outside the solver.
Opaque owning handles and independent solution snapshots let callers
keep results across updates. The generated header and the C99 and
C++11 clients exercise the same ABI.

## Findings addressed before merge

* **Output initialization** at `capi/src/lib.rs:377,698,989` in the
  reviewed version. A caller can pass uninitialized storage for an output,
  including an enum in the summary. Creating a typed mutable reference
  assumes initialized data. The fix uses [MaybeUninit](https://doc.rust-lang.org/std/mem/union.MaybeUninit.html)
  and initializes each output with `out.write(value)`. Handles are set
  to null before fallible work. The header now spells out lifetime and
  exclusive access requirements.
* **Construction cost** at `capi/src/lib.rs:580,600,629–631`. A constant
  change cloned the entire model. Adding each cone copied all previous
  offsets twice. Checked setters now commit after validation. For
  `problem.add_cone(cone)`, the sorted list allows a binary search for
  the first possible overlap. In-order insertion appends.
* **Derivative allocations** at `capi/src/lib.rs:1113,1172`. Each
  derivative request cloned the zero inputs and allocated fresh arrays
  for supplied fields. The existing handle now reuses those vectors with
  `copy_from_slice` and fills omitted fields with zero. The C and C++
  tests check a nonzero call followed by an all-zero direction.

## C call costs

[Seven alternating trials](results/embedding-capi-m1-pro.tsv) of the
[C driver](embedding.c) compare `4694fdb` and `1669142`. Each cell is
the median CPU time for the whole batch on an Apple M1 Pro. The model
has 2,048 variables and 2,048 rows for edits. The derivative test uses
a two-variable equality QP. These ratios apply to the measured calls.

| Operation | Calls | Before | After |
| --- | ---: | ---: | ---: |
| Add two-row cones | 1,024 | 24.669 ms | 0.063 ms |
| Change offset | 500 | 11.722 ms | 0.007 ms |
| Replace diagonal Hessian | 128 | 4.744 ms | 1.643 ms |
| Forward derivative | 50,000 | 31.319 ms | 26.360 ms |

The offset batch is close to the clock resolution. For reproduction
build each version with `mise exec -- cargo build --locked --release -p jkopt-capi`,
save its library in a separate directory and compile the driver with
`cc -O3 -std=c99 -Icapi/include benchmarks/embedding.c -L"$dir" -ljkopt_c -o "$dir/measure"`.
On macOS set `DYLD_LIBRARY_PATH="$dir"` with an absolute path and
check `DYLD_PRINT_LIBRARIES=1` for every trial. A copied library can
retain the original build directory as its install name.

## Effect on the CLI

The comparison isolates the original embedding branch, including the
solver control changes. The CLI uses no control handle. The C library
is a separate build product.

* The [one-iteration test](results/embedding-root-m1-pro.tsv) matched
  all 178 objectives and bounds including missing results. Each build
  found 73 points, returned 171 finite bounds and proved ten optima.
* On [19 models](results/embedding-limits-m1-pro.tsv) with 128 nodes,
  one million iterations and three seconds available, all incumbents
  matched. On `rail507` the bound fell from 167.945 to 167.655 with
  fewer iterations. At [10,000 iterations](results/embedding-rail-m1-pro.tsv)
  both builds returned 153.396875 with an incumbent of 220 in all three trials. The bound was 150 on `fast0507`.
* In [five alternating LP trials](results/embedding-relax-m1-pro.tsv)
  every status, iteration count and printed primal and dual objective
  matched. The median across ten ratios of median solve times was
  1.007 (branch divided by main). Individual ratios ranged from
  0.875 to 1.047. This sample cannot rule out small timing regressions.

Use the [milestone 12 commands](milp-12.md#reproduction), substituting
the two reviewed commits. Use three seconds for the 19-model sample.
For `rail507` and `fast0507`, pass `--iterations 10000 --nodes 1
--seconds 5 --repeat 3` to the root runner. All CPU runs used f64 and
one thread. No accelerator timings are inferred from them.

## Cost of progress reporting

The [warm-start driver](control.c) solves 128 independent equalities
over 512 columns. It changes the cheapest variable in every group
at each update. After one warmup it times 100 objective edits, solves
and solution reads. With a control handle it also reads progress
after each solve and checks the reported iteration count. Both paths
check the optimal objective and primal and dual residuals.

In [seven alternating pairs](results/embedding-control-m1-pro.tsv)
using `1669142`, every timed batch used 12,800 simplex iterations.
Median CPU time was 41.563 ms without a handle and 41.404 ms with
one. The difference is within the observed variation. Concurrent
polling and cancellation latency were outside this test.

Compile as for the other C driver, replacing `benchmarks/embedding.c`
with `benchmarks/control.c` and linking with `-lm`. Run once with
the reviewed library on the loader path. The program alternates
order internally.
