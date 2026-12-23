# jkopt in Blood

For a language comparison, start with the [matched CPU study](reference/README.md).
It uses a separate build that follows the Rust algorithms and checks numerical
states before timing. The CLI and bindings described below use the broader
experimental implementation. Its algorithms differ from the release.

This development build runs the solver in Blood. It has no Rust solver fallback.
[Measurements and coverage](RESULTS.md) compare it with jkopt 0.1.3. Keep the
release for deployments that require a verified replacement.

## Build and verify

Run from the repository root. The mise tasks pin
[Blood 0.0.19](https://github.com/anomalyco/blood/releases/tag/v0.0.19).
The tested host was macOS 27.3 on an Apple M5 Pro.

```sh
mise run check-blood
blood/jkopt solve examples/demo.mps --relax --method simplex
blood/jkopt solve examples/demo.mps --method milp --search-stats
blood/jkopt solve examples/demo.mps --relax --device metal --precision f32
mise run check-blood-cli
mise run check-blood-bindings
mise run check-blood-clients
mise run check-blood-lean
mise run check-blood-wgpu
mise run check-blood-web
mise run package-blood-macos
```

The demo LP objective is −14.8 and the integer optimum is −14. Use
`--solution FILE` to create a named primal TSV. An existing file is preserved.
The CLI returns 0 for an optimal solution, 1 for another solver status and 2
for an invalid request or I/O error. The CPU path loads no GPU framework.

Native wgpu uses the driver and runtime beside the executable. The build task
extracts wgpu-native 29.0.1.1 from wgpu 0.33.0. Use `--device wgpu --precision f32`
for PDHG. For a supported fixed-charge path use `--method milp --device wgpu`
with the default f64 settings. Its dynamic program uses integer arithmetic.
On macOS `--device metal --precision f32` also supports LP iteration.

On a host with CUDA 12 and NVIDIA hardware, run `mise run check-blood-cuda`.
With NCCL installed and at least two GPUs, run
`JKOPT_NCCL=1 mise run check-blood-cuda` to include both grid orientations.
CUDA execution was unavailable on the test host.

The native tests use release mode with guards. The package also exports
library functions for clients outside the CLI, so [lint configuration](blood-lint.json)
permits public exports without a CLI caller. All other Blood lints run.
The [Lean check](check_answers.py) replays four Blood CLI answers covering
an LP, two QPs and a MILP. It does not certify the other benchmark points.

### Other release targets

On macOS arm64, `mise run check-blood-targets` writes five CLI executables to
`.cache/blood-port/cross/<target>/`. The [cross-build check](bindings/cross.py)
uses Blood's LLVM output. For Intel macOS it merges the modules before
code generation so Mach-O can resolve references between modules.
Linux uses Clang and Zig's glibc 2.31 sysroot. Windows uses Blood's MSVC
target IR with the MinGW runtime and its synchronization import library.
The optional Windows loader resolves driver DLLs beside the host module.
The check links the CLIs only. To run both Linux builds on a local Docker
Engine that supports linux/arm64 and linux/amd64, pass its Unix socket to
the [Linux replay](check_linux.py). This example uses OrbStack.

```sh
mise exec -- uv run --python 3.12 blood/check_linux.py "$HOME/.orbstack/run/docker.sock"
```

The replay uses a pinned Debian Bookworm image and mounts a temporary
directory with the binary and test inputs. Each container runs without
network access. The host checks CLI output and the full solution of each
of the 200 benchmark models. The cross-builds do not include GPU drivers.

## Native Blood sessions

[Solver](solver.blood) takes ownership of a continuous model. Its CPU
constructors return `.None` if the method, model or settings are incompatible.
The following example uses the package's minimization convention.

```blood
let p = Problem {
    c: [-1.0], lower: [0.0], upper: [10.0],
    a: Csr { ptr: [0, 1], col: [0], val: [1.0] },
    row_lower: [0.0], row_upper: [2.0],
}
let .Some(s) = Solver.new_simplex(move p, Settings {}) else { assert false; return }
assert s.solve().x[0] == 2.0
assert s.set_row_bounds([0.0], [3.0])
let next = s.solve()
assert next.status == "Optimal" && next.x[0] == 3.0 && next.iterations == 0
```

Use `new_lp`, `new_qp` or `new_socp` to check a model family, or select
`new` for PDHG, `new_hsd` for homogeneous LP iteration and `new_direct`
for cached ADMM. PDHG supports `solve_with_hook`. On an LP, `crossover`
switches to simplex. The [examples](solver_tests.blood) exercise rejected
edits, cancellation and repeated solves. The session is single-threaded.
Parallel PDHG and device execution have separate entry points.

## Bindings

`mise run build-blood-bindings` creates the following files under
`.cache/blood-port/dist/`. Blood compiles the numerical code into each target.
The native library uses a [C helper](bindings/handles.c) for atomic progress
and cancellation and thread-local error storage. The optional Metal driver uses
[Objective-C](bindings/metal.m) to submit the [shader](metal.blood).

| Client | Files and interface |
| --- | --- |
| C and C++ | Use `jkopt.h` from the release for the 28 public functions. Link `libjkopt.a` or the shared library in `python/jkopt/`. The compiler also emits `blood.h` for the low-level ABI and runtime. Use one header per translation unit. |
| Python | Put the output's `python/` on PYTHONPATH. The existing public jkopt modules use [a Python adapter](bindings/_native.py) and the Blood shared library. The [Blood generator](bindings/generator/main.blood) writes 19 named wrappers in `_abi.py` from the compiled signatures. [The ctypes helper](bindings/_buffers.py) checks NumPy buffers before borrowing memory. No Rust Python extension is copied. |
| JavaScript | Ship `jkopt.wasm`, `jkopt.mjs` and the generated `abi.mjs` together. Use `createSolver(bytes)` for the model API or `createBindings(bytes)` for the 15 generated functions taking typed arrays. The adapter copies results out and frees each temporary buffer. [Node tests](bindings/test.mjs) cover LP, QP, MILP, SOCP, JVP, VJP, layer gradients, warm starts and invalid requests. |

For the release browser example copy `web.js` and `web_bg.wasm` together.
The module interface also provides `solveAsync` and repeated sessions. Keep
`webgpu.mjs` and `web-worker.mjs` beside `jkopt.mjs` for browser GPU and worker
support. Chrome tests exercise the browser adapter, model edits, cancellation,
and conic and linear certificates.

`mise run package-blood-macos` creates a local arm64 archive and a Python wheel
in `.cache/blood-port/`. To try the wheel in an isolated Python environment run

```sh
mise exec -- uv run --no-project --python 3.12 \
  --with .cache/blood-port/jkopt-0.1.3+blood-py3-none-macosx_15_0_arm64.whl \
  python blood/bindings/test_gpu.py wgpu
```

Use the [existing C example](../capi/tests/smoke.c) for ownership and error
handling. Release each handle using its matching free function. For deterministic
runtime cleanup, call `blood_thread_leave()` on each foreign thread after
its last call. See [the repeated C test](bindings/repeat.c). The generated
header specifies the borrowed buffer and aliasing rules. A native control
argument must be a live control handle or null.

```sh
export PYTHONPATH="$PWD/.cache/blood-port/dist/python"
mise exec -- uv run --no-project --python 3.12 --with numpy python - <<'PY'
from pathlib import Path
import jkopt
model = jkopt.parse_mps(Path("examples/demo.mps").read_text())
print(model.solve_milp().incumbent.objective)
PY
```

```js
import {createSolver} from "./jkopt.mjs";
const bytes = await (await fetch("./jkopt.wasm")).arrayBuffer();
const solver = await createSolver(bytes);
const model = solver.parse(await (await fetch("./demo.mps")).text());
console.log(solver.solve(model, {method: "milp"}).objective);
```

### Certificates

For an infeasible LP, call `solution.certificate.verify(problem)` in Python
or `solver.verifyInfeasible(model, result.certificate.y)` in JavaScript.
The verifier checks implied bounds when the original variable bounds alone
do not establish strict separation. For an unbounded LP the feasible point
can require a common denominator. In that case the certificate carries
`numerators` and `denominator` alongside the rounded `feasible` vector and
the improving `direction`. [Rational replay](rational.blood) checks each
product and sum against the signed 128-bit range. As in 0.1.3, the LP data
for this proof must be integral and have magnitude at most 2^53.
Blood first tries continued fractions, then fraction-free elimination on
up to 256 coordinates. It checks every proposed proof on the original LP.

For large integers the Python binding returns arrays of Python integers
and Wasm returns arrays of JavaScript `BigInt` values. Use those integers
for exact calculations. The `feasible` vector is a floating-point estimate.
Low-level array callers should reserve `14 + n + m + max(8*n + 4, n + m)`
doubles for LPs. Tag 4 in entry 12 encodes the denominator, numerators
and direction after the primal and dual vectors. Each integer occupies four
little-endian 32-bit words with a signed high word. Tag 3 retains the
compact encoding for small integers.

## Implementation and limits

| Area | Implementation | Limits and differences |
| --- | --- | --- |
| LP | Two-phase simplex, [revised simplex](revised.blood) with [sparse LU and updates](revised_factor.blood), warm bases, crossover, presolve, a bounded [predictor-corrector trial](interior.blood), HSD and checked rays | Automatic selection, scaling, presolve and pricing can change basis availability, pivot counts and outcomes under limits. Simplex factors allow 8,388,608 entries. The augmented LDLᵀ factor allows 16,777,216. |
| QP and conic | f32/f64 PDHG, [reflected splitting](split.blood), sparse LDLᵀ ADMM, [convex regression](regression.blood), [interior refinement](interior.blood), [supporting planes](polish.blood), conic witnesses and original-unit checks | Automatic selection tries interior steps before ADMM on eligible QPs. Late recovery has a 4,096 combined row and column limit. Host polishing handles small LPs and linear-cost cones up to 256 combined rows and columns. GPU timing includes host work. |
| MILP | [Integer propagation](milp_domains.blood), [parallel branching](branching.blood), sibling probes, MIR and conflict cuts, node budgets, indicators, flow, packing and assignment paths | Search heuristics and specialized reductions differ from the release. Tree size, root bound, incumbent and progress under a limit may differ. Native GPU MILP accepts recognized fixed-charge paths only. |
| Sessions and derivatives | Simplex and direct factor reuse, data edits, CPU hooks, active-set sensitivity, batched quadratic layer, callback SQP | Dense BFGS uses quadratic storage after the initial identity. Supply convex quadratic objectives. The browser worker moves a solve off the main thread. |
| Embedded | [Caller-owned sparse f32 and f64 buffers](embedded_sparse.blood), no-allocation tests, device callback and checked fallback | Validation runs at runtime. The legacy fixed-size API remains available. Microcontroller execution is unverified. |
| Distribution | Local CLI, C and C++ libraries, Python wheel, Wasm, WebGPU and workers | Tested the macOS arm64 bundle and both Linux CLIs locally. Windows and Intel macOS linked only. CUDA, multi-GPU and non-macOS native bindings still need runtime checks. |

The supported operations and passing examples do not establish full parity
for all inputs. In particular, errors, timeouts, automatic method selection
and numerical behavior near tolerances can differ.
