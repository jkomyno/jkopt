# Observing PDHG in Rust and WebAssembly

Enable `--features hooks` for `Solver::solve_with_hook` and
`solve_with_hook_async`. The callback receives a one-based step number and
a borrowed primal slice in original units. It is local to one solve.
Return false to interrupt with the last evaluated point. An already
optimal start emits nothing. CPU engines emit each projected update.
Accelerators report only completed batches already read by the solver.
The trace omits any polishing and simplex fallback. A point can be infeasible.
Observation preserves check and restart cadence, and consumes wall time.

## Run the tutorial

```sh
JKOPT_HOOKS=1 mise run build-web
portless run --name jkopt-trace sh -c 'python3 -m http.server "$PORT" --bind 127.0.0.1 --directory examples/web'
```

Open `/trace.html` at the printed HTTP address. Chrome blocks module
imports on `file://`. The [production example](../examples/web/trace.html)
compares the Wasm trace against plain PDHG, its running mean and Halpern
PDHG. The references use equations 3 and 4 from
[Lu and Yang](https://arxiv.org/html/2407.16144v2#S2) adapted to inequality
constraints. The plot counts updates, with different scaling and stopping
rules. Run `mise exec -- bun test examples/web/production.test.js` to check
the three optima. The original QP is at [budget.html](../examples/web/budget.html).

Each tutorial buffers two coordinates during a solve. For a
prepared session, pass two zero-based column indices and a synchronous
function. A thrown exception rejects the promise. Do not call the same
session from its callback. The plain build omits this method.

```js
const result = JSON.parse(await session.runWithHook(0, 1, (step, x, y) => {
  samples[2 * step - 2] = x;
  samples[2 * step - 1] = y;
}));
```

## Reproduce the comparison

```sh
mise run build-web
baseline=$(mktemp -d)
cp -R examples/web/pkg/. "$baseline"
JKOPT_HOOKS=1 mise run build-web
mise exec -- bun examples/web/hooks.js "$baseline"
mise exec -- cargo test --locked --features hooks --test solver --test conic
```

The [runner](../examples/web/hooks.js) rotates four modes, discards five
warmups and measures 25 trials with fresh sessions. Every status, objective,
residual, iteration and restart count must match. It tests cancellation,
exceptions, reentry, session reuse and a zero-step warm solve. Rust tests
compare the trace to independently truncated solves. The two workloads
are the budget tutorial QP and a generated sparse LP with 300 columns.

| CPU Wasm, median µs | Steps | Feature absent | Enabled, idle | Counter | Preallocated playback |
| --- | ---: | ---: | ---: | ---: | ---: |
| QP solver | 68 | 29.63 | 22.71 | 30.21 | 27.04 |
| LP solver | 27 | 251.88 | 221.00 | 237.08 | 232.58 |
| QP JS call | 68 | 1764 | 1527 | 1796 | 1767 |
| LP JS call | 27 | 1898 | 1716 | 1987 | 1959 |

[Raw medians and p95](results/iteration-observation.jsonl) from Bun 1.4.5
on an M1 Pro. Solver times include callbacks. JS times include the async
binding and final JSON serialization, excluding setup, parsing the result
and rendering. Different builds and JIT warmup make small timing differences
noisy. Compare enabled modes within the same build. The callback passes
numbers directly across Wasm. No per-step JSON, array allocation or extra
GPU readback is needed. Restoring the borrowed slice costs linear work in
the number of columns. No real GPU timing was collected.
