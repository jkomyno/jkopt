# Browser stress probe on two MPC quadratic programs

[Raw browser reports](results/stress-browser-m1-pro.tsv) cover one sweep of
each model and backend on an Apple M1 Pro running macOS 27.2.1. Chromium
159.0.8154.6 reported `google/swiftshader` for both WebGPU requests, a
software adapter. These results say nothing about physical GPU throughput.

Only the CPU run on `lipmwalk0` completed within 40 seconds. Neither
WebGPU page returned a first solution. The CPU page for `whlipbal0` reported
the last update after its deadline, so its total includes a late result.

| WASM CPU | First solve (ms) | Median of six updates (ms) | Update range (ms) | Sum of seven solves (ms) |
| --- | ---: | ---: | ---: | ---: |
| lipmwalk0 | 345.7 | 374.6 | 227.7 to 586.4 | 2,646.1 |
| whlipbal0 | 2,403.1 | 6,790.7 | 4,765.9 to 8,287.2 | 42,311.6 |

All 14 CPU reports returned `Optimal` in `f32` with reported worst residual
at most `1e-4`. I checked each displayed objective against single-threaded
HiGHS 1.16.1 using the same QPS bytes with an `.mps` suffix, replacing the
linear cost each time. All 14 reference solves returned optimal. Maximum
relative objective difference was `1.29e-5` after rounding up. The browser
API omits primal and dual vectors, so these residuals lack an independent
check. Local builds ran concurrently. Each update changes the problem,
and there is no matching cold restart. This probe establishes neither a
device ranking nor a warm-start speedup.

[bench.html](../examples/web/bench.html) uses one session per model and
backend. Update zero solves the original problem. Updates 1 through 6
replace each original linear cost `c[j]` with
`c[j] * (1 + 0.01 sin(i (j + 1)))` for update `i`, retaining the previous
iterate. The matrix and bounds stay fixed. These are synthetic cost changes
on two [public MPC inputs](convex.tsv). Each page gets 40 seconds after
navigation commits, including initialization and preparation. A timeout is a
page-level record with no update index. A synchronous CPU solve can block
the page until after the deadline. The script retains late reports.

`elapsed_ms` includes setting costs and returning the report. `solver_s`
comes from the solver. `init_ms` measures WASM initialization after input
download. `prepare_ms` includes parsing and workspace setup. Both setup times
repeat on all rows from the same page. `wasm_bytes` is the size of WASM
linear memory at return. It excludes browser and driver allocations.

## Reproduction

Use Node 26.15.0 with Playwright 1.65.2 and its Chromium headless shell.
The replay script serves a fixed list of files on loopback. The checked-in
measurements used the existing SIMD package in `examples/web/pkg` built
before MILP work began. A fresh build uses the current source. The WASM
SHA-256 for this run was
`d4288e9673744b8e1a77026feaa1da4f1c0766d641c49af6f42ed0e9f781ac7c`.

```sh
uv run --script scripts/fetch_convex.py --suite mpc --tier 1
CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUSTFLAGS='-C target-feature=+simd128' scripts/build_web.sh
npm install --prefix .cache/browser playwright@1.65.2
.cache/browser/node_modules/.bin/playwright install chromium --only-shell
NODE_PATH="$PWD/.cache/browser/node_modules" node scripts/stress_browser.cjs > .cache/browser/results.tsv
```
