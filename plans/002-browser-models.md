# Prevent silent relaxation of browser uploads

P1 · Correctness · S · Low risk · No dependencies · Base `4882d6a` plus local solver changes, 2026-12-20

## Why and current state

The binary fixture in `tests/milp_cli.rs:6-37` has integer optimum 0 and
relaxed optimum −0.5. The CLI requires explicit relaxation at
`src/main.rs:179-187`. Browser preparation at `examples/web.rs:94-106`
calls `Solver::new_async(&model.problem, settings).await?` and discards
`integer_columns` and `indicators`. The latter carry restrictions whose
bounds are absent from the continuous rows (`src/mps.rs:11-16,31-45`).
Both browser entry points depend on preparation.

## Scope and Git

Change only `examples/web.rs`, `examples/web/bench.html` and a browser
regression fixture under `examples/web/`. Rust uses typed errors and
the browser converts them to `JsError` as in the unknown-device branch
at line 98. No parser changes, MILP backend, implicit opt-in or changes to
the continuous output format. Preserve unrelated work. No commits or pushes.

## Steps and tests

1. Run `mise exec -- cargo test --locked --test milp_cli`. Expect the
   deliberate relaxation test to pass. Use its inline MPS text and the
   indicator fixture in `src/mps.rs:929`. Add browser checks using
   `prepare` and `solve` on CPU, following the module initialization in
   `examples/web/index.html:9-18`. Build with `mise run build-web`.
   Confirm the rejection test catches today's unintended success.
2. Reject either restriction after parsing, before allocating a backend.
   Direct users to the CLI MILP path. Run `mise run check-web && mise run build-web`.
   Both must exit zero. Serve via
   `portless run sh -c 'python3 -m http.server "$PORT" --directory examples/web'`.
   Run both fixtures on CPU and request WebGPU as well. Require the same
   model error before device selection, even without an adapter.
3. Solve `allocation.qps` twice on CPU, including a cost update. Expect
   finite objective and no model error. Run `mise run check` and expect
   exit zero. Keep the fixture runnable separately from timed trials.

## Done and stop conditions

- [ ] Both restricted models fail via both entry points. A continuous QP succeeds.
- [ ] All commands above and `git diff --check` pass. Update `plans/README.md`.

Stop if callers rely on an undocumented automatic relaxation, if the model
representation changed, or if a new API or dependency is required. Record
any missing browser validation. Keep future restrictions at the same
preparation boundary so one-shot and persistent sessions remain consistent.

## Local evidence

The existing December 19 Wasm artifact returned `Optimal` with objective
−0.4999745065 after 36 steps in Bun on CPU. This is a reproduction on an
older generated artifact. Rebuild before accepting a fix. From the root
this command should reject with a model error after the change.

```sh
mise exec -- bun -e '
import {initSync, prepare} from "./examples/web/pkg/web.js"
initSync({module: await Bun.file("examples/web/pkg/web_bg.wasm").arrayBuffer()})
let s=await prepare("NAME binary\nROWS\n N cost\n L cap\nCOLUMNS\n x cost -1 cap 2\n y cap 1\nRHS\n rhs cap 1\nBOUNDS\n BV b x\n UP b y 1\nENDATA\n","cpu")
console.log(await s.runJson())
s.free()
'
```
