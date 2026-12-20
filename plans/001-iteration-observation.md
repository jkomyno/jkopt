# Measure iteration observation for browser tutorials

P1 · Direction spike · M · Medium risk · No dependencies · Base `4882d6a` plus local solver changes, 2026-12-20

## Why this matters

A tutorial should show how a point moves without changing the optimization
trajectory. The first decision is which data the lesson needs. An iteration
number, two projected coordinates and the entire verified KKT state have
different costs. This plan gathers evidence before choosing a public interface.

## Current state

- `examples/web.rs:43-67,93-106` prepares one f32 PDHG session and formats
  a final report with `let r = self.solver.solve_async().await;`.
  On CPU the future can finish on the first poll (`src/pdlp/mod.rs:861-866`).
  Calling JavaScript during that poll does not give the browser a paint opportunity.
- `src/pdlp/control.rs:104-129,172-180` publishes relaxed atomic snapshots.
  `src/pdlp/mod.rs:1292,1361-1422` batches updates and may pair the first
  step with the next batch. Changing check frequency changes restart decisions.
- `src/pdlp/engine.rs:203-217,493-496` writes the reflected state every step.
  Only recorded steps save the projected candidate. The same batch pattern
  appears at `src/pdlp/conic.rs:198-217`. Both store corrections. Original
  coordinates require scaling, cone transforms and center addition
  (`src/pdlp/mod.rs:1610-1640`). Movement, residual and iteration are distinct.
- `src/pdlp/gpu.rs:890-935,976-1013` already waits for device data at
  checkpoints. Extra host waits would undermine GPU batching.

## Scope and Git

For an approved experiment only, touch `src/pdlp/{engine,conic,mod}.rs`,
`examples/web.rs`, `examples/web/bench.html`, `tests/solver.rs` and
`benchmarks/iteration-observation.md`. Keep the experiment private.
No stable API, new dependencies, unsafe code, new GPU reads, worker-pool
callbacks, settings changes, Python/C changes or promises for other methods.
Keep pre-existing work. No commits or publication without authorization.

## Steps and tests

1. Confirm baseline with `git rev-parse --short HEAD`, `mise run check-web`
   and `mise run build-web`. Expect the base above, successful lint and
   `examples/web/pkg/web.js`. Capture a release baseline before instrumentation.
   Use `portless run sh -c 'python3 -m http.server "$PORT" --directory examples/web'` with
   the assigned port passed to the server, or the existing `mise run bench-site`
   when testing its prepared session. Record browser, machine and configuration.
2. Follow `tests/solver.rs:260-279` for deterministic, iteration-limited
   comparisons on planted LPs and use a small QP from `tests/conic.rs` or
   `examples/web/allocation.qps`. Compare unobserved, counter only, two
   selected original coordinates and buffered playback. Preserve original
   batch boundaries and run callbacks on the owning thread after a complete
   update. Do not mark an unmeasured residual as fresh. Compare selected
   coordinates with an independent recorded candidate on the same step.
   Run `mise exec -- cargo test --locked --test solver` and
   `mise exec -- cargo test --locked --test conic`. Expect identical final
   vectors, statuses, iterations and restart counts with fixed limits and
   no wall deadline. Cover a zero-step warm solve, one-step limit, restart,
   last partial batch and repeated solve. Require zero callbacks for zero
   steps and exactly one per completed step in CPU per-step trials.
3. Exercise the Wasm boundary using a runtime-supplied JavaScript function
   in a disposable benchmark. Compare empty, numeric counter, preallocated
   trace and sampled playback. Include a throwing callback, reentry attempt,
   cancellation and session reuse. Never retain a view across memory growth
   or let failures look like an optimal solve. Keep rendering and formatting
   outside the timed hot loop. Run `mise run build-web` and load
   `bench.html` on CPU. Require no uncaught exceptions, explicit failure
   outcomes, matching trace lengths and a successful subsequent fresh solve.
4. Alternate baseline and instrumented builds over at least 20 paired runs
   after warmup. Use a small tutorial and a larger sparse LP. Record preparation
   separately, solve median and p95, time per completed step, callbacks,
   allocations and bytes copied. Count device readbacks if a GPU is available.
   Compare the disabled build against baseline noise and report overhead for
   each enabled mode. A GPU checkpoint is never counted as a single step.
   Run `mise run check && mise run check-web` and require exit zero.
   If a change touches answer exports also run `mise run check-lean`.

## Done criteria and stop conditions

- [ ] Native parity tests pass and browser counts match completed updates.
- [ ] Report includes paired samples, disabled cost and failures. No extra
      per-step allocation or device readback on the disabled path.
- [ ] `git diff --check` passes. Update this plan's status in `plans/README.md`.

Stop on source drift affecting these assumptions, an unmeasurable baseline,
changed convergence, a required public API choice or an out-of-scope edit.
Record missing hardware as unmeasured. Keep the experiment out of production
until the observation semantics and benchmark budget have been agreed.

## Maintenance

Keep the parity cases beside the iteration-limit tests. Re-run them after
changes to scaling, batching or restart policy. Keep wall-time cancellation
separate from deterministic iteration parity.

## Preliminary boundary measurement

On the Apple M1 Pro host, Bun 1.4.5 measured a median incremental **4.75 ns**
per call (range 4.61–4.91 ns) for one i32 and two f64 arguments. The
import increments a counter and sums its arguments. The control loop
retains the integer checksum. The difference includes argument conversion.
This is a synthetic measurement in JavaScriptCore, excluding jkopt, binding
glue, coordinate recovery, memory growth, DOM painting and browser scheduling.
It cannot set a solver overhead budget. To reproduce, run this from the
repository root. The Wasm module exists only in memory.

```sh
mise exec -- bun -e '
// Wasm loops use the same summation. The observed loop calls JS with (i, i, i).
const section=(id,data)=>[id,data.length,...data]
const signature=[2,96,3,127,124,124,0,96,1,127,1,127]
const fn=(watch)=>{
 const call=watch?[32,0,32,0,183,32,0,183,16,0]:[]
 const body=[1,1,127,3,64,32,1,32,0,106,33,1,...call,32,0,65,1,107,34,0,13,0,11,32,1,11]
 return [body.length,...body]
}
const bytes=Uint8Array.from([0,97,115,109,1,0,0,0,...section(1,signature),...section(2,[1,1,109,1,102,0,0]),...section(3,[2,1,1]),...section(7,[2,1,97,0,1,1,98,0,2]),...section(10,[2,...fn(false),...fn(true)])])
let count=0,last=0
const {instance:{exports:{a,b}}}=await WebAssembly.instantiate(bytes,{m:{f:(i,x,y)=>{count++;last=i+x+y}}})
const n=1000000,t=f=>{const s=performance.now();if(f(n)!==((n*(n+1)/2)|0))throw Error();return (performance.now()-s)*1e6/n}
let pairs=[]
for(let i=0;i<30;i++) {
 const [off,on]=i%2?[t(a),t(b)]:[t(b),t(a)].reverse()
 if(i>=5)pairs.push(on-off)
}
if(count!==n*30||last!==3)throw Error()
console.log(Bun.version, pairs.sort((a,b)=>a-b)[12],pairs[0],pairs[24])
'
```
