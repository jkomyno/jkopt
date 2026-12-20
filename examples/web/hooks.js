// Run with mise exec -- bun examples/web/hooks.js [path-to-disabled-pkg].
import { strict as assert } from "node:assert";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

async function load(path) {
  const lib = await import(pathToFileURL(resolve(path, "web.js")).href);
  lib.initSync({module: await Bun.file(resolve(path, "web_bg.wasm")).arrayBuffer()});
  return lib;
}

const enabled = await load("examples/web/pkg");
const disabled = process.argv[2] && await load(process.argv[2]);
const qp = await Bun.file("examples/web/allocation.qps").text();
const session = await enabled.prepare(qp, "cpu");
const trace = [];
const result = JSON.parse(await session.runWithHook(0, 1, (step, x, y) => {
  assert.equal(step, trace.length + 1);
  assert(Number.isFinite(x) && Number.isFinite(y));
  trace.push([x, y]);
}));
assert.equal(result.status, "Optimal");
assert.equal(trace.length, result.iterations);
assert(Math.abs(trace.at(-1)[0] - 0.25) < 0.001);
assert(Math.abs(trace.at(-1)[1] - 0.75) < 0.001);
assert.equal(JSON.parse(await session.runWithHook(0, 1, assert.fail)).iterations, 0);
await assert.rejects(session.runWithHook(0, 2, assert.fail), /column/);
session.setObjective([-2, -1]);
const stopped = JSON.parse(await session.runWithHook(0, 1, () => false));
assert.equal(stopped.status, "Interrupted");
assert.equal(stopped.iterations, 1);
const thrown = new Error("tutorial callback");
await assert.rejects(session.runWithHook(0, 1, () => { throw thrown; }), e => e === thrown);
let nested;
await session.runWithHook(0, 1, () => {
  nested = assert.rejects(session.runJson());
  return false;
});
await nested;
assert.equal(JSON.parse(await session.runJson()).status, "Optimal");
session.free();

function sparse(n) {
  const rows = Array.from({length: n}, (_, i) => ` G r${i}`);
  const columns = rows.map((_, i) => ` x${i} cost 1 r${i} 2\n x${i} r${(i+1)%n} 1`);
  const rhs = rows.map((_, i) => ` b r${i} ${1 + (i%3)}`);
  return ["NAME ring","ROWS"," N cost", ...rows,"COLUMNS",...columns,"RHS",...rhs,"ENDATA"].join("\n");
}

for (const [model, text] of [["allocation",qp],["ring",sparse(300)]]) {
  const modes = disabled ? ["disabled","idle","counter","buffer"] : ["idle","counter","buffer"];
  const solveTimes = Object.fromEntries(modes.map(m => [m, []]));
  const samples = Object.fromEntries(modes.map(m => [m, []]));
  let reference;
  for (let r = 0; r < 30; r++) {
    for (let j = 0; j < modes.length; j++) {
      const mode = modes[(j+r)%modes.length];
      const lib = mode === "disabled" ? disabled : enabled;
      const s = await lib.prepare(text,"cpu");
      if (mode === "disabled") assert.equal(s.runWithHook, undefined);
      const points = mode === "buffer" ? new Float64Array(2 * reference.iterations) : null;
      let count = 0;
      const callback = points ? (i,x,y) => {
        points[count*2]=x;
        points[count*2+1]=y;
        count++;
      } : () => { count++; };
      const start = performance.now();
      const raw = mode === "counter" || points ? await s.runWithHook(0,1,callback) : await s.runJson();
      const us = (performance.now()-start)*1000;
      s.free();
      const { solve_ms, ...answer } = JSON.parse(raw);
      reference ??= answer;
      assert.deepEqual(answer,reference);
      assert.equal(answer.status,"Optimal");
      assert.equal(count, mode === "counter" || points ? answer.iterations : 0);
      if (r >= 5) {
        solveTimes[mode].push(solve_ms * 1000);
        samples[mode].push(us);
      }
    }
  }
  for (const [mode, times] of Object.entries(samples)) {
    times.sort((a,b)=>a-b);
    console.log(JSON.stringify({model, mode, iterations:reference.iterations, solve_us:solveTimes[mode].sort((a,b)=>a-b)[12], median_us:times[12],p95_us:times[23]}));
  }
}
