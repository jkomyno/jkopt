// Run with mise exec -- bun examples/web/models.js after mise run build-web.
import { strict as assert } from "node:assert";
import { initSync, prepare, solve } from "./pkg/web.js";

initSync({module: await Bun.file("examples/web/pkg/web_bg.wasm").arrayBuffer()});

// Binary optimum 0, continuous optimum -0.5.
const binary = `NAME binary
ROWS
 N cost
 L cap
COLUMNS
 x cost -1 cap 2
 y cap 1
RHS
 rhs cap 1
BOUNDS
 BV b x
 UP b y 1
ENDATA
`;
const indicator = binary.replace("ENDATA", "INDICATORS\n IF cap x 1\nENDATA");

for (const device of ["cpu", "wgpu"]) {
  for (const run of [prepare, solve]) {
    await assert.rejects(run(binary, device), /integer columns.*--method milp/);
    await assert.rejects(run(indicator, device), /indicator rows.*--method milp/);
  }
}
const qp = await Bun.file("examples/web/allocation.qps").text();
const session = await prepare(qp,"cpu");
try {
  assert.equal(JSON.parse(await session.runJson()).status,"Optimal");
  session.setObjective([-2,-1]);
  assert.equal(JSON.parse(await session.runJson()).status,"Optimal");
} finally {
  session.free();
}
