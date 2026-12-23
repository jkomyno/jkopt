import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {pathToFileURL} from "node:url";
const {createSolver, createBindings} = await import(new URL("./jkopt.mjs", pathToFileURL(process.argv[2])));

const bytes = await readFile(process.argv[2]);
const abi = await createBindings(bytes);
const source = await readFile(new URL("../../examples/demo.mps", import.meta.url));
assert.throws(() => abi.jkopt_parse(source, new Float64Array(0)), /Uint8Array/);
const length = Number(abi.jkopt_parse(source, new Uint8Array(0)));
const dest = new Uint8Array(length + 1).fill(255);
assert.equal(abi.jkopt_parse(source, dest), BigInt(length));
assert.equal(dest[length - 1], 125);
assert.equal(dest[length], 255);
const layer = [new BigUint64Array([0n, 2n]), new BigUint64Array([0n, 1n]),
  new Float64Array([1, 1]), new Float64Array([1, 1]), new Float64Array([0]), 1e-10];
assert.equal(abi.jkopt_layer_check(...layer), 0);
const batch = new Float64Array(6);
assert.equal(abi.jkopt_layer_forward(...layer, new Float64Array([-2, 0, 0, -1]),
  new Float64Array([1, 1]), batch), 0);
assert.deepEqual([...batch], [1.5, -0.5, 0, 1, -0.5, 0]);
const grad = new Float64Array(11);
assert.equal(abi.jkopt_layer_backward(...layer, batch.subarray(0, 4), batch.subarray(4),
  new Float64Array([1, 0, 0, 1]), grad), 0);
assert.deepEqual([...grad], [-0.5, 0.5, 0.5, -0.5, 0.5, 0.5, -1, 0, -0.75, -0.75, 0.25]);
const {parse, solve, sensitivity, prepare, solveAsync, verifyInfeasible} = await createSolver(bytes);
assert.throws(() => parse("ROWS\n N c\nCOLUMNS\n x missing 1\nENDATA\n"), /line 4 .*UnknownRow.*missing/);
const demo = parse(source.toString());
assert.throws(() => parse("garbage"));
assert.equal(solve(demo, {method: "milp"}).objective, -14);
const lp = {...demo, integer_columns: []};
for (const method of ["simplex", "auto", "hsd", "pdhg", "direct"]) {
  const result = solve(lp, {method, tolerance: 1e-7});
  assert.equal(result.status, "Optimal", method);
  assert.ok(Math.abs(result.objective + 14.8) < 1e-5, method);
  assert.equal(result.y.length, 2);
}
assert.throws(() => solve({...lp, col_idx: [500]}));
assert.equal(solve(lp, {method: "pdhg", iterations: 0}).status, "IterationLimit");
const qp = parse("NAME q\nROWS\n N c\nCOLUMNS\n x c -2\nQUADOBJ\n x x 2\nENDATA\n");
for (let i = 0; i < 50; i++) {
  const sol = solve(qp, {method: "direct", tolerance: 1e-8});
  assert.equal(sol.status, "Optimal");
  assert.ok(Math.abs(sol.x[0] - 1) < 1e-6);
}
const point = solve(qp, {method: "direct", tolerance: 1e-10});
const jvp = sensitivity(qp, point, "jvp", [1, 0, 0, 0]);
const vjp = sensitivity(qp, point, "vjp", [1, 0]);
assert.ok(Math.abs(jvp[0] + 0.5) < 1e-8 && Math.abs(jvp[1] - 1) < 1e-8);
assert.ok(Math.abs(vjp[0] - jvp[0]) < 1e-8);
assert.throws(() => sensitivity(qp, point, "jvp", [1]));
const box = parse("NAME box\nROWS\n N c\nCOLUMNS\n x c -2\nBOUNDS\n UP b x 3\nENDATA\n");
const cold = solve(box, {method: "simplex"});
const warm = solve(box, {method: "simplex", warm: [3]});
assert.equal(warm.objective, -6);
assert.equal(warm.basis[0], "upper");
assert.ok(warm.iterations < cold.iterations);
const updated = solve({...box, objective: [1]}, {method: "simplex", warm: [3]});
assert.equal(updated.x[0], 0);
assert.equal(updated.basis[0], "lower");
const emptyCone = {
  objective: [0], row_ptr: [0, 0, 0], col_idx: [], values: [],
  row_lower: [-Infinity, -Infinity], row_upper: [Infinity, Infinity],
  var_lower: [0], var_upper: [1], cones: [{first_row: 0, offset: [1, 2]}]
};
const infeasible = solve(emptyCone, {method: "pdhg", iterations: 512});
assert.equal(infeasible.status, "Infeasible");
assert.ok(infeasible.certificate.y[0] > 0);
console.log("Wasm SOCP, LP, MILP, QP, JVP, VJP, warm starts, invalid input and repeated solves passed");

const allocation = await readFile(new URL("../../examples/web/allocation.qps", import.meta.url), "utf8");
const session = await prepare(allocation, "cpu");
assert.throws(() => session.setObjective([1, NaN]), /finite/);
await assert.rejects(prepare(demo), /Integer/);
await assert.rejects(prepare(lp, "wgpu", {precision: "f64"}), /settings/);
await assert.rejects(session.runWithHook(0, 2, assert.fail), /column/);
const trace = [];
const report = JSON.parse(await session.runWithHook(0, 1, (k, x, y) => {
  assert.equal(k, trace.length + 1);
  trace.push([x, y]);
}));
assert.equal(report.iterations, trace.length);
assert.equal(report.status, "Optimal");
assert.ok(Math.abs(trace.at(-1)[0] - 0.25) < 1e-3);
assert.equal(JSON.parse(await session.runWithHook(0, 1, assert.fail)).iterations, 0);
session.setObjective([-2, -1]);
assert.deepEqual([...session.objective()], [-1, -2]);
let nested;
const stop = JSON.parse(await session.runWithHook(0, 1, () => {
  nested = assert.rejects(session.runJson(), /busy/);
  return false;
}));
await nested;
assert.equal(stop.status, "Interrupted");
assert.equal(stop.iterations, 1);
const userError = new Error("User callback");
await assert.rejects(session.runWithHook(0, 1, () => { throw userError; }), e => e === userError);
assert.ok(Math.abs((await session.solve()).x[0] - 0.75) < 1e-3);
session.free();
await assert.rejects(session.run(), /freed/);
assert.equal((await solveAsync(lp, {timeLimit: 0})).status, "TimeLimit");
assert.equal((await solveAsync(lp, {signal: AbortSignal.abort()})).status, "Interrupted");
assert.equal((await solveAsync(lp, {iterations: 1})).status, "IterationLimit");
assert.equal((await solveAsync(emptyCone, {iterations: 100, checkEvery: 1})).status, "Infeasible");
console.log("Wasm sessions, CPU hooks, updates, cancellation and time limits passed");

const contradiction = {objective: [0], row_ptr: [0, 1, 2], col_idx: [0, 0], values: [1, 1],
  row_lower: [1, -Infinity], row_upper: [Infinity, 0], var_lower: [-Infinity], var_upper: [Infinity]};
assert.equal(verifyInfeasible(contradiction, solve(contradiction).certificate.y), true);
assert.equal(verifyInfeasible(contradiction, [-1, 1]), false);
assert.equal(verifyInfeasible(contradiction, []), false);
const third = solve({objective: [0, -1], row_ptr: [0, 1], col_idx: [0], values: [3],
  row_lower: [1], row_upper: [1], var_lower: [0, 0], var_upper: [1, Infinity]}, {method: "hsd"});
assert.equal(third.status, "Unbounded");
assert.equal(third.certificate.denominator, 3);
assert.equal(third.certificate.numerators[0], 1);
assert.equal(third.certificate.feasible[0], 1 / 3);
assert.equal(third.basis, undefined);
const wide = solve({objective: [0, 0, -1], row_ptr: [0, 1, 2], col_idx: [0, 1],
  values: [100000007, 100000037], row_lower: [1, 1], row_upper: [1, 1],
  var_lower: [0, 0, 0], var_upper: [1, 1, Infinity]}, {method: "simplex"});
assert.equal(wide.status, "Unbounded");
assert.equal(wide.certificate.denominator, 10000004400000259n);
assert.deepEqual(wide.certificate.numerators, [100000037n, 100000007n, 0n]);
assert.deepEqual(wide.certificate.direction, [0n, 0n, 1n]);
