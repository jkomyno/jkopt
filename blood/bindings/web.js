// Compatibility entry for examples/web. Each prepared session has independent
// data, GPU buffers and warm starts, sharing only the synchronous Wasm exports.
import {createSolverSync} from "./jkopt.mjs";

let solver;

/** Initialize from complete Wasm bytes or an already compiled module. */
export function initSync(input) {
  if (!solver) solver = createSolverSync(input?.module ?? input);
  return {memory: solver.memory};
}

/** Initialize using web_bg.wasm in this directory, or an explicit source. */
export default async function init(input) {
  if (solver) return {memory: solver.memory};
  let source = await (input?.module_or_path ?? input ?? new URL("./web_bg.wasm", import.meta.url));
  if (typeof source === "string" || source instanceof URL || source instanceof Request)
    source = await fetch(source);
  if (source instanceof Response) {
    if (!source.ok) throw new Error("Cannot load web_bg.wasm: " + source.status);
    source = await source.arrayBuffer();
  }
  return initSync(source);
}

/** Parse a continuous model and allocate its f32 PDHG workspace. */
export async function prepare(text, device) {
  if (!solver) throw new Error("Call init() before prepare()");
  return solver.prepare(text, device);
}

/** Solve once and release any device buffers on both success and failure. */
export async function solve(text, device) {
  const session = await prepare(text, device);
  try { return await session.run(); }
  finally { session.free(); }
}
