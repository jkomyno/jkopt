import {bind} from "./abi.mjs";

// The same module runs in browsers and Node. Each invocation owns its scratch
// buffers until the result has been copied out of WebAssembly linear memory.
const methods = ["auto", "pdhg", "simplex", "direct", "hsd", "milp"];
const statuses = ["Optimal", "Infeasible", "Unbounded", "IterationLimit",
  "TimeLimit", "NodeLimit", "Interrupted", "NumericalError", "OtherError"];
const indices = values => BigUint64Array.from(values, v => {
  if (!Number.isSafeInteger(v) || v < 0) throw new RangeError("Invalid index or limit");
  return BigInt(v);
});
const doubles = values => Float64Array.from(values, Number);

/** Bind the generated array functions to a fresh Wasm instance.
 * Pass typed arrays for slices, including outputs. Return values are status
 * codes or byte counts as bigints. jkopt_read_model returns a negative count
 * when its output is a diagnostic.
 */
export async function createBindings(bytes) {
  return bindings(new WebAssembly.Instance(await moduleOf(bytes), {}));
}

async function moduleOf(bytes) {
  return bytes instanceof WebAssembly.Module ? bytes : WebAssembly.compile(bytes);
}

function bindings(instance) {
  const e = instance.exports;
  e.__wasm_call_ctors?.();
  const types = {f64: Float64Array, u64: BigUint64Array, u8: Uint8Array};
  return bind(e, (fn, kinds, values) => {
    const buffers = [], args = [], outputs = [];
    try {
      for (const [i, kind] of kinds.entries()) {
        const value = values[i];
        if (kind === "scalar") {
          if (typeof value !== "number") throw new TypeError("Expected number");
          args.push(value);
          continue;
        }
        const output = kind.startsWith("out_");
        const Type = types[output ? kind.slice(4) : kind];
        if (!(value instanceof Type)) throw new TypeError("Expected " + Type.name);
        const n = value.byteLength;
        if (n > 0xffffffff) throw new RangeError("Buffer exceeds wasm32 address space");
        const address = n ? e.blood_alloc(n, 16) >>> 0 : 0;
        if (n && !address) throw new RangeError("Out of WebAssembly memory");
        if (n) buffers.push([address, n]);
        args.push(address, value.length);
        if (output) outputs.push([value, address, Type]);
        else new Type(e.memory.buffer, address, value.length).set(value);
      }
      const result = fn(...args);
      // The call can grow memory, invalidating all earlier Wasm views.
      for (const [array, address, Type] of outputs) {
        if (result === 0) array.set(new Type(e.memory.buffer, address, array.length));
        // Only read_model writes diagnostic bytes on a negative return.
        const count = fn === e.jkopt_read_model && result < 0n ? -result : result;
        if (typeof count === "bigint" && count > 0n && count <= BigInt(array.length))
          array.set(new Type(e.memory.buffer, address, Number(count)));
      }
      return result;
    } finally {
      for (const [address, size] of buffers.reverse()) e.blood_free(address, size);
    }
  });
}

/** Instantiate a Blood jkopt module from the bytes of jkopt.wasm. */
export async function createSolver(bytes) {
  return solverFor(await moduleOf(bytes));
}

function solverFor(module) {
  const instance = new WebAssembly.Instance(module, {});
  const e = bindings(instance);

  /** Parse an MPS or QPS string. Bounds may be infinite. */
  function parse(text) {
    const input = new TextEncoder().encode(text);
    const size = Number(e.jkopt_read_model(input, 0, new Uint8Array()));
    const out = new Uint8Array(Math.abs(size));
    if (Number(e.jkopt_read_model(input, 0, out)) !== size) throw new Error("Parse failed");
    if (size < 0) throw new TypeError("Invalid MPS or QPS at " + new TextDecoder().decode(out));
    const model = JSON.parse(new TextDecoder().decode(out));
    const bound = v => v === "inf" ? Infinity : v === "-inf" ? -Infinity : v;
    for (const key of ["row_lower", "row_upper", "var_lower", "var_upper"]) {
      model[key] = model[key].map(bound);
    }
    model.indicators = model.indicators.map(rule => rule.map(bound));
    return model;
  }

  /** Check strict separation for a continuous LP or linear-cost cone model. */
  function verifyInfeasible(p, y) {
    if (p.q_values?.length || p.integer_columns?.length || p.indicators?.length ||
        p.objective.length !== p.var_lower.length) return false;
    return e.jkopt_verify_infeasible(indices(p.row_ptr), indices(p.col_idx), doubles(p.values),
      doubles(p.row_lower), doubles(p.row_upper), doubles(p.var_lower), doubles(p.var_upper),
      doubles((p.cones ?? []).flatMap(c => [c.first_row, c.offset.length, ...c.offset])),
      doubles(y)) === 1;
  }

  function matrix(p) {
    return [doubles(p.objective),
      indices(p.row_ptr), indices(p.col_idx), doubles(p.values), doubles(p.row_lower),
      doubles(p.row_upper), doubles(p.var_lower), doubles(p.var_upper),
      indices(p.q_row_ptr ?? []), indices(p.q_col_idx ?? []), doubles(p.q_values ?? [])];
  }

  /** Solve a parsed model or a model specified with the same CSR arrays.
   * For conic PDHG, pass cones as [{first_row, offset}]. Grid is [rows, cols].
   * Warm starts concatenate x and y. Use solveAsync for deadlines or WebGPU.
   */
  function solve(p, settings = {}) {
    if ((settings.device ?? "cpu") !== "cpu" || settings.timeLimit !== undefined || settings.worker)
      throw new TypeError("Use solveAsync for WebGPU, workers or time limits");
    return runCpu(p, settings, matrix(p));
  }

  function runCpu(p, {method = "auto", tolerance = 1e-4, iterations = 1000000,
      nodes = 10000, checkEvery = 64, precision = "f64", grid = [1, 1], warm = []}, data, trace) {
    if (!methods.includes(method) || !["f32", "f64"].includes(precision) ||
        !["minimize", "maximize"].includes(p.sense ?? "minimize") || grid.length !== 2)
      throw new TypeError("Invalid solve settings");
    const n = p.objective.length, m = p.row_lower.length;
    const config = indices([methods.indexOf(method), +(p.sense === "maximize"), iterations,
      nodes, checkEvery, 1, +(precision === "f32"), ...grid]);
    const args = [config, doubles([tolerance, Infinity, p.offset ?? 0]), ...data,
      indices(p.integer_columns ?? []), doubles((p.indicators ?? []).flat()),
      doubles((p.cones ?? []).flatMap(c => [c.first_row, c.offset.length, ...c.offset])),
      doubles(warm)];
    const wide = ["auto", "simplex", "hsd"].includes(method) && !p.q_values?.length && !p.cones?.length;
    const tail = 14 + n + m, count = tail + Math.max(wide ? 8 * n + 4 : 2 * n, n + m);
    const r = new Float64Array(count);
    const code = trace?.verify ? e.jkopt_web_verify(...args, r)
      : trace ? e.jkopt_web_trace(...args, trace.columns, trace.samples, r)
      : e.jkopt_solve_portable(...args, r);
    if (code) throw new TypeError(code === 3 ? "Unsupported method" : "Invalid problem or settings");
    const result = {
      status: statuses[r[0]], objective: r[1], bound: r[2], primal: r[3], dual: r[4],
      gap: r[5], iterations: r[6], restarts: r[7], nodes: r[9],
      x: r[11] ? r.slice(14, 14 + n) : null,
      y: method === "milp" ? null : r.slice(14 + n, tail),
    };
    if (method === "milp") {
      result.dual = null;
      result.method = ["branch_and_bound", "presolve",
        "fixed_charge_flow(cpu)", "binary_packing", "bin_packing", "quadratic_assignment"][r[4]];
    }
    if (r[12] === 1) result.certificate = {y: r.slice(tail, tail + m)};
    if (r[12] === 2) result.certificate = {
      feasible: r.slice(tail, tail + n), direction: r.slice(tail + n, tail + 2 * n)};
    if (r[12] === 3) {
      const numerators = r.slice(tail, tail + n), denominator = r[13];
      result.certificate = {numerators, denominator, feasible: numerators.map(v => v / denominator),
        direction: r.slice(tail + n, tail + 2 * n)};
    }
    if (r[12] === 4) {
      const integer = index => {
        const pos = tail + 4 * index;
        return BigInt(r[pos]) + (BigInt(r[pos + 1]) << 32n)
          + (BigInt(r[pos + 2]) << 64n) + (BigInt(r[pos + 3]) << 96n);
      };
      const denominator = integer(0);
      const numerators = Array.from({length: n}, (_, j) => integer(j + 1));
      result.certificate = {numerators, denominator,
        feasible: Float64Array.from(numerators, v => Number(v) / Number(denominator)),
        direction: Array.from({length: n}, (_, j) => integer(n + 1 + j))};
    }
    if (!r[12] && r[13]) result.basis = Array.from(r.slice(tail, tail + n + m),
      i => ["basic", "lower", "upper", "free"][i]);
    return result;
  }
  /** Differentiate a regular LP or QP optimum using the stored CSR order.
   * JVP input and VJP output follow objective, row_lower, row_upper, var_lower,
   * var_upper, values and q_values. The solution order is x, y, objective.
   */
  function sensitivity(p, point, mode, delta) {
    if (point.status !== "Optimal" || !point.y || p.cones?.length || p.integer_columns?.length)
      throw new TypeError("Expected an optimal continuous LP or QP point");
    const op = ["check", "jvp", "vjp"].indexOf(mode);
    if (op < 0) throw new TypeError("Unknown differentiation mode");
    const n = p.objective.length, m = p.row_lower.length;
    const sizes = [0, n + m + 1, 3 * n + 2 * m + p.values.length + (p.q_values?.length ?? 0)];
    const args = [indices([op, +(p.sense === "maximize")]), ...matrix(p),
      doubles(point.x), doubles(point.y), doubles(delta ?? [])];
    const out = new Float64Array(sizes[op]);
    const code = e.jkopt_sensitivity(...args, out);
    if (code) throw new TypeError(code === 3 ? "Derivative unavailable" : "Invalid tangent");
    return out;
  }
  /** Prepare a persistent PDHG session. The options use seconds for timeLimit,
   * and the device name is cpu or wgpu. A GPU request never falls back to CPU.
   * Await session.solve() for a point. Call session.free() when finished.
   * runWithHook(i, j, callback) observes the selected columns at each CPU
   * step or GPU checkpoint. Return false to retain that point and interrupt.
   */
  async function prepare(input, device = "cpu", settings = {}) {
    const p = typeof input === "string" ? parse(input) : structuredClone(input);
    if (p.integer_columns?.length || p.indicators?.length)
      throw new TypeError("Integer columns and indicator rows require the MILP method");
    if (device !== "cpu" && device !== "wgpu") throw new TypeError("Unknown device " + device);
    const {method = "pdhg", tolerance = 1e-4, iterations = 1000000, checkEvery = 64,
      precision = "f32", timeLimit = Infinity, grid = [1, 1], signal} = settings;
    if (method !== "pdhg" || typeof timeLimit !== "number" || !(timeLimit >= 0) ||
        (device === "wgpu" && (precision !== "f32" || grid[0] !== 1 || grid[1] !== 1)))
      throw new TypeError("Invalid asynchronous PDHG settings");
    indices([iterations]);
    const n = p.objective.length, m = p.row_lower.length;
    const data = matrix(p);
    const original = data[0].slice();
    const options = {method, tolerance, iterations: 0, checkEvery, precision, grid};
    let warm = doubles(settings.warm ?? []);
    const initial = runCpu(p, {...options, warm}, data);
    let gpu;
    if (device === "wgpu") {
      const {workspace} = await import("./webgpu.mjs");
      const cones = doubles((p.cones ?? []).flatMap(c => [c.first_row, c.offset.length, ...c.offset]));
      gpu = await workspace(e, p, data, cones, initial, settings.gpuDevice);
    }

    let freed = false, running = false;
    function idle() {
      if (freed || running) throw new Error(freed ? "Session has been freed" : "Session is busy");
    }
    function setObjective(costs) {
      idle();
      const replacement = doubles(costs);
      if (replacement.length !== n || !replacement.every(Number.isFinite))
        throw new TypeError("Expected finite costs for every column");
      data[0].set(replacement);
    }
    function remember(result) {
      if (result.x && result.y && result.status !== "NumericalError") {
        warm = new Float64Array(n + m);
        warm.set(result.x);
        warm.set(result.y, n);
      }
    }

    async function runPoint(columns, callback) {
      idle();
      running = true;
      const start = performance.now();
      const elapsed = () => performance.now() - start;
      try {
        let result = runCpu(p, {...options, warm}, data);
        let count = 0;
        // Keep CPU checkpoints inside Blood. Re-entering Wasm on every
        // iteration would discard its residual history and ray probes.
        const capacity = callback || Number.isFinite(timeLimit) || signal ? 128 : 16384;
        const batch = Math.min(capacity, Math.max(1, Math.floor(capacity / checkEvery)) * checkEvery);
        while (result.status === "IterationLimit" && count < iterations) {
          if (signal?.aborted) { result.status = "Interrupted"; break; }
          if (elapsed() >= timeLimit * 1000) { result.status = "TimeLimit"; break; }
          const steps = Math.min(iterations - count, gpu ? Math.min(checkEvery, 1024) : batch);
          if (gpu) {
            const next = await gpu.advance(result, steps);
            count += steps;
            result = runCpu(p, {...options, warm: next, iterations: count}, data, {verify: true});
            if (callback && callback(count, result.x[columns[0]], result.x[columns[1]]) === false)
              result.status = "Interrupted";
          } else {
            const trace = callback ? {columns: indices(columns), samples: new Float64Array(2 * steps)} : null;
            result = runCpu(p, {...options, warm, iterations: steps}, data, trace);
            if (trace) {
              for (let k = 0; k < result.iterations; k++) {
                if (callback(count + k + 1, trace.samples[2 * k], trace.samples[2 * k + 1]) === false) {
                  // Recompute only the accepted prefix to retain its dual warm start.
                  result = runCpu(p, {...options, warm, iterations: k + 1}, data);
                  result.status = "Interrupted";
                  break;
                }
              }
            }
            count += result.iterations;
            if (!result.iterations && result.status === "IterationLimit") throw new Error("Empty CPU batch");
          }
          remember(result);
          // Let abort handlers and rendering run during long CPU solves.
          if (!gpu && count < iterations && result.status === "IterationLimit")
            await new Promise(resolve => setTimeout(resolve, 0));
        }
        return {...result, iterations: count, device, tolerance, precision, solve_ms: elapsed()};
      } finally {
        running = false;
      }
    }

    function json({status, objective, bound, iterations, restarts, solve_ms, primal, dual, gap}) {
      return JSON.stringify({status, objective, dual_objective: bound, iterations, restarts,
        solve_ms, tolerance, precision, primal, dual, gap});
    }
    return {
      objective() { idle(); return original.slice(); },
      setObjective,
      async runJson() { return json(await runPoint()); },
      async runWithHook(first, second, callback) {
        if (![first, second].every(i => Number.isInteger(i) && i >= 0 && i < n))
          throw new RangeError("Hook column outside the model");
        if (typeof callback !== "function") throw new TypeError("Expected callback");
        return json(await runPoint([first, second], callback));
      },
      async run() {
        const r = await runPoint();
        const worst = Math.max(r.primal, r.dual, r.gap);
        return (p.name ?? "") + " on " + device + ": " + r.status + ", objective " +
          r.objective.toExponential(6) + ", " + r.iterations + " iterations, " +
          (r.solve_ms / 1000).toFixed(6) + " s, worst residual " + worst.toExponential(3);
      },
      solve() { return runPoint(); },
      free() { idle(); freed = true; gpu?.free(); }
    };
  }

  /** Run PDHG cooperatively or dispatch a one-shot CPU solve to a Web Worker. */
  async function solveAsync(model, options = {}) {
    const {device = "cpu", worker = false, signal, ...settings} = options;
    if (worker) {
      if (device !== "cpu") throw new TypeError("Workers support CPU solves only");
      if (signal?.aborted) throw signal.reason;
      const thread = new Worker(new URL("./web-worker.mjs", import.meta.url), {type: "module"});
      let abort;
      try {
        return await new Promise((resolve, reject) => {
          abort = () => reject(signal.reason);
          signal?.addEventListener("abort", abort, {once: true});
          thread.onmessage = ({data}) => data.error ? reject(new Error(data.error)) : resolve(data.result);
          thread.onerror = event => reject(new Error(event.message));
          thread.postMessage({module, model, settings});
        });
      } finally {
        signal?.removeEventListener("abort", abort);
        thread.terminate();
      }
    }
    const session = await prepare(model, device, options);
    try { return await session.solve(); }
    finally { session.free(); }
  }

  return {parse, solve, solveAsync, prepare, sensitivity, verifyInfeasible, memory: instance.exports.memory};
}

/** Instantiate synchronously from a complete buffer or a compiled module. */
export function createSolverSync(bytes) {
  return solverFor(bytes instanceof WebAssembly.Module ? bytes : new WebAssembly.Module(bytes));
}
