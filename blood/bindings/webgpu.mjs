// The Blood module supplies the shader and packs sparse data and coefficients.
// Only f32 corrections live on device. Wasm keeps the f64 center and tests it.
function f32(data, coefficients) {
  const values = Float32Array.from(data);
  for (let i = 0; i < values.length; i++) {
    if ((!Number.isFinite(values[i]) &&
        (Number.isFinite(data[i]) || Number.isNaN(data[i]) || !coefficients || i % 4 >= 2)) ||
        (values[i] === 0 && (coefficients ? i % 4 === 3 : data[i] !== 0)))
      throw new RangeError("Data outside WebGPU f32 range");
  }
  return values;
}

/** One device workspace for a validated model with fixed CSR matrices. */
export async function workspace(api, model, matrix, cones, point, provided) {
  const n = point.x.length, m = point.y.length;
  const maximize = model.sense === "maximize";
  const config = new BigUint64Array([maximize ? 1n : 0n, 1n]);
  const rows = 2 * n + m + 1, nonzeros = 2 * matrix[3].length + matrix[10].length;
  const packed = new Float64Array(rows + 2 * nonzeros);
  function plan(p, out) {
    if (api.jkopt_webgpu_plan(config, ...matrix, cones, p.x, p.y, out))
      throw new TypeError("Invalid WebGPU model or point");
  }
  plan(point, packed);
  const sizes = [rows, nonzeros, nonzeros, 4 * (n + m), 2 * n + m];
  const upload = [Uint32Array.from(packed.subarray(0, rows)),
    Uint32Array.from(packed.subarray(rows, rows + nonzeros)),
    f32(packed.subarray(rows + nonzeros), false)];
  config[1] = 0n;
  const metric = new Float64Array(4 * (n + m));
  const shader = new Uint8Array(Number(api.jkopt_webgpu_shader(new Uint8Array(0))));
  if (Number(api.jkopt_webgpu_shader(shader)) !== shader.length) throw new Error("Missing WGSL");
  const device = provided ?? await (await globalThis.navigator?.gpu?.requestAdapter())?.requestDevice();
  if (!device) throw new Error("No WebGPU device available");
  const buffers = [];
  function free() {
    for (const buffer of buffers) buffer.destroy();
    if (!provided) device.destroy();
  }
  try {
    if (Math.ceil(Math.max(n, m) / 64) > device.limits.maxComputeWorkgroupsPerDimension ||
        sizes.some(v => 4 * v > device.limits.maxStorageBufferBindingSize))
      throw new RangeError("Problem exceeds WebGPU device limits");
    const module = device.createShaderModule({code: new TextDecoder().decode(shader)});
    const layout = device.createBindGroupLayout({entries: sizes.map((_, binding) => ({
      binding, visibility: GPUShaderStage.COMPUTE,
      buffer: {type: binding === 4 ? "storage" : "read-only-storage"}
    }))});
    const pipelineLayout = device.createPipelineLayout({bindGroupLayouts: [layout]});
    const pipelines = await Promise.all(["primal", "dual", "commit"].map(entryPoint =>
      device.createComputePipelineAsync({layout: pipelineLayout, compute: {module, entryPoint}})));
    const U = GPUBufferUsage;
    for (const [i, size] of sizes.entries()) {
      const buffer = device.createBuffer({size: Math.max(4, size * 4),
        usage: U.STORAGE | U.COPY_DST | (i === 4 ? U.COPY_SRC : 0)});
      buffers.push(buffer);
      if (upload[i]?.byteLength) device.queue.writeBuffer(buffer, 0, upload[i]);
    }
    const group = device.createBindGroup({layout,
      entries: buffers.map((buffer, binding) => ({binding, resource: {buffer}}))});
    const readback = device.createBuffer({size: (n + m) * 4, usage: U.COPY_DST | U.MAP_READ});
    buffers.push(readback);

    async function advance(center, count) {
      plan(center, metric);
      device.queue.writeBuffer(buffers[3], 0, f32(metric, true));
      const encoder = device.createCommandEncoder();
      encoder.clearBuffer(buffers[4]);
      const pass = encoder.beginComputePass();
      pass.setBindGroup(0, group);
      for (let it = 0; it < count; it++) {
        for (let stage = 0; stage < 3; stage++) {
          const size = stage === 1 ? m : n;
          if (!size) continue;
          pass.setPipeline(pipelines[stage]);
          pass.dispatchWorkgroups(Math.ceil(size / 64));
        }
      }
      pass.end();
      encoder.copyBufferToBuffer(buffers[4], 0, readback, 0, readback.size);
      device.queue.submit([encoder.finish()]);
      await readback.mapAsync(GPUMapMode.READ);
      try {
        const correction = new Float32Array(readback.getMappedRange());
        const warm = new Float64Array(n + m);
        for (let j = 0; j < n; j++)
          warm[j] = Math.max(model.var_lower[j], Math.min(model.var_upper[j], center.x[j] + correction[j]));
        for (let i = 0; i < m; i++)
          warm[n + i] = center.y[i] + (maximize ? -1 : 1) * correction[n + i];
        if (!correction.every(Number.isFinite) || !warm.every(Number.isFinite))
          throw new RangeError("Nonfinite WebGPU iterate");
        return warm;
      } finally {
        readback.unmap();
      }
    }
    return {advance, free};
  } catch (error) {
    free();
    throw error;
  }
}
