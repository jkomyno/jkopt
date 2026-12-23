import {bind} from "./abi.mjs";

export async function createReference(bytes, math = Math) {
  const {instance} = await WebAssembly.instantiate(bytes, {env: math});
  const e = instance.exports;
  e.__wasm_call_ctors?.();
  return bind(e, (fn, kinds, values) => {
    const [input, config, output] = values;
    if (kinds.join() !== "u8,u64,out_u8" || !(input instanceof Uint8Array)
        || !(config instanceof BigUint64Array) || !(output instanceof Uint8Array)) {
      throw new TypeError("Expected bytes, two unsigned 64-bit integers and output bytes");
    }
    const pointers = [];
    try {
      for (const array of values) {
        const size = array.byteLength;
        if (size > 0xffffffff) throw new RangeError("buffer too large");
        const ptr = size ? e.blood_alloc(size, 16) >>> 0 : 0;
        if (size && !ptr) throw new RangeError("allocation failed");
        pointers.push(ptr);
        if (pointers.length < 3)
          new Uint8Array(e.memory.buffer, ptr, size).set(
            new Uint8Array(array.buffer, array.byteOffset, size));
      }
      const n = fn(pointers[0], input.length, pointers[1], config.length, pointers[2], output.length);
      if (n > 0n && n <= output.length)
        output.set(new Uint8Array(e.memory.buffer, pointers[2], Number(n)));
      return n;
    } finally {
      for (let i = pointers.length - 1; i >= 0; i--)
        if (pointers[i]) e.blood_free(pointers[i], values[i].byteLength);
    }
  });
}

// Node 26 can use the same host math library as native jkopt. The
// standalone browser entry above never loads the experimental FFI module.
export async function createSystemReference(bytes) {
  if (!["darwin", "linux"].includes(process.platform))
    throw new Error("System math requires Node on macOS or Linux");
  const {dlopen} = await import("node:ffi");
  const unary = {arguments: ["double"], return: "double"};
  const host = dlopen(process.platform === "darwin" ? "/usr/lib/libSystem.B.dylib" : "libm.so.6", {
    exp: unary, log: unary, log10: unary, pow: {arguments: ["double", "double"], return: "double"},
  });
  let api;
  try {
    api = await createReference(bytes, host.functions);
  } catch (error) {
    host.lib.close();
    throw error;
  }
  return {
    jkopt_reference(...args) {
      if (!api) throw new Error("Reference instance closed");
      return api.jkopt_reference(...args);
    },
    close() {
      if (api) {
        api = null;
        host.lib.close();
      }
    },
  };
}
