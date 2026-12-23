import {readFileSync, writeFileSync} from "node:fs";
import {pathToFileURL} from "node:url";
const [directory, manifest] = process.argv.slice(2);
const {createReference, createSystemReference} = await import(pathToFileURL(directory + "/reference.mjs"));
const bytes = readFileSync(directory + "/reference.wasm");
for (const [suffix, create] of [["out", createSystemReference], ["js", createReference]]) {
  const api = await create(bytes);
  for (const [file, method] of JSON.parse(readFileSync(manifest, "utf8"))) {
    const data = readFileSync(file);
    const config = BigUint64Array.of(BigInt(method), 1000000n);
    const sentinel = Uint8Array.of(123);
    const n = api.jkopt_reference(data, config, sentinel);
    if (n <= 1n || sentinel[0] !== 123) throw new Error(file + " size " + n);
    const output = new Uint8Array(Number(n));
    if (api.jkopt_reference(data, config, output) !== n) throw new Error(file);
    writeFileSync(file + "." + suffix, output);
  }
  api.close?.();
}
