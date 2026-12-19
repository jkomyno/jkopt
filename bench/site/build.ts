#!/usr/bin/env bun
/**
 * Builds the benchmark page into dist/bench-site: the bundled page, the
 * WebAssembly solver from examples/web/pkg, the browser models and the
 * rendered summary from benchmarks/report/summary.json.
 */
import { cp, mkdir, rm } from "node:fs/promises";
import { join, resolve } from "node:path";

const ROOT = resolve(import.meta.dir, "../..");
const OUT = join(ROOT, "dist/bench-site");

/** Small Netlib LPs that solve in a browser in well under a second each. */
const NETLIB = ["afiro", "sc50a", "sc50b", "kb2", "adlittle", "blend", "share2b", "sc105", "recipe", "scsd1"];

async function exists(path: string) {
  return Bun.file(path).exists();
}

await rm(OUT, { recursive: true, force: true });
const result = await Bun.build({ entrypoints: [join(import.meta.dir, "index.html")], outdir: OUT, minify: true });
if (!result.success) throw new AggregateError(result.logs, "site build failed");

const pkg = join(ROOT, "examples/web/pkg");
if (!(await exists(join(pkg, "web.js")))) throw new Error("examples/web/pkg is missing: run mise run build-web first");
await cp(pkg, join(OUT, "pkg"), { recursive: true });

const summary = join(ROOT, "benchmarks/report/summary.json");
if (await exists(summary)) await cp(summary, join(OUT, "summary.json"));

await mkdir(join(OUT, "models"), { recursive: true });
const manifest = (await Bun.file(join(ROOT, "benchmarks/netlib.tsv")).text()).trim().split("\n");
const header = manifest[0]!.split("\t");
const records = manifest.slice(1).map((line) => Object.fromEntries(line.split("\t").map((v, i) => [header[i], v])));
const corpus = join(ROOT, "benchmarks/corpora/netlib");
const models = [];
for (const name of NETLIB) {
  const record = records.find((r) => r.name === name);
  const source = join(corpus, `${name}.mps.gz`);
  if (!record || !(await exists(source))) throw new Error(`${source} is missing: run git submodule update --init benchmarks/corpora/netlib`);
  await cp(source, join(OUT, "models", `${name}.mps.gz`));
  models.push({
    name, file: `${name}.mps.gz`, family: "lp", suite: "netlib",
    rows: Number(record.rows), cols: Number(record.cols), nnz: Number(record.nnz), ref_objective: Number(record.objective),
  });
}
await cp(join(ROOT, "examples/web/allocation.qps"), join(OUT, "models/allocation.qps"));
models.push({ name: "allocation", file: "allocation.qps", family: "qp", suite: "examples", rows: 1, cols: 3, nnz: 3, ref_objective: null });
await Bun.write(join(OUT, "models/models.json"), JSON.stringify(models, null, 1));
console.error(`built ${OUT}`);
