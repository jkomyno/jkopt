#!/usr/bin/env bun
/**
 * Runs a benchmark profile one cell at a time and appends rows to
 * benchmarks/runs/<run>/rows.jsonl. Rerunning with --resume skips finished
 * cells. Solves run serially so that timings do not compete for cores.
 */
import { existsSync } from "node:fs";
import { appendFile, mkdir } from "node:fs/promises";
import { cpus, totalmem, arch, platform, release } from "node:os";
import { join, resolve } from "node:path";
import { parseArgs } from "node:util";

import { candidates, detect } from "./device.ts";
import { SOLVERS, PROFILES, type Profile, type SolverSpec } from "./profiles.ts";
import {
  SCHEMA_VERSION,
  cellKey,
  parseMeasurement,
  parseRow,
  type Family,
  type Machine,
  type Manifest,
  type Measurement,
  type Row,
} from "./schema.ts";

const ROOT = resolve(import.meta.dir, "../..");
const ADAPTER = join(ROOT, "bench/solve.py");

interface Instance {
  instance: string;
  family: Family;
  ref_objective: number | null;
  ref_status: string | null;
  available: boolean;
}

interface Cell {
  suite: string;
  instance: Instance;
  spec: SolverSpec;
  tolerance: number;
  limit_s: number;
  trial: number;
  position: number;
}

const { values: args } = parseArgs({
  options: {
    profile: { type: "string", default: "local" },
    cpu: { type: "boolean" },
    modal: { type: "boolean" },
    resume: { type: "string" },
    out: { type: "string" },
    suite: { type: "string", multiple: true },
    solver: { type: "string", multiple: true },
    instance: { type: "string", multiple: true },
    trials: { type: "string" },
    "dry-run": { type: "boolean", default: false },
    help: { type: "boolean", short: "h" },
    list: { type: "boolean", default: false },
  },
});

if (args.help) {
  console.log(`mise run bench [-- OPTIONS]

  --profile NAME       Select a profile (default local)
  --cpu                Skip local GPU probing
  --modal              Request a paid CUDA run on Modal (local or gpu profile)
  --dry-run            Preview without dataset downloads, probes or remote jobs
  --suite NAME         Filter by suite, solver or instance. Repeat to include more.
  --solver NAME
  --instance NAME
  --trials N           Override the trial count
  --resume RUN         Continue a local run with the same options
  --out DIRECTORY      Override the run directory

Profiles`);
}
if (args.list || args.help) {
  for (const [name, p] of Object.entries(PROFILES)) console.log(`${name.padEnd(8)} ${p.description}`);
  process.exit(0);
}

const chosen: Profile | undefined = PROFILES[args.profile!];
if (!chosen) throw new Error(`unknown profile ${args.profile}; try --list`);
const profile: Profile = chosen;

const pick = <T,>(items: readonly T[], keep: string[] | undefined, key: (t: T) => string) =>
  keep ? items.filter((t) => keep.includes(key(t))) : items;

const suites = pick(profile.suites, args.suite, (s) => s).filter((s) => !args.modal || s !== "lots");
let solvers: SolverSpec[] = [...pick(profile.solvers, args.solver, (s) => s.solver)];
if (args.modal && (args.cpu || args.resume || args.solver || !["local", "gpu"].includes(args.profile!))) {
  throw new Error("--modal runs only new jkopt CUDA jobs with the local or gpu profile");
}
if (args.modal) solvers = [SOLVERS.jkoptCuda];
if (!solvers.length || !suites.length) throw new Error("No matching suites or solvers");
const trials = args.trials ? Number(args.trials) : profile.trials;

if (!Number.isSafeInteger(trials) || trials < 1) throw new Error("expected positive integer trials");

function adapter(spec: Pick<SolverSpec, "with"> | null, ...rest: string[]): string[] {
  const extra = (spec?.with ?? []).flatMap((p) => ["--with", p]);
  return ["uv", "run", "--quiet", ...extra, "--script", ADAPTER, ...rest];
}

async function exec(cmd: string[], timeoutMs?: number) {
  const started = performance.now();
  const proc = Bun.spawn(cmd, { cwd: ROOT, stdout: "pipe", stderr: "pipe", timeout: timeoutMs });
  const [stdout, stderr, code] = await Promise.all([
    new Response(proc.stdout).text(),
    new Response(proc.stderr).text(),
    proc.exited,
  ]);
  return { stdout, stderr, code, killed: proc.signalCode != null, wall_ms: performance.now() - started };
}

const lastLine = (s: string) => s.trim().split("\n").at(-1) ?? "";

async function json(cmd: string[]): Promise<unknown> {
  const r = await exec(cmd);
  if (r.code !== 0) throw new Error(`${cmd.join(" ")} exited ${r.code}: ${r.stderr.trim().slice(-500)}`);
  return JSON.parse(lastLine(r.stdout));
}

async function machine(): Promise<Machine> {
  const sh = async (cmd: string[]) => (await exec(cmd)).stdout.trim();
  const mac = platform() === "darwin";
  const gpu = mac
    ? (await sh(["sh", "-c", "system_profiler SPDisplaysDataType | awk -F': ' '/Chipset Model/{print $2; exit}'"])) || null
    : (await sh(["sh", "-c", "nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1"])) || null;
  return {
    os: `${platform()} ${release()}`,
    arch: arch(),
    cpu: cpus()[0]?.model ?? "unknown",
    cores: cpus().length,
    memory_gib: Math.round(totalmem() / 2 ** 30),
    gpu: gpuName ?? gpu,
  };
}

async function git() {
  const rev = (await exec(["git", "rev-parse", "HEAD"])).stdout.trim();
  const dirty = (await exec(["git", "status", "--porcelain", "--untracked-files=no"])).stdout.trim() !== "";
  return { rev, dirty };
}

function cells(instances: Map<string, Instance[]>): Cell[] {
  const out: Cell[] = [];
  for (let trial = 0; trial < trials; trial++) {
    for (const suite of suites) {
      (instances.get(suite) ?? []).forEach((instance, index) => {
        const family = instance.family;
        const eligible = solvers.filter((s) => s.families.includes(family));
        for (const tolerance of profile.tolerances[family] ?? []) {
          for (const limit_s of profile.limits_s[family] ?? []) {
            // Rotate the order per trial and instance so no solver always runs first.
            const shift = (trial + index) % Math.max(eligible.length, 1);
            const order = [...eligible.slice(shift), ...eligible.slice(0, shift)];
            order.forEach((spec, position) =>
              out.push({ suite, instance, spec, tolerance, limit_s, trial, position }),
            );
          }
        }
      });
    }
  }
  return out;
}

function failure(cell: Cell, status: Measurement["status"], error: string): Measurement {
  const { spec, instance } = cell;
  return {
    family: instance.family,
    suite: cell.suite,
    instance: instance.instance,
    solver: spec.solver,
    variant: spec.variant,
    version: null,
    device: spec.options?.device ?? "cpu",
    precision: spec.options?.precision ?? "f64",
    threads: Number(spec.options?.threads ?? 1),
    limit_s: cell.limit_s,
    tolerance: cell.tolerance,
    status,
    raw_status: status,
    checked: false,
    solve_ms: null,
    iterations: null,
    nodes: null,
    objective: null,
    bound: null,
    ref_objective: instance.ref_objective,
    ref_status: instance.ref_status,
    ref_error: null,
    gap: null,
    primal: null,
    dual: null,
    first_incumbent_ms: null,
    peak_mib: null,
    error: error.slice(-500),
  };
}

async function solve(cell: Cell): Promise<Omit<Row, "schema" | "run">> {
  const { spec } = cell;
  const options = Object.entries(spec.options ?? {}).flatMap(([k, v]) => ["--option", `${k}=${v}`]);
  const cmd = adapter(
    spec,
    "solve",
    "--suite", cell.suite,
    "--instance", cell.instance.instance,
    "--solver", spec.solver,
    "--variant", spec.variant,
    "--limit", String(cell.limit_s),
    "--tolerance", String(cell.tolerance),
    ...options,
  );
  // The adapter enforces the limit through the solver. This wall covers start-up,
  // checks and solvers that ignore their limit.
  const r = await exec(cmd, (cell.limit_s * 2 + 120) * 1000);
  let m: Measurement;
  if (r.killed) m = failure(cell, "time_limit", "killed at the wall timeout");
  else {
    try {
      m = parseMeasurement(JSON.parse(lastLine(r.stdout)), `${cell.suite}/${cell.instance.instance}`);
    } catch (error) {
      m = failure(cell, "error", `exit ${r.code}: ${String(error)} ${r.stderr.trim()}`);
    }
  }
  return { ...m, trial: cell.trial, position: cell.position, wall_ms: r.wall_ms };
}

const runId = args.resume ?? `${new Date().toISOString().replace(/\D/g, "")}-${args.profile}${args.modal ? "-modal" : ""}`;
const dir = resolve(args.out ?? join(ROOT, "benchmarks/runs", runId.split("/").at(-1)!));
const rowsPath = join(dir, "rows.jsonl");
const manifestPath = join(dir, "manifest.json");

const instances = new Map<string, Instance[]>();
for (const suite of suites) {
  const keep = args.instance ?? profile.instances?.[suite];
  const list = async () => {
    const listed = (await json(adapter(null, "list", "--suite", suite))) as Instance[];
    return listed.filter((i) => !keep || keep.includes(i.instance));
  };
  let selected = await list();
  const missing = selected.filter((i) => !i.available).map((i) => i.instance);
  if (missing.length && !args["dry-run"]) {
    console.error(`Preparing ${missing.length} missing or invalid inputs for ${suite}…`);
    const r = await exec(adapter(null, "fetch", "--suite", suite, ...missing));
    if (r.code !== 0) throw new Error(r.stderr.slice(-1000));
    selected = await list();
    if (selected.some((i) => !i.available)) throw new Error(`${suite}: inputs still missing or invalid`);
  }
  instances.set(suite, selected);
}

async function prepare(spec: SolverSpec) {
  const options = Object.entries(spec.options ?? {}).flatMap(([k, v]) => ["--option", `${k}=${v}`]);
  return exec(adapter(spec, "prepare", "--solver", spec.solver, "--variant", spec.variant, ...options));
}

let gpuName: string | null = null;
const continuous = [...instances.values()].some((items) => items.some((i) => i.family !== "milp"));
if (!args.cpu && !args.modal && continuous && !["hsd", "milp"].includes(args.profile!) &&
    solvers.some((s) => s.solver === "jkopt")) {
  const devices = candidates(platform(), Boolean(Bun.which("nvidia-smi")) || existsSync("/dev/nvidiactl") ||
    existsSync("/dev/dxg"), existsSync("/dev/dri") || Boolean(process.env.VK_ICD_FILENAMES));
  if (args["dry-run"]) {
    console.error("CPU plan only. Live runs also probe:", devices.map((s) => s.variant).join(", ") || "none");
  } else {
    const gpu = await detect(devices, async (spec) => {
      console.error(`Building and probing ${spec.variant}…`);
      const r = await prepare(spec);
      if (r.code === 0) return JSON.parse(lastLine(r.stdout)) as string;
      console.error(`${spec.variant} unavailable: ${r.stderr.slice(-600)}`);
      return null;
    });
    if (gpu) {
      solvers.push(gpu.spec);
      gpuName = gpu.name === "CUDA" ? null : gpu.name;
      console.error(`Using ${gpu.name} alongside CPU`);
    } else console.error("No usable GPU found, running on CPU");
  }
}

const plan = cells(instances);
if (!plan.length) throw new Error("No matching benchmark cells");
if (args["dry-run"]) {
  console.log(`${plan.length} cells in ${dir}`);
  for (const c of plan.slice(0, 50)) {
    console.log([c.trial, c.suite, c.instance.instance, c.spec.solver, c.spec.variant, c.tolerance, c.limit_s].join("\t"));
  }
  process.exit(0);
}

await mkdir(dir, { recursive: true });
const done = new Set<string>();
const rowsFile = Bun.file(rowsPath);
if (await rowsFile.exists()) {
  if (!args.resume) throw new Error(`${dir} already has results. Use --resume or choose another output directory.`);
  for (const line of (await rowsFile.text()).split("\n").filter(Boolean)) done.add(cellKey(parseRow(JSON.parse(line))));
}

const used = [...new Map(plan.map(({ spec }) => [spec.solver, spec])).values()];
const versions: Record<string, string | null> = {};
for (const spec of used) {
  const reported = (await json(adapter(spec, "versions"))) as Record<string, string | null>;
  versions[spec.solver] = reported[spec.solver] ?? null;
}

const manifest: Manifest = {
  schema: SCHEMA_VERSION,
  run: runId.split("/").at(-1)!,
  created: new Date().toISOString(),
  profile: args.profile!,
  git: await git(),
  machine: await machine(),
  solvers: versions,
  config: { ...profile, suites, solvers, trials, filter: args.instance, modal: Boolean(args.modal) },
};
const manifestFile = Bun.file(manifestPath);
if (await manifestFile.exists()) {
  const previous = (await manifestFile.json()) as Manifest;
  if (!args.resume || previous.run !== manifest.run || previous.git.rev !== manifest.git.rev ||
      JSON.stringify(previous.machine) !== JSON.stringify(manifest.machine) ||
      JSON.stringify(previous.config) !== JSON.stringify(manifest.config) ||
      JSON.stringify(previous.solvers) !== JSON.stringify(versions)) {
    throw new Error(`${dir} was recorded with different settings, machine, revision or versions; start a new run`);
  }
} else {
  if (args.resume) throw new Error(`No manifest to resume in ${dir}`);
  await Bun.write(manifestPath, JSON.stringify(manifest, null, 2) + "\n");
}

for (const spec of used) {
  if (args.modal) continue;
  // GPU binaries were already built and probed. CPU methods share one worker.
  const worker = spec.solver === "jkopt" ? SOLVERS.jkopt : spec;
  console.error(`Preparing ${worker.solver}…`);
  const r = await prepare(worker);
  if (r.code !== 0) {
    const message = `${worker.solver} unavailable: ${r.stderr.trim().slice(-800)}`;
    if (worker.solver === "jkopt") throw new Error(message);
    console.error(message);
  }
}

const todo = plan.filter((c) =>
  !done.has(cellKey({ suite: c.suite, instance: c.instance.instance, solver: c.spec.solver, variant: c.spec.variant, tolerance: c.tolerance, limit_s: c.limit_s, trial: c.trial })),
);
console.error(`${dir}: ${todo.length} of ${plan.length} cells to run`);

if (args.modal) {
  const remote = Bun.spawn(["uv", "run", "--script", "bench/modal_gpu.py", dir, "--modal"], {
    cwd: ROOT, stdin: new Blob([JSON.stringify(todo)]), stdout: "inherit", stderr: "inherit",
  });
  if (await remote.exited !== 0) throw new Error("Modal benchmark failed");
} else {
  let index = 0;
  for (const cell of todo) {
    const row: Row = { schema: SCHEMA_VERSION, run: manifest.run, ...(await solve(cell)) };
    await appendFile(rowsPath, JSON.stringify(row) + "\n");
    const time = row.solve_ms == null ? "-" : `${row.solve_ms.toFixed(1)} ms`;
    console.error(
      `[${++index}/${todo.length}] ${row.suite}/${row.instance} ${row.solver}/${row.variant} ${row.status}${row.checked ? " checked" : ""} ${time}`,
    );
  }
}

const report = join(dir, "report");
const rendered = await exec(["bun", "bench/src/render.ts", dir, "--out", report]);
if (rendered.code !== 0) throw new Error(rendered.stderr);
console.error(`Report: ${join(report, "README.md")}`);
