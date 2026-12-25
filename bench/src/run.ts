#!/usr/bin/env bun
/**
 * Runs a benchmark profile one cell at a time and appends rows to
 * benchmarks/runs/<run>/rows.jsonl. Rerunning with --resume skips finished
 * cells. Solves run serially so that timings do not compete for cores.
 */
import { existsSync, unlinkSync, writeFileSync, readFileSync } from "node:fs";
import { appendFile, mkdir } from "node:fs/promises";
import { cpus, totalmem, arch, platform, release } from "node:os";
import { join, resolve } from "node:path";
import { parseArgs } from "node:util";

import { compatible, publish, resumeOffset, unfinished } from "./checkpoint.ts";
import { load } from "./render.ts";
import { candidates, detect, route } from "./device.ts";
import {
  BALANCED_ORDER, duration, key, schedule, settings, SOLVERS, PROFILES,
  type Cell, type Instance, type Profile, type SolverSpec,
} from "./profiles.ts";
import {
  SCHEMA_VERSION,
  parseMeasurement,
  type Machine,
  type Manifest,
  type Measurement,
  type Row,
} from "./schema.ts";

const ROOT = resolve(import.meta.dir, "../..");
const ADAPTER = join(ROOT, "bench/solve.py");

const { values: args } = parseArgs({
  options: {
    profile: { type: "string" },
    seed: { type: "string" },
    expand: { type: "boolean" },
    "route-from": { type: "string" },
    quick: { type: "boolean" },
    balanced: { type: "boolean" },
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

  --quick              Compare solvers on nine small problems
  --profile NAME       Select a category (default all, also called full)
  --seed N             Rotate sample or calibrated models with a 32-bit unsigned seed
  --expand             Follow a close sample with a separate calibrated run
  --balanced           Start with one complete model per selected family
  --route-from DIR     Reuse checked local routes from a completed gpu profile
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

if (args.resume && !/^[a-zA-Z0-9_-]+$/.test(args.resume)) throw new Error("Expected a run ID");
if (args.quick && args.profile) throw new Error("Choose either --quick or --profile");
args.profile ??= args.modal ? "local" : args.quick ? "smoke" : "all";
if (args.profile === "full") args.profile = "all";
const calibration = args["route-from"];
if (calibration && (args.modal || args.profile !== "gpu" || args.cpu)) {
  throw new Error("--route-from requires a local --profile gpu run");
}
const chosen: Profile | undefined = PROFILES[args.profile!];
if (!chosen) throw new Error(`unknown profile ${args.profile}; try --list`);
const profile: Profile = chosen;
const seed = args.seed === undefined ? undefined : Number(args.seed);
if (seed !== undefined && (!["sample", "calibrated"].includes(args.profile!) ||
    !/^\d+$/.test(args.seed!) || !Number.isSafeInteger(seed) || seed > 0xffffffff)) {
  throw new Error("--seed requires sample or calibrated and an unsigned 32-bit integer");
}
const draw = profile.tier ? (await import("./sampling.ts")).draw(profile.tier, seed) : undefined;
const includeNlp = !!draw && !args.suite && !args.instance && !args.solver;
if (args.expand && (profile.tier !== "sample" || !includeNlp || args.out || args.trials)) {
  throw new Error("--expand requires an unfiltered sample with default output and trials");
}

const pick = <T,>(items: readonly T[], keep: string[] | undefined, key: (t: T) => string) =>
  keep ? items.filter((t) => keep.includes(key(t))) : items;

const suites = pick(profile.suites, args.suite, (s) => s).filter((s) => !args.modal || s !== "lots");
let solvers: SolverSpec[] = [...pick(profile.solvers, args.solver, (s) => s.solver)];
if (args.modal && (args.cpu || args.resume || args.solver || !["local", "gpu"].includes(args.profile!))) {
  throw new Error("--modal runs only new jkopt CUDA jobs with the local or gpu profile");
}
if (args.modal) solvers = [SOLVERS.jkoptCuda];
if (!solvers.length || !suites.length) throw new Error("No matching suites or solvers");
const trials = args.trials === undefined ? undefined : Number(args.trials);

if (trials !== undefined && (!Number.isSafeInteger(trials) || trials < 1)) throw new Error("expected positive integer trials");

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
  const diff = dirty ? (await exec(["git", "diff", "--binary", "HEAD"])).stdout : "";
  return { rev, dirty, diff: dirty ? Bun.hash(diff).toString() : undefined };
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

const root = join(ROOT, "benchmarks/runs");
const instances = new Map<string, Instance[]>();
for (const suite of suites) {
  const keep = args.instance ?? profile.instances?.[suite];
  const listed = (await json(adapter(null, "list", "--suite", suite))) as Instance[];
  const selected = draw?.filter((m) => m.suite === suite);
  if (selected?.some((m) => !listed.some((i) => i.family === m.family && i.instance === m.instance))) {
    throw new Error("Missing panel model in " + suite);
  }
  instances.set(suite, listed.filter((i) =>
    (!selected || selected.some((m) => m.instance === i.instance)) &&
    (!keep || keep.includes(i.instance)) && (profile.tolerances[i.family]?.length ?? 0) > 0));
}

async function ensureInputs(suite: string, models = instances.get(suite)!) {
  const missing = models.filter((i) => !i.available).map((i) => i.instance);
  if (!missing.length) return;
  console.error(`Preparing ${missing.length} missing or invalid inputs for ${suite}…`);
  const r = await exec(adapter(null, "fetch", "--suite", suite, ...missing));
  if (r.code !== 0) throw new Error(r.stderr.slice(-1000));
  const checked = (await json(adapter(null, "list", "--suite", suite))) as Instance[];
  const valid = new Set(checked.filter((i) => i.available).map((i) => i.instance));
  if (missing.some((name) => !valid.has(name))) throw new Error(`${suite}: inputs still missing or invalid`);
  // Some generators materialize the entire suite in one call.
  for (const model of instances.get(suite)!) model.available = valid.has(model.instance);
}

async function prepare(spec: SolverSpec) {
  const options = Object.entries(spec.options ?? {}).flatMap(([k, v]) => ["--option", `${k}=${v}`]);
  return exec(adapter(spec, "prepare", "--solver", spec.solver, "--variant", spec.variant, ...options));
}

let gpuName: string | null = null;
const continuous = [...instances].some(([suite, items]) =>
  items.some((i) => settings(profile, suite, i.family).eligible(SOLVERS.jkoptWgpu)));
if (!profile.tier && !args.cpu && !args.modal && continuous &&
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

const scheduled = schedule(profile, instances, solvers, trials, args.balanced);
let { plan, panelSize } = scheduled;
const { scheduledByFamily } = scheduled;
const revision = args["dry-run"] && !calibration ? undefined : await git();
const host = args["dry-run"] ? undefined : await machine();
if (calibration) {
  const [prior] = await load([resolve(calibration)]);
  const source = prior?.manifests[0];
  if (!prior?.progress?.finished || !source || source.profile !== "gpu" ||
      source.schema !== SCHEMA_VERSION || JSON.stringify(source.git) !== JSON.stringify(revision) ||
      (!args["dry-run"] && JSON.stringify(source.machine) !== JSON.stringify(host))) {
    throw new Error("Calibration requires a completed gpu profile on this revision and machine");
  }
  ({ plan, panelSize } = route(plan, panelSize, prior.settings));
  for (const family of Object.keys(scheduledByFamily) as (keyof typeof scheduledByFamily)[]) {
    scheduledByFamily[family] = plan.filter((c) => c.instance.family === family).length;
  }
}
if (!plan.length) throw new Error("No matching benchmark cells");
if (args.balanced) {
  const names = new Set(plan.slice(0, panelSize).map((c) => c.suite + "/" + c.instance.instance));
  console.error(BALANCED_ORDER, ...names);
}
if (args["dry-run"]) {
  if (args.expand) console.log("Close comparisons add one calibrated run (684 native cells and 12 NLP pairs)");
  if (includeNlp) console.log("Plus 12 small NLP pairs (one trial, separate report)");
  console.log(`${plan.length} cells in ${args.out ?? root}`);
  for (const [suite, group] of Map.groupBy(plan, (c) => c.suite)) console.log(`${suite}  ${group.length}`);
  for (const c of plan.slice(0, 50)) {
    console.log([c.trial, c.suite, c.instance.instance, c.spec.solver, c.spec.variant, c.tolerance, c.limit_s].join("\t"));
  }
  process.exit(0);
}

const used = [...new Map(plan.map(({ spec }) => [spec.solver, spec])).values()];
const versions: Record<string, string | null> = {};
for (const spec of used) {
  try {
    const reported = (await json(adapter(spec, "versions", "--solver", spec.solver))) as Record<string, string | null>;
    versions[spec.solver] = reported[spec.solver] ?? null;
  } catch (error) {
    if (!spec.with) throw error;
    console.error(String(error));
    versions[spec.solver] = null;
  }
}

const manifest: Manifest = {
  schema: SCHEMA_VERSION,
  run: "",
  created: new Date().toISOString(),
  profile: args.profile!,
  git: revision!,
  machine: host!,
  solvers: versions,
  config: { ...profile, suites, solvers, overrideTrials: trials, filter: args.instance, modal: Boolean(args.modal),
    ...(draw && { sampling: { seed: seed ?? "published", includeNlp,
      models: draw.filter((m) => instances.get(m.suite)?.some((i) => i.instance === m.instance)) } }),
    scheduledByFamily, ...(calibration && { calibration }), ...(args.balanced && { order: BALANCED_ORDER }),
    schedule: Bun.hash(JSON.stringify(plan.map(key))).toString() },
};
const resume = args.resume ?? (!args.modal && !args.out ? await unfinished(root, manifest) : undefined);
manifest.run = resume ?? `${new Date().toISOString().replace(/\D/g, "")}-${args.profile}${args.modal ? "-modal" : ""}`;
const dir = resolve(args.out ?? join(root, manifest.run));
const rowsPath = join(dir, "rows.jsonl");
const manifestPath = join(dir, "manifest.json");
const checkpoint = join(dir, "checkpoint.json");
const report = join(dir, "report");
await mkdir(dir, { recursive: true });

const lock = join(dir, ".pid");
if (existsSync(lock)) {
  const pid = Number(readFileSync(lock, "utf8"));
  try {
    process.kill(pid, 0);
    throw new Error(`Run active in process ${pid}`);
  } catch (error) {
    if ((error as NodeJS.ErrnoException).code !== "ESRCH") throw error;
    unlinkSync(lock);
  }
}
writeFileSync(lock, String(process.pid), { flag: "wx" });
process.on("exit", () => unlinkSync(lock));

if (resume) {
  const previous = await Bun.file(manifestPath).json() as Manifest;
  if (previous.run !== resume || !compatible(previous, manifest)) throw new Error("Run settings changed");
} else {
  if (existsSync(manifestPath) || existsSync(rowsPath)) throw new Error(`Existing run in ${dir}`);
  await publish(manifestPath, JSON.stringify(manifest, null, 2) + "\n");
}
const offset = await resumeOffset(rowsPath, manifest.run, plan.map(key));
console.error(`${dir}: ${offset} of ${plan.length} cells saved`);

async function render() {
  const rendered = await exec(["bun", "bench/src/render.ts", dir, "--out", report]);
  if (rendered.code !== 0) throw new Error(rendered.stderr);
}

if (args.modal) {
  for (const suite of suites) await ensureInputs(suite);
  const remote = Bun.spawn(["uv", "run", "--script", "bench/modal_gpu.py", dir, "--modal"], {
    cwd: ROOT, stdin: new Blob([JSON.stringify(plan)]), stdout: "inherit", stderr: "inherit",
  });
  if (await remote.exited !== 0) throw new Error("Modal benchmark failed");
  await render();
} else {
  const save = async (completed: number, suite: string, finished = false) =>
    publish(checkpoint, JSON.stringify({ completed, total: plan.length, suite, finished }) + "\n");
  if (!resume) await save(0, plan[0]!.suite);
  else if (existsSync(checkpoint) && (await Bun.file(checkpoint).json()).completed > offset) {
    throw new Error("Rows missing from a saved batch");
  }
  if (offset < plan.length && used.some((s) => s.solver === "jkopt")) {
    console.error("Preparing jkopt…");
    const result = await prepare(SOLVERS.jkopt);
    if (result.code !== 0) throw new Error(result.stderr.slice(-800));
  }
  if (includeNlp && !existsSync(join(dir, "nlp.tsv"))) {
    console.error("Comparing the twelve small NLP models…");
    const result = await exec(["uv", "run", "--quiet", "--python", "3.14", "--script", "bench/nonlinear.py"]);
    if (result.code !== 0) throw new Error(result.stderr.slice(-1000));
    await publish(join(dir, "nlp.tsv"), result.stdout);
  }
  const started = performance.now();
  let suite = "";
  let batch = offset;
  for (let i = offset; i < plan.length; i++) {
    const cell = plan[i]!;
    const panel = i < panelSize;
    if (suite !== cell.suite || i === panelSize || (panel && plan[i - 1]?.instance !== cell.instance)) {
      suite = cell.suite;
      console.error(`\n${suite} · ${plan.filter((c) => c.suite === suite).length} measurements in suite`);
      await ensureInputs(suite, panel ? [cell.instance] : instances.get(suite)!);
    }
    const result = versions[cell.spec.solver] == null
      ? { ...failure(cell, "unavailable", "Package or license unavailable"), trial: cell.trial,
          position: cell.position, wall_ms: 0 }
      : await solve(cell);
    const row: Row = { schema: SCHEMA_VERSION, run: manifest.run, ...result };
    await appendFile(rowsPath, JSON.stringify(row) + "\n");
    console.error(`[${i + 1}/${plan.length}] ${suite}/${row.instance} ${row.solver}/${row.variant} ${row.status}${row.checked ? " checked" : ""} ${duration(row.solve_ms)}`);
    const next = plan[i + 1];
    if (next?.suite !== suite || (next.instance !== cell.instance && (panel || i + 1 - batch >= 50))) {
      batch = i + 1;
      await save(batch, suite);
      await render();
      const elapsed = performance.now() - started;
      const left = elapsed * (plan.length - batch) / (batch - offset);
      console.error(`Saved ${batch}/${plan.length} · elapsed ${duration(elapsed)} · estimated remaining ${duration(left)} · ${join(report, "README.md")}`);
    }
  }
  if (offset === plan.length) {
    await save(offset, plan.at(-1)!.suite);
    await render();
  }
  await save(plan.length, plan.at(-1)!.suite, true);
}
console.error(`Report: ${join(report, "README.md")}`);

if (args.expand) {
  const { closePairs } = await import("./panel-report.ts");
  const [pilot] = await load([dir]);
  const close = closePairs(pilot?.panel?.comparisons ?? []);
  if (close.length) {
    console.error("Remeasuring at calibrated size for", close.join(", "));
    const command = [process.execPath, import.meta.path, "--profile", "calibrated"];
    if (args.balanced) command.push("--balanced");
    if (seed !== undefined) command.push("--seed", String(seed));
    const child = Bun.spawn(command, { cwd: ROOT, stdout: "inherit", stderr: "inherit" });
    if (await child.exited !== 0) throw new Error("Calibrated run failed");
  }
}
