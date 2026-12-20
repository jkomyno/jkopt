#!/usr/bin/env bun
/**
 * Renders benchmark runs into markdown tables and a JSON summary for the site.
 *
 *   bun bench/src/render.ts benchmarks/runs/<run> [more runs] [--out benchmarks/report]
 *
 * With no run given it renders every run under benchmarks/runs. Runs
 * are kept separate to avoid mixing revisions and settings.
 */
import { mkdir, readdir } from "node:fs/promises";
import { join, resolve } from "node:path";
import { parseArgs } from "node:util";

import { publish, type Progress } from "./checkpoint.ts";
import { BASELINE, duration } from "./profiles.ts";
import { FAMILIES, parseRow, type Family, type Manifest, type Row } from "./schema.ts";
import { compare, median, performanceProfile, range, shiftedGeomean, type Range } from "./stats.ts";

const ROOT = resolve(import.meta.dir, "../..");

/** Shifts for the geometric mean, in ms: small for continuous solves, one second for MILP. */
export const SHIFT_MS: Record<Family, number> = { lp: 10, qp: 10, socp: 10, milp: 1000 };

export const FAMILY_NAMES: Record<Family, string> = {
  lp: "Linear programs",
  qp: "Convex quadratic programs",
  socp: "Second-order cone programs",
  milp: "Mixed-integer linear programs",
};

const series = (r: Pick<Row, "solver" | "variant">) => `${r.solver}/${r.variant}`;
const BASE = series(BASELINE);

/** One solver configuration on one instance, across trials. */
export interface Outcome {
  solved: boolean;
  times: Range | null;
  primal: number | null;
  dual: number | null;
  ref_error: number | null;
  gap: number | null;
  iterations: number | null;
  nodes: number | null;
  status: Row["status"];
}

export interface SeriesSummary {
  series: string;
  solver: string;
  variant: string;
  version: string | null;
  instances: number;
  solved: number;
  available: number;
  sgm_ms: number | null;
  ratio: number | null;
  paired_ratio: number | null;
  paired: number;
  /** Instances where jkopt was faster, tied or slower than this series. */
  jkopt_faster: number;
  ties: number;
  jkopt_slower: number;
  median_primal: number | null;
  median_dual: number | null;
  median_ref_error: number | null;
  median_gap: number | null;
  median_iterations: number | null;
  median_nodes: number | null;
}

export interface Setting {
  family: Family;
  suite: string;
  tolerance: number;
  limit_s: number;
  instances: string[];
  references: Record<string, number | null>;
  outcomes: Record<string, Record<string, Outcome>>;
  unavailable: string[];
  summary: SeriesSummary[];
  profile: { taus: number[]; curves: Record<string, number[]> };
}

function outcome(rows: Row[]): Outcome {
  const solved = rows.every((r) => r.checked && r.solve_ms != null);
  const pick = (f: (r: Row) => number | null) =>
    median(rows.map(f).filter((v): v is number => v != null));
  const statuses = rows.map((r) => r.status);
  return {
    solved,
    times: solved ? range(rows.map((r) => r.solve_ms!)) : null,
    primal: pick((r) => r.primal),
    dual: pick((r) => r.dual),
    ref_error: pick((r) => r.ref_error),
    gap: pick((r) => r.gap),
    iterations: pick((r) => r.iterations),
    nodes: pick((r) => r.nodes),
    status: statuses.includes("unavailable") ? "unavailable" : statuses.find((s) => s !== "optimal") ?? statuses[0]!,
  };
}

const TAUS = [1, 1.25, 1.5, 2, 3, 5, 10, 20, 50, 100];

export function summarize(rows: Row[]): Setting[] {
  const groups = Map.groupBy(rows, (r) => [r.family, r.suite, r.tolerance, r.limit_s].join("\t"));
  return [...groups.values()].map((group) => {
    const first = group[0]!;
    const instances = [...new Set(group.map((r) => r.instance))].sort();
    const references = Object.fromEntries(group.map((r) => [r.instance, r.ref_objective]));
    const bySeries = Map.groupBy(group, series);
    const outcomes: Setting["outcomes"] = {};
    const unavailable: string[] = [];
    for (const [name, list] of bySeries) {
      const excluded = list.filter((r) => r.status === "unavailable");
      if (excluded.length) {
        const reasons = [...new Set(excluded.map((r) => r.raw_status))].join(", ");
        unavailable.push(`${name} (${new Set(excluded.map((r) => r.instance)).size} of ${instances.length}, ${reasons})`);
      }
      if (excluded.length === list.length) continue;
      const byInstance = Map.groupBy(list, (r) => r.instance);
      outcomes[name] = Object.fromEntries([...byInstance].map(([i, rs]) => [i, outcome(rs)]));
    }
    const limit = first.limit_s * 1000;
    const shift = SHIFT_MS[first.family];
    const effective = (o: Outcome | undefined) => (o?.solved && o.times ? o.times.median : limit);
    const sgm = (name: string) => {
      const results = instances.map((i) => outcomes[name]?.[i]);
      if (results.some((o) => !o || o.status === "unavailable")) return null;
      return shiftedGeomean(results.map(effective), shift);
    };
    const base = outcomes[BASE];
    const baseSgm = base ? sgm(BASE) : null;
    const summary = Object.keys(outcomes).map((name): SeriesSummary => {
      const mine = outcomes[name]!;
      const solvedHere = instances.filter((i) => mine[i]?.solved);
      const paired = base ? solvedHere.filter((i) => base[i]?.solved) : [];
      const verdicts = paired.map((i) => compare(mine[i]!.times!, base![i]!.times!));
      const ratios = paired.map((i) => mine[i]!.times!.median / Math.max(base![i]!.times!.median, 1e-6));
      const own = sgm(name);
      const med = (f: (o: Outcome) => number | null) =>
        median(solvedHere.map((i) => f(mine[i]!)).filter((v): v is number => v != null));
      const [solver, variant] = name.split("/") as [string, string];
      return {
        series: name,
        solver,
        variant,
        version: group.find((r) => series(r) === name)?.version ?? null,
        instances: instances.length,
        solved: solvedHere.length,
        available: Object.values(mine).filter((o) => o.status !== "unavailable").length,
        sgm_ms: own,
        ratio: own != null && baseSgm ? own / baseSgm : null,
        paired_ratio: ratios.length ? Math.exp(ratios.reduce((a, r) => a + Math.log(r), 0) / ratios.length) : null,
        paired: paired.length,
        jkopt_faster: verdicts.filter((v) => v === "loss").length,
        ties: verdicts.filter((v) => v === "tie").length,
        jkopt_slower: verdicts.filter((v) => v === "win").length,
        median_primal: med((o) => o.primal),
        median_dual: med((o) => o.dual),
        median_ref_error: med((o) => o.ref_error),
        median_gap: med((o) => o.gap),
        median_iterations: med((o) => o.iterations),
        median_nodes: med((o) => o.nodes),
      };
    });
    summary.sort((a, b) => (a.series === BASE ? -1 : b.series === BASE ? 1 : (a.sgm_ms ?? Infinity) - (b.sgm_ms ?? Infinity)));
    const times = new Map(
      Object.entries(outcomes).filter(([name]) => sgm(name) != null).map(([name, perInstance]) => [
        name,
        new Map(instances.map((i) => [i, perInstance[i]?.solved ? perInstance[i]!.times!.median : null])),
      ]),
    );
    const curves = Object.fromEntries(performanceProfile(times, TAUS));
    return {
      family: first.family,
      suite: first.suite,
      tolerance: first.tolerance,
      limit_s: first.limit_s,
      instances,
      references,
      outcomes,
      unavailable,
      summary,
      profile: { taus: TAUS, curves },
    };
  }).sort((a, b) =>
    FAMILIES.indexOf(a.family) - FAMILIES.indexOf(b.family) ||
    a.suite.localeCompare(b.suite) || a.tolerance - b.tolerance || a.limit_s - b.limit_s);
}

const sig = (v: number | null, digits = 3) => (v == null ? "-" : v >= 1000 ? Math.round(v).toLocaleString("en-US") : Number(v.toPrecision(digits)).toString());
const sci = (v: number | null) => (v == null ? "-" : v === 0 ? "0" : v.toExponential(1));
const times = (v: number | null) => (v == null ? "-" : v >= 100 || v < 0.1 ? `${sig(v)}×` : `${v.toFixed(2)}×`);
const STATUS_MARK: Partial<Record<Row["status"], string>> = {
  time_limit: "TL",
  iteration_limit: "IL",
  node_limit: "NL",
  memory_limit: "ML",
  error: "err",
  unavailable: "n/a",
};

function table(head: string[], align: ("l" | "r")[], rows: string[][]): string {
  const sep = head.map((_, i) => (align[i] === "r" ? "---:" : "---"));
  return [head, sep, ...rows].map((cells) => `| ${cells.join(" | ")} |`).join("\n");
}

const title = (s: Setting) =>
  `${s.suite}, tolerance ${s.tolerance.toExponential(0)}, ${s.limit_s} s limit, ${s.instances.length} instance${s.instances.length === 1 ? "" : "s"}`;

export function overview(s: Setting): string {
  const milp = s.family === "milp";
  const head = [
    "Solver", "Solved / available", "Time SGM", "Time / jkopt", "Paired / jkopt",
    "jkopt faster · tie · slower", "Median error to optimum", milp ? "Median MIP gap" : "Median duality gap",
    "Median primal residual", ...(milp ? [] : ["Median dual residual"]), "Median iterations", ...(milp ? ["Median nodes"] : []),
  ];
  const rows = s.summary.map((m) => [
    `${m.series}${m.version ? ` ${m.version}` : ""}`,
    `${m.solved}/${m.available}`,
    duration(m.sgm_ms),
    m.series === BASE ? "1.00×" : times(m.ratio),
    m.series === BASE ? "-" : m.paired ? `${times(m.paired_ratio)} (${m.paired})` : "-",
    m.series === BASE ? "-" : `${m.jkopt_faster} · ${m.ties} · ${m.jkopt_slower}`,
    sci(m.median_ref_error),
    sci(m.median_gap),
    sci(m.median_primal), ...(milp ? [] : [sci(m.median_dual)]),
    sig(m.median_iterations),
    ...(milp ? [sig(m.median_nodes)] : []),
  ]);
  const note = s.unavailable.length ? `\n\nUnavailable for some or all inputs — ${s.unavailable.join(", ")}.` : "";
  return table(head, head.map((_, i) => i ? "r" : "l"), rows) + note;
}

const labels: Record<string, string> = {
  highs: "HiGHS", gurobi: "Gurobi", scip: "SCIP", clarabel: "Clarabel", osqp: "OSQP",
  pdlp: "PDLP", piqp: "PIQP", proxqp: "ProxQP", scs: "SCS", ecos: "ECOS",
};

/** Pair each native jkopt backend with the same competitor on common checked inputs. */
export function comparisons(s: Setting, gpu: string | null) {
  const others = s.summary.filter((m) => m.solver !== "jkopt");
  if (!others.length || !s.summary.some((m) => m.solver === "jkopt")) return "";
  const devices: [string, string][] = [[BASE, "CPU f64"]];
  if (s.family !== "milp") devices.push(
    ["jkopt/wgpu-f32", gpu?.startsWith("Vulkan") ? "Vulkan f32" : "Metal f32"],
    ["jkopt/cuda-f64", "CUDA f64"],
  );
  const rows = others.map((other) => {
    const name = labels[other.solver] ?? other.solver;
    const label = other.variant === "default" ? name : `${name} ${other.variant}`;
    return [label, ...devices.map(([key]) => {
      const ours = s.outcomes[key];
      const theirs = s.outcomes[other.series]!;
      if (!ours) return "";
      const pairs = s.instances.filter((i) => ours[i]?.solved && theirs[i]?.solved &&
        ours[i]!.times!.median > 0 && theirs[i]!.times!.median > 0);
      if (!pairs.length) return "—";
      const logs = pairs.map((i) => Math.log(theirs[i]!.times!.median / ours[i]!.times!.median));
      return `${times(Math.exp(logs.reduce((a, b) => a + b) / pairs.length))} (${pairs.length})`;
    })];
  });
  return table(["Against", ...devices.map(([, label]) => label)], ["l", "r", "r", "r"], rows);
}

function perInstance(s: Setting, cell: (o: Outcome) => string, best?: (o: Outcome) => number | null): string {
  const names = s.summary.map((m) => m.series);
  const rows = s.instances.map((i) => {
    const values = names.map((n) => s.outcomes[n]?.[i]);
    const scores = best ? values.map((o) => (o?.solved ? best(o) : null)) : [];
    const top = Math.min(...scores.filter((v): v is number => v != null));
    return [
      i,
      sig(s.references[i] ?? null, 8),
      ...values.map((o, k) => {
        if (!o) return "-";
        if (!o.solved && (o.status === "optimal" || o.status === "infeasible" || o.status === "unbounded")) return `${o.status} (unchecked)`;
        const text = o.solved ? cell(o) : (STATUS_MARK[o.status] ?? o.status);
        return scores[k] === top && Number.isFinite(top) ? `**${text}**` : text;
      }),
    ];
  });
  return table(["Instance", "Optimum", ...names], ["l", "r", ...names.map(() => "r" as const)], rows);
}

function details(s: Setting): string {
  const milp = s.family === "milp";
  return [
    `### ${title(s)}`,
    overview(s),
    "#### Solve time (median over trials)",
    perInstance(s, (o) => duration(o.times?.median ?? null), (o) => o.times?.median ?? null),
    "#### Relative error to the known optimum",
    perInstance(s, (o) => sci(o.ref_error)),
    milp ? "#### Final MIP gap" : "#### Relative duality gap (independent check)",
    perInstance(s, (o) => sci(o.gap)),
    "#### Primal residual",
    perInstance(s, (o) => sci(o.primal)),
    ...(milp ? [] : ["#### Dual residual", perInstance(s, (o) => sci(o.dual))]),
    milp ? "#### Nodes" : "#### Iterations",
    perInstance(s, (o) => sig(milp ? o.nodes : o.iterations)),
  ].join("\n\n");
}

const LEGEND = `**jkopt speedup** is competitor time divided by jkopt time. Above 1× favors jkopt.
Parentheses show how many inputs both verified. Empty device cells mean no measurement.
Native wgpu uses Metal on macOS and Vulkan on Linux. No browser timing is included.

Solved / available excludes unavailable licenses and packages. Time SGM is omitted
when coverage is incomplete. Solved means every trial passed an independent check of feasibility,
optimality and the claimed status at the stated tolerance, outside the timed region.
Time SGM is the shifted geometric mean of the median solve time, shift ${SHIFT_MS.lp} ms for
continuous families and ${SHIFT_MS.milp} ms for MILP, counting unsolved instances at the time
limit. Time / jkopt divides it by \`${BASE}\`; above 1 means slower than jkopt.
Paired / jkopt is the geometric mean of per-instance time ratios over instances both
solved, with their count. The next column counts those instances by whether jkopt was
faster, tied or slower. With several trials, only nonoverlapping ranges count.
TL, IL, NL, ML and err mark time, iteration, node and memory limits and errors.
Bold marks the fastest solved configuration.`;

function machineLine(m: Manifest) {
  const x = m.machine;
  return `${x.cpu}, ${x.cores} cores, ${x.memory_gib} GiB, ${x.os} ${x.arch}${x.gpu ? `, ${x.gpu}` : ""}`;
}

function runsTable(manifests: Manifest[]) {
  return table(
    ["Run", "Profile", "Date", "Commit", "Solvers"],
    ["l", "l", "l", "l", "l"],
    manifests.map((m) => [
      m.run,
      m.profile,
      m.created.slice(0, 10),
      `${m.git.rev.slice(0, 7)}${m.git.dirty ? " (dirty)" : ""}`,
      Object.entries(m.solvers).map(([k, v]) => `${k} ${v ?? "n/a"}`).join(", "),
    ]),
  );
}

export interface Group {
  machine: string;
  manifests: Manifest[];
  progress?: Progress;
  settings: Setting[];
}

export async function load(dirs: string[]): Promise<Group[]> {
  const loaded = await Promise.all(
    dirs.map(async (dir) => {
      const manifest = (await Bun.file(join(dir, "manifest.json")).json()) as Manifest;
      const state = Bun.file(join(dir, "checkpoint.json"));
      const progress: Progress | undefined = await state.exists() ? await state.json() : undefined;
      const file = Bun.file(join(dir, "rows.jsonl"));
      const text = await file.exists() ? await file.text() : "";
      const lines = text.split("\n").filter(Boolean).slice(0, progress?.completed);
      if (progress && lines.length !== progress.completed) throw new Error(`Incomplete checkpoint in ${dir}`);
      const rows = lines.map((l, n) => parseRow(JSON.parse(l), `${dir}:${n + 1}`));
      return { manifest, rows, progress };
    }),
  );
  return loaded.map(({ manifest, rows, progress }) => ({
    machine: machineLine(manifest),
    manifests: [manifest],
    progress,
    settings: summarize(rows),
  }));
}

export function renderIndex(groups: Group[]): string {
  const parts = [
    "# Benchmark results",
    "<!-- Generated by bench/src/render.ts. Do not edit by hand. -->",
    "Each table compares solvers on the same machine, inputs, tolerance and time limit.",
    "Run `mise run bench -- --list` for the profiles and [bench/README.md](https://github.com/jkomyno/jkopt/blob/main/bench/README.md) for the method.",
    LEGEND,
  ];
  for (const g of groups) {
    parts.push(`## ${g.machine}`, runsTable(g.manifests));
    if (g.progress) parts.push(`**${g.progress.completed} / ${g.progress.total} measurements saved**`);
    for (const family of FAMILIES) {
      const settings = g.settings.filter((s) => s.family === family);
      if (!settings.length) continue;
      parts.push(`### ${FAMILY_NAMES[family]}`, `Per-instance tables: [${family}.md](${family}.md).`);
      for (const s of settings) {
        parts.push(`#### ${title(s)}`);
        const paired = comparisons(s, g.manifests[0]?.machine.gpu ?? null);
        if (paired) parts.push(paired);
        parts.push(overview(s));
      }
    }
  }
  return parts.join("\n\n") + "\n";
}

export function renderFamily(groups: Group[], family: Family): string | null {
  const parts = [`# ${FAMILY_NAMES[family]}`, "<!-- Generated by bench/src/render.ts. Do not edit by hand. -->", LEGEND];
  let any = false;
  for (const g of groups) {
    const settings = g.settings.filter((s) => s.family === family);
    if (!settings.length) continue;
    any = true;
    parts.push(`## ${g.machine}`, ...settings.map(details));
  }
  return any ? parts.join("\n\n") + "\n" : null;
}

if (import.meta.main) {
  const { values, positionals } = parseArgs({
    allowPositionals: true,
    options: { out: { type: "string", default: join(ROOT, "benchmarks/report") } },
  });
  let dirs = positionals.map((p) => resolve(p));
  if (!dirs.length) {
    const runs = join(ROOT, "benchmarks/runs");
    dirs = (await readdir(runs, { withFileTypes: true }))
      .filter((d) => d.isDirectory())
      .map((d) => join(runs, d.name));
  }
  const groups = await load(dirs);
  const out = resolve(values.out!);
  await mkdir(out, { recursive: true });
  await publish(join(out, "README.md"), renderIndex(groups));
  for (const family of FAMILIES) {
    const text = renderFamily(groups, family);
    if (text) await publish(join(out, `${family}.md`), text);
  }
  await publish(join(out, "summary.json"), JSON.stringify({ generated: new Date().toISOString(), groups }, null, 1) + "\n");
  console.error(`rendered ${dirs.length} runs into ${out}`);
}
