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
import type { PanelReport, Sampling } from "./panel-report.ts";
import { BASELINE, duration, settings, type Profile } from "./profiles.ts";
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
  complete: boolean;
  checked: boolean;
  on_time: boolean;
  late: boolean;
  solved: boolean;
  lp_proof?: Row["lp_proof"];
  milp?: {
    sense: "min" | "max" | null;
    objective: number | null;
    bound: number | null;
    improvement: number | null;
    first_incumbent_ms: number | null;
    reference_agrees: boolean;
    proof_verified: boolean;
    errors: string[];
  };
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
  completed: number;
  checked: number;
  late: number;
  milp?: {
    numerical: number;
    points: number;
    reference: number;
    infeasible_reference: number;
    proofs: number;
    objective: Tally;
    bound: Tally;
    gap: Tally;
  };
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

interface Route {
  instance: string;
  variant: string;
  heldOutMs: number | null;
}

export interface Setting {
  routes?: Route[];
  family: Family;
  suite: string;
  tolerance: number;
  limit_s: number;
  instances: string[];
  references: Record<string, number | null>;
  ref_status: Record<string, string | null>;
  outcomes: Record<string, Record<string, Outcome>>;
  unavailable: string[];
  summary: SeriesSummary[];
  profile: { taus: number[]; curves: Record<string, number[]> };
}

const bestKnown = (status: string | null) => status === "best_known" || status === "best";
const knownOptimum = (status: string | null) => status === "optimal" || status === "opt";

function outcome(rows: Row[], trials: number): Outcome {
  const complete = rows.length === trials && new Set(rows.map((r) => r.trial)).size === trials &&
    rows.every((r) => Number.isSafeInteger(r.trial) && r.trial >= 0 && r.trial < trials);
  const checked = complete && rows.every((r) => r.checked && !r.error && r.status !== "unavailable" &&
    (r.schema !== 1 || r.family !== "milp" || r.status !== "infeasible" || r.ref_status === "infeasible"));
  const late = rows.some((r) => r.solve_ms != null && r.solve_ms > r.limit_s * 1000);
  const on_time = !late && rows.every((r) => r.solve_ms != null && Number.isFinite(r.solve_ms) && r.solve_ms >= 0);
  const solved = checked && on_time;
  const pick = (f: (r: Row) => number | null) =>
    median(rows.map(f).filter((v): v is number => v != null));
  const statuses = rows.map((r) => r.status);
  const first = rows[0]!;
  // Never infer point checks, bound validity or proof replay from a legacy status.
  let milp: Outcome["milp"];
  if (first.family === "milp" && first.schema !== 1) {
    const sense = first.milp?.sense ?? null;
    const point = rows.every((r) => r.milp?.point_checked && r.objective != null);
    const bound = rows.every((r) => r.milp?.bound_consistent && r.bound != null);
    const objective = point ? pick((r) => r.objective) : null;
    milp = {
      sense,
      objective,
      bound: bound ? pick((r) => r.bound) : null,
      improvement: bestKnown(first.ref_status) && objective != null && first.ref_objective != null
        ? (objective - first.ref_objective) * (sense === "min" ? -1 : 1) : null,
      first_incumbent_ms: point ? pick((r) => r.first_incumbent_ms) : null,
      reference_agrees: rows.every((r) => r.milp?.reference_agrees),
      proof_verified: rows.every((r) => r.milp?.proof_verified),
      errors: [...new Set(rows.flatMap((r) => {
        if (r.error) return [r.error];
        if (r.status === "error" || r.status === "numerical") return [r.raw_status || r.status];
        if (!r.checked && (r.status === "optimal" || r.status === "infeasible")) return ["unchecked claim"];
        return [];
      }))],
    };
  }
  return {
    complete, checked, on_time, late, solved, milp,
    lp_proof: complete && rows.every((r) => !r.error && r.schema !== 1 && r.lp_proof === first.lp_proof &&
      r.status === first.status && r.ref_status === first.ref_status) ? first.lp_proof : undefined,
    times: solved ? range(rows.map((r) => r.solve_ms!)) : null,
    primal: pick((r) => r.primal),
    dual: pick((r) => r.dual),
    ref_error: pick((r) => r.family !== "milp" || knownOptimum(r.ref_status) ? r.ref_error : null),
    gap: milp && (milp.objective == null || milp.bound == null || rows.some((r) => r.gap == null))
      ? null : pick((r) => r.gap),
    iterations: pick((r) => r.iterations),
    nodes: pick((r) => r.nodes),
    status: statuses.includes("unavailable") ? "unavailable" : statuses.find((s) => s !== "optimal") ?? statuses[0]!,
  };
}

type Tally = { wins: number; ties: number; losses: number; jkopt_only: number; peer_only: number };

function milpSummary(instances: string[], mine: Record<string, Outcome>, base?: Record<string, Outcome>) {
  const available = Object.values(mine).filter((o) => o.complete && o.status !== "unavailable" && o.on_time);
  const count = (test: (o: Outcome) => boolean) => available.filter(test).length;
  function tally(field: "objective" | "bound" | "gap"): Tally {
    const result = { wins: 0, ties: 0, losses: 0, jkopt_only: 0, peer_only: 0 };
    if (!base || base === mine) return result;
    const score = (o: Outcome) => o.on_time && o.milp && !o.milp.errors.length
      ? (field === "gap" ? o.gap : o.milp[field]) : null;
    for (const i of instances) {
      const ours = base[i], peer = mine[i];
      if (!ours?.complete || !peer?.complete || ours.status === "unavailable" || peer.status === "unavailable") continue;
      const a = score(ours), b = score(peer);
      if (a == null || b == null) {
        if (a != null) result.jkopt_only++;
        if (b != null) result.peer_only++;
        continue;
      }
      const sense = ours.milp!.sense;
      if (!sense || sense !== peer.milp!.sense) continue;
      const lower = field === "gap" || sense === (field === "bound" ? "max" : "min");
      if (Math.abs(a - b) <= 1e-8 * Math.max(1, Math.abs(a), Math.abs(b))) result.ties++;
      else if ((a < b) === lower) result.wins++;
      else result.losses++;
    }
    return result;
  }
  return {
    numerical: count((o) => o.solved && o.status === "optimal"),
    points: count((o) => o.milp?.objective != null),
    reference: count((o) => !!o.milp?.reference_agrees),
    infeasible_reference: count((o) => o.status === "infeasible" && !!o.milp?.reference_agrees),
    proofs: count((o) => !!o.milp?.proof_verified),
    objective: tally("objective"),
    bound: tally("bound"),
    gap: tally("gap"),
  };
}

const TAUS = [1, 1.25, 1.5, 2, 3, 5, 10, 20, 50, 100];

// Calibrate only on earlier trials of this input, machine and setting.
// Keep a failed final trial visible even when another device succeeded.
function calibrate(group: Row[], trials: number): Route[] {
  if (trials < 3 || !group.some((r) => r.solver === "jkopt" && r.device !== "cpu")) return [];
  const routes: Route[] = [];
  const native = group.filter((r) => r.solver === "jkopt");
  for (const [instance, rows] of Map.groupBy(native, (r) => r.instance)) {
    const choices = [];
    for (const [variant, runs] of Map.groupBy(rows, (r) => r.variant)) {
      const earlier = outcome(runs.filter((r) => r.trial < trials - 1), trials - 1);
      if (earlier.times) choices.push({ variant, time: earlier.times.median });
    }
    const best = choices.sort((a, b) => a.time - b.time || a.variant.localeCompare(b.variant))[0];
    if (!best) continue;
    const final = rows.filter((r) => r.variant === best.variant && r.trial === trials - 1);
    const heldOut = final.length === 1 ? outcome([{ ...final[0]!, trial: 0 }], 1) : null;
    routes.push({ instance, variant: best.variant, heldOutMs: heldOut?.times?.median ?? null });
  }
  return routes;
}

export function summarize(rows: Row[], config?: PlanConfig): Setting[] {
  const groups = Map.groupBy(rows, (r) => [r.family, r.suite, r.tolerance, r.limit_s].join("\t"));
  return [...groups.values()].map((group) => {
    const first = group[0]!;
    const trials = config?.trials ? settings(config, first.suite, first.family, config.overrideTrials).trials
      : group.reduce((n, r) => Math.max(n, r.trial + 1), 1);
    const instances = [...new Set(group.map((r) => r.instance))].sort();
    const references = Object.fromEntries(group.map((r) => [r.instance, r.ref_objective]));
    const bySeries = Map.groupBy(group, series);
    const outcomes: Setting["outcomes"] = {};
    const unavailable: string[] = [];
    for (const [name, list] of bySeries) {
      const excluded = list.filter((r) => r.status === "unavailable");
      if (excluded.length) {
        const reasons = [...new Set(excluded.map((r) => r.raw_status || r.error || "unavailable"))].join(", ");
        unavailable.push(`${name} (${new Set(excluded.map((r) => r.instance)).size} of ${instances.length}, ${reasons})`);
      }
      if (excluded.length === list.length) continue;
      const byInstance = Map.groupBy(list, (r) => r.instance);
      outcomes[name] = Object.fromEntries([...byInstance].map(([i, rs]) => [i, outcome(rs, trials)]));
    }
    const limit = first.limit_s * 1000;
    const shift = SHIFT_MS[first.family];
    const effective = (o: Outcome | undefined) => (o?.solved && o.times ? o.times.median : limit);
    const sgm = (name: string) => {
      const results = instances.map((i) => outcomes[name]?.[i]);
      if (results.some((o) => !o?.complete || o.status === "unavailable")) return null;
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
        completed: Object.values(mine).filter((o) => o.complete).length,
        available: Object.values(mine).filter((o) => o.complete && o.status !== "unavailable").length,
        checked: Object.values(mine).filter((o) => o.checked).length,
        late: Object.values(mine).filter((o) => o.late).length,
        milp: first.family === "milp" && first.schema !== 1 ? milpSummary(instances, mine, base) : undefined,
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
      routes: calibrate(group, trials),
      family: first.family,
      suite: first.suite,
      tolerance: first.tolerance,
      limit_s: first.limit_s,
      instances,
      references,
      ref_status: Object.fromEntries(group.map((r) => [r.instance, r.ref_status])),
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
  const result = table(head, head.map((_, i) => i ? "r" : "l"), rows) + note;
  if (s.suite === "miplib-infeas" && s.summary.some(({ series }) =>
    Object.values(s.outcomes[series]!).some((o) => o.lp_proof))) {
    const evidence = table(
      ["Solver", "Binary64 proofs", "Of which match archive", "Of which differ after rounding"],
      ["l", "r", "r", "r"],
      s.summary.map(({ series }) => {
        const proofs = Object.values(s.outcomes[series]!).filter((o) => o.lp_proof);
        return [series, String(proofs.length), String(proofs.filter((o) => o.checked).length),
          String(proofs.filter((o) => o.lp_proof === "input_rounding").length)];
      }),
    );
    return result + "\n\n" + evidence + "\n\nProof counts include late returns. Solved cases require on-time archive agreement.";
  }
  if (!milp || !s.summary.length) return result;
  if (!s.summary.some((m) => m.milp)) return result + "\n\nLegacy run. Separate MILP evidence is unavailable.";
  const evidence = table(
    ["Solver", "Gap closed", "Valid points", "Reference matches", "Of which infeasible", "Proofs replayed", "Late returns"],
    ["l", "r", "r", "r", "r", "r", "r"],
    s.summary.map(({ series, milp: e, late }) => [series, ...[e!.numerical, e!.points, e!.reference,
      e!.infeasible_reference, e!.proofs, late].map(String)]),
  );
  const peers = s.summary.filter((m) => m.series !== BASE);
  const score = (t: Tally) => `${t.wins} · ${t.ties} · ${t.losses} (${t.jkopt_only} / ${t.peer_only})`;
  const ranks = s.outcomes[BASE] && peers.length ? table(
    ["Against", "Objective", "Bound", "Gap"], ["l", "r", "r", "r"],
    peers.map(({ series, milp: e }) => [series, score(e!.objective), score(e!.bound), score(e!.gap)]),
  ) : "";
  return [result, evidence, ranks].filter(Boolean).join("\n\n");
}

const labels: Record<string, string> = {
  highs: "HiGHS", gurobi: "Gurobi", scip: "SCIP", clarabel: "Clarabel", osqp: "OSQP",
  pdlp: "PDLP", piqp: "PIQP", proxqp: "ProxQP", scs: "SCS", ecos: "ECOS",
};

/** Pair each native jkopt backend with the same competitor on common checked inputs. */
export function comparisons(s: Setting, gpu: string | null, cpuOnly = false) {
  const others = s.summary.filter((m) => m.solver !== "jkopt");
  if (!others.length || !s.summary.some((m) => m.solver === "jkopt")) return "";
  const devices: [string, string][] = [[BASE, "CPU f64"]];
  if (!cpuOnly && s.family !== "milp") devices.push(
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

function perInstance(s: Setting, cell: (o: Outcome) => string, best?: (o: Outcome) => number | null, final = false): string {
  const names = s.summary.map((m) => m.series);
  const rows = s.instances.map((i) => {
    const status = s.ref_status[i] ?? null;
    const label = bestKnown(status) ? "best known" : status;
    const reference = s.references[i];
    const values = names.map((n) => s.outcomes[n]?.[i]);
    const scores = best ? values.map((o) => (o?.solved ? best(o) : null)) : [];
    const top = Math.min(...scores.filter((v): v is number => v != null));
    return [
      i,
      s.suite === "miplib-infeas" ? label ?? "-" : s.family === "milp" ? [reference, label].filter((x) => x != null).join(" ") || "-" : sig(reference ?? null, 8),
      ...values.map((o, k) => {
        if (!o) return "-";
        if (!o.complete) return "partial";
        if (o.status === "unavailable") return "n/a";
        const mark = o.late ? "late" : !o.on_time ? "no valid time" : STATUS_MARK[o.status];
        if (final && o.milp) {
          const value = cell(o);
          const suffix = [mark, ...o.milp.errors.map((e) => e.replaceAll("|", "\\|").replaceAll("\n", " "))].filter(Boolean);
          return suffix.length ? `${value} (${suffix.join(", ")})` : value;
        }
        if (o.lp_proof && !o.checked) {
          const reason = o.lp_proof === "input_rounding" ? "input rounding" : "archive mismatch";
          return `${o.status} (binary64 verified, ${reason}${o.late ? ", late" : ""})`;
        }
        if (o.late) return o.checked ? "checked (late)" : "late";
        if (!o.on_time && o.checked) return "checked (no valid time)";
        if (!o.solved && (o.status === "optimal" || o.status === "infeasible" || o.status === "unbounded")) return `${o.status} (unchecked)`;
        const text = o.solved ? cell(o) : (STATUS_MARK[o.status] ?? o.status);
        return scores[k] === top && Number.isFinite(top) ? `**${text}**` : text;
      }),
    ];
  });
  return table(["Instance", "Reference", ...names], ["l", "r", ...names.map(() => "r" as const)], rows);
}

/** Show the fastest checked configuration separately from like-for-like PDHG. */
export function deviceTable(s: Setting): string {
  if (s.family === "milp") return "";
  const variants = s.summary.filter((m) => m.solver === "jkopt").map((m) => m.variant);
  const gpu = variants.filter((v) => v === "wgpu-f32" || v === "cuda-f64");
  if (!gpu.length) return "";
  const cpu = variants.filter((v) => v.startsWith("cpu-"));
  const routes = new Map(s.routes?.map((r) => [r.instance, r]));
  const rows = s.instances.map((i) => {
    const ms = (variant: string) => s.outcomes["jkopt/" + variant]?.[i]?.times?.median;
    const best = (list: string[]) => {
      const v = list.filter((v) => ms(v) != null).sort((a, b) => ms(a)! - ms(b)!)[0];
      return v ? v + " " + duration(ms(v)!) : "—";
    };
    const cells = [i, best(cpu), ...gpu.map((v) => best([v]))];
    if (s.family !== "socp") for (const v of gpu) {
      const host = ms(v === "wgpu-f32" ? "cpu-f32" : "cpu-f64-pdhg");
      const device = ms(v);
      cells.push(host && device ? times(host / device) : "—");
    }
    if (routes.size) {
      const r = routes.get(i);
      cells.push(r ? r.variant + " " + (r.heldOutMs == null ? "miss" : duration(r.heldOutMs)) : "—");
    }
    return cells;
  });
  const head = ["Instance", "Best CPU", ...gpu,
    ...(s.family === "socp" ? [] : gpu.map((v) => "PDHG CPU / " + v)),
    ...(routes.size ? ["Earlier choice on final trial"] : [])];
  return table(head, head.map((_, i) => i ? "r" : "l"), rows);
}

function details(s: Setting): string {
  const milp = s.family === "milp";
  const devices = deviceTable(s);
  return [
    `### ${title(s)}`,
    overview(s),
    ...(devices ? ["#### Checked device comparisons", devices] : []),
    "#### Solve time (median over trials)",
    perInstance(s, (o) => duration(o.times?.median ?? null), (o) => o.times?.median ?? null),
    "#### Relative error to the known optimum",
    perInstance(s, (o) => sci(o.ref_error)),
    ...(milp && s.summary.some((m) => m.milp) ? [
      "#### Final checked objective",
      perInstance(s, (o) => String(o.milp?.objective ?? "-"), undefined, true),
      "#### Signed improvement over best known (positive is better)",
      perInstance(s, (o) => String(o.milp?.improvement ?? "-"), undefined, true),
      "#### Final consistent bound",
      perInstance(s, (o) => String(o.milp?.bound ?? "-"), undefined, true),
      "#### First incumbent time",
      perInstance(s, (o) => duration(o.milp?.first_incumbent_ms ?? null), undefined, true),
    ] : []),
    milp ? "#### Final MIP gap" : "#### Relative duality gap (independent check)",
    perInstance(s, (o) => sci(o.gap), undefined, milp),
    "#### Primal residual",
    perInstance(s, (o) => sci(o.primal)),
    ...(milp ? [] : ["#### Dual residual", perInstance(s, (o) => sci(o.dual))]),
    milp ? "#### Nodes" : "#### Iterations",
    perInstance(s, (o) => sig(milp ? o.nodes : o.iterations)),
  ].join("\n\n");
}

const LEGEND = `**jkopt speedup** is competitor time divided by jkopt time. Above 1× favors jkopt.
Parentheses show how many inputs both solved. Empty device cells mean no measurement.
Native wgpu uses Metal on macOS and Vulkan on Linux. No browser timing is included.

Available counts complete instance blocks with no unavailable trials. Solved requires
every planned trial to pass the check and return within budget. Time SGM is omitted
when coverage is incomplete. MILP counts overlap. A checked point with a closed
reported gap or a corroborated infeasibility can count as solved. Reference agreement
and independent proof replay are separate. Late final values are diagnostic only.
MILP quality tables show jkopt wins · ties · losses on each metric's shared support
and (jkopt only / peer only) among available pairs. Rankings exclude flagged values.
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

interface PlanConfig extends Profile {
  sampling?: Sampling;
  overrideTrials?: number;
  scheduledByFamily?: Partial<Record<Family, number>>;
}

function coverage(rows: Row[], scheduled: PlanConfig["scheduledByFamily"]) {
  const groups = Map.groupBy(rows, (r) => r.family);
  return FAMILIES.filter((family) => scheduled?.[family] || groups.has(family)).map((family) => {
    const saved = groups.get(family) ?? [];
    const available = saved.filter((r) => r.status !== "unavailable");
    return {
      family,
      scheduled: scheduled?.[family] ?? null,
      completed: saved.length,
      available: available.length,
      checked: available.filter((r) => r.checked).length,
    };
  });
}

export interface Group {
  panel?: PanelReport;
  machine: string;
  coverage?: ReturnType<typeof coverage>;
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
      if (rows.some((r) => r.schema !== manifest.schema || r.run !== manifest.run)) {
        throw new Error(`Measurement does not match manifest in ${dir}`);
      }
      const config = manifest.config as PlanConfig;
      const settings = summarize(rows, config);
      let panel: PanelReport | undefined;
      if (config?.sampling?.includeNlp) {
        const file = Bun.file(join(dir, "nlp.tsv"));
        if (progress?.finished && !await file.exists()) throw new Error("Missing NLP results in " + dir);
        const { panelReport } = await import("./panel-report.ts");
        panel = panelReport(config, config.sampling, settings, await file.exists() ? await file.text() : undefined);
      }
      return { manifest, rows, progress, settings, panel };
    }),
  );
  return loaded.map(({ manifest, rows, progress, panel, settings }) => ({
    machine: machineLine(manifest),
    manifests: [manifest],
    progress,
    coverage: coverage(rows, (manifest.config as PlanConfig | null)?.scheduledByFamily),
    settings, panel,
  }));
}

export function renderIndex(groups: Group[]): string {
  const parts = [
    "# Benchmark results",
    "<!-- Generated by bench/src/render.ts. Do not edit by hand. -->",
    "Each table compares solvers on the same machine, inputs, tolerance and time limit.",
    "Run `mise run bench -- --list` for the profiles and [bench/README.md](https://github.com/jkomyno/jkopt/blob/main/bench/README.md) for the method.",
  ];
  for (const g of groups) {
    parts.push(`## ${g.machine}`, runsTable(g.manifests));
    if (g.progress) parts.push(`**${g.progress.completed} / ${g.progress.total} measurements saved**`);
    if (g.panel?.comparisons.length) {
      const sampling = (g.manifests[0]!.config as PlanConfig).sampling!;
      parts.push("### Weighted panel results",
        `Draw \`${sampling.seed}\`. Each model represents its stratum size divided by the number drawn. ` +
        "Only complete families with available peers appear. MILP also requires reference agreement. " +
        "The separate NLP comparison uses all twelve small models once. Detailed suite counts below are unweighted.",
        table(["Family", "Peer", "Pairs", "jkopt", "Peer pass", "Difference (pp)"], ["l","l","r","r","r","r"],
          g.panel.comparisons.map((r) => [r.family, r.peer, String(r.n), r.ours.toFixed(1) + "%",
            r.theirs.toFixed(1) + "%", r.gap.toFixed(1)])));
      if (g.panel.calibration.length) parts.push(
        "95th percentile of the larger absolute pass-rate difference error over both peers, from 5,000 stratified draws.",
        table(["Family", "24 models (pp)", "Larger draw", "Larger draw (pp)"], ["l","r","r","r"],
          g.panel.calibration.map((r) => [r.family, r.fastError.toFixed(2), String(r.size), r.calibratedError.toFixed(2)])));
    }
    if (g.coverage?.length) parts.push(table(
      ["Raw trials by family", "Scheduled", "Saved", "Available", "Checked (including late)"],
      ["l", "r", "r", "r", "r"],
      g.coverage.map((c) => [c.family, String(c.scheduled ?? "-"), String(c.completed), String(c.available), String(c.checked)]),
    ));
    for (const family of FAMILIES) {
      const settings = g.settings.filter((s) => s.family === family);
      if (!settings.length) continue;
      parts.push(`### ${FAMILY_NAMES[family]}`, `Per-instance tables: [${family}.md](${family}.md).`);
      for (const s of settings) {
        parts.push(`#### ${title(s)}`);
        const paired = comparisons(s, g.manifests[0]?.machine.gpu ?? null, !!g.panel);
        if (paired) parts.push(paired);
        parts.push(overview(s));
      }
    }
  }
  parts.push("## Reading the tables", LEGEND);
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
  let index = renderIndex(groups);
  const comparisons = groups.length === 1 && groups[0]?.panel?.comparisons;
  if (comparisons && comparisons.length) {
    const { coveragePlot } = await import("./panel-report.ts");
    await publish(join(out, "coverage.svg"), coveragePlot(comparisons));
    index = index.replace("### Weighted panel results", "### Weighted panel results\n\n![On-time pass rates](coverage.svg)");
  }
  await publish(join(out, "README.md"), index);
  for (const family of FAMILIES) {
    const text = renderFamily(groups, family);
    if (text) await publish(join(out, `${family}.md`), text);
  }
  await publish(join(out, "summary.json"), JSON.stringify({ generated: new Date().toISOString(), groups }, null, 1) + "\n");
  console.error(`rendered ${dirs.length} runs into ${out}`);
}
