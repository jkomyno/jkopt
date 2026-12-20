import type { Family } from "./schema.ts";

/** One solver configuration. The variant names the settings in results. */
export interface SolverSpec {
  solver: string;
  variant: string;
  families: readonly Family[];
  options?: Record<string, string>;
  /** Extra Python packages for the adapter, passed to `uv run --with`. */
  with?: readonly string[];
}

/** A grid of suites, solvers, tolerances, time limits and trials. */
export interface Profile {
  description: string;
  suites: readonly string[];
  solvers: readonly SolverSpec[];
  trials: number;
  tolerances: Partial<Record<Family, readonly number[]>>;
  limits_s: Partial<Record<Family, readonly number[]>>;
  /** Restrict a suite to these instances. */
  instances?: Record<string, readonly string[]>;
}

const CONTINUOUS = ["lp", "qp", "socp"] as const;

/** Relative timings divide by this configuration. */
export const BASELINE = { solver: "jkopt", variant: "cpu-f64" } as const;

export const SOLVERS = {
  jkopt: { solver: "jkopt", variant: "cpu-f64", families: [...CONTINUOUS, "milp"] },
  hsd: { solver: "jkopt", variant: "cpu-f64-hsd", families: ["lp"] },
  pdhg: { solver: "jkopt", variant: "cpu-f64-pdhg", families: ["lp", "qp"] },
  jkoptWgpu: {
    solver: "jkopt",
    variant: "wgpu-f32",
    families: CONTINUOUS,
    options: { device: "wgpu", precision: "f32" },
  },
  jkoptCuda: {
    solver: "jkopt",
    variant: "cuda-f64",
    families: CONTINUOUS,
    options: { device: "cuda", precision: "f64" },
  },
  highs: { solver: "highs", variant: "default", families: ["lp", "qp", "milp"] },
  highsIpm: { solver: "highs", variant: "ipm", families: ["lp"] },
  highsPdlp: { solver: "highs", variant: "pdlp", families: ["lp"] },
  pdlp: { solver: "pdlp", variant: "default", families: ["lp"] },
  clarabel: { solver: "clarabel", variant: "default", families: CONTINUOUS },
  osqp: { solver: "osqp", variant: "default", families: ["qp"] },
  piqp: { solver: "piqp", variant: "default", families: ["qp"], with: ["piqp==0.8.2"] },
  proxqp: { solver: "proxqp", variant: "default", families: ["qp"], with: ["proxsuite==0.8.4"] },
  scs: { solver: "scs", variant: "default", families: ["socp"], with: ["scs==3.3.2"] },
  ecos: { solver: "ecos", variant: "default", families: ["socp"], with: ["ecos==2.0.14"] },
  scip: { solver: "scip", variant: "default", families: ["milp"], with: ["pyscipopt==6.3.0"] },
  gurobi: { solver: "gurobi", variant: "default", families: ["lp", "qp", "milp"], with: ["gurobipy==14.0.0"] },
} as const satisfies Record<string, SolverSpec>;

const CPU = [
  SOLVERS.jkopt,
  SOLVERS.highs,
  SOLVERS.highsIpm,
  SOLVERS.highsPdlp,
  SOLVERS.piqp,
  SOLVERS.proxqp,
  SOLVERS.scs,
  SOLVERS.ecos,
  SOLVERS.pdlp,
  SOLVERS.clarabel,
  SOLVERS.osqp,
  SOLVERS.scip,
  SOLVERS.gurobi,
];

const TOLERANCES = { lp: [1e-6], qp: [1e-6], socp: [1e-6], milp: [1e-6] } as const;

const SMOKE: Profile = {
  description: "Compare jkopt and external solvers on the nine sample problems",
  suites: ["netlib", "maros", "cblib", "lots", "infeasible"],
  instances: {
    netlib: ["afiro", "sc50a", "kb2"],
    maros: ["hs21", "hs35"],
    cblib: ["chainsing-1000-1"],
    lots: ["lots-4", "lots-8"],
    infeasible: ["itest6"],
  },
  solvers: CPU,
  trials: 1,
  tolerances: TOLERANCES,
  limits_s: { lp: [10], qp: [10], socp: [10], milp: [10] },
};

export const PROFILES: Record<string, Profile> = {
  all: {
    description: "All native comparison categories, checkpointed by instance (default)",
    suites: ["netlib", "maros", "cblib", "lots", "assignment", "infeasible", "convex", "generated",
      "budgets", "portfolios", "coupled", "nested", "reordered", "reordered-extra",
      "controls", "allocations", "timing", "stress", "miplib-infeas", "miplib",
      "holdout", "transfer", "difficult", "unseen"],
    solvers: [...CPU, SOLVERS.pdhg, SOLVERS.hsd],
    trials: 3,
    tolerances: { lp: [1e-4, 1e-8], qp: [1e-4, 1e-6], socp: [1e-4, 1e-6], milp: [1e-6] },
    limits_s: { lp: [60], qp: [60], socp: [60], milp: [60] },
  },
  local: {
    ...SMOKE,
    description: "Local jkopt sample with CPU baselines and an available GPU",
    solvers: [SOLVERS.jkopt, SOLVERS.hsd, SOLVERS.pdhg],
    tolerances: { ...TOLERANCES, lp: [1e-4], qp: [1e-4], socp: [1e-4] },
  },
  smoke: SMOKE,
  hsd: {
    description: "CPU auto, HSD and PDHG on 60 MIPLIB infeasible and unbounded LP relaxations",
    suites: ["miplib-infeas"],
    solvers: [SOLVERS.jkopt, SOLVERS.hsd, SOLVERS.pdhg],
    trials: 2,
    tolerances: { lp: [1e-4] },
    limits_s: { lp: [30] },
  },
  lp: {
    description: "Netlib, its infeasible set and generated LPs at two accuracies",
    suites: ["netlib", "assignment", "infeasible", "generated", "reordered", "reordered-extra", "controls", "stress", "miplib-infeas"],
    solvers: [...CPU, SOLVERS.pdhg, SOLVERS.hsd],
    trials: 3,
    tolerances: { lp: [1e-4, 1e-8] },
    limits_s: { lp: [60] },
  },
  qp: {
    description: "The Maros-Meszaros convex QPs and the MPC and QPLIB set",
    suites: ["maros", "convex", "budgets", "portfolios", "coupled"],
    solvers: [...CPU, SOLVERS.pdhg],
    trials: 3,
    tolerances: { qp: [1e-4, 1e-6] },
    limits_s: { qp: [60] },
  },
  socp: {
    description: "The CBLIB second-order cone subset",
    suites: ["cblib", "nested"],
    solvers: CPU,
    trials: 3,
    tolerances: { socp: [1e-4, 1e-6] },
    limits_s: { socp: [60] },
  },
  milp: {
    description: "The MIPLIB 2017 benchmark set and generated lot sizing models",
    suites: ["lots", "controls", "allocations", "timing", "stress", "miplib", "holdout", "transfer", "difficult", "unseen"],
    solvers: CPU,
    trials: 1,
    tolerances: { milp: [1e-6] },
    limits_s: { milp: [60] },
  },
  gpu: {
    description: "jkopt on the GPU against the CPU solvers on continuous suites",
    suites: ["assignment", "netlib", "maros", "cblib"],
    solvers: [SOLVERS.jkopt, SOLVERS.highs, SOLVERS.highsPdlp, SOLVERS.gurobi, SOLVERS.clarabel],
    trials: 3,
    tolerances: { lp: [1e-4], qp: [1e-4], socp: [1e-4] },
    limits_s: { lp: [60], qp: [60], socp: [60] },
  },
};

/** Keep the certificate experiment CPU-only and preserve the MILP trial budget. */
export function settings(profile: Profile, suite: string, family: Family, override?: number) {
  const grid = suite === "miplib-infeas" ? PROFILES.hsd! : profile;
  return {
    trials: override ?? (family === "milp" ? 1 : grid.trials),
    tolerances: grid.tolerances[family] ?? [],
    limits: grid.limits_s[family] ?? [],
    eligible: (s: SolverSpec) => s.families.includes(family) &&
      (suite !== "miplib-infeas" || grid.solvers.includes(s)),
  };
}

export function duration(ms: number | null): string {
  if (ms == null) return "—";
  if (ms >= 3_600_000) return `${Number((ms / 3_600_000).toPrecision(3))} h`;
  if (ms >= 60_000) return `${Number((ms / 60_000).toPrecision(3))} min`;
  if (ms === 0) return "0 ms";
  const [factor, unit] = ms < 0.001 ? [1e6, "ns"] : ms < 1 ? [1000, "µs"] :
    ms < 1000 ? [1, "ms"] : [0.001, "s"];
  return `${Number((ms * factor).toPrecision(3))} ${unit}`;
}
