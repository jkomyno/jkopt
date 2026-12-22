/** One benchmark result per solver, instance, settings variant and trial. */

export const SCHEMA_VERSION = 2;

export interface MilpEvidence {
  sense: "min" | "max";
  point_checked: boolean;
  bound_consistent: boolean;
  reference_agrees: boolean;
  proof_verified: boolean;
}

export const FAMILIES = ["lp", "qp", "socp", "milp"] as const;
export type Family = (typeof FAMILIES)[number];

/** Normalized termination. `raw_status` keeps what the solver said. */
export const STATUSES = [
  "optimal",
  "infeasible",
  "unbounded",
  "time_limit",
  "iteration_limit",
  "node_limit",
  "memory_limit",
  "numerical",
  "error",
  "unavailable",
  "other",
] as const;
export type Status = (typeof STATUSES)[number];

/** What the adapter reports for one solve. Times are milliseconds. */
export interface Measurement {
  family: Family;
  milp?: MilpEvidence | null;
  /** A verified LP certificate. Input rounding also requires a replayed decimal half-line. */
  lp_proof?: "binary64" | "input_rounding" | null;
  suite: string;
  instance: string;
  solver: string;
  variant: string;
  version: string | null;
  device: string;
  precision: string;
  threads: number;
  limit_s: number;
  tolerance: number;
  status: Status;
  raw_status: string;
  /** Accepted by the family checker, independently of the time limit. See milp for the evidence. */
  checked: boolean;
  /** Solver time after model reading, including setup when timed by the adapter. */
  solve_ms: number | null;
  iterations: number | null;
  nodes: number | null;
  objective: number | null;
  /** Dual objective for continuous problems, best bound for MILP. */
  bound: number | null;
  ref_objective: number | null;
  ref_status: string | null;
  /** |objective - ref_objective| / max(1, |ref_objective|). */
  ref_error: number | null;
  /** Relative primal-dual gap: KKT gap from the checker, or MILP (objective - bound) / max(1, |objective|). */
  gap: number | null;
  /** Independent primal and dual residuals in original units. */
  primal: number | null;
  dual: number | null;
  first_incumbent_ms: number | null;
  peak_mib: number | null;
  error: string | null;
}

/** A measurement placed in a run. */
export interface Row extends Measurement {
  schema: 1 | typeof SCHEMA_VERSION;
  run: string;
  trial: number;
  /** Order of this solver among the solvers timed on the instance in this trial. */
  position: number;
  /** Adapter process wall time, including start-up and checks. */
  wall_ms: number;
}

export interface Machine {
  os: string;
  arch: string;
  cpu: string;
  cores: number;
  memory_gib: number;
  gpu: string | null;
}

export interface Manifest {
  schema: 1 | typeof SCHEMA_VERSION;
  run: string;
  created: string;
  profile: string;
  git: { rev: string; dirty: boolean };
  machine: Machine;
  /** Solver id to the version string its adapter reported. */
  solvers: Record<string, string | null>;
  config: unknown;
}

type Check = (value: unknown) => boolean;
const num: Check = (v) => typeof v === "number" && Number.isFinite(v);
const optNum: Check = (v) => v === null || num(v);
const str: Check = (v) => typeof v === "string";
const optStr: Check = (v) => v === null || str(v);
const oneOf =
  (values: readonly string[]): Check =>
  (v) => typeof v === "string" && values.includes(v);

const MEASUREMENT: Record<keyof Measurement, Check> = {
  family: oneOf(FAMILIES),
  lp_proof: (v) => v === null || v === "binary64" || v === "input_rounding",
  milp: (v) => {
    if (v === null) return true;
    if (typeof v !== "object") return false;
    const e = v as MilpEvidence;
    return (e.sense === "min" || e.sense === "max") &&
      [e.point_checked, e.bound_consistent, e.reference_agrees, e.proof_verified].every((x) => typeof x === "boolean");
  },
  suite: str,
  instance: str,
  solver: str,
  variant: str,
  version: optStr,
  device: str,
  precision: str,
  threads: num,
  limit_s: num,
  tolerance: num,
  status: oneOf(STATUSES),
  raw_status: str,
  checked: (v) => typeof v === "boolean",
  solve_ms: optNum,
  iterations: optNum,
  nodes: optNum,
  objective: optNum,
  bound: optNum,
  ref_objective: optNum,
  ref_status: optStr,
  ref_error: optNum,
  gap: optNum,
  primal: optNum,
  dual: optNum,
  first_incumbent_ms: optNum,
  peak_mib: optNum,
  error: optStr,
};

const ROW: Record<keyof Row, Check> = {
  ...MEASUREMENT,
  schema: (v) => v === 1 || v === SCHEMA_VERSION,
  run: str,
  trial: num,
  position: num,
  wall_ms: num,
};

function parseWith<T>(fields: Record<string, Check>, value: unknown, what: string): T {
  if (typeof value !== "object" || value === null || Array.isArray(value)) {
    throw new TypeError(`${what}: expected an object`);
  }
  const record = value as Record<string, unknown>;
  const bad = Object.entries(fields)
    .filter(([key, check]) => !check(record[key] ?? null))
    .map(([key]) => `${key}=${JSON.stringify(record[key])}`);
  if (bad.length) throw new TypeError(`${what}: invalid ${bad.join(", ")}`);
  return value as T;
}

function validate<T extends Measurement>(r: T, what: string): T {
  const first = r.first_incumbent_ms;
  if (first != null && (first < 0 || r.solve_ms == null || first > r.solve_ms || r.objective == null)) {
    throw new TypeError(`${what}: invalid first_incumbent_ms`);
  }
  if (r.lp_proof && (r.family !== "lp" || r.suite !== "miplib-infeas" || r.error ||
      !["infeasible", "unbounded"].includes(r.status) || !["infeasible", "unbounded"].includes(r.ref_status ?? "") ||
      r.checked !== (r.status === r.ref_status) ||
      (r.lp_proof === "input_rounding" && (r.status !== "infeasible" || r.ref_status !== "unbounded")))) {
    throw new TypeError(`${what}: invalid LP proof`);
  }
  if (r.family !== "milp") return r;
  const e = r.milp;
  const knownFeasible = ["optimal", "opt", "best_known", "best"].includes(r.ref_status ?? "");
  const referenceMatchesClaim = r.status === "infeasible"
    ? r.ref_status === "infeasible"
    : e?.point_checked && (r.ref_status === "optimal" || r.ref_status === "opt") && r.ref_objective != null;
  if ((!e && !r.error && r.status !== "unavailable" && r.status !== "error") ||
      (e?.point_checked && r.objective == null) || (e?.bound_consistent && r.bound == null) ||
      (first != null && !e?.point_checked) ||
      (e?.reference_agrees && !referenceMatchesClaim)) {
    throw new TypeError(`${what}: invalid milp evidence`);
  }
  if (r.checked) {
    const supported = r.status === "infeasible"
      ? !knownFeasible && r.objective == null && (e?.proof_verified || e?.reference_agrees)
      : r.status === "optimal" && r.ref_status !== "infeasible" && e?.point_checked && e.bound_consistent &&
        r.objective != null && r.bound != null && r.gap != null && r.gap >= 0 && r.gap <= r.tolerance;
    if (!supported || r.error) throw new TypeError(`${what}: incomplete milp evidence`);
  }
  return r;
}

export const parseMeasurement = (value: unknown, what = "measurement") =>
  validate(parseWith<Measurement>(MEASUREMENT, value, what), what);

export function parseRow(value: unknown, what = "row"): Row {
  const r = parseWith<Row>(ROW, value, what);
  return r.schema === 1 ? r : validate(r, what);
}

/** Identity of a cell in the matrix, used to resume interrupted runs. */
export const cellKey = (
  r: Pick<Row, "suite" | "instance" | "solver" | "variant" | "tolerance" | "limit_s" | "trial">,
) => [r.suite, r.instance, r.solver, r.variant, r.tolerance, r.limit_s, r.trial].join("\t");
