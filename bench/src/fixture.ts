import { SCHEMA_VERSION, type Row } from "./schema.ts";

export function row(over: Partial<Row>): Row {
  return {
    schema: SCHEMA_VERSION, run: "r", trial: 0, position: 0, wall_ms: 1000,
    family: "lp", suite: "netlib", instance: "afiro", solver: "jkopt", variant: "cpu-f64",
    version: "0.1.0", device: "cpu", precision: "f64", threads: 1, limit_s: 10, tolerance: 1e-6,
    status: "optimal", raw_status: "Optimal", checked: true, solve_ms: 10, iterations: 100,
    nodes: null, objective: -464.75, bound: -464.75, ref_objective: -464.75, ref_status: "opt",
    ref_error: 1e-9, gap: 1e-8, primal: 1e-9, dual: 1e-9, first_incumbent_ms: null, peak_mib: null,
    error: null, ...over,
  };
}
