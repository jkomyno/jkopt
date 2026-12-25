import { expect, test } from "bun:test";
import { readFileSync } from "node:fs";
import { draw, gapErrors, quotas } from "./sampling.ts";
import { closePairs, coveragePlot, panelReport } from "./panel-report.ts";
import { PROFILES, schedule, type Instance } from "./profiles.ts";
import { summarize } from "./render.ts";
import { row } from "./fixture.ts";
import type { Row } from "./schema.ts";

test("the published and rotated draws are nested, stratified, and reproduce population weights", () => {
  for (const seed of [undefined, 0, 1234]) {
    const fast = draw("sample", seed);
    const larger = draw("calibrated", seed);
    expect(fast).toEqual(draw("sample", seed));
    expect(fast.length).toBe(96);
    expect(larger.length).toBe(228);
    const keys = new Set(larger.map((m) => m.suite + "/" + m.instance));
    expect(keys.size).toBe(228);
    expect(fast.every((m) => keys.has(m.suite + "/" + m.instance))).toBeTrue();
    for (const models of [fast, larger]) {
      const byFamily = Map.groupBy(models, (m) => m.family);
      expect([...byFamily.values()].map((g) => g.length)).toEqual(
        models === fast ? [24, 24, 24, 24] : [32, 104, 36, 56]);
      expect([...byFamily.values()].map((g) => Math.round(g.reduce((a, m) => a + m.weight, 0))))
        .toEqual([91, 138, 41, 72]);
      const strata = Map.groupBy(models, (m) => m.family + "/" + m.stratum);
      expect(strata.size).toBe(29);
      for (const group of strata.values()) expect(group.length).toBeGreaterThanOrEqual(Math.min(2, group[0]!.population));
    }
  }
  expect(draw("sample", 1)).not.toEqual(draw("sample", 2));
  expect(() => quotas([4, 4], 3)).toThrow("Budget");
});

test("sample schedules only the intended family peers and preserves solver rotation", () => {
  const cases = new Map<string, Instance[]>();
  for (const m of draw("sample")) {
    if (!cases.has(m.suite)) cases.set(m.suite, []);
    cases.get(m.suite)!.push({ ...m, available: true, ref_status: null, ref_objective: null });
  }
  const p = PROFILES.sample!;
  const { plan, scheduledByFamily } = schedule(p, cases, p.solvers);
  expect(scheduledByFamily).toEqual({ lp: 72, qp: 72, socp: 72, milp: 72 });
  const expected = {
    lp: ["highs/ipm", "highs/simplex"], qp: ["osqp/default", "piqp/default"],
    socp: ["clarabel/default", "scs/default"], milp: ["highs/default", "scip/default"],
  };
  for (const block of Map.groupBy(plan, (c) => c.instance).values()) {
    const family = block[0]!.instance.family;
    expect(block.map((c) => c.spec.solver + "/" + c.spec.variant).sort())
      .toEqual(["jkopt/cpu-f64", ...expected[family]].sort());
  }
  expect(plan[0]!.spec.solver).not.toEqual(plan[3]!.spec.solver);
});

test("weighted estimates count late answers as misses and suppress incomplete comparisons", () => {
  const profile = PROFILES.sample!;
  const models = draw("sample").filter((m) => m.family === "milp");
  const sampling = { seed: 1, models, includeNlp: true };
  const rows = models.flatMap((m) => ["jkopt", "highs", "scip"].map((solver) => row({
    ...m, trial: 0, solver, variant: solver === "jkopt" ? "cpu-f64" : "default",
    status: "optimal", checked: true, tolerance: 1e-8, limit_s: 1, schema: 2,
    solve_ms: solver === "highs" && m === models[0] ? 1001 : 1000,
    milp: { reference_agrees: solver !== "scip", sense: "min", point_checked: true, bound_consistent: true, proof_verified: false },
  })));
  const report = (rows: Row[]) => panelReport(profile, sampling, summarize(rows, profile)).comparisons;
  expect(report(rows)[0]?.gap).toBeCloseTo(100 * models[0]!.weight / 72);
  expect(report(rows)[1]?.gap).toBe(100);
  expect(report(rows.slice(1))).toEqual([]);
  expect(report(rows.map((r) => r.solver === "scip" ? { ...r, status: "unavailable" } : r))).toEqual([]);
  expect(coveragePlot(report(rows))).toContain("100.0%");
});

test("calibration is deterministic and measures the worse peer on paired draws", () => {
  const groups = [[[0, -1], [0, -1], [0, 1], [0, 1]]];
  expect(gapErrors(groups, [2, 4], 100)).toEqual([100, 0]);
  const raw = readFileSync(new URL("../../benchmarks/results/sampling/nlp.tsv", import.meta.url), "utf8");
  const sampling = { seed: 1, models: [], includeNlp: true };
  const report = panelReport(PROFILES.sample!, sampling, [], raw);
  expect(report.comparisons.map((r) => [r.n, r.ours, Math.round(r.theirs)])).toEqual([[5,100,80],[7,100,86]]);
  expect(() => panelReport(PROFILES.sample!, sampling, [], raw.split("\n").slice(1).join("\n"))).toThrow();
});

test("the published draw and calibrated prefix reproduce the recorded comparisons", () => {
  const read = (file: string) => {
    const [header, ...lines] = readFileSync(new URL("../../benchmarks/results/sampling/" + file, import.meta.url),
      "utf8").trimEnd().split("\n");
    const keys = header!.split("\t");
    return lines.map((line) => Object.fromEntries(line.split("\t").map((v, i) => [keys[i]!, v])));
  };
  const expected = read("summary.tsv");
  for (const tier of ["sample", "panel", "calibrated"] as const) {
    const selection = draw(tier);
    const rows: Row[] = [];
    for (const [family, models] of Map.groupBy(selection, (m) => m.family)) {
      const byName = new Map(models.map((m) => [m.instance, m]));
      for (const r of read("all-" + family.toUpperCase() + ".tsv")) {
        const m = byName.get(r.name!);
        if (!m) continue;
        const id = r.solver!.toLowerCase().split("-");
        const solver = id[0] === "auto" ? "jkopt" : id[0]!;
        const variant = solver === "jkopt" ? "cpu-f64" : family === "lp" ? id[1]! : "default";
        const checked = family === "milp" ? r.accepted === "1" : r.verified === "True";
        rows.push(row({ ...m, solver, variant, checked,
          milp: { reference_agrees: checked, sense: "min", point_checked: true, bound_consistent: true, proof_verified: false } }));
      }
    }
    const p = PROFILES[tier]!;
    const report = panelReport(p, { seed: "published", models: selection, includeNlp: true }, summarize(rows, p));
    const baseline = expected.filter((r) => r.group === (tier === "sample" ? "pilot" : "panel"));
    expect(report.comparisons).toHaveLength(8);
    report.comparisons.forEach((r, i) => {
      const error = Math.abs(r.gap - Number(baseline[i]!.delta_pp));
      expect(error).toBeLessThan(tier === "calibrated" ? 5 : 1e-8);
    });
    if (tier === "panel") {
      expect(report.calibration).toHaveLength(4);
      for (const c of report.calibration) {
        expect(c.fastError).toBeGreaterThan(5);
        expect(c.calibratedError).toBeLessThanOrEqual(5);
      }
    }
  }
});

test("expansion considers either direction and ignores the nonlinear census", () => {
  expect(closePairs([
    { family: "lp", peer: "ipm", gap: -5 },
    { family: "qp", peer: "piqp", gap: 16 },
    { family: "nlp", peer: "SLSQP", gap: 0 },
    { family: "milp", peer: "scip", gap: 12 },
  ])).toEqual(["lp vs ipm", "milp vs scip"]);
});
