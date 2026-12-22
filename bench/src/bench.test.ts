import { describe, expect, test } from "bun:test";

import { mkdtemp, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { publish, resumeOffset, unfinished } from "./checkpoint.ts";
import { duration, PROFILES, settings, SOLVERS } from "./profiles.ts";
import { candidates, detect, route } from "./device.ts";
import { deviceTable, comparisons, load, renderFamily, renderIndex, summarize } from "./render.ts";
import { cellKey, type Manifest, SCHEMA_VERSION, parseMeasurement, parseRow, type Row } from "./schema.ts";
import { compare, median, performanceProfile, shiftedGeomean } from "./stats.ts";

function row(over: Partial<Row>): Row {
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

describe("stats", () => {
  test("shifted geometric mean equals the value for constant input", () => {
    expect(shiftedGeomean([5, 5, 5], 10)).toBeCloseTo(5);
    expect(shiftedGeomean([], 10)).toBeNull();
  });

  test("median of even and odd lists", () => {
    expect(median([3, 1, 2])).toBe(2);
    expect(median([4, 1, 3, 2])).toBe(2.5);
  });

  test("overlapping trial ranges tie, separated ones decide", () => {
    expect(compare({ min: 1, median: 2, max: 3 }, { min: 2.5, median: 4, max: 5 })).toBe("tie");
    expect(compare({ min: 1, median: 2, max: 2.4 }, { min: 2.5, median: 4, max: 5 })).toBe("win");
    expect(compare({ min: 10, median: 10, max: 10 }, { min: 10.2, median: 10.2, max: 10.2 })).toBe("tie");
  });

  test("performance profile counts unsolved instances as never within tau", () => {
    const times = new Map([
      ["a", new Map([["x", 1], ["y", 4]])],
      ["b", new Map<string, number | null>([["x", 2], ["y", null]])],
    ]);
    const curves = performanceProfile(times, [1, 2]);
    expect(curves.get("a")).toEqual([1, 1]);
    expect(curves.get("b")).toEqual([0, 0.5]);
  });
});

describe("schema", () => {
  test("rejects NaN and unknown statuses", () => {
    const { schema: _s, run: _r, trial: _t, position: _p, wall_ms: _w, ...m } = row({});
    expect(() => parseMeasurement({ ...m, objective: Number.NaN })).toThrow(/objective/);
    expect(() => parseMeasurement({ ...m, status: "Optimal" })).toThrow(/status/);
    expect(parseRow(row({})).instance).toBe("afiro");
  });
});

describe("render", () => {
  const rows = [
    row({ instance: "afiro", solve_ms: 10 }),
    row({ instance: "sc50a", solve_ms: 20 }),
    row({ instance: "afiro", solver: "highs", variant: "default", solve_ms: 5 }),
    row({ instance: "sc50a", solver: "highs", variant: "default", status: "time_limit", checked: false, solve_ms: null }),
    row({ instance: "afiro", solver: "gurobi", variant: "default", status: "unavailable", raw_status: "LicenseLimit", checked: false }),
  ];

  test("relative numbers divide by the jkopt baseline and count unsolved at the limit", () => {
    const [setting] = summarize(rows);
    const jk = setting!.summary.find((s) => s.solver === "jkopt")!;
    const hi = setting!.summary.find((s) => s.solver === "highs")!;
    expect(jk.solved).toBe(2);
    expect(hi.solved).toBe(1);
    expect(hi.sgm_ms).toBeCloseTo(Math.sqrt(15 * 10010) - 10);
    expect(hi.ratio).toBeCloseTo(hi.sgm_ms! / jk.sgm_ms!);
    expect(hi.paired).toBe(1);
    expect(hi.paired_ratio).toBeCloseTo(0.5);
    expect(hi.jkopt_slower).toBe(1);
    expect(setting!.summary.some((s) => s.solver === "gurobi")).toBe(false);
  });

  test("markdown marks limits and keeps the baseline first", () => {
    const groups = [{ machine: "m", manifests: [], settings: summarize(rows) }];
    const index = renderIndex(groups);
    expect(index).toContain("gurobi/default (1 of 2, LicenseLimit)");
    expect(index).toContain("| jkopt/cpu-f64 0.1.0 | 2/2 |");
    const lp = renderFamily(groups, "lp")!;
    expect(lp).toContain("| sc50a | -64.575077 |".replace("-64.575077", "-464.75"));
    expect(lp).toContain("TL");
    expect(renderFamily(groups, "milp")).toBeNull();
  });
});

describe("local GPU selection", () => {
  test("prefers CUDA and stops after the first successful probe", async () => {
    const attempts: string[] = [];
    const gpu = await detect(candidates("linux", true, true), async (spec) => {
      attempts.push(spec.variant);
      return "CUDA";
    });
    expect(gpu?.spec.variant).toBe("cuda-f64");
    expect(attempts).toEqual(["cuda-f64"]);
  });

  test("uses hardware wgpu on macOS and Linux, including after CUDA fails", async () => {
    for (const devices of [candidates("darwin", false, false), candidates("linux", false, true),
      candidates("linux", true, true)]) {
      const gpu = await detect(devices, async (spec) => spec.options?.device === "wgpu" ? "GPU" : null);
      expect(gpu?.spec.variant).toBe("wgpu-f32");
    }
  });

  test("falls back to CPU when no GPU works", async () => {
    expect(candidates("linux", false, false)).toEqual([]);
    expect(await detect(candidates("linux", true, true), async () => null)).toBeNull();
  });
});

test("rejects remote CPU, resume and HSD combinations before preparing any work", () => {
  for (const flags of [["--cpu"], ["--resume", "old"], ["--profile", "hsd"]]) {
    const result = Bun.spawnSync([process.execPath, import.meta.dir + "/run.ts", "--modal", "--dry-run", ...flags]);
    expect(result.exitCode).not.toBe(0);
    expect(result.stderr.toString()).toContain("--modal runs only new jkopt CUDA jobs");
  }
});

describe("native comparisons", () => {
  test("the default includes competitors and preserves per-category settings", () => {
    const all = PROFILES.all!;
    const lp = settings(all, "netlib", "lp");
    expect(all.solvers.filter(lp.eligible).map((s) => s.solver)).toContain("gurobi");
    expect(lp.eligible(SOLVERS.highs)).toBe(true);
    expect(lp.eligible(SOLVERS.jkoptWgpu)).toBe(true);
    expect(settings(all, "miplib", "milp").trials).toBe(1);
    const hsd = settings(all, "miplib-infeas", "lp");
    expect(hsd.trials).toBe(2);
    expect(all.solvers.filter(hsd.eligible)).toEqual([SOLVERS.jkopt, SOLVERS.pdhg, SOLVERS.hsd]);
    expect(hsd.eligible(SOLVERS.jkoptCuda)).toBe(false);
  });

  test("compares only paired verified inputs and leaves absent CUDA blank", () => {
    const [s] = summarize([
      row({ solve_ms: 2 }), row({ variant: "wgpu-f32", solve_ms: 8 }),
      row({ solver: "highs", variant: "default", solve_ms: 4 }),
      row({ instance: "b" }),
      row({ instance: "b", solver: "highs", variant: "default", checked: false, status: "unavailable" }),
    ]);
    expect(comparisons(s!, "Metal Apple")).toContain("| HiGHS | 2.00× (1) | 0.50× (1) |  |");
    const hi = s!.summary.find((m) => m.solver === "highs")!;
    expect(hi.sgm_ms).toBeNull();
    expect(hi.available).toBe(1);
    expect(hi.median_dual).toBe(1e-9);
  });

  test("scales durations without rounding short solves to zero", () => {
    expect([0.00042, 0.016, 43.1, 3540].map(duration)).toEqual(["420 ns", "16 µs", "43.1 ms", "3.54 s"]);
  });

  test("reports only saved batches and resumes all complete rows after a torn write", async () => {
    const root = await mkdtemp(join(tmpdir(), "jkopt-test-"));
    try {
      const dir = await mkdtemp(join(root, "run-"));
      const id = dir.slice(root.length + 1);
      const config = { ...PROFILES.all!, overrideTrials: 2, schedule: "a", scheduledByFamily: { lp: 2, qp: 2 } };
      const manifest: Manifest = {
        schema: SCHEMA_VERSION, run: id, profile: "all", created: "", git: { rev: "a", dirty: false },
        machine: { cpu: "cpu", gpu: null, memory_gib: 8, cores: 4, os: "linux", arch: "arm64" },
        solvers: { jkopt: "1" }, config,
      };
      const path = join(dir, "rows.jsonl");
      const checkpoint = join(dir, "checkpoint.json");
      await publish(join(dir, "manifest.json"), JSON.stringify(manifest));
      await publish(checkpoint, JSON.stringify({ completed: 2, total: 4 }));
      const qp = row({ run: id, instance: "hs35", suite: "maros", family: "qp" });
      const rows = [row({ run: id }), row({ run: id, trial: 1 }), qp, { ...qp, trial: 1 }];
      const keys = rows.map(cellKey);
      const prefix = (n: number) => rows.slice(0, n).map((r) => JSON.stringify(r) + "\n").join("");
      await publish(path, prefix(2));
      expect(await resumeOffset(path, id, keys)).toBe(2);
      await publish(path, prefix(3) + '{"partial"');
      const report = (await load([dir]))[0]!;
      expect(report.settings.map((s) => s.family)).toEqual(["lp"]);
      expect(report.coverage).toEqual([
        { family: "lp", scheduled: 2, completed: 2, available: 2, checked: 2 },
        { family: "qp", scheduled: 2, completed: 0, available: 0, checked: 0 },
      ]);
      expect(await unfinished(root, manifest)).toBe(id);
      for (const change of [{ schema: 1 as const }, { config: { ...config, schedule: "b" } },
        { git: { rev: "b", dirty: false } }, { solvers: { highs: "2" } }]) {
        expect(await unfinished(root, { ...manifest, ...change })).toBeUndefined();
      }
      expect(await resumeOffset(path, id, keys)).toBe(3);
      expect(await Bun.file(path).text()).toBe(prefix(3));
      await expect(resumeOffset(path, id, keys.toReversed())).rejects.toThrow("Unexpected measurement");
      await publish(checkpoint, JSON.stringify({ completed: 3, total: 4 }));
      const partial = (await load([dir]))[0]!;
      expect(partial.settings[1]!.summary[0]!).toMatchObject({ solved: 0, available: 0, sgm_ms: null });
      await publish(path, prefix(3) + JSON.stringify({ ...rows[3], schema: 1 }) + "\n");
      await expect(resumeOffset(path, id, keys)).rejects.toThrow("Unexpected measurement");
      await publish(checkpoint, JSON.stringify({ completed: 4, total: 4, finished: true }));
      await expect(load([dir])).rejects.toThrow("does not match manifest");
      await publish(path, prefix(4));
      expect((await load([dir]))[0]!.settings[1]!.summary[0]!.solved).toBe(1);
      expect(await unfinished(root, manifest)).toBeUndefined();
    } finally {
      await rm(root, { recursive: true });
    }
  });
});

describe("MILP scorecard", () => {
  const valid = { sense: "min", point_checked: true, bound_consistent: true,
    reference_agrees: false, proof_verified: false } as const;
  const mip = (over: Partial<Row> = {}) => row({
    family: "milp", suite: "miplib", instance: "supportcase22", limit_s: 1, objective: 109, bound: 109,
    ref_status: "best_known", ref_objective: 110, gap: 0, milp: valid, ...over,
  });
  const inf = mip({
    status: "infeasible", objective: null, bound: null, gap: null, ref_status: "infeasible", ref_objective: null,
    milp: { ...valid, point_checked: false, bound_consistent: false, reference_agrees: true },
  });

  test("legacy claims remain readable but cannot provide new evidence", () => {
    const old = parseRow(mip({ schema: 1, milp: undefined }));
    expect(summarize([old])[0]!.summary[0]!.milp).toBeUndefined();
    const unknown = parseRow({ ...old, status: "infeasible", objective: null, ref_status: null });
    expect(summarize([unknown])[0]!.summary[0]!.solved).toBe(0);
    expect(summarize([row({ schema: 1, ref_status: null })])[0]!.summary[0]!.median_ref_error).toBe(1e-9);
    expect(() => parseRow({ ...old, schema: SCHEMA_VERSION })).toThrow(/milp/);
    expect(() => parseRow({ ...old, schema: 3 })).toThrow(/schema/);
    expect(parseMeasurement(mip({ status: "unavailable", checked: false, milp: null })).checked).toBe(false);
  });

  test("requires supporting evidence and validates first-incumbent time including zero", () => {
    expect(parseRow(mip({ first_incumbent_ms: 0 })).first_incumbent_ms).toBe(0);
    for (const t of [-1, 10.1]) expect(() => parseRow(mip({ first_incumbent_ms: t }))).toThrow(/first_incumbent/);
    for (const invalid of [
      mip({ gap: 1.1e-6 }), mip({ gap: -1 }), mip({ objective: null }), mip({ bound: null }),
      mip({ checked: false, status: "time_limit", milp: null }),
      mip({ milp: { ...valid, reference_agrees: true } }),
      { ...inf, ref_status: "unknown" }, { ...inf, objective: 1 },
      { ...inf, ref_status: "best_known", milp: { ...inf.milp!, reference_agrees: false, proof_verified: true } },
      mip({ ref_status: "infeasible" }),
      { ...inf, milp: { ...inf.milp!, reference_agrees: false } },
    ]) expect(() => parseRow(invalid)).toThrow(/milp/);
    expect(parseRow(mip({ raw_status: "gaplimit", gap: 1e-6 })).checked).toBe(true);
  });

  test("distinguishes reference agreement, replay, numerical completion and unsupported claims", () => {
    const rows = [
      parseRow(inf),
      parseRow({ ...inf, instance: "unsupported", ref_status: null, checked: false,
        milp: { ...inf.milp!, reference_agrees: false }, error: "check: unsupported" }),
      parseRow({ ...inf, instance: "proof", ref_status: null,
        milp: { ...inf.milp!, reference_agrees: false, proof_verified: true } }),
      parseRow(mip({ instance: "completed" })),
    ];
    const result = summarize(rows)[0]!.summary[0]!;
    expect(result.solved).toBe(3);
    expect(result.milp).toMatchObject({ reference: 1, infeasible_reference: 1, proofs: 1, numerical: 1, points: 1 });
  });

  test("requires every planned trial with a valid time and includes the exact deadline", () => {
    const profile = { ...PROFILES.all!, overrideTrials: 2 };
    const exact = mip({ solve_ms: 1000 });
    const check = (rows: Row[]) => summarize(rows, profile)[0]!.summary[0]!;
    expect(check([exact])).toMatchObject({ solved: 0, available: 0, sgm_ms: null });
    expect(check([exact, exact]).solved).toBe(0);
    expect(check([exact, mip({ trial: 1 })]).solved).toBe(1);
    expect(check([exact, mip({ trial: 1, checked: false })]).solved).toBe(0);
    for (const solve_ms of [1000.001, -1, null]) {
      const result = check([exact, mip({ trial: 1, solve_ms })]);
      expect(result).toMatchObject({ solved: 0, checked: 1, late: solve_ms === 1000.001 ? 1 : 0 });
      expect(result.sgm_ms).toBeCloseTo(1000);
      expect(result.milp!.points).toBe(0);
    }
  });

  test("retains final values on limits without inferring an optimum or a deadline point", () => {
    const rows = [
      mip({ status: "time_limit", checked: false, first_incumbent_ms: 0, gap: 1 / 109, bound: 108 }),
      mip({ instance: "late", solve_ms: 1000.001 }),
    ];
    const setting = summarize(rows)[0]!;
    const ours = setting.outcomes["jkopt/cpu-f64"]!.supportcase22!;
    expect(ours.ref_error).toBeNull();
    expect(ours.milp).toMatchObject({ objective: 109, bound: 108, improvement: 1, first_incumbent_ms: 0 });
    expect(setting.summary[0]!.milp!.points).toBe(1);
    const text = renderFamily([{ machine: "m", settings: [setting], manifests: [] }], "milp")!;
    expect(text).toContain("110 best known | 109 (TL)");
    expect(text).toContain("109 (late)");
    expect(text).toContain("0 ms (TL)");
  });

  test("compares each usable metric separately with sense-aware ties and one-sided coverage", () => {
    const timeout = (over: Partial<Row>) => mip({ status: "time_limit", checked: false, ...over });
    const peer = (over: Partial<Row>) => timeout({ solver: "highs", variant: "default", ...over });
    const max = { ...valid, sense: "max" } as const;
    const rows = [
      timeout({ objective: 109, bound: 100, gap: 9 / 109 }),
      peer({ objective: 110, bound: 101, gap: 9 / 110 }),
      timeout({ instance: "max", milp: max, objective: 111, bound: 112, gap: 1 / 111 }),
      peer({ instance: "max", milp: max, objective: 110, bound: 113, gap: 3 / 110 }),
      timeout({ instance: "noPoint", objective: null, gap: null, milp: { ...valid, point_checked: false } }),
      peer({ instance: "noPoint", bound: 109 - 1e-7 }),
      timeout({ instance: "flag" }), peer({ instance: "flag", error: "check: crossed bound" }),
      timeout({ instance: "slow", solve_ms: 1001 }), peer({ instance: "slow" }),
      timeout({ instance: "failed", status: "numerical" }), peer({ instance: "failed", status: "error" }),
      timeout({ instance: "disputed", status: "optimal" }), peer({ instance: "disputed", status: "optimal" }),
    ];
    const m = summarize(rows)[0]!.summary[1]!.milp!;
    expect(m.objective).toEqual({ wins: 2, ties: 0, losses: 0, jkopt_only: 1, peer_only: 2 });
    expect(m.bound).toEqual({ wins: 1, ties: 1, losses: 1, jkopt_only: 1, peer_only: 1 });
    expect(m.gap).toEqual({ wins: 1, ties: 0, losses: 1, jkopt_only: 1, peer_only: 2 });
  });
});

test("license restrictions leave 61 solved among 63 available of 77 scheduled", () => {
  const rows = Array.from({ length: 77 }, (_, i) => row({ instance: String(i), solver: "gurobi",
    checked: i < 61, status: i < 61 ? "optimal" : i < 63 ? "error" : "unavailable" }));
  const settings = summarize(rows);
  expect(settings[0]!.summary[0]!).toMatchObject({ solved: 61, available: 63, instances: 77, sgm_ms: null });
  const index = renderIndex([{ machine: "m", settings, manifests: [] }]);
  expect(index).toContain("61/63");
  expect(index).toContain("77 instances");
});

test("device comparison matches precision and keeps a failed held-out choice", () => {
  const rows = [0, 1, 2].flatMap((trial) => [
    row({ trial, solve_ms: 10 }),
    row({ trial, precision: "f32", variant: "cpu-f32", solve_ms: 20 }),
    row({ trial, device: "wgpu", precision: "f32", variant: "wgpu-f32", solve_ms: 2, checked: trial !== 2 }),
  ]);
  const result = summarize(rows)[0]!;
  expect(deviceTable(result)).toContain("wgpu-f32 miss");
  expect(deviceTable(result)).not.toContain("10.00×");
  const cell = { suite: "netlib", instance: { instance: "afiro", family: "lp" as const, ref_status: "opt", ref_objective: -1, available: true },
    tolerance: 1e-6, limit_s: 10, trial: 0, position: 0, spec: SOLVERS.jkopt };
  const plan = [cell, { ...cell, position: 1, spec: SOLVERS.jkoptWgpu }, { ...cell, position: 2, spec: SOLVERS.highs }];
  expect(route(plan, 3, [result]).plan[0]!.spec).toBe(SOLVERS.jkopt);
  rows.at(-1)!.checked = true;
  const measured = summarize(rows);
  expect(route(plan, 3, measured)).toEqual({
    plan: [{ ...cell, spec: SOLVERS.jkoptWgpu }, { ...cell, position: 1, spec: SOLVERS.highs }], panelSize: 2,
  });
  expect(route([cell], 1, measured).plan[0]!.spec).toBe(SOLVERS.jkopt);
  expect(route([{ ...cell, tolerance: 1e-8 }, plan[1]!], 0, measured).plan[0]!.spec).toBe(SOLVERS.jkopt);
  expect(deviceTable(summarize(rows)[0]!)).toContain("10.00×");
  expect(deviceTable(summarize(rows.filter((r) => r.variant !== "cpu-f32"))[0]!)).not.toContain("5.00×");
});

test("LP replay separates archive agreement from input rounding across complete trials", () => {
  const proof = row({ suite: "miplib-infeas", status: "infeasible", ref_status: "infeasible",
    objective: null, ref_objective: null, lp_proof: "binary64" });
  const rounded = parseRow({ ...proof, instance: "rounded", checked: false, ref_status: "unbounded",
    lp_proof: "input_rounding" });
  expect(() => parseRow({ ...rounded, checked: true })).toThrow("invalid LP proof");
  expect(() => parseRow({ ...proof, lp_proof: "input_rounding" })).toThrow("invalid LP proof");
  const rows = [proof, rounded].flatMap((r) => [r, { ...r, trial: 1 }]);
  rows.push({ ...proof, instance: "partial" }, { ...proof, instance: "legacy", schema: 1 });
  const settings = summarize(rows);
  expect(settings[0]!.summary[0]!.solved).toBe(1);
  const report = renderFamily([{ machine: "m", manifests: [], settings }], "lp")!;
  expect(report).toContain("| jkopt/cpu-f64 | 2 | 1 | 1 |");
  expect(report).toContain("infeasible (binary64 verified, input rounding)");
});
