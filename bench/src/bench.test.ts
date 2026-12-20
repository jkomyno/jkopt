import { describe, expect, test } from "bun:test";

import { mkdtemp, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { publish, resumeOffset, unfinished } from "./checkpoint.ts";
import { duration, PROFILES, settings, SOLVERS } from "./profiles.ts";
import { candidates, detect } from "./device.ts";
import { comparisons, load, renderFamily, renderIndex, summarize } from "./render.ts";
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
      const manifest: Manifest = {
        schema: SCHEMA_VERSION, run: id, profile: "all", created: "", git: { rev: "a", dirty: false },
        machine: { cpu: "cpu", gpu: null, memory_gib: 8, cores: 4, os: "linux", arch: "arm64" },
        solvers: { jkopt: "1" }, config: { schedule: "a" },
      };
      const path = join(dir, "rows.jsonl");
      const checkpoint = join(dir, "checkpoint.json");
      await publish(join(dir, "manifest.json"), JSON.stringify(manifest));
      await publish(checkpoint, JSON.stringify({ completed: 1, total: 3 }));
      const rows = [row({ run: id }), row({ run: id, instance: "b" })];
      const saved = rows.map((r) => JSON.stringify(r) + "\n").join("");
      await publish(path, saved + '{"partial"');
      expect((await load([dir]))[0]!.settings[0]!.instances).toEqual(["afiro"]);
      expect(await unfinished(root, manifest)).toBe(id);
      expect(await unfinished(root, { ...manifest, config: { schedule: "b" } })).toBeUndefined();
      expect(await resumeOffset(path, id, rows.map(cellKey))).toBe(2);
      expect(await Bun.file(path).text()).toBe(saved);
      await expect(resumeOffset(path, id, [])).rejects.toThrow("Unexpected measurement");
      await publish(checkpoint, JSON.stringify({ completed: 3, total: 3, finished: true }));
      expect(await unfinished(root, manifest)).toBeUndefined();
    } finally {
      await rm(root, { recursive: true });
    }
  });
});
