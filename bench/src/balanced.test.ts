import { expect, test } from "bun:test";
import { mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { compatible, resumeOffset } from "./checkpoint.ts";
import { BALANCED_ORDER, key, PROFILES, schedule, SOLVERS, type Instance } from "./profiles.ts";
import { cellKey, type Family, type Manifest, type Row } from "./schema.ts";

function model(family: Family, instance: string): Instance {
  return { family, instance, available: false, ref_objective: null, ref_status: null };
}

test("balanced order moves whole blocks and preserves the exact rotated CPU grid", () => {
  const profile = PROFILES.all!;
  const inputs = new Map([
    ["netlib", [model("lp", "x"), model("lp", "scsd8"), model("lp", "afiro")]],
    ["maros", [model("qp", "hs35")]],
    ["cblib", [model("socp", "chainsing-1000-1")]],
    ["lots", [model("milp", "lots-4")]],
    ["stress", [model("milp", "enlight4")]],
    ["controls", [model("milp", "packing-1")]],
    ["difficult", [model("milp", "neos-3009394-lami")]],
  ]);
  const original = schedule(profile, inputs, profile.solvers);
  const run = () => schedule(profile, inputs, profile.solvers, undefined, true);
  const { plan, scheduledByFamily, panelSize } = run();
  expect(original.panelSize).toBe(0);
  expect(original.plan[0]!.instance.instance).toBe("x");
  expect(scheduledByFamily).toEqual({ lp: 162, qp: 48, socp: 24, milp: 16 });
  expect(plan.map(key).sort()).toEqual(original.plan.map(key).sort());
  expect(plan.map(key)).toEqual(run().plan.map(key));
  const names = plan.filter((c, i) => c.instance !== plan[i - 1]?.instance).map((c) => c.instance.instance);
  expect(names).toEqual(["afiro", "hs35", "chainsing-1000-1", "lots-4",
    "scsd8", "enlight4", "packing-1", "neos-3009394-lami", "x"]);
  expect(plan[panelSize]!.instance.instance).toBe("x");
  for (const [instance, cells] of Map.groupBy(plan, (c) => c.instance)) {
    expect(cells).toEqual(original.plan.filter((c) => c.instance === instance));
  }
});

test("filtered suites fall back to their first eligible model and skip absent families", () => {
  const inputs = new Map([
    ["maros", [model("qp", "other")]],
    ["cblib", [model("socp", "chainsing-1000-1")]],
    ["netlib", [model("lp", "b"), model("lp", "a")]],
  ]);
  const { plan, scheduledByFamily } = schedule(PROFILES.smoke!, inputs, [SOLVERS.highs], 2, true);
  expect(plan.map((c) => c.instance.instance)).toEqual(["b", "b", "other", "other", "a", "a"]);
  expect(scheduledByFamily).toEqual({ lp: 4, qp: 2 });
});

test("runner fetches early models once and resumes every complete row across suite changes", async () => {
  const root = await mkdtemp(join(tmpdir(), "jkopt-balanced-"));
  try {
    // Simulate an unavailable package and a generator that prepares all lots at once.
    await writeFile(join(root, "uv"), `#!/bin/sh
set -eu
case "$5" in
  list)
    case "$7" in
      netlib) names="afiro sc50a kb2"; family=lp ;;
      lots) names="lots-4 lots-8"; family=milp ;;
      *) exit 1 ;;
    esac
    printf '['
    comma=""
    for name in $names; do
      available=false
      if test -f "$FIXTURE/$name"; then available=true; fi
      printf '%s{"instance":"%s","family":"%s","available":%s}' "$comma" "$name" "$family" "$available"
      comma=","
    done
    echo ']'
    ;;
  fetch)
    shift 7
    echo "$*" >> "$FIXTURE/fetched"
    for name; do touch "$FIXTURE/$name"; done
    if test "$1" = lots-4; then touch "$FIXTURE/lots-8"; fi
    ;;
  versions) echo '{"highs":null}' ;;
  *) exit 1 ;;
esac
`, { mode: 0o755 });
    const dir = join(root, "run");
    const result = Bun.spawnSync([process.execPath, import.meta.dir + "/run.ts",
      "--quick", "--balanced", "--cpu", "--suite", "netlib", "--suite", "lots", "--solver", "highs",
      "--instance", "afiro", "--instance", "sc50a", "--instance", "lots-4", "--instance", "lots-8",
      "--trials", "2", "--out", dir], {
      env: { ...process.env, PATH: root + ":" + process.env.PATH, FIXTURE: root },
    });
    expect(result.exitCode, result.stderr.toString()).toBe(0);
    expect(await readFile(join(root, "fetched"), "utf8")).toBe("afiro\nlots-4\nsc50a\n");
    const manifest: Manifest = await Bun.file(join(dir, "manifest.json")).json();
    expect(manifest.config).toMatchObject({ order: BALANCED_ORDER, scheduledByFamily: { lp: 12, milp: 4 } });
    for (const change of [{ schema: 1 as const }, { git: { rev: "old", dirty: true } },
      { config: { order: "old" } }, { solvers: { other: "1" } }]) {
      expect(compatible(manifest, { ...manifest, ...change })).toBe(false);
    }
    const lines = (await readFile(join(dir, "rows.jsonl"), "utf8")).trim().split("\n");
    const rows: Row[] = lines.map((line) => JSON.parse(line));
    expect(rows.length).toBe(16);
    expect(new Set(rows.map((r) => r.variant))).toEqual(new Set(["default", "ipm", "pdlp"]));
    expect(rows.every((r) => r.status === "unavailable" && !r.checked && r.error)).toBe(true);
    const path = join(root, "partial.jsonl");
    for (const n of [1, 6, 7]) {
      const prefix = lines.slice(0, n).join("\n") + "\n";
      await writeFile(path, prefix + lines[n]!.slice(0, 20));
      expect(await resumeOffset(path, manifest.run, rows.map(cellKey))).toBe(n);
      expect(await readFile(path, "utf8")).toBe(prefix);
    }
  } finally {
    await rm(root, { recursive: true });
  }
});
