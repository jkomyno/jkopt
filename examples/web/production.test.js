// Run after JKOPT_HOOKS=1 mise run build-web.
import { test, expect } from "bun:test";
import { initSync, prepare } from "./pkg/web.js";
import {
  optimum,
  profit,
  references,
  scenarios,
  solve,
  violation,
} from "./production.js";

initSync({
  module: await Bun.file(
    new URL("./pkg/web_bg.wasm", import.meta.url),
  ).arrayBuffer(),
});

test("averaging and anchoring diverge after projection", () => {
  const [plain, average, halpern] = references([5, 4], 30);
  expect(plain[1]).toEqual([5, 4]);
  expect(average[1]).toEqual([2.5, 2]);
  expect(halpern[1]).toEqual(average[1]);
  expect(violation(plain[10])).toBeGreaterThan(0);
  expect(halpern[30]).not.toEqual(average[30]);
  for (const j of [0, 1]) {
    expect(average[30][j]).toBeCloseTo(
      plain.reduce((s, p) => s + p[j], 0) / 31,
      10,
    );
  }
});

for (const [i, costs] of scenarios.entries()) {
  test("Wasm production trace for " + costs, async () => {
    const target = [
      [30, 40],
      [40, 20],
      [20, 45],
    ][i];
    expect(optimum(costs)).toEqual(target);
    expect(violation(target)).toBe(0);
    const { paths, result } = await solve(prepare, costs);
    expect(paths[0].length).toBe(result.iterations + 1);
    expect(-result.objective).toBeCloseTo(profit(target, costs), 0);
    const last = paths[0].at(-1);
    expect(violation(last)).toBeLessThan(0.1);
    expect(Math.hypot(last[0] - target[0], last[1] - target[1])).toBeLessThan(
      0.1,
    );
    for (const points of paths) {
      expect(points[0]).toEqual([0, 0]);
      expect(
        points.flat().every((t) => Number.isFinite(t) && t >= 0 && t <= 60),
      ).toBe(true);
    }
  });
}
