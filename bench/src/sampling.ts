import { readFileSync } from "node:fs";
import { splitmix32 } from "knotkit/prng";
import { shuffled } from "knotkit/sampling";
import { FAMILIES, type Family } from "./schema.ts";

export type Tier = "sample" | "calibrated" | "panel";
export const CALIBRATED = { lp: 32, qp: 104, socp: 36, milp: 56 };

interface Model {
  family: Family;
  suite: string;
  instance: string;
  stratum: string;
}

export interface Draw extends Model {
  population: number;
  count: number;
  weight: number;
}

export function panel(): Model[] {
  const file = new URL("../../benchmarks/panel.tsv", import.meta.url);
  const seen = new Set<string>();
  return readFileSync(file, "utf8").trimEnd().split("\n").slice(1).map((line) => {
    const [family, suite, instance, stratum] = line.trimEnd().split("\t");
    const id = suite + "/" + instance;
    if (!FAMILIES.includes(family as Family) || !suite || !instance || !stratum || seen.has(id)) {
      throw new Error("Invalid benchmark panel row " + line);
    }
    seen.add(id);
    return { family: family as Family, suite, instance, stratum };
  });
}

// Take two where possible, then allocate seats proportionally using highest averages.
// The deterministic tie break is the order of strata in the pinned panel.
export function quotas(sizes: number[], budget: number): number[] {
  const q = sizes.map((n) => Math.min(n, 2));
  let used = q.reduce((a, b) => a + b, 0);
  if (budget < used) throw new Error("Budget too small for stratum coverage");
  while (used < budget) {
    let best = -1;
    let score = 0;
    for (const [i, n] of sizes.entries()) {
      const priority = n / (q[i]! + 1);
      if (q[i]! < n && priority > score) {
        best = i;
        score = priority;
      }
    }
    if (best < 0) break;
    q[best] = q[best]! + 1;
    used++;
  }
  return q;
}

/** Preserve the published draw by default. A rotation shuffles once per stratum,
 * so larger budgets and suite filters never replace a previously chosen model. */
export function draw(tier: Tier, seed?: number): Draw[] {
  const random = seed === undefined ? undefined : splitmix32(seed);
  const result: Draw[] = [];
  for (const [family, models] of Map.groupBy(panel(), (m) => m.family)) {
    const strata = [...Map.groupBy(models, (m) => m.stratum).values()];
    const budget = tier === "panel" ? models.length : tier === "sample" ? 24 : CALIBRATED[family];
    const counts = quotas(strata.map((s) => s.length), budget);
    for (const [i, group] of strata.entries()) {
      const count = counts[i]!;
      const population = group.length;
      const order = random ? shuffled(random, group) : group;
      for (const m of order.slice(0, count)) {
        result.push({ ...m, population, count, weight: population / count });
      }
    }
  }
  return result;
}

/** Resample paired pass indicators from a complete panel. Each column holds
 * jkopt minus one peer on that model. Take the worst error before the quantile. */
export function gapErrors(groups: number[][][], budgets: number[], draws = 5000) {
  if (budgets.some((budget, i) => i > 0 && budget < budgets[i - 1]!)) {
    throw new Error("Expected increasing draw sizes");
  }
  const random = splitmix32(20261225);
  const sizes = groups.map((g) => g.length);
  const n = sizes.reduce((a, b) => a + b);
  const diffs = groups.flat();
  const total = (column: number) => diffs.reduce((sum, d) => sum + d[column]!, 0);
  const truth = [total(0), total(1)];
  const plans = budgets.map((size) => quotas(sizes, size));
  const errors = budgets.map(() => [] as number[]);
  for (let k = 0; k < draws; k++) {
    const estimates = budgets.map(() => [0, 0]);
    groups.forEach((g, i) => {
      const order = shuffled(random, g);
      let a = 0, b = 0, j = 0;
      plans.forEach((q, p) => {
        const count = q[i]!;
        while (j < count) {
          a += order[j]![0]!;
          b += order[j]![1]!;
          j++;
        }
        estimates[p]![0]! += a * g.length / count;
        estimates[p]![1]! += b * g.length / count;
      });
    });
    estimates.forEach(([a, b], p) => {
      errors[p]!.push(100 * Math.max(Math.abs(a! - truth[0]!), Math.abs(b! - truth[1]!)) / n);
    });
  }
  return errors.map((values) => values.sort((a, b) => a - b)[Math.ceil(.95 * draws) - 1]!);
}
