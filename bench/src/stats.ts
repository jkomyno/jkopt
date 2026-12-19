/** Shifted geometric mean, the usual summary of solver times. */
export function shiftedGeomean(values: readonly number[], shift: number): number | null {
  if (!values.length) return null;
  const logs = values.map((v) => Math.log(v + shift));
  return Math.exp(logs.reduce((a, b) => a + b, 0) / logs.length) - shift;
}

export function median(values: readonly number[]): number | null {
  if (!values.length) return null;
  const sorted = [...values].sort((a, b) => a - b);
  const mid = sorted.length >> 1;
  return sorted.length % 2 ? sorted[mid]! : (sorted[mid - 1]! + sorted[mid]!) / 2;
}

export interface Range {
  min: number;
  median: number;
  max: number;
}

export function range(values: readonly number[]): Range | null {
  if (!values.length) return null;
  return { min: Math.min(...values), median: median(values)!, max: Math.max(...values) };
}

export type Verdict = "win" | "loss" | "tie";

/**
 * Compares two timing ranges. With repeated trials only nonoverlapping ranges
 * count. With one trial each, a difference within the relative band is a tie.
 */
export function compare(a: Range, b: Range, band = 0.05): Verdict {
  if (a.min === a.max && b.min === b.max) {
    if (a.median < b.median * (1 - band)) return "win";
    if (b.median < a.median * (1 - band)) return "loss";
    return "tie";
  }
  if (a.max < b.min) return "win";
  if (b.max < a.min) return "loss";
  return "tie";
}

/**
 * Dolan-More performance profile: for each solver, the fraction of instances
 * solved within tau times the fastest solver on that instance.
 */
export function performanceProfile(
  times: ReadonlyMap<string, ReadonlyMap<string, number | null>>,
  taus: readonly number[],
): Map<string, number[]> {
  const instances = new Set<string>();
  for (const perInstance of times.values()) for (const name of perInstance.keys()) instances.add(name);
  const best = new Map<string, number>();
  for (const name of instances) {
    const solved = [...times.values()]
      .map((m) => m.get(name))
      .filter((t): t is number => t != null);
    if (solved.length) best.set(name, Math.min(...solved));
  }
  const out = new Map<string, number[]>();
  for (const [solver, perInstance] of times) {
    const ratios = [...instances].map((name) => {
      const t = perInstance.get(name);
      const b = best.get(name);
      return t == null || b == null ? Infinity : t / Math.max(b, Number.MIN_VALUE);
    });
    out.set(
      solver,
      taus.map((tau) => (instances.size ? ratios.filter((r) => r <= tau).length / instances.size : 0)),
    );
  }
  return out;
}
