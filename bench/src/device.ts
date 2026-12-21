import type { Setting } from "./render.ts";
import { SOLVERS, type Cell, type SolverSpec } from "./profiles.ts";

export function candidates(os: string, nvidia: boolean, graphics: boolean): SolverSpec[] {
  if (os === "darwin") return [SOLVERS.jkoptWgpu];
  return [
    ...(nvidia ? [SOLVERS.jkoptCuda] : []),
    ...(graphics || nvidia ? [SOLVERS.jkoptWgpu] : []),
  ];
}

export async function detect(
  devices: SolverSpec[],
  probe: (spec: SolverSpec) => Promise<string | null>,
) {
  for (const spec of devices) {
    const name = await probe(spec);
    if (name) return { spec, name };
  }
  return null;
}

/** Select one measured native route per job. Missing data or a failed
 * validation trial preserves CPU auto. Only the local plan supplies options. */
export function route(plan: Cell[], panelSize: number, settings: Setting[]) {
  const available = new Map(plan.filter((c) => c.spec.solver === "jkopt").map((c) => [c.spec.variant, c.spec]));
  const key = (suite: string, instance: string, tol: number, limit: number) =>
    JSON.stringify([suite, instance, tol, limit]);
  const choices = new Map<string, SolverSpec>();
  for (const setting of settings) {
    for (const r of setting.routes ?? []) {
      const spec = available.get(r.variant);
      if (spec && r.heldOutMs !== null && spec.families.includes(setting.family)) {
        choices.set(key(setting.suite, r.instance, setting.tolerance, setting.limit_s), spec);
      }
    }
  }
  const routed: Cell[] = [];
  let panel = 0;
  let position = 0;
  for (const [i, cell] of plan.entries()) {
    if (cell.position === 0) position = 0;
    if (cell.spec.solver === "jkopt" && cell.spec.variant !== SOLVERS.jkopt.variant) continue;
    const choice = choices.get(key(cell.suite, cell.instance.instance, cell.tolerance, cell.limit_s));
    const spec = cell.spec.solver === "jkopt" && choice ? choice : cell.spec;
    routed.push({ ...cell, spec, position: position++ });
    if (i < panelSize) panel++;
  }
  return { plan: routed, panelSize: panel };
}
