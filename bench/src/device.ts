import { SOLVERS, type SolverSpec } from "./profiles.ts";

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
