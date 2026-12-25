import { BASELINE, type Profile } from "./profiles.ts";
import type { Family } from "./schema.ts";
import type { Outcome, Setting } from "./render.ts";
import { CALIBRATED, gapErrors, type Draw } from "./sampling.ts";

export interface Sampling {
  seed: number | "published";
  models: Draw[];
  includeNlp: boolean;
}

interface Comparison {
  family: Family | "nlp";
  peer: string;
  n: number;
  ours: number;
  theirs: number;
  gap: number;
}

export interface PanelReport {
  comparisons: Comparison[];
  calibration: { family: string; size: number; fastError: number; calibratedError: number }[];
}

// Pilot p95 errors in benchmarks/results/sampling/calibration.tsv, rounded up
// to a tenth of a percentage point. A trigger for remeasurement, not a CI.
const PILOT_ERROR = { lp: 6.1, qp: 15.8, socp: 11.3, milp: 16 };

export function closePairs(rows: Pick<Comparison, "family" | "peer" | "gap">[]) {
  return rows.filter((r) => r.family !== "nlp" && Math.abs(r.gap) <= PILOT_ERROR[r.family])
    .map((r) => r.family + " vs " + r.peer);
}

const key = (s: Pick<Profile["solvers"][number], "solver" | "variant">) => s.solver + "/" + s.variant;

export function panelReport(profile: Profile, sampling: Sampling, settings: Setting[], nlp?: string): PanelReport {
  const comparisons: Comparison[] = [];
  const calibration: PanelReport["calibration"] = [];
  // A filtered run is diagnostic. Its subset no longer represents the panel.
  if (!sampling.includeNlp) return { comparisons, calibration };
  for (const [family, models] of Map.groupBy(sampling.models, (m) => m.family)) {
    const solvers = profile.solvers.filter((s) => s.families.includes(family));
    const peers = solvers.filter((s) => key(s) !== key(BASELINE));
    const data = settings.filter((s) => s.family === family);
    const get = (m: Draw, solver: string) =>
      data.find((s) => s.suite === m.suite)?.outcomes[solver]?.[m.instance];
    const valid = (o?: Outcome) => o?.complete && o.status !== "unavailable";
    if (models.some((m) => solvers.some((s) => !valid(get(m, key(s)))))) continue;
    const pass = (m: Draw, solver: string) => {
      const o = get(m, solver)!;
      return Number(o.solved && (family !== "milp" || o.milp?.reference_agrees));
    };
    const total = models.reduce((sum, m) => sum + m.weight, 0);
    const rate = (solver: string) => 100 * models.reduce((sum, m) => sum + pass(m, solver) * m.weight, 0) / total;
    const ours = rate(key(BASELINE));
    for (const peer of peers) {
      const theirs = rate(key(peer));
      comparisons.push({ family, peer: key(peer), n: models.length, ours, theirs, gap: ours - theirs });
    }
    if (profile.tier === "panel" && peers.length === 2) {
      const groups = [...Map.groupBy(models, (m) => m.stratum).values()];
      const diffs = groups.map((group) => group.map((m) =>
        peers.map((peer) => pass(m, key(BASELINE)) - pass(m, key(peer)))));
      const size = CALIBRATED[family];
      const errors = gapErrors(diffs, [24, size]);
      calibration.push({ family, size, fastError: errors[0]!, calibratedError: errors[1]! });
    }
  }

  if (nlp) {
    const rows = nlp.trimEnd().split("\n").slice(1).map((line) => line.split("\t"));
    for (const peer of ["L-BFGS-B", "SLSQP"]) {
      const names = new Set(rows.filter((r) => r[1] === peer).map((r) => r[0]));
      const n = names.size;
      const rate = (solver: string) => {
        const cases = rows.filter((r) => r[1] === solver && names.has(r[0]));
        if (n !== (peer === "SLSQP" ? 7 : 5) || cases.length !== n || new Set(cases.map((r) => r[0])).size !== n) {
          throw new Error("Incomplete NLP pairs for " + peer);
        }
        return 100 * cases.filter((r) => r[8]?.trim() === "True").length / n;
      };
      const ours = rate("jkopt"), theirs = rate(peer);
      comparisons.push({ family: "nlp", peer, n, ours, theirs, gap: ours - theirs });
    }
  }
  return { comparisons, calibration };
}

/** A portable figure for Markdown viewers, paired with the numeric table. */
export function coveragePlot(rows: Comparison[]) {
  const height = 88 + rows.length * 52;
  const svg = [
    `<svg xmlns="http://www.w3.org/2000/svg" width="830" height="${height}" viewBox="0 0 830 ${height}" role="img">`,
    '<title>Weighted share of models passing within budget, by family and solver</title>',
    `<rect width="830" height="${height}" fill="white"/>`,
    '<g font-family="system-ui,sans-serif" font-size="15" fill="#163048">',
    '<text x="20" y="34" font-weight="bold" font-size="20">On-time pass rates by family</text>',
    '<text x="660" y="58" fill="#007566">jkopt</text><text x="745" y="58" fill="#4659a3">Peer</text>',
  ];
  const labels: Record<string, string> = {
    "highs/ipm": "HiGHS IPM", "highs/simplex": "HiGHS simplex", "highs/default": "HiGHS",
    "piqp/default": "PIQP", "osqp/default": "OSQP", "clarabel/default": "Clarabel",
    "scs/default": "SCS", "scip/default": "SCIP",
  };
  rows.forEach((r, i) => {
    const y = 90 + 52 * i;
    const peer = (labels[r.peer] ?? r.peer).replaceAll("&", "&amp;").replaceAll("<", "&lt;").replace(/\/default$/, "");
    svg.push(`<text x="20" y="${y}">${r.family.toUpperCase()}</text><text x="90" y="${y}">${peer}</text>`);
    for (const [j, rate] of [r.ours, r.theirs].entries()) {
      const top = y - 18 + j * 15, color = j === 0 ? "#007566" : "#4659a3";
      svg.push(`<rect x="235" y="${top}" width="390" height="11" fill="#e6edf2"/>`,
        `<rect x="235" y="${top}" width="${(3.9 * rate).toFixed(2)}" height="11" fill="${color}"/>`,
        `<text x="${660 + 85 * j}" y="${y}" fill="${color}">${rate.toFixed(1)}%</text>`);
    }
  });
  return svg.join("\n") + "</g></svg>\n";
}
