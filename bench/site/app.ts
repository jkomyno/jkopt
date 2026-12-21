import type { Group, SeriesSummary, Setting } from "../src/render.ts";
import { SCHEMA_VERSION, type Row, type Status } from "../src/schema.ts";

interface Model {
  name: string;
  file: string;
  family: "lp" | "qp";
  suite: string;
  rows: number;
  cols: number;
  nnz: number;
  ref_objective: number | null;
}

interface Report {
  status: string;
  objective: number | null;
  dual_objective: number | null;
  iterations: number;
  solve_ms: number | null;
  tolerance: number | null;
  precision: string;
  primal: number | null;
  dual: number | null;
  gap: number | null;
}

interface Session {
  runJson(): Promise<string>;
  free(): void;
}

interface Wasm {
  default(): Promise<unknown>;
  prepare(model: string, device: string): Promise<Session>;
}

const FAMILY_NAMES: Record<string, string> = {
  lp: "Linear",
  qp: "Quadratic",
  socp: "Second-order cone",
  milp: "Mixed-integer",
};

const $ = <T extends Element>(selector: string) => document.querySelector<T>(selector)!;

function el<K extends keyof HTMLElementTagNameMap>(tag: K, props: Partial<HTMLElementTagNameMap[K]> = {}, ...children: (Node | string)[]) {
  const node = Object.assign(document.createElement(tag), props);
  node.append(...children);
  return node;
}

const sig = (v: number | null | undefined, digits = 3) =>
  v == null ? "-" : v >= 1000 ? Math.round(v).toLocaleString("en-US") : Number(v.toPrecision(digits)).toString();
const sci = (v: number | null | undefined) => (v == null ? "-" : v === 0 ? "0" : v.toExponential(1));
const ratio = (v: number | null | undefined) => (v == null ? "-" : v >= 100 ? `${sig(v)}×` : `${v.toFixed(2)}×`);

function overview(setting: Setting) {
  const milp = setting.family === "milp";
  const evidence = milp && setting.summary.some((s) => s.milp);
  const head = ["Solver", "Solved / available", "Time SGM (ms)", "Time / jkopt", "Paired / jkopt", "Error to optimum", milp ? "MIP gap" : "Duality gap", milp ? "Nodes" : "Iterations",
    ...(evidence ? ["Gap closed", "Valid points", "Reference matches", "Of which infeasible", "Proofs replayed", "Late returns"] : [])];
  const fastest = Math.min(...setting.summary.map((s) => s.sgm_ms ?? Infinity));
  const row = (s: SeriesSummary) =>
    el(
      "tr",
      {},
      el("td", {}, `${s.series}${s.version ? ` ${s.version}` : ""}`),
      el("td", { className: "num" }, `${s.solved}/${s.available ?? s.instances}`),
      el("td", { className: s.sgm_ms === fastest ? "num best" : "num" }, sig(s.sgm_ms)),
      el("td", { className: "num" }, s.solver === "jkopt" && s.variant === "cpu-f64" ? "1.00×" : ratio(s.ratio)),
      el("td", { className: "num" }, s.paired ? `${ratio(s.paired_ratio)} (${s.paired})` : "-"),
      el("td", { className: "num" }, sci(s.median_ref_error)),
      el("td", { className: "num" }, sci(s.median_gap)),
      el("td", { className: "num" }, sig(milp ? s.median_nodes : s.median_iterations)),
      ...(evidence ? [s.milp?.numerical, s.milp?.points, s.milp?.reference, s.milp?.infeasible_reference,
        s.milp?.proofs, s.late].map((n) => el("td", { className: "num" }, String(n ?? "-"))) : []),
    );
  return el(
    "table",
    {},
    el("thead", {}, el("tr", {}, ...head.map((h, i) => el("th", { className: i ? "num" : "" }, h)))),
    el("tbody", {}, ...setting.summary.map(row)),
  );
}

const PALETTE = ["#3355cc", "#cc5533", "#2f9e6e", "#9b59b6", "#c49a00", "#1f9bb8", "#b8336a", "#7f8c8d"];

function profileChart(setting: Setting) {
  const { taus, curves } = setting.profile;
  const w = 780, h = 260, pad = 36, legend = 170;
  const x = (i: number) => pad + (i / (taus.length - 1)) * (w - legend - pad * 2);
  const y = (v: number) => h - pad - v * (h - pad * 2);
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox", `0 0 ${w} ${h}`);
  svg.setAttribute("class", "profile");
  svg.setAttribute("role", "img");
  svg.setAttribute("aria-label", "Performance profile: share of instances solved within tau times the fastest solver");
  const add = (tag: string, attrs: Record<string, string | number>, text?: string) => {
    const node = document.createElementNS(ns, tag);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, String(v));
    if (text) node.textContent = text;
    svg.append(node);
  };
  add("line", { x1: pad, y1: y(0), x2: x(taus.length - 1), y2: y(0), class: "axis" });
  add("line", { x1: pad, y1: y(0), x2: pad, y2: y(1), class: "axis" });
  taus.forEach((t, i) => add("text", { x: x(i), y: h - pad + 14, "text-anchor": "middle" }, String(t)));
  [0, 0.5, 1].forEach((v) => add("text", { x: pad - 6, y: y(v) + 4, "text-anchor": "end" }, `${v * 100}%`));
  add("text", { x: x(taus.length - 1), y: h - 6, "text-anchor": "end" }, "τ (times the fastest)");
  Object.entries(curves).forEach(([name, values], k) => {
    const color = PALETTE[k % PALETTE.length]!;
    add("polyline", { points: values.map((v, i) => `${x(i)},${y(v)}`).join(" "), fill: "none", stroke: color, "stroke-width": 2 });
    add("text", { x: w - legend + 12, y: pad + 16 * k, style: `fill:${color}` }, name);
  });
  return svg;
}

function renderResults(groups: Group[]) {
  const tables = $("#tables");
  const nav = $("#families");
  const families = [...new Set(groups.flatMap((g) => g.settings.map((s) => s.family)))];
  if (!families.length) {
    tables.replaceChildren(el("p", { className: "muted" }, "No recorded runs yet. Run mise run bench, then mise run bench-render."));
    return;
  }
  const show = (family: string) => {
    for (const b of nav.querySelectorAll("button")) b.setAttribute("aria-selected", String(b.dataset.family === family));
    tables.replaceChildren(
      ...groups.flatMap((g) => {
        const settings = g.settings.filter((s) => s.family === family);
        if (!settings.length) return [];
        const c = g.coverage?.find((item) => item.family === family);
        return [
          el("h3", {}, g.machine),
          ...(c ? [el("p", {}, `Raw trials · ${c.scheduled ?? "?"} scheduled · ${c.completed} saved · ${c.available} available · ${c.checked} checked including late`)] : []),
          ...(family === "milp" && g.manifests[0]?.schema === 1 ? [el("p", {}, "Legacy run. Separate MILP evidence is unavailable.")] : []),
          ...settings.flatMap((s) => [
            el("h4", {}, `${s.suite}, tolerance ${s.tolerance.toExponential(0)}, ${s.limit_s} s limit, ${s.instances.length} instances`),
            overview(s),
            profileChart(s),
          ]),
        ];
      }),
    );
  };
  nav.replaceChildren(
    ...families.map((f) => {
      const b = el("button", { type: "button" }, FAMILY_NAMES[f] ?? f);
      b.dataset.family = f;
      b.setAttribute("role", "tab");
      b.addEventListener("click", () => show(f));
      return b;
    }),
  );
  show(families[0]!);

  const solvers = new Map<string, string | null>();
  for (const g of groups) for (const m of g.manifests) for (const [k, v] of Object.entries(m.solvers)) solvers.set(k, v);
  $("#solver-cards").replaceChildren(
    ...[...solvers].map(([name, version]) => el("div", { className: "card" }, el("strong", {}, name), el("span", {}, version ?? "version unknown"))),
  );
  $("#runs").replaceChildren(
    el("p", { className: "muted" }, "Recorded runs: ", ...groups.flatMap((g) => g.manifests.map((m) => `${m.run} at ${m.git.rev.slice(0, 7)} on ${g.machine}. `))),
  );
}

const STATUS: Record<string, Status> = {
  Optimal: "optimal",
  Infeasible: "infeasible",
  Unbounded: "unbounded",
  TimeLimit: "time_limit",
  IterationLimit: "iteration_limit",
};

async function environment() {
  const gpu = (navigator as Navigator & { gpu?: { requestAdapter(): Promise<{ info?: { vendor: string; architecture: string; description: string } } | null> } }).gpu;
  const adapter = gpu ? await gpu.requestAdapter() : null;
  const info = adapter?.info;
  const name = info ? [info.vendor, info.architecture, info.description].filter(Boolean).join(" ") : null;
  return { webgpu: Boolean(adapter), gpu: name || (adapter ? "WebGPU adapter" : null) };
}

async function decompress(response: Response, gzip: boolean) {
  if (!gzip) return response.text();
  const stream = response.body!.pipeThrough(new DecompressionStream("gzip"));
  return new Response(stream).text();
}

function checkbox(value: string, checked: boolean) {
  const input = document.createElement("input");
  Object.assign(input, { type: "checkbox", name: "model", value, checked });
  return input;
}

async function main() {
  const [summary, models] = await Promise.all([
    fetch("./summary.json").then((r) => (r.ok ? (r.json() as Promise<{ groups: Group[] }>) : { groups: [] })),
    fetch("./models/models.json").then((r) => r.json() as Promise<Model[]>),
  ]);
  renderResults(summary.groups);

  const env = await environment();
  $("#environment").textContent = env.webgpu
    ? `WebGPU available: ${env.gpu}. ${navigator.hardwareConcurrency} logical cores.`
    : "WebGPU is not available in this browser, so only the CPU run works.";
  if (!env.webgpu) {
    const wgpu = document.querySelector<HTMLInputElement>('input[value="wgpu"]')!;
    wgpu.disabled = true;
    document.querySelector<HTMLInputElement>('input[value="cpu"]')!.checked = true;
  }

  $("#models").append(
    ...models.map((m, i) =>
      el("label", {}, checkbox(m.name, i < 3), `${m.name} `, el("span", { className: "muted" }, `${m.rows}×${m.cols}`)),
    ),
  );

  let wasm: Wasm | null = null;
  let rows: Row[] = [];
  const progress = $("#progress");
  const body = $("#live-results tbody");

  $<HTMLFormElement>("#controls").addEventListener("submit", async (event) => {
    event.preventDefault();
    const form = new FormData(event.target as HTMLFormElement);
    const device = String(form.get("device"));
    const repeats = Number(form.get("repeats"));
    const chosen = models.filter((m) => form.getAll("model").includes(m.name));
    const run = $<HTMLButtonElement>("#run");
    run.disabled = true;
    rows = [];
    body.replaceChildren();
    $<HTMLTableElement>("#live-results").hidden = false;
    try {
      progress.textContent = "Loading the solver…";
      if (!wasm) {
        wasm = (await import(/* @vite-ignore */ new URL("./pkg/web.js", location.href).href)) as Wasm;
        await wasm.default();
      }
      const runId = `browser-${new Date().toISOString().slice(0, 19).replace(/[-:T]/g, "")}`;
      for (const [k, model] of chosen.entries()) {
        progress.textContent = `${k + 1}/${chosen.length}: ${model.name}`;
        const response = await fetch(`./models/${model.file}`);
        const text = await decompress(response, model.file.endsWith(".gz"));
        // A session keeps its warm start, so every trial prepares a fresh one and
        // times a cold solve. One untimed solve first compiles the GPU kernels.
        const warmup = await wasm.prepare(text, device);
        await warmup.runJson();
        warmup.free();
        const prepares: number[] = [];
        const reports: (Report & { wall: number })[] = [];
        for (let t = 0; t < repeats; t++) {
          const before = performance.now();
          const session = await wasm.prepare(text, device);
          prepares.push(performance.now() - before);
          try {
            const start = performance.now();
            const report = JSON.parse(await session.runJson()) as Report;
            reports.push({ ...report, wall: performance.now() - start });
          } finally {
            session.free();
          }
        }
        const prepareMs = prepares.sort((a, b) => a - b)[prepares.length >> 1]!;
        for (const [trial, r] of reports.entries()) {
          const ref = model.ref_objective;
          const status = STATUS[r.status] ?? "other";
          rows.push({
            schema: SCHEMA_VERSION, run: runId, trial, position: 0, wall_ms: r.wall,
            family: model.family, suite: model.suite, instance: model.name, solver: "jkopt",
            variant: `browser-${device}-${r.precision}`, version: null, device: device === "wgpu" ? `webgpu ${env.gpu ?? ""}`.trim() : "wasm",
            precision: r.precision, threads: 1, limit_s: 0, tolerance: r.tolerance ?? 0, status, raw_status: r.status,
            checked: false, solve_ms: r.solve_ms, iterations: r.iterations, nodes: null, objective: r.objective,
            bound: r.dual_objective, ref_objective: ref, ref_status: ref == null ? null : "opt",
            ref_error: ref != null && r.objective != null ? Math.abs(r.objective - ref) / Math.max(1, Math.abs(ref)) : null,
            gap: r.gap, primal: r.primal, dual: r.dual, first_incumbent_ms: null, peak_mib: null, error: null,
          });
        }
        const times = reports.map((r) => r.wall).sort((a, b) => a - b);
        const last = rows.at(-1)!;
        body.append(
          el(
            "tr",
            {},
            el("td", {}, model.name),
            el("td", {}, device === "wgpu" ? "WebGPU" : "CPU"),
            el("td", { className: "num" }, sig(prepareMs)),
            el("td", { className: "num" }, sig(times[times.length >> 1])),
            el("td", { className: "num" }, `${sig(times[0])}–${sig(times.at(-1))}`),
            el("td", { className: "num" }, sig(last.iterations)),
            el("td", { className: "num" }, sci(last.ref_error)),
            el("td", { className: "num" }, sci(last.gap)),
            el("td", {}, last.raw_status),
          ),
        );
      }
      progress.textContent = `Done: ${chosen.length} models, ${repeats} solves each after one preparation.`;
      $<HTMLButtonElement>("#download").disabled = rows.length === 0;
    } catch (error) {
      progress.textContent = `Error: ${error instanceof Error ? error.message : String(error)}`;
    } finally {
      run.disabled = false;
    }
  });

  $("#download").addEventListener("click", () => {
    const blob = new Blob([rows.map((r) => JSON.stringify(r)).join("\n") + "\n"], { type: "application/x-ndjson" });
    const a = el("a", { href: URL.createObjectURL(blob), download: `${rows[0]?.run ?? "browser"}.jsonl` });
    a.click();
    URL.revokeObjectURL(a.href);
  });
}

main().catch((error) => {
  $("#progress").textContent = `Error: ${error instanceof Error ? error.message : String(error)}`;
});
