// Each row gives the resource use per batch of A and B, then capacity.
export const resources = [
  [2, 1, 100],
  [1, 2, 110],
  [4, 1, 180],
  [1, 4, 200],
];
export const scenarios = [
  [5, 4],
  [9, 4],
  [3, 8],
];

export function model([a, b]) {
  const rows = resources.map((_, i) => "R" + i);
  const column = (name, j) =>
    resources.map((r, i) => " " + name + " " + rows[i] + " " + r[j]);
  return [
    "NAME FACTORY",
    "ROWS",
    " N COST",
    ...rows.map((r) => " L " + r),
    "COLUMNS",
    " A COST " + -a,
    ...column("A", 0),
    " B COST " + -b,
    ...column("B", 1),
    "RHS",
    ...column("RHS1", 2),
    "ENDATA",
    "",
  ].join("\n");
}

export const profit = ([x, y], [a, b]) => a * x + b * y;
export const violation = ([x, y]) =>
  Math.max(0, -x, -y, ...resources.map(([a, b, c]) => a * x + b * y - c));

// Intersect every pair of boundaries independently of the iterative solvers.
function vertices() {
  const lines = [...resources, [1, 0, 0], [0, 1, 0]];
  const points = [];
  for (const [i, [a, b, c]] of lines.entries()) {
    for (const [d, e, f] of lines.slice(i + 1)) {
      const det = a * e - b * d;
      if (!det) continue;
      const p = [(c * e - b * f) / det, (a * f - c * d) / det];
      if (violation(p) < 1e-9) points.push(p);
    }
  }
  const angle = ([x, y]) => Math.atan2(y - 20, x - 20);
  return points.sort((a, b) => angle(a) - angle(b));
}

export const polygon = vertices();
export const optimum = (costs) =>
  polygon.reduce((p, q) => (profit(p, costs) > profit(q, costs) ? p : q));

// Lu & Yang, equations 3–4, with nonnegative multipliers for <= rows.
// tau*sigma*||A||² = 0.02*(9+25) = 0.68. Both methods start at zero.
export function references([a, b], steps) {
  function update([x, y, ...dual]) {
    const price = (j) => dual.reduce((s, d, i) => s + d * resources[i][j], 0);
    const u = Math.max(0, x + (a - price(0)));
    const v = Math.max(0, y + (b - price(1)));
    return [
      u,
      v,
      ...resources.map(([m, n, c], i) =>
        Math.max(0, dual[i] + 0.02 * (m * (2 * u - x) + n * (2 * v - y) - c)),
      ),
    ];
  }
  let z = [0, 0, ...resources.map(() => 0)];
  let h = z;
  const plain = [[0, 0]],
    average = [[0, 0]],
    anchored = [[0, 0]];
  for (let k = 1; k <= steps; k++) {
    z = update(z);
    h = update(h).map((t) => (t * k) / (k + 1));
    plain.push(z.slice(0, 2));
    anchored.push(h.slice(0, 2));
    average.push(average[k - 1].map((t, j) => t + (z[j] - t) / (k + 1)));
  }
  return [plain, average, anchored];
}

export async function solve(prepare, costs) {
  const session = await prepare(model(costs), "cpu");
  try {
    if (!session.runWithHook)
      throw Error("Rebuild with JKOPT_HOOKS=1 mise run build-web");
    const buffer = new Float64Array(2 * 10001);
    const result = JSON.parse(
      await session.runWithHook(0, 1, (k, x, y) => {
        if (2 * k >= buffer.length)
          throw Error("Trace exceeded 10,000 updates");
        buffer[2 * k] = x;
        buffer[2 * k + 1] = y;
      }),
    );
    if (result.status !== "Optimal") throw Error(result.status);
    const path = Array.from({ length: result.iterations + 1 }, (_, k) => [
      buffer[2 * k],
      buffer[2 * k + 1],
    ]);
    return {
      result,
      paths: [path, ...references(costs, Math.max(160, result.iterations))],
    };
  } finally {
    session.free();
  }
}
