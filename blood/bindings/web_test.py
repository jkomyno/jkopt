"""Run staged browser bindings in Chrome with a real WebGPU adapter.

mise exec -- uv run --no-project --python 3.12 --with playwright python blood/bindings/web_test.py

Playwright intercepts every URL, including module workers. No server or
network access is needed during the test. A missing hardware adapter fails.
"""
from pathlib import Path
import sys
from urllib.parse import urlparse

from playwright.sync_api import sync_playwright


ROOT = Path(__file__).resolve().parents[2]
DIST = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / ".cache/blood-port/dist"
MODULES = ("web.js", "jkopt.mjs", "abi.mjs", "webgpu.mjs", "web-worker.mjs")


def serve(route):
    url = urlparse(route.request.url)
    if url.hostname != "jkopt.test":
        return route.abort()
    if url.path == "/":
        return route.fulfill(content_type="text/html", body="<!doctype html><body>jkopt</body>")
    if url.path in ("/jkopt.wasm", "/web_bg.wasm"):
        return route.fulfill(path=DIST / url.path[1:], content_type="application/wasm")
    if url.path == "/allocation.qps":
        return route.fulfill(path=ROOT / "examples/web/allocation.qps", content_type="text/plain")
    if url.path[1:] in MODULES:
        return route.fulfill(path=DIST / url.path[1:], content_type="text/javascript")
    return route.abort()


CHECK = r"""
async () => {
  function check(condition, message) {
    if (!condition) throw new Error(message);
  }
  function optimal(r, objective, tolerance) {
    check(r.status === "Optimal", r.status);
    check(Math.abs(r.objective - objective) < tolerance * (1 + Math.abs(objective)), "objective");
    check(Math.max(r.primal, r.dual, r.gap) <= tolerance, "residuals");
  }
  const adapter = await navigator.gpu?.requestAdapter();
  check(adapter && !adapter.info.isFallbackAdapter, "No hardware WebGPU adapter");
  const {createSolver} = await import("./jkopt.mjs");
  const solver = await createSolver(await (await fetch("./jkopt.wasm")).arrayBuffer());
  const {default: init, prepare} = await import("./web.js");
  const {memory} = await init();
  check(memory.buffer.byteLength, "Missing Wasm memory");
  const allocation = await (await fetch("./allocation.qps")).text();
  const options = {device: "wgpu", iterations: 512, tolerance: 1e-6};
  const session = await prepare(allocation, "wgpu");
  try {
    const trace = [];
    const r = JSON.parse(await session.runWithHook(0, 1, (k,x,y) => { trace.push([k,x,y]); }));
    optimal(r, -1.125, r.tolerance);
    check(trace.at(-1)[0] === r.iterations && Math.abs(trace.at(-1)[1] - 0.25) < 1e-3, "GPU trace");
    check((await session.solve()).iterations === 0, "Warm start");
    session.setObjective([-2,-1]);
    check(Math.abs((await session.solve()).x[0] - 0.75) < 1e-3, "Objective update");
  } finally { session.free(); }
  for (const method of ["pdhg","direct"]) {
    const r = await solver.solveAsync(solver.parse(allocation), {worker: true, method});
    optimal(r, -1.125, 1e-4);
  }
  const model = solver.parse("NAME m\nROWS\n N c\n L cap\nCOLUMNS\n x c 2 cap 1\nRHS\n b cap 1\nENDATA\n");
  model.sense = "maximize";
  const mx = await solver.solveAsync(model, options);
  optimal(mx, 2, options.tolerance);
  check(Math.abs(mx.y[0] - 2) < 1e-5, "Maximization dual");
  const cone = {
    objective:[1], row_ptr:[0,1,1,1], col_idx:[0], values:[1],
    row_lower:[-Infinity,-Infinity,-Infinity], row_upper:[Infinity,Infinity,Infinity],
    var_lower:[0], var_upper:[Infinity], cones:[{first_row:0, offset:[0,3,4]}]
  };
  optimal(await solver.solveAsync(cone, options), 5, options.tolerance);
  cone.var_upper = [1];
  const infeasible = await solver.solveAsync(cone, options);
  check(infeasible.status === "Infeasible" && infeasible.certificate.y[0] > 0, "Conic ray");
  model.row_upper = [Infinity];
  const unbounded = await solver.solveAsync(model, options);
  check(unbounded.status === "Unbounded" && unbounded.certificate.direction[0] > 0, "LP ray");

  // A non-multiple of the 64-lane workgroup size exercises tail guards.
  const n = 257;
  const rows = fn => Array.from({length:n}, (_,i) => fn(i));
  const ring = ["NAME ring","ROWS"," N cost", ...rows(i => " G r" + i), "COLUMNS",
    ...rows(i => " x"+i+" cost 1 r"+i+" 2\n x"+i+" r"+((i+1)%n)+" 1"),
    "RHS", ...rows(i => " b r"+i+" 3"), "ENDATA"].join("\n");
  const big = await solver.solveAsync(ring, options);
  optimal(big, n, options.tolerance);
  check(big.x.every(v => Math.abs(v - 1) < 1e-5), "Ring variables");
  return [adapter.info.vendor, adapter.info.architecture];
}
"""


def main():
    with sync_playwright() as playwright:
        chrome = playwright.chromium.launch(channel="chrome", headless=True)
        try:
            page = chrome.new_page()
            page.route("**/*", serve)
            page.goto("https://jkopt.test/")
            device = page.evaluate(CHECK)
            print("Chrome", chrome.version, "WebGPU and CPU workers passed", *device)
        finally:
            chrome.close()


if __name__ == "__main__":
    main()
