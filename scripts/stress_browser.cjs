const { readFileSync } = require("node:fs");
const { createServer } = require("node:http");
const { chromium } = require("playwright");

const models = ["lipmwalk0", "whlipbal0"];
const files = new Map([
  ["/", ["examples/web/bench.html", "text/html"]],
  ["/pkg/web.js", ["examples/web/pkg/web.js", "text/javascript"]],
  ["/pkg/web_bg.wasm", ["examples/web/pkg/web_bg.wasm", "application/wasm"]],
  ...models.map(m => [`/${m}.qps`, [`.cache/benchmarks/convex/${m}.qps`, "text/plain"]])
]);
const server = createServer((req, res) => {
  const path = new URL(req.url, "http://localhost").pathname;
  if (!files.has(path)) return res.writeHead(404).end();
  const [file, type] = files.get(path);
  res.writeHead(200, { "Content-Type": type }).end(readFileSync(file));
});

function line(...fields) {
  console.log(fields.map(v => String(v ?? "").replace(/\s+/g, " ")).join("\t"));
}

async function probe(browser, model, device) {
  const page = await browser.newPage();
  let adapter, init, prepare, next = 0;
  const record = (...fields) => line(model, device, adapter, init, prepare, ...fields);
  page.on("console", message => {
    const text = message.text();
    if (!text.startsWith("probe:")) return;
    const row = JSON.parse(text.slice(6));
    if (row.adapter) adapter = row.adapter;
    if (row.initMs !== undefined) init = row.initMs.toFixed(3);
    if (row.prepareMs !== undefined) prepare = row.prepareMs.toFixed(3);
    if (row.error) record(next, "error", "", "", "", "", "", "", row.error);
    if (row.report) {
      const result = row.report.match(/: (\w+), objective (\S+), (\d+) iterations, (\S+) s, worst residual (\S+)/);
      if (!result) throw new Error(row.report);
      const [, status, objective, iterations, seconds, residual] = result;
      record(row.update, status, row.elapsedMs.toFixed(3), seconds, iterations, objective, residual, row.wasmBytes, "-");
      next++;
    }
  });
  await page.addInitScript(() => {
    const emit = row => console.log("probe:" + JSON.stringify(row));
    const gpu = navigator.gpu;
    if (gpu) {
      const request = gpu.requestAdapter.bind(gpu);
      gpu.requestAdapter = async options => {
        const adapter = await request(options);
        const info = adapter?.info;
        if (info) emit({ adapter: [info.vendor, info.architecture, info.description].filter(Boolean).join("/") });
        return adapter;
      };
    }
    let seen = 0;
    new MutationObserver(() => {
      const report = document.getElementById("report")?.textContent;
      if (!report?.startsWith("{")) return;
      const rows = report.split("\n");
      while (seen < rows.length) emit(JSON.parse(rows[seen++]));
    }).observe(document, {childList: true, subtree: true});
  });
  const url = `http://127.0.0.1:${server.address().port}/?device=${device}&model=${model}.qps`;
  try {
    await page.goto(url, { waitUntil: "commit", timeout: 3000 });
    await page.waitForFunction(() => /"update":6|"error"/.test(document.querySelector("#report")?.textContent), null, { timeout: 40000 });
  } catch (error) {
    const status = error.name === "TimeoutError" ? "timeout" : "error";
    record("", status, "", "", "", "", "", "", error.message.split("\n")[0]);
  } finally {
    await page.close();
  }
}

server.listen(0, "127.0.0.1", async () => {
  let browser;
  try {
    browser = await chromium.launch({ args: ["--enable-unsafe-webgpu"] });
    console.error("Chromium", browser.version());
    line("model", "device", "adapter", "init_ms", "prepare_ms", "update", "status", "elapsed_ms", "solver_s", "iterations", "objective", "worst_residual", "wasm_bytes", "error");
    for (const model of models) {
      for (const device of ["cpu", "wgpu"]) await probe(browser, model, device);
    }
  } finally {
    await browser?.close();
    server.close();
  }
});
