#!/usr/bin/env bun
/** Serves dist/bench-site. Run through portless: mise run bench-site. */
import { join, normalize, resolve } from "node:path";

const OUT = resolve(import.meta.dir, "../../dist/bench-site");

const server = Bun.serve({
  port: Number(process.env.PORT ?? 0),
  async fetch(request) {
    const path = normalize(decodeURIComponent(new URL(request.url).pathname)).replace(/^(\.\.[/\\])+/, "");
    const file = Bun.file(join(OUT, path.endsWith("/") ? `${path}index.html` : path));
    if (!(await file.exists())) return new Response("not found", { status: 404 });
    // The .gz models are fetched as data and decompressed in the page.
    const headers = path.endsWith(".gz") ? { "content-type": "application/octet-stream" } : undefined;
    return new Response(file, { headers });
  },
});
console.error(`serving ${OUT} at ${server.url}`);
