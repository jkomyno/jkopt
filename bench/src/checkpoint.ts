import { mkdir, readdir, rename, truncate, writeFile } from "node:fs/promises";
import { join } from "node:path";
import { cellKey, parseRow, SCHEMA_VERSION, type Manifest } from "./schema.ts";

export interface Progress {
  completed: number;
  total: number;
  suite: string;
  finished?: boolean;
}

export async function publish(path: string, text: string) {
  const temp = path + ".tmp";
  await writeFile(temp, text);
  await rename(temp, path);
}

export function compatible(a: Manifest, b: Manifest) {
  return ["profile", "git", "machine", "config", "solvers", "schema"].every((key) =>
    JSON.stringify(a[key as keyof Manifest]) === JSON.stringify(b[key as keyof Manifest]));
}

/** Only unfinished local runs with an identical plan are candidates. */
export async function unfinished(root: string, manifest: Manifest) {
  await mkdir(root, { recursive: true });
  for (const id of (await readdir(root)).sort().reverse()) {
    const dir = join(root, id);
    const file = Bun.file(join(dir, "checkpoint.json"));
    if (!(await file.exists())) continue;
    const state: Progress = await file.json();
    if (state.finished) continue;
    const previous: Manifest = await Bun.file(join(dir, "manifest.json")).json();
    if (compatible(previous, manifest)) return id;
  }
}

/** Recover a torn final append. Complete lines must match the original schedule exactly. */
export async function resumeOffset(path: string, run: string, keys: string[]) {
  const file = Bun.file(path);
  if (!(await file.exists())) return 0;
  const text = await file.text();
  const end = text.lastIndexOf("\n") + 1;
  const lines = text.slice(0, end).split("\n").slice(0, -1);
  lines.forEach((line, i) => {
    const row = parseRow(JSON.parse(line));
    if (row.schema !== SCHEMA_VERSION || row.run !== run || cellKey(row) !== keys[i]) throw new Error(`Unexpected measurement at ${path}:${i + 1}`);
  });
  if (end < text.length) await truncate(path, Buffer.byteLength(text.slice(0, end)));
  return lines.length;
}
