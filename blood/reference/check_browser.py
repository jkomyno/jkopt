"""Run the reference Wasm module using Chrome's own math functions, offline."""

import json
from pathlib import Path
import tempfile
from urllib.parse import urlparse

from playwright.sync_api import sync_playwright

from replay import OUT, digest, generate, state_digest, validate
from time_solves import gate

LIB = OUT / "bindings"


def serve(route):
    url = urlparse(route.request.url)
    if url.hostname == "jkopt.test":
        if url.path == "/":
            return route.fulfill(content_type="text/html", body="<!doctype html><title>jkopt</title>")
        if url.path in ("/reference.mjs", "/abi.mjs"):
            return route.fulfill(content_type="text/javascript", path=LIB / url.path[1:])
        if url.path == "/reference.wasm":
            return route.fulfill(content_type="application/wasm", path=LIB / url.path[1:])
    route.abort()


def check(browser, directory):
    cases = list(generate(directory))
    rows = gate(cases, OUT / "replay.jsonl")
    page = browser.new_page()
    page.route("**/*", serve)
    page.goto("https://jkopt.test/")
    page.evaluate("""async () => {
        const {createReference} = await import("./reference.mjs");
        const bytes = await (await fetch("./reference.wasm")).arrayBuffer();
        const api = await createReference(bytes);
        window.solve = ([text, method]) => {
            const data = new TextEncoder().encode(text);
            const config = BigUint64Array.of(BigInt(method), 1000000n);
            const out = new Uint8Array(1024 * 1024);
            const n = Number(api.jkopt_reference(data, config, out));
            if (n <= 0 || n > out.length) throw new Error("invalid answer length " + n);
            return new TextDecoder().decode(out.subarray(0, n));
        };
    }""")
    exact = 0
    with (OUT / "browser.jsonl").open("w") as log:
        print(json.dumps(dict(chrome=browser.version, driver=digest(Path(__file__)),
                              wasm=digest(LIB / "reference.wasm"),
                              replay=digest(OUT / "replay.jsonl"))), file=log)
        for case, row in zip(cases, rows, strict=True):
            method = {"pdhg": 1, "simplex": 2, "milp": 5}[case.method]
            answer = page.evaluate("window.solve", [case.path.read_text(), method]).encode().splitlines()
            validate(case, answer)
            if answer[0].decode() != row["rust_final"]:
                raise ValueError(f"status or counters changed on {case.path}")
            sha = state_digest([answer])
            exact += sha == row["answer"]
            print(json.dumps(dict(name=case.path.stem, sha256=row["sha256"],
                                  rust=row["answer"], browser=sha)), file=log)
    print("Chrome", browser.version, "validated", len(cases), "exact", exact)


if __name__ == "__main__":
    with sync_playwright() as pw, tempfile.TemporaryDirectory() as work:
        browser = pw.chromium.launch(channel="chrome", headless=True)
        try:
            check(browser, Path(work))
        finally:
            browser.close()
