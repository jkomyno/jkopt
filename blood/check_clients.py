"""Replay the 200 CLI workloads through the staged Python and Wasm APIs."""

import json
from pathlib import Path
import subprocess
import tempfile

import jkopt
from cases import generate
from compare import digest


ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / ".cache/blood-port/dist"
NODE = """
import {readFileSync} from "node:fs";
import {createSolver} from "./jkopt.mjs";
const api = await createSolver(readFileSync("jkopt.wasm"));
for (const [file, method] of JSON.parse(readFileSync(0, "utf8"))) {
    const p = api.parse(readFileSync(file, "utf8"));
    const s = api.solve(p, {method, tolerance: 1e-6, iterations: 1000000});
    if (s.status !== "Optimal") throw Error(file + " " + s.status);
    console.log(JSON.stringify([p.column_names, Array.from(s.x), s.objective]));
}
"""


def check(directory):
    if not Path(jkopt.__file__).resolve().is_relative_to(DIST):
        raise RuntimeError("expected the staged Blood package on PYTHONPATH")
    cases = list(generate(directory))
    data = ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl"
    with data.open() as stream:
        hashes = json.loads(next(stream))["inputs"]
    if len(cases) != 200 or hashes != [digest(c.path) for c in cases]:
        raise ValueError("the generated models differ from the CPU report")
    settings = jkopt.Settings(tolerance=1e-6, iteration_limit=1_000_000)
    for case in cases:
        model = jkopt.parse_qps(case.path.read_text())
        if case.method == "milp":
            result = model.solve_milp(settings)
            point = result.incumbent
        else:
            result = jkopt.Solver(model.problem, settings, method=case.method).solve()
            point = result
        if result.status != "optimal" or point is None:
            raise ValueError(f"{case.path.name} returned {result.status}")
        case.validate(dict(zip(model.column_names, point.x, strict=True)), point.objective)
    print(f"Python validated {len(cases)} solutions", flush=True)
    models = [(str(case.path), case.method) for case in cases]
    wasm = subprocess.run(
        ["node", "--input-type=module", "-e", NODE], cwd=DIST, input=json.dumps(models),
        text=True, check=True, stdout=subprocess.PIPE, timeout=120,
    )
    for case, line in zip(cases, wasm.stdout.splitlines(), strict=True):
        names, x, cost = json.loads(line)
        case.validate(dict(zip(names, x, strict=True)), cost)
    print(f"Wasm validated {len(cases)} solutions")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
