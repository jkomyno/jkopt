# /// script
# requires-python = ">=3.12"
# dependencies = ["docker==7.2.0"]
# ///
"""Replay both Linux cross-builds on a local Docker Engine with both architectures."""

from argparse import ArgumentParser
import json
import math
from pathlib import Path
import shlex
import shutil
import tempfile

import docker

import parity
from cases import generate
from compare import digest


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".cache/blood-port/cross"
IMAGE = "debian@sha256:8fc23199a66929a35c183c2592c022cd5a99f07fd512fc0e1b9cee4b7329fe2c"


def replay(client, work, platform, arch):
    binary = OUT / f"{arch}-unknown-linux-gnu/jkopt"
    shutil.copy2(binary, work / "jkopt")
    cases = list(generate(work))
    with (ROOT / "benchmarks/results/blood-0.1.3-m5-pro.jsonl").open() as stream:
        hashes = json.loads(next(stream))["inputs"]
    if len(cases) != 200 or hashes != [digest(c.path) for c in cases]:
        raise ValueError("the generated models differ from the CPU report")
    commands = ["set -eu", f'test "$(uname -m)" = {arch}']
    probes = list(parity.examples(work))
    shutil.copy2(parity.DEMO, work / parity.DEMO.name)
    for i, (path, args, _, _) in enumerate(probes):
        command = shlex.join(["./jkopt", "solve", path.name, *args.split()])
        commands.extend([
            "code=0",
            f"{command} > probe{i}.log || code=$?",
            f'echo "$code" > probe{i}.exit',
        ])
    for i, case in enumerate(cases):
        command = shlex.join([
            "./jkopt", "solve", case.path.name, "--method", case.method,
            "--tolerance", "1e-6", "--iteration-limit", "1000000", "--solution", f"{i}.tsv",
        ])
        commands.append(f"{command} > {i}.log")
    (work / "run.sh").write_text("\n".join(commands) + "\n")
    container = client.containers.run(
        IMAGE, ["timeout", "60", "sh", "run.sh"], platform=platform,
        volumes={str(work): {"bind": "/checks", "mode": "rw"}}, working_dir="/checks",
        network_disabled=True, detach=True, mem_limit="512m", nano_cpus=2_000_000_000,
    )
    try:
        if container.wait(timeout=90)["StatusCode"]:
            raise RuntimeError(f"{platform} failed: {container.logs(tail=10)!r}")
    finally:
        container.remove(force=True)
    for i, probe in enumerate(probes):
        code = int((work / f"probe{i}.exit").read_text())
        report = (work / f"probe{i}.log").read_text()
        fields = dict(line.split(None, 1) for line in report.splitlines() if len(line.split()) >= 2)
        result = parity.check_output(*probe, code, fields.get("status"), fields, report)
        if result != "pass":
            raise ValueError(f"{platform} {probe[:2]} failed: {result}")
    print(f"{platform} passed {len(probes)} CLI checks")
    for i, case in enumerate(cases):
        lines = (work / f"{i}.log").read_text().splitlines()
        fields = dict(line.split(None, 1) for line in lines if len(line.split()) >= 2)
        cost = float(fields["objective"])
        if fields["status"] != "Optimal" or not math.isfinite(cost):
            raise ValueError(f"{case.path.name} failed: {fields}")
        point = {}
        for line in (work / f"{i}.tsv").read_text().splitlines():
            name, value = line.split("\t")
            if name in point or not math.isfinite(float(value)):
                raise ValueError(line)
            point[name] = float(value)
        case.validate(point, cost)
    print(f"{platform} validated {len(cases)} solutions with {digest(binary)}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("socket", type=Path, help="Local Docker Engine Unix socket")
    socket = parser.parse_args().socket.resolve(strict=True)
    if not socket.is_socket():
        parser.error("expected a Unix socket")
    client = docker.DockerClient(base_url=f"unix://{socket}", timeout=120)
    try:
        for platform, arch in (("linux/arm64", "aarch64"), ("linux/amd64", "x86_64")):
            with tempfile.TemporaryDirectory(dir=OUT) as directory:
                replay(client, Path(directory), platform, arch)
    finally:
        client.close()
