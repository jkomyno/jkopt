"""Build a local Rust benchmark once for isolated, repeated solver runs."""

import json
import shutil
import subprocess
from pathlib import Path


def build(directory, name, features=()):
    command = ["mise", "exec", "--", "cargo", "bench", "--locked", "--bench", name,
               "--no-run", "--message-format=json"]
    if features:
        command.extend(["--features", ",".join(features)])
    result = subprocess.run(command, cwd=Path(__file__).resolve().parent.parent,
                            stdout=subprocess.PIPE, text=True, check=True)
    for line in result.stdout.splitlines():
        message = json.loads(line)
        if message.get("target", {}).get("name") == name and message.get("executable"):
            return Path(shutil.copy2(message["executable"], directory / name))
    raise RuntimeError(f"cargo did not report the {name} executable")
