"""Coordinate read-only archive builds. Only the tagged workflow can publish."""

import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone

MAC = ("aarch64-apple-darwin", "x86_64-apple-darwin")
OTHER = {
    "aarch64-unknown-linux-gnu": "ubuntu-24.04-arm",
    "x86_64-unknown-linux-gnu": "ubuntu-24.04",
    "aarch64-pc-windows-msvc": "windows-11-arm",
    "x86_64-pc-windows-msvc": "windows-latest",
}
WORKFLOW = "binary-build.yml"


def matrix(intel, mac_only, mac_target=""):
    if mac_target and (not mac_only or mac_target not in MAC):
        raise ValueError("A single macOS target requires a mac-only build")
    hosts = dict.fromkeys(MAC, "macos-26-intel" if intel else "macos-15")
    if not mac_only:
        hosts.update(OTHER)
    return [{"target": target, "runner": runner} for target, runner in hosts.items()
            if not mac_target or target == mac_target]


def api(path, body=None):
    cmd = ["gh", "api", "-H", "X-GitHub-Api-Version: 2026-03-10",
           f"repos/{os.environ['GITHUB_REPOSITORY']}/actions/{path}"]
    if body is not None:
        # Never retry a dispatch whose result is uncertain.
        return json.loads(subprocess.check_output(cmd + ["--input", "-"], text=True,
                                                  input=json.dumps(body), timeout=45))
    for delay in (2, 5, None):
        try:
            return json.loads(subprocess.check_output(cmd, text=True, timeout=30))
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
            if delay is None:
                raise
            time.sleep(delay)


def dispatch(tag, intel, mac_only=False, mac_target=""):
    inputs = {"tag": tag, "macos_intel": intel, "mac_only": mac_only}
    if mac_target:
        inputs["mac_target"] = mac_target
    run = api(f"workflows/{WORKFLOW}/dispatches", {"ref": "main", "inputs": inputs})
    print(f"Dispatched {run['html_url']}", flush=True)
    return int(run["workflow_run_id"])


def jobs(run):
    return api(f"runs/{run}/jobs?per_page=100")["jobs"]


def archives(rows, sha, tag):
    expected = {f"archive {target} {sha} {tag}": target for target in (*MAC, *OTHER)}
    return {expected[row["name"]]: row for row in rows if row["name"] in expected}


def staged(main, sha, tag):
    if not re.fullmatch("[0-9a-f]{40}", main):
        return None
    data = api(f"workflows/{WORKFLOW}/runs?event=push&branch=main&head_sha={main}")
    for run in data["workflow_runs"]:
        if (run["event"] == "push" and run["head_branch"] == "main" and run["head_sha"] == main
                and run["path"] == f".github/workflows/{WORKFLOW}"
                and run["head_repository"]["full_name"] == os.environ["GITHUB_REPOSITORY"]
                and run["conclusion"] in (None, "success", "failure")):
            built = archives(jobs(run["id"]), sha, tag)
            if set(built) != set(MAC) | set(OTHER):
                continue
            # A long validation can outlast the hosted runner queue. Retain
            # completed work only when the failed run lost unassigned Macs.
            if run["conclusion"] == "failure":
                failed = {t for t, row in built.items() if row["conclusion"] != "success"}
                if not failed or not all(t in MAC and queue_timeout(built[t]) for t in failed):
                    continue
            return int(run["id"])
    return None


def queue_timeout(row):
    if (row.get("conclusion") != "cancelled" or row.get("runner_id") or row.get("steps")
            or not row.get("completed_at") or not row.get("created_at")):
        return False
    start = datetime.fromisoformat(row["created_at"].replace("Z", "+00:00"))
    end = datetime.fromisoformat(row["completed_at"].replace("Z", "+00:00"))
    return (end - start).total_seconds() >= 900


def starved(row, now):
    # A runner that has started a step owns the result, even if compilation fails.
    if row.get("runner_id") or row.get("steps") or row["status"] != "queued":
        return False
    created = datetime.fromisoformat(row["created_at"].replace("Z", "+00:00"))
    return (now - created).total_seconds() >= 150


def ready(built, targets):
    for target in targets:
        row = built.get(target)
        if row and row["status"] == "completed" and row["conclusion"] != "success":
            raise RuntimeError(f"{target} ended with {row['conclusion']}")
    return all(built.get(target, {}).get("conclusion") == "success" for target in targets)


def poll(run, sha, tag, targets):
    built = archives(jobs(run), sha, tag)
    if not all(t in built for t in targets) and api(f"runs/{run}")["status"] == "completed":
        # Jobs can finish between the two API calls. Read the final list once.
        built = archives(jobs(run), sha, tag)
        missing = set(targets) - built.keys()
        if missing:
            raise RuntimeError(f"Run {run} did not build {sorted(missing)} for {sha} at {tag}")
    return built


def coordinate(tag, sha, main, intel):
    primary = None if intel else staged(main, sha, tag)
    if primary:
        print(f"Using main build {primary} for {tag} at {sha}", flush=True)
    else:
        primary = dispatch(tag, intel)
    # At most one fallback per architecture. Never move an assigned job.
    replacements = {}
    selected = {}
    for _ in range(120):
        base = poll(primary, sha, tag, (*OTHER, *MAC))
        other_ready = ready(base, OTHER)
        now = datetime.now(timezone.utc)
        missing = []
        for target in MAC:
            if target in selected:
                continue
            row = base.get(target)
            if row is None:
                continue
            if not intel and queue_timeout(row):
                if target not in replacements:
                    missing.append(target)
                continue
            if ready(base, [target]):
                selected[target] = primary
            elif not intel and target not in replacements and starved(row, now):
                missing.append(target)

        # A late Apple Silicon runner can still win while Intel is compiling.
        # Only consult the fallback for targets that have no successful build.
        for run in set(replacements.values()):
            pending = [t for t in MAC if replacements.get(t) == run and t not in selected]
            if pending:
                fallback = poll(run, sha, tag, pending)
                for target in pending:
                    if ready(fallback, [target]):
                        selected[target] = run

        if other_ready and len(selected) == len(MAC):
            return primary, selected
        if missing:
            print(f"Apple Silicon queue exceeded 150s for {missing}. Trying Intel.", flush=True)
            if len(missing) == len(MAC):
                run = dispatch(tag, True, mac_only=True)
            else:
                run = dispatch(tag, True, mac_only=True, mac_target=missing[0])
            replacements.update(dict.fromkeys(missing, run))
        time.sleep(15)
    raise TimeoutError("Timed out waiting for all six archives")


if __name__ == "__main__":
    intel = os.getenv("INTEL") == "true"
    if sys.argv[1] == "matrix":
        rows = matrix(intel, os.getenv("MAC_ONLY") == "true", os.getenv("MAC_TARGET", ""))
        print("matrix=" + json.dumps(rows))
    elif sys.argv[1] == "build":
        tag = os.environ["RELEASE_TAG"]
        if not re.fullmatch(r"v\d+\.\d+\.\d+", tag):
            raise ValueError("Expected a stable version tag")
        sha = subprocess.check_output(["git", "rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}"],
                                      text=True).strip()
        subprocess.run(["git", "merge-base", "--is-ancestor", sha, "origin/main"], check=True)
        primary, mac = coordinate(tag, sha, os.getenv("STAGED_SHA", ""), intel)
        with open(os.environ["GITHUB_OUTPUT"], "a") as out:
            print(f"sha={sha}\nprimary={primary}", file=out)
            for target, run in mac.items():
                print(f"mac_{target.split('-')[0]}={run}", file=out)
