"""Offline regression checks for the release validation gate."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parent


class Validation(unittest.TestCase):
    def test_exact_release_tree(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            env = dict(os.environ, PATH=tmp + os.pathsep + os.environ["PATH"],
                       GITHUB_REPOSITORY="owner/project", GITHUB_SERVER_URL="https://github.com",
                       GITHUB_STEP_SUMMARY=os.devnull, GITHUB_OUTPUT=str(root / "output"))

            gh = root / "gh"
            gh.write_text('#!/bin/sh\ncat response\n')
            gh.chmod(0o755)
            fake_git = root / "git"
            fake_git.write_text("""#!/bin/sh
case "$*" in
    *"HEAD^2^{tree}") echo "$PARENT_TREE" ;;
    *"HEAD^{tree}") echo main-tree ;;
    *"HEAD^2") echo release-head ;;
    *) exit 1 ;;
esac
""")
            fake_git.chmod(0o755)
            run = dict(id=42, event="workflow_dispatch", head_sha="release-head",
                       head_repository={"full_name": "owner/project"}, head_branch="release-plz-test",
                       path=".github/workflows/ci.yml", conclusion="success")

            def check(tree="main-tree", **change):
                (root / "response").write_text(json.dumps({"workflow_runs": [run | change]}))
                (root / "output").write_text("")
                subprocess.run(["bash", SCRIPTS / "reuse-ci.sh"], check=True, cwd=root,
                               env=dict(env, PARENT_TREE=tree), stdout=subprocess.DEVNULL)
                return (root / "output").read_text()

            self.assertEqual(check(), "run=42\n")
            for override in [dict(tree="other"), dict(event="pull_request"), dict(head_sha="other"),
                             dict(head_repository={"full_name": "fork/project"}), dict(head_branch="dev"),
                             dict(path=".github/workflows/other.yml"), dict(conclusion="cancelled")]:
                with self.subTest(**override):
                    self.assertEqual(check(**override), "")


if __name__ == "__main__":
    unittest.main()
