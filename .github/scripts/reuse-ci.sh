#!/usr/bin/env bash
# A release-plz dispatch tests the branch commit itself. PR runs can test a
# synthetic merge instead, so never use their head_sha as proof of the tree.
set -euo pipefail
parent=$(git rev-parse --verify -q HEAD^2) || exit 0
[[ "$(git rev-parse 'HEAD^{tree}')" == "$(git rev-parse 'HEAD^2^{tree}')" ]] || exit 0
runs=$(gh api "repos/$GITHUB_REPOSITORY/actions/workflows/ci.yml/runs?event=workflow_dispatch&head_sha=$parent&status=success") || exit 0
run=$(jq -er --arg repo "$GITHUB_REPOSITORY" --arg sha "$parent" '
  first(.workflow_runs[] | select(
    .path == ".github/workflows/ci.yml" and .event == "workflow_dispatch" and
    .head_repository.full_name == $repo and .head_sha == $sha and
    (.head_branch | startswith("release-plz-")) and .conclusion == "success"
  ) | .id)' <<< "$runs") || exit 0
[[ "$run" =~ ^[0-9]+$ ]] || exit 0
echo "Reusing release checks from $GITHUB_SERVER_URL/$GITHUB_REPOSITORY/actions/runs/$run for $parent" | tee -a "$GITHUB_STEP_SUMMARY"
echo "run=$run" >> "$GITHUB_OUTPUT"
