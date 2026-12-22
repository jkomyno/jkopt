"""Offline release routing tests. No credentials or dispatches required."""

from datetime import datetime, timedelta, timezone
import os
from pathlib import Path
import tomllib
import unittest
from unittest.mock import patch

import archives as a

TAG, SHA, MAIN = "v0.1.2", "a" * 40, "b" * 40
NOW = datetime.now(timezone.utc)


def job(target, **changes):
    return dict(name=f"archive {target} {SHA} {TAG}", status="completed", conclusion="success") | changes


def expired(target):
    return job(target, runner_id=0, conclusion="cancelled", steps=[],
               created_at=(NOW - timedelta(seconds=901)).isoformat(), completed_at=NOW.isoformat())


def waiting(target, age=151):
    return job(target, runner_id=0, status="queued", steps=[], conclusion=None,
               created_at=(NOW - timedelta(seconds=age)).isoformat())


class Archives(unittest.TestCase):
    def test_matrix_matches_dist(self):
        config = Path(__file__).resolve().parents[2] / "dist-workspace.toml"
        targets = tomllib.loads(config.read_text())["dist"]["targets"]
        self.assertCountEqual([row["target"] for row in a.matrix(False, False)], targets)
        self.assertEqual(a.matrix(True, True), [
            {"target": t, "runner": "macos-26-intel"} for t in a.MAC
        ])

    def test_single_target_requires_a_mac_only_build(self):
        for target in a.MAC:
            self.assertEqual(a.matrix(True, True, target), [
                {"target": target, "runner": "macos-26-intel"}
            ])
        with self.assertRaises(ValueError):
            a.matrix(True, False, a.MAC[0])
        with self.assertRaises(ValueError):
            a.matrix(True, True, "other")

    def test_only_unassigned_jobs_trigger_fallback(self):
        row = waiting(a.MAC[0], 150)
        self.assertTrue(a.starved(row, NOW))
        self.assertFalse(a.starved(waiting(a.MAC[0], 149), NOW))
        for changed in [dict(status="in_progress"), dict(runner_id=123), dict(steps=[{}])]:
            self.assertFalse(a.starved(row | changed, NOW))

    @patch.dict(os.environ, GITHUB_REPOSITORY="owner/repo")
    @patch("archives.jobs")
    @patch("archives.api")
    def test_only_use_exact_main_build(self, api, jobs):
        run = dict(id=45, event="push", head_branch="main", head_sha=MAIN, conclusion=None,
                   path=".github/workflows/binary-build.yml", head_repository={"full_name": "owner/repo"})
        jobs.return_value = [job(t) for t in (*a.MAC, *a.OTHER)]
        api.return_value = {"workflow_runs": [run]}
        self.assertEqual(a.coordinate(TAG, SHA, MAIN, False), (45, dict.fromkeys(a.MAC, 45)))
        self.assertIsNone(a.staged(MAIN, SHA, "v0.1.3"))
        self.assertIsNone(a.staged(MAIN, MAIN, TAG))
        for changed in [dict(event="pull_request"), dict(head_branch="dev"), dict(head_sha=SHA),
                        dict(path="other.yml"), dict(head_repository={"full_name": "fork/repo"}),
                        dict(conclusion="failure")]:
            api.return_value = {"workflow_runs": [run | changed]}
            self.assertIsNone(a.staged(MAIN, SHA, TAG))

    @patch.dict(os.environ, GITHUB_REPOSITORY="owner/repo")
    @patch("archives.time.sleep")
    @patch("archives.dispatch", return_value=46)
    @patch("archives.jobs")
    @patch("archives.api")
    def test_slow_ci_can_recover_an_expired_staged_queue(self, api, jobs, dispatch, sleep):
        api.return_value = {"workflow_runs": [dict(
            id=45, event="push", head_branch="main", head_sha=MAIN, conclusion="failure",
            path=".github/workflows/binary-build.yml", head_repository={"full_name": "owner/repo"}
        )]}
        arm, x64 = a.MAC
        base = [job(t) for t in (*a.OTHER, x64)]
        delayed = base + [expired(arm)]
        jobs.side_effect = [delayed, delayed, delayed, [job(arm)]]
        self.assertEqual(a.coordinate(TAG, SHA, MAIN, False), (45, {arm: 46, x64: 45}))
        dispatch.assert_called_once_with(TAG, True, mac_only=True, mac_target=arm)
        jobs.side_effect = None
        for override in [dict(runner_id=123), dict(steps=[{}]), dict(conclusion="failure"),
                         dict(created_at=NOW.isoformat())]:
            jobs.return_value = base + [expired(arm) | override]
            self.assertIsNone(a.staged(MAIN, SHA, TAG))

    @patch("archives.time.sleep")
    @patch("archives.jobs")
    @patch("archives.dispatch")
    def test_capacity_retry_keeps_linux_and_windows(self, dispatch, jobs, sleep):
        dispatch.side_effect = [1, 2]
        primary = [job(t) for t in a.OTHER] + [waiting(t) for t in a.MAC]
        jobs.side_effect = [primary, primary, [waiting(t) for t in a.MAC],
                            primary, [job(t) for t in a.MAC]]
        self.assertEqual(a.coordinate(TAG, SHA, "", False), (1, dict.fromkeys(a.MAC, 2)))
        self.assertEqual(dispatch.call_count, 2)
        dispatch.assert_called_with(TAG, True, mac_only=True)

    @patch("archives.time.sleep")
    @patch("archives.jobs")
    @patch("archives.dispatch", side_effect=[1, 2])
    def test_retry_only_the_queued_architecture(self, dispatch, jobs, sleep):
        arm, x64 = a.MAC
        other = [job(t) for t in a.OTHER]
        busy = job(x64, status="in_progress", conclusion=None, runner_id=51)
        jobs.side_effect = [other + [waiting(arm), busy],
                            other + [waiting(arm), job(x64)], [job(arm)]]
        self.assertEqual(a.coordinate(TAG, SHA, "", False), (1, {arm: 2, x64: 1}))
        dispatch.assert_called_with(TAG, True, mac_only=True, mac_target=arm)

    @patch("archives.time.sleep")
    @patch("archives.jobs")
    @patch("archives.dispatch", side_effect=[1, 2])
    def test_late_apple_runner_beats_intel_and_queue_timeout_is_recovered(self, dispatch, jobs, sleep):
        arm, x64 = a.MAC
        other = [job(t) for t in a.OTHER]
        late = other + [expired(arm), job(x64)]
        jobs.side_effect = [other + [waiting(arm), waiting(x64)],
                            late, [waiting(arm), waiting(x64)], late, [job(arm), waiting(x64)]]
        self.assertEqual(a.coordinate(TAG, SHA, "", False), (1, {arm: 2, x64: 1}))
        self.assertEqual(dispatch.call_count, 2)

    @patch("archives.time.sleep")
    @patch("archives.jobs")
    @patch("archives.dispatch", side_effect=[1, 2])
    def test_late_build_failure_cannot_be_hidden_by_fallback(self, dispatch, jobs, sleep):
        arm, x64 = a.MAC
        other = [job(t) for t in a.OTHER]
        jobs.side_effect = [other + [waiting(arm), job(x64)],
                            other + [job(arm, conclusion="failure"), job(x64)]]
        with self.assertRaisesRegex(RuntimeError, "failure"):
            a.coordinate(TAG, SHA, "", False)

    @patch("archives.api", return_value={"status": "completed"})
    @patch("archives.jobs")
    def test_incomplete_or_stale_results(self, jobs, api):
        jobs.return_value = [job(a.MAC[0])]
        with self.assertRaisesRegex(RuntimeError, a.MAC[1]):
            a.poll(1, SHA, TAG, a.MAC)
        jobs.side_effect = [[], [job(t) for t in a.MAC]]
        self.assertTrue(a.ready(a.poll(1, SHA, TAG, a.MAC), a.MAC))

    @patch("archives.jobs")
    @patch("archives.dispatch", return_value=1)
    def test_build_errors_stop_publication(self, dispatch, jobs):
        jobs.return_value = [job(t) for t in a.OTHER] + [
            job(a.MAC[0], conclusion="failure"), waiting(a.MAC[1])
        ]
        with self.assertRaises(RuntimeError):
            a.coordinate(TAG, SHA, "", False)
        dispatch.assert_called_once_with(TAG, False)

    @patch("archives.time.sleep")
    @patch("archives.jobs", return_value=[waiting(t) for t in (*a.MAC, *a.OTHER)])
    @patch("archives.dispatch", return_value=1)
    def test_forced_intel_never_loops(self, dispatch, jobs, sleep):
        with self.assertRaises(TimeoutError):
            a.coordinate(TAG, SHA, "", True)
        dispatch.assert_called_once_with(TAG, True)
