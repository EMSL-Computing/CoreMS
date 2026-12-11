"""``just tag`` creates an annotated vX.Y.Z tag and refuses any other name."""

import os
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _just_bin():
    just = shutil.which("just")
    if just is None:
        pytest.skip("just is not installed")
    return just


def _run_tag(tmp_path, version, stage=None):
    """Run the real ``tag`` recipe against a fake ``git`` that only records calls."""
    cfg_lines = [
        "[bumpversion]",
        f"current_version = {version}",
        "commit = False",
        "tag = False",
        "",
    ]
    if stage is not None:
        cfg_lines.extend(
            [
                "[bumpversion:part:release]",
                f"optional_value = {stage}",
                "",
            ]
        )
    (tmp_path / ".bumpversion.cfg").write_text("\n".join(cfg_lines))
    shutil.copy(REPO_ROOT / "justfile", tmp_path / "justfile")

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    git = bin_dir / "git"
    git.write_text('#!/bin/sh\nprintf \'%s\\n\' "$*" >> "$GIT_CALLS"\nexit 0\n')
    git.chmod(git.stat().st_mode | stat.S_IXUSR | stat.S_IRUSR)

    log_path = tmp_path / "git-calls.txt"
    env = os.environ.copy()
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["GIT_CALLS"] = str(log_path)
    result = subprocess.run(
        [_just_bin(), "tag"],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )
    calls = log_path.read_text() if log_path.exists() else ""
    return result, calls


def test_tag_uses_v_prefix_and_omits_empty_stage(tmp_path):
    result, calls = _run_tag(tmp_path, "4.1.1")

    assert result.returncode == 0, result.stderr
    assert "tag -a v4.1.1 -m version v4.1.1\n" in calls
    assert "push origin v4.1.1\n" in calls
    assert "4.1.1." not in calls


def test_tag_refuses_nonempty_stage_before_git(tmp_path):
    result, calls = _run_tag(tmp_path, "4.1.1", stage="rc")

    assert result.returncode != 0
    assert calls == ""
    assert "v4.1.1.rc" in result.stderr
    assert "vX.Y.Z" in result.stderr


def test_tag_refuses_version_that_is_not_three_numbers(tmp_path):
    result, calls = _run_tag(tmp_path, "4.1.1.dev0")

    assert result.returncode != 0
    assert calls == ""
    assert "v4.1.1.dev0" in result.stderr
