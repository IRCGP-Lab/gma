"""Run records (§91): git status --porcelain in the run manifest; tracked changes refuse a development or
evaluation run (untracked files are only listed)."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from gma_core.errors import EngineStateError
from gma_core.provenance import TRACKED_CHANGES_ENV, EngineIdentity, git_state


def _git(repo: Path, *args: str) -> None:
    subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    r = tmp_path / "repo"
    (r / "pkg").mkdir(parents=True)
    _git(r, "init", "-q")
    _git(r, "config", "user.email", "test@example.invalid")
    _git(r, "config", "user.name", "test")
    (r / "pkg" / "a.py").write_text("A = 1\n")
    _git(r, "add", "pkg/a.py")
    _git(r, "commit", "-q", "-m", "init")
    return r


def _identity(state: dict) -> EngineIdentity:
    return EngineIdentity("gmatest", "0", "0", "f" * 64, state)


def test_clean_and_untracked_only(repo: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(TRACKED_CHANGES_ENV, raising=False)
    st = git_state(repo / "pkg")
    assert (st["dirty"], st["status_porcelain"], st["tracked_changes"]) == (False, [], [])
    (repo / "notes.txt").write_text("x\n")
    st = git_state(repo / "pkg")
    assert st["dirty"] and st["status_porcelain"] == ["?? notes.txt"] and st["untracked"] == ["notes.txt"]
    ident = _identity(st)
    ident.check_tracked_changes()  # untracked files only: the run starts, the list is recorded
    rec = ident.record()
    assert rec["git_status_porcelain"] == ["?? notes.txt"] and rec["git_untracked"] == ["notes.txt"]
    assert (rec["git_tracked_changes"], rec["git_tracked_changes_allowed"]) == (0, False)


def test_tracked_change_refused(repo: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    (repo / "pkg" / "a.py").write_text("A = 2\n")
    st = git_state(repo / "pkg")
    assert st["tracked_changes"] == [" M pkg/a.py"]
    monkeypatch.delenv(TRACKED_CHANGES_ENV, raising=False)
    with pytest.raises(EngineStateError, match="1 tracked file"):
        _identity(dict(st)).check_tracked_changes()
    monkeypatch.setenv(TRACKED_CHANGES_ENV, "1")
    ident = _identity(dict(st))
    ident.check_tracked_changes()
    assert (
        ident.record()["git_tracked_changes_allowed"] is True and ident.record()["git_tracked_changes"] == 1
    )
