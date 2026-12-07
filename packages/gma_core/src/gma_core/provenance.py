"""Run manifest: engine identity, configuration hash, resources, timing.

<outdir>/provenance/run_manifest.json holds the latest invocation. A copy of
every invocation's final manifest is kept in <outdir>/provenance/runs/.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import os
import platform
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from types import ModuleType
from typing import Any

from . import BUILD_STATUS, DEVELOPMENT_BUILD, __version__
from .config import ResolvedConfig, canonical_json
from .errors import EngineStateError
from .runner import StageResult, sha256_file, write_text_atomic

RUN_MANIFEST_SCHEMA = "gma.run_manifest.v1"
_FINGERPRINT_SUFFIXES = {".py", ".toml", ".tsv"}


def utc_now() -> str:
    return _dt.datetime.now(_dt.UTC).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def _package_dir(module: ModuleType) -> Path:
    return Path(module.__file__).resolve().parent  # type: ignore[arg-type]


def engine_fingerprint(modules: Sequence[ModuleType]) -> str:
    """SHA-256 over the source and data files of the given packages."""
    entries: list[str] = []
    for module in modules:
        root = _package_dir(module)
        for path in sorted(root.rglob("*")):
            if (path.is_file() and path.suffix in _FINGERPRINT_SUFFIXES
                    and "__pycache__" not in path.parts):
                rel = f"{module.__name__}/{path.relative_to(root).as_posix()}"
                entries.append(f"{rel}\t{sha256_file(path)}")
    return hashlib.sha256("\n".join(entries).encode("utf-8")).hexdigest()


TRACKED_CHANGES_ENV = "GMA_V2_ALLOW_TRACKED_CHANGES"  # '1': tests and development only, recorded


def git_state(start: Path) -> dict[str, Any]:
    """Commit and work-tree state of the git work tree that contains start, if any (§91 run records):
    status_porcelain = every line of `git status --porcelain --untracked-files=all`, tracked_changes = the
    lines of tracked files, untracked = the untracked paths; dirty = any line."""
    for candidate in [start, *start.parents]:
        if (candidate / ".git").exists():
            root = candidate
            break
    else:
        return {"repository": None, "commit": None, "dirty": None}
    try:
        commit = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True,
                                text=True, check=False)
        status = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=all"],
                                capture_output=True, text=True, check=False)
    except OSError:
        return {"repository": str(root), "commit": None, "dirty": None}
    if commit.returncode != 0 or status.returncode != 0:
        return {"repository": str(root), "commit": None, "dirty": None}
    lines = [ln for ln in status.stdout.splitlines() if ln]
    return {"repository": str(root), "commit": commit.stdout.strip(), "dirty": bool(lines),
            "status_porcelain": lines, "tracked_changes": [ln for ln in lines if not ln.startswith("??")],
            "untracked": [ln[3:] for ln in lines if ln.startswith("??")]}


@dataclass
class EngineIdentity:
    wrapper: str
    wrapper_version: str
    core_version: str
    fingerprint: str
    git: dict[str, Any]

    @classmethod
    def collect(cls, core_module: ModuleType, wrapper_module: ModuleType) -> EngineIdentity:
        return cls(
            wrapper=wrapper_module.__name__,
            wrapper_version=getattr(wrapper_module, "__version__", "unknown"),
            core_version=__version__,
            fingerprint=engine_fingerprint([core_module, wrapper_module]),
            git=git_state(_package_dir(core_module)),
        )

    def stage_tools(self) -> dict[str, str]:
        """Engine entries that every stage manifest records as tool versions."""
        return {"gma-core": self.core_version, f"{self.wrapper}": self.wrapper_version,
                "engine_fingerprint": self.fingerprint}

    def describe(self) -> str:
        commit = self.git.get("commit")
        git = "git unknown" if not commit else f"git {commit[:12]}" + (
            "-dirty" if self.git.get("dirty") else "")
        dev = f" {BUILD_STATUS};"
        return (f"{self.wrapper} {self.wrapper_version} (gma-core {self.core_version}; {git};"
                f"{dev} engine fingerprint {self.fingerprint[:12]})")

    def record(self) -> dict[str, Any]:
        return {"wrapper": self.wrapper, "wrapper_version": self.wrapper_version,
                "gma_core_version": self.core_version, "engine_fingerprint": self.fingerprint,
                "git_repository": self.git.get("repository"), "git_commit": self.git.get("commit"),
                "git_dirty": self.git.get("dirty"),
                "git_status_porcelain": self.git.get("status_porcelain"),
                "git_tracked_changes": len(self.git.get("tracked_changes") or []),
                "git_untracked": self.git.get("untracked"),
                "git_tracked_changes_allowed": self.git.get("tracked_changes_allowed", False)}

    def check_tracked_changes(self) -> None:
        """§91: refuse a development or evaluation run when tracked files differ from the commit (untracked
        files are only listed). GMA_V2_ALLOW_TRACKED_CHANGES=1 (tests, development) runs anyway and is
        recorded."""
        tracked = self.git.get("tracked_changes") or []
        if not tracked:
            return
        if os.environ.get(TRACKED_CHANGES_ENV) == "1":
            self.git["tracked_changes_allowed"] = True
            return
        raise EngineStateError(
            f"the engine work tree {self.git.get('repository')} differs from commit "
            f"{str(self.git.get('commit'))[:12]} in {len(tracked)} tracked file(s) ({'; '.join(tracked[:5])}"
            f"{'; ...' if len(tracked) > 5 else ''}): commit first ({TRACKED_CHANGES_ENV}=1 for tests)")


@dataclass
class RunManifest:
    outdir: Path
    command: str
    assay: str
    argv: list[str]
    engine: EngineIdentity
    config: ResolvedConfig
    samplesheet: Path | None
    batch: str | None
    unimplemented_columns: list[str] = field(default_factory=list)
    not_applicable_columns: dict[str, list[str]] = field(default_factory=dict)  # reason -> columns (N/A)
    start_utc: str = field(default_factory=utc_now)
    end_utc: str | None = None
    status: str = "running"
    error: str | None = None
    results: list[StageResult] = field(default_factory=list)
    capacity: dict[str, Any] | None = None  # resource check (DECISIONS §82)

    @property
    def path(self) -> Path:
        return self.outdir / "provenance" / "run_manifest.json"

    def to_obj(self) -> dict[str, Any]:
        counts: dict[str, int] = {}
        for r in self.results:
            counts[r.status] = counts.get(r.status, 0) + 1
        sheet = None
        if self.samplesheet is not None:
            sheet = {"path": str(self.samplesheet), "sha256": sha256_file(self.samplesheet)}
        return {
            "schema": RUN_MANIFEST_SCHEMA,
            "command": self.command,
            "assay": self.assay,
            "argv": self.argv,
            "batch": self.batch,
            "engine": self.engine.record(),
            "development_build": DEVELOPMENT_BUILD,
            "development_value": None,
            "build_status": BUILD_STATUS,
            "unimplemented_columns": sorted(self.unimplemented_columns),
            "not_applicable_columns": {k: sorted(v) for k, v in sorted(self.not_applicable_columns.items())},
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "samplesheet": sheet,
            "resolved_config_sha256": self.config.sha256(),
            "resolved_config_file": "provenance/resolved_config.json",
            "resources": self.config.resources,
            "interpretation_mode": self.config.value("interpretation.mode")
            if "interpretation.mode" in self.config.params else None,
            "non_default_parameters": [p.name for p in self.config.non_default()],
            "provisional_parameters": [p.name for p in self.config.provisional()],
            "capacity": self.capacity,
            "start_utc": self.start_utc,
            "end_utc": self.end_utc,
            "status": self.status,
            "error": self.error,
            "stage_counts": dict(sorted(counts.items())),
            "stages": [r.record() for r in self.results],
        }

    def write(self) -> None:
        write_text_atomic(self.path, canonical_json(self.to_obj()))

    def finish(self, status: str, error: str | None = None) -> None:
        self.status = status
        self.error = error
        self.end_utc = utc_now()
        text = canonical_json(self.to_obj())
        write_text_atomic(self.path, text)
        stamp = self.start_utc.replace(":", "").replace("-", "").replace(".", "_")
        write_text_atomic(self.outdir / "provenance" / "runs" / f"{stamp}.run_manifest.json", text)
