"""Output folder of run, interpret, batch-evidence and batch-interpret (DECISIONS §97, v2.0.1; PI sync 18 4).

Before a run the engine looks at the output folder and decides:
  new       the folder is absent or empty
  continue  the folder holds a GMA run (provenance/run_manifest.json) with the same command, assay, batch
            name, sample sheet (SHA-256 of the file), settings (resolved configuration without the
            scheduling parameters, which change only the order of execution and the resources:
            config.SCHEDULING_PARAMETERS), resources (DB bundles, reference, run entry, ...; not the stage
            limits) and engine (engine_fingerprint). The run continues there without an option: a stage
            whose stored manifest is identical is skipped, the others run (runner: as --resume).
  stop      anything else (the differences are listed): the run does not start. --resume continues anyway
            (the v2.0 behaviour: stages whose key changed run again), --restart starts again, or use a new
            folder.
  restart   --restart on a GMA output folder: the folder is renamed to <name>.prev_<UTC time> next to it
            (nothing is removed; the new name is logged) and the run starts in a new empty folder. A folder
            that is not a GMA output folder is never moved.
batch-run decides for the whole output folder (batch.chunks); each chunk process then decides for its own
folders as above.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from .config import SCHEDULING_PARAMETERS, ResolvedConfig, canonical_json

MANIFEST_REL = Path("provenance") / "run_manifest.json"
CONFIG_REL = Path("provenance") / "resolved_config.json"
RUN_DEPENDENT_RESOURCES = frozenset({"stage_limits"})  # effective stage limits: from the host load and jobs


@dataclass
class Decision:
    mode: str  # new | continue | stop | restart
    message: str
    differences: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.mode != "stop"

    @property
    def resume(self) -> bool:
        return self.mode == "continue"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def identity(command: str, assay: str, batch: str, samplesheet: Path, config: ResolvedConfig,
             engine_fingerprint: str) -> dict[str, Any]:
    """What must be equal for a run to continue in an existing folder (module docstring)."""
    return {
        "command": command,
        "assay": assay,
        "batch": batch,
        "samplesheet_sha256": sha256_file(samplesheet),
        "settings": {n: p.value for n, p in config.params.items() if n not in SCHEDULING_PARAMETERS},
        "resources": {k: v for k, v in config.resources.items() if k not in RUN_DEPENDENT_RESOURCES},
        "engine_fingerprint": engine_fingerprint,
    }


def previous_identity(outdir: Path) -> dict[str, Any]:
    """The identity of the run recorded in outdir (its latest invocation). Raises ValueError if unreadable."""
    m = json.loads((outdir / MANIFEST_REL).read_text(encoding="utf-8"))
    c = json.loads((outdir / CONFIG_REL).read_text(encoding="utf-8"))
    return {
        "command": m.get("command"),
        "assay": m.get("assay"),
        "batch": m.get("batch"),
        "samplesheet_sha256": (m.get("samplesheet") or {}).get("sha256"),
        "settings": {n: v.get("value") for n, v in c.get("parameters", {}).items()
                     if n not in SCHEDULING_PARAMETERS},
        "resources": {k: v for k, v in (m.get("resources") or {}).items()
                      if k not in RUN_DEPENDENT_RESOURCES},
        "engine_fingerprint": (m.get("engine") or {}).get("engine_fingerprint"),
    }


def differences(previous: dict[str, Any], current: dict[str, Any]) -> list[str]:
    out = []
    for key in ("command", "assay", "batch", "samplesheet_sha256", "engine_fingerprint"):
        if previous.get(key) != current.get(key):
            out.append(f"{key}: {previous.get(key)} -> {current.get(key)}")
    for part, label in (("settings", "setting"), ("resources", "resource")):
        a, b = previous.get(part) or {}, current.get(part) or {}
        for name in sorted(set(a) | set(b)):
            x, y = canonical_json(a.get(name)), canonical_json(b.get(name))
            if x != y:
                out.append(f"{label} {name}: {x} -> {y}")
    return out


def is_gma_folder(outdir: Path) -> bool:
    return (outdir / MANIFEST_REL).is_file()


def decide(outdir: Path, *, resume: bool, restart: bool, current: dict[str, Any]) -> Decision:
    if resume and restart:
        return Decision("stop", "--resume and --restart exclude each other")
    if not outdir.exists() or (outdir.is_dir() and not any(outdir.iterdir())):
        return Decision("new", f"{outdir} (new)")
    if not outdir.is_dir():
        return Decision("stop", f"output path exists and is not a directory: {outdir}")
    if not is_gma_folder(outdir):
        return Decision("stop", f"{outdir} is not empty and not a GMA output folder (no {MANIFEST_REL}); "
                                "use a new folder")
    if restart:
        return Decision("restart", f"{outdir}: --restart, the earlier results are moved aside")
    try:
        prev = previous_identity(outdir)
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        return Decision("stop", f"{outdir}: cannot read the earlier run record ({exc}); use --restart or a "
                                "new folder")
    if prev.get("assay") != current.get("assay"):
        return Decision("stop", f"{outdir} holds a {prev.get('assay')} run, not {current.get('assay')}")
    diff = differences(prev, current)
    if resume:
        note = f" ({len(diff)} differences: stages whose key changed run again)" if diff else ""
        return Decision("continue", f"{outdir}: --resume{note}", diff)
    if not diff:
        return Decision("continue", f"{outdir}: continuing the earlier run (same settings and inputs; "
                                    "unchanged stages are skipped; --restart starts again)")
    shown = "; ".join(diff[:8]) + (f"; ... ({len(diff)} in all)" if len(diff) > 8 else "")
    return Decision("stop", f"{outdir} holds a run with other settings or inputs: {shown}. Use --resume to "
                            "continue anyway (changed stages run again), --restart to start again (the "
                            "earlier results are moved aside), or a new folder", diff)


def move_aside(outdir: Path, now: datetime | None = None) -> Path:
    """Rename outdir to <name>.prev_<UTC time> in the same parent folder (nothing is removed)."""
    stamp = (now or datetime.now(UTC)).strftime("%Y%m%dT%H%M%S_%fZ")
    target = outdir.with_name(f"{outdir.name}.prev_{stamp}")
    if target.exists():
        raise FileExistsError(f"{target} exists")
    os.rename(outdir, target)
    return target
