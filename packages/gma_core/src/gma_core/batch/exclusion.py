"""Exclusion list enforcement of the batch mode (§90, §91, §92 D1, D6).

The exclusion list (prepared with the TB-GPDB evaluation; given with --exclusion-dir) is a folder with
SHA256SUMS ('<sha256>  <file>' per line) and the files it names. The list version is the SHA-256 of
SHA256SUMS (list v2: cbe93ed8...). ID files are read by
their columns: 'id' (id, id_type, set) or 'value' (id_type, value); a file with neither (the
correspondence hold list) is checked by its SHA-256 and recorded but holds no exclusion IDs. IDs only
(BioProject, BioSample, SRA sample / run / experiment, labels, internal IDs); a sample is matched by its
sample_id and aliases.
A run starts only when
    - the SHA-256 of SHA256SUMS equals the version given on the command line (--exclusion-list-version),
    - every file of SHA256SUMS has its SHA-256,
    - no sample_id and no alias of the sheet (column aliases, ';'-separated) is an ID of the list
      (compared without case),
    - the sheet is not a hold sheet (file name containing 'hold', or a column 'status' with the value 'hold'),
    - no sample_id and no alias of the sheet is a sample_id (or alias) of a hold sheet given with
      --hold-sheet (each with its SHA-256, --hold-sheet-sha256), no bam / bai path of the sheet is a path of a
      hold sheet, and no (v1_output_dir, v1 sample name) of the sheet is that of a hold sheet (PI 2026-11-24).
      The v1 output folder alone is not compared: a GMA 1.1.6 output folder holds a whole batch (TB-GPDB v6:
      75,527 ready samples in 228 folders), so the sample is the folder with its v1 sample name
      (v1_sample_name, default sample_id). Evidence sheets (batch-interpret) are checked by sample_id and
      alias.
"""

from __future__ import annotations

import csv
import hashlib
import os
from dataclasses import dataclass
from pathlib import Path

from ..errors import ConfigError
from ..samplesheet import SampleSheet


class ExclusionError(ConfigError):
    """The batch run is refused by the exclusion list check."""


@dataclass(frozen=True)
class ExclusionList:
    folder: Path
    version: str  # SHA-256 of SHA256SUMS
    ids: frozenset[str]
    files: tuple[tuple[str, str, int], ...]  # (file, use 'ids' / 'not an ID file', IDs)

    def record(self) -> dict[str, object]:
        return {
            "folder": str(self.folder),
            "manifest": "SHA256SUMS",
            "version": self.version,
            "files": [{"file": f, "use": u, "ids": n} for f, u, n in self.files],
            "ids": len(self.ids),
        }


HOLD_FILE_COLUMNS = ("bam", "bai")


@dataclass(frozen=True)
class HoldSheets:
    sheets: tuple[tuple[str, str, int], ...]  # (path, sha256, rows)
    ids: frozenset[str]
    paths: frozenset[str]  # bam / bai
    v1_samples: frozenset[tuple[str, str]] = frozenset()  # (v1_output_dir, v1 sample name)

    def record(self) -> list[dict[str, object]]:
        return [{"path": p, "sha256": s, "rows": n} for p, s, n in self.sheets]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_exclusion(folder: Path, expected_version: str) -> ExclusionList:
    manifest = folder / "SHA256SUMS"
    if not manifest.is_file():
        raise ExclusionError(f"exclusion list: {manifest} not found")
    actual = _sha256(manifest)
    if actual != expected_version.strip().lower():
        raise ExclusionError(
            f"exclusion list: version (SHA-256 of SHA256SUMS) {actual} differs from --exclusion-list-version "
            f"{expected_version}; not started"
        )
    entries = []
    for n, line in enumerate(manifest.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        parts = line.split(None, 1)
        if len(parts) != 2 or len(parts[0]) != 64:
            raise ExclusionError(f"exclusion list: SHA256SUMS line {n} is not '<sha256>  <file>'")
        entries.append((parts[0].lower(), parts[1].strip().lstrip("*")))
    if not entries:
        raise ExclusionError("exclusion list: SHA256SUMS names no file")
    ids: set[str] = set()
    files = []
    for want, name in entries:
        f = folder / name
        if "/" in name or not f.is_file() or _sha256(f) != want:
            raise ExclusionError(f"exclusion list: {name} missing or its SHA-256 differs from SHA256SUMS")
        with f.open(encoding="utf-8", newline="") as h:
            idrows = list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))
        cols = set(idrows[0]) if idrows else set()
        col = "id" if "id" in cols else "value" if {"id_type", "value"} <= cols else None
        if col is None:
            files.append((name, "not an ID file", 0))
            continue
        found = {x[col].strip().casefold() for x in idrows if (x.get(col) or "").strip()}
        ids |= found
        files.append((name, "ids", len(found)))
    if not ids:
        raise ExclusionError("exclusion list: no ID file in SHA256SUMS")
    return ExclusionList(folder, actual, frozenset(ids), tuple(files))


def _norm(path: str) -> str:
    return os.path.normpath(path.strip()) if path.strip() else ""


def load_hold(paths: list[Path], expected: list[str]) -> HoldSheets:
    """The hold sheets (TSV, header with sample_id; optional aliases and path columns), each checked against
    its SHA-256 (same order as the --hold-sheet options)."""
    if len(paths) != len(expected):
        raise ExclusionError(f"{len(paths)} --hold-sheet but {len(expected)} --hold-sheet-sha256 values")
    sheets, ids, held, pairs = [], set(), set(), set()
    for path, want in zip(paths, expected, strict=True):
        if not path.is_file():
            raise ExclusionError(f"hold sheet: {path} not found")
        actual = _sha256(path)
        if actual != want.strip().lower():
            raise ExclusionError(
                f"hold sheet: {path.name} SHA-256 {actual} differs from --hold-sheet-sha256 {want}; "
                "not started"
            )
        with path.open(encoding="utf-8", newline="") as h:
            rows = list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))
        if rows and "sample_id" not in rows[0]:
            raise ExclusionError(f"hold sheet: {path.name} has no column 'sample_id'")
        for r in rows:
            names = [r["sample_id"], *(r.get("aliases") or "").split(";")]
            ids |= {n.strip().casefold() for n in names if n and n.strip()}
            held |= {_norm(r[c]) for c in HOLD_FILE_COLUMNS if r.get(c) and r[c].strip()}
            if r.get("v1_output_dir") and r["v1_output_dir"].strip():
                pairs.add(_v1_sample(r["v1_output_dir"], r.get("v1_sample_name") or "", r["sample_id"]))
        sheets.append((str(path), actual, len(rows)))
    return HoldSheets(tuple(sheets), frozenset(ids), frozenset(held), frozenset(pairs))


def _v1_sample(folder: str, v1_name: str, sample_id: str) -> tuple[str, str]:
    """The v1 data of a sample: its output folder and the name v1 used inside it (default sample_id)."""
    return _norm(folder), (v1_name.strip() or sample_id.strip()).casefold()


def check_sheet(sheet: SampleSheet, excl: ExclusionList, hold: HoldSheets | None = None) -> None:
    """Refuse a hold sheet, a sheet with an excluded sample (sample_id or alias) and a sheet with a sample of
    a hold sheet (sample_id, alias, BAM / BAI path, or v1 folder with the same v1 sample name)."""
    if "hold" in sheet.path.name.casefold():
        raise ExclusionError(f"hold sheets are not accepted: {sheet.path.name}")
    hits: list[str] = []
    held: list[str] = []
    for row in sheet.rows:
        if (row.get("status") or "").strip().casefold() == "hold":
            raise ExclusionError(
                f"hold sheets are not accepted: {sheet.path.name} line {row.line} status hold"
            )
        names = [row.sample_id, *[a for a in (row.get("aliases") or "").split(";") if a.strip()]]
        if any(n.strip().casefold() in excl.ids for n in names):
            hits.append(f"line {row.line}")
        if hold is not None and (
            any(n.strip().casefold() in hold.ids for n in names)
            or any(_norm(row.get(c) or "") in hold.paths for c in HOLD_FILE_COLUMNS if row.get(c))
            or (row.get("v1_output_dir") and _v1_sample(row.get("v1_output_dir") or "",
                                                        row.get("v1_sample_name") or "", row.sample_id)
                in hold.v1_samples)
        ):
            held.append(f"line {row.line}")
    if hits:
        raise ExclusionError(
            f"{len(hits)} sample(s) of {sheet.path.name} are on the exclusion list ({', '.join(hits[:5])}"
            f"{', ...' if len(hits) > 5 else ''}); not started"
        )
    if held:
        raise ExclusionError(
            f"{len(held)} sample(s) of {sheet.path.name} are in a hold sheet (sample_id, alias, BAM path or "
            "v1 folder and name; "
            f"{', '.join(held[:5])}{', ...' if len(held) > 5 else ''}); not started"
        )
