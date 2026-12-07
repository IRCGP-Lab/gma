"""Upstream sheet of the batch mode (§92 D4, D9; TB-GPDB engine_sheet_upstream_v6.tsv format).

The upstream sheet holds, per sample, the server that made the BAM (GMA 1.1.6) and its samtools version:
columns sample_id, upstream_server, upstream_samtools_version, upstream_source (TSV, one header, no empty
cells). It may hold more samples than the batch sheet (TB-GPDB: ready and hold). The batch evidence layer
joins it by sample_id: a sample of the batch sheet without a row, a duplicated sample_id or an empty cell
stops the run before any output. The values go to provenance/inputs/<s>.bam_header.tsv (carried by the
evidence archive) and to <batch>.provenance.tsv, next to the BAM @PG samtools version (neither overwritten).
"""

from __future__ import annotations

import csv
import hashlib
from dataclasses import dataclass, field
from pathlib import Path

from ..samplesheet import SampleSheet
from .exclusion import ExclusionError

UPSTREAM_COLUMNS = ("sample_id", "upstream_server", "upstream_samtools_version", "upstream_source")


@dataclass(frozen=True)
class UpstreamSheet:
    path: str
    sha256: str
    rows: dict[str, dict[str, str]] = field(default_factory=dict)

    def record(self) -> dict[str, object]:
        return {"path": self.path, "sha256": self.sha256, "rows": len(self.rows)}

    def values(self, sample_id: str) -> dict[str, str]:
        r = self.rows[sample_id]
        return {k: r[k] for k in UPSTREAM_COLUMNS[1:]}


def load_upstream(path: Path, expected_sha256: str) -> UpstreamSheet:
    if not path.is_file():
        raise ExclusionError(f"upstream sheet: {path} not found")
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    actual = h.hexdigest()
    if actual != expected_sha256.strip().lower():
        raise ExclusionError(
            f"upstream sheet: {path.name} SHA-256 {actual} differs from --upstream-sheet-sha256 "
            f"{expected_sha256}; not started"
        )
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [c for c in UPSTREAM_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise ExclusionError(f"upstream sheet: {path.name} lacks the column(s) {', '.join(missing)}")
        rows: dict[str, dict[str, str]] = {}
        dup, empty = [], []
        for n, r in enumerate(reader, start=2):
            if any(not (r.get(c) or "").strip() for c in UPSTREAM_COLUMNS):
                empty.append(n)
                continue
            sid = r["sample_id"].strip()
            if sid in rows:
                dup.append(n)
                continue
            rows[sid] = {c: r[c].strip() for c in UPSTREAM_COLUMNS}
    if dup or empty:
        raise ExclusionError(
            f"upstream sheet: {path.name} has {len(dup)} duplicated sample_id row(s) and {len(empty)} "
            f"row(s) with an empty cell (lines {', '.join(str(x) for x in (dup + empty)[:5])}"
            f"{', ...' if len(dup) + len(empty) > 5 else ''}); not started"
        )
    return UpstreamSheet(str(path), actual, rows)


def check_upstream(sheet: SampleSheet, up: UpstreamSheet) -> None:
    """Every sample of the batch sheet has a row of the upstream sheet (lines of the batch sheet only)."""
    miss = [f"line {row.line}" for row in sheet.rows if row.sample_id not in up.rows]
    if miss:
        raise ExclusionError(
            f"{len(miss)} sample(s) of {sheet.path.name} are not in the upstream sheet ({', '.join(miss[:5])}"
            f"{', ...' if len(miss) > 5 else ''}); not started"
        )
