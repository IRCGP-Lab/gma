"""Sample sheet reading and validation.

A sample sheet is a UTF-8, tab-separated file with one header line and one row
per sample. Sample names come only from the sheet; they are never derived from
file or directory names (output map r5, Sample row).

Sheet kinds:
    interpret  sample_id, v1_output_dir [, v1_sample_name, fastq_r1, fastq_r2]
               v1_output_dir is a v1 results folder (the folder that holds
               3_fastqc/, 5_QC/, 8_Kraken2/ ...). v1_sample_name is the name
               v1 used inside that folder (default: sample_id). fastq_r1 / fastq_r2: the raw
               reads, read only by upstream.filtered_fastq_fallback refilter (v2.2 registration 3.6).
    run        sample_id, fastq_r1, fastq_r2
interpret, run and run_bam also take run_id (the sequencing run) and ntc (yes | no | empty = no; a no-template
control), read only by the run_qc stage (v2.2 registration 3.1, Hyb).

All paths must be absolute. Every failure raises SampleSheetError.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .errors import SampleSheetError

SAMPLE_ID_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")

SHEET_COLUMNS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    # kind: (required, optional)
    "interpret": (
        ("sample_id", "v1_output_dir"),
        ("v1_sample_name", "fastq_r1", "fastq_r2", "run_id", "ntc"),
    ),
    "run": (("sample_id", "fastq_r1", "fastq_r2"), ("run_id", "ntc")),
    # batch reinterpretation (§91, TB-GPDB): v1 output folders with an optional BAM / BAI that replaces the
    # v1 4_Aligned_Bams/<s>_dup_removed.bam; aliases = other IDs of the sample (';'), checked against the
    # exclusion list
    "batch": (("sample_id", "v1_output_dir"), ("v1_sample_name", "bam", "bai", "aliases", "status")),
    # interpretation layer of the batch mode: one evidence archive per sample
    "evidence": (("sample_id", "evidence"), ("aliases",)),
    # run --from-bam: a v1 BAM and the v1 output folder of the unchanged steps
    # (FastQC, Kraken2)
    "run_bam": (("sample_id", "bam", "v1_output_dir"),
                ("bai", "v1_sample_name", "fastq_r1", "fastq_r2", "run_id", "ntc")),
}
NTC_VALUES = ("", "yes", "no")
PATH_COLUMNS = {"v1_output_dir", "fastq_r1", "fastq_r2", "bam", "bai", "evidence"}


@dataclass(frozen=True)
class SampleRow:
    sample_id: str
    fields: dict[str, str]
    line: int

    def path(self, column: str) -> Path:
        return Path(self.fields[column])

    def get(self, column: str, default: str | None = None) -> str | None:
        value = self.fields.get(column, "")
        return value if value else default


@dataclass(frozen=True)
class SampleSheet:
    path: Path
    kind: str
    columns: tuple[str, ...]
    rows: tuple[SampleRow, ...]

    @property
    def sample_ids(self) -> list[str]:
        return [r.sample_id for r in self.rows]


def validate_sample_id(sample_id: str) -> None:
    if not SAMPLE_ID_RE.fullmatch(sample_id) or ".." in sample_id:
        raise SampleSheetError(
            f"invalid sample_id {sample_id!r}: use 1-64 characters A-Z a-z 0-9 . _ -, "
            "starting with a letter or digit"
        )


def read_sample_sheet(path: Path, kind: str) -> SampleSheet:
    if kind not in SHEET_COLUMNS:
        raise SampleSheetError(f"unknown sample sheet kind: {kind}")
    required, optional = SHEET_COLUMNS[kind]
    if not path.exists():
        raise SampleSheetError(f"sample sheet not found: {path}")
    if not path.is_file():
        raise SampleSheetError(f"sample sheet is not a regular file: {path}")
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise SampleSheetError(f"cannot read sample sheet {path}: {exc}") from exc
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SampleSheetError(f"sample sheet {path} is not UTF-8: {exc}") from exc
    if "\r" in text:
        raise SampleSheetError(f"sample sheet {path} has CR characters; use LF line endings")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines:
        raise SampleSheetError(f"sample sheet {path} is empty")

    header = lines[0].split("\t")
    if len(set(header)) != len(header):
        raise SampleSheetError(f"sample sheet {path}: duplicate column names in header")
    missing = [c for c in required if c not in header]
    if missing:
        raise SampleSheetError(f"sample sheet {path}: missing required column(s): {', '.join(missing)}")
    unknown = [c for c in header if c not in required and c not in optional]
    if unknown:
        raise SampleSheetError(f"sample sheet {path}: unknown column(s): {', '.join(unknown)}")

    rows: list[SampleRow] = []
    seen: dict[str, int] = {}
    seen_folded: dict[str, str] = {}
    for lineno, line in enumerate(lines[1:], start=2):
        if line == "":
            raise SampleSheetError(f"sample sheet {path}:{lineno}: empty line")
        cells = line.split("\t")
        if len(cells) != len(header):
            raise SampleSheetError(
                f"sample sheet {path}:{lineno}: expected {len(header)} fields, found {len(cells)}"
            )
        fields = dict(zip(header, cells, strict=True))
        sample_id = fields["sample_id"]
        try:
            validate_sample_id(sample_id)
        except SampleSheetError as exc:
            raise SampleSheetError(f"sample sheet {path}:{lineno}: {exc}") from exc
        if sample_id in seen:
            raise SampleSheetError(
                f"sample sheet {path}:{lineno}: duplicate sample_id {sample_id} "
                f"(first on line {seen[sample_id]})"
            )
        folded = sample_id.casefold()
        if folded in seen_folded:
            raise SampleSheetError(
                f"sample sheet {path}:{lineno}: sample_id {sample_id} differs only in case "
                f"from {seen_folded[folded]}"
            )
        seen[sample_id] = lineno
        seen_folded[folded] = sample_id
        for column in required:
            if fields[column] == "":
                raise SampleSheetError(f"sample sheet {path}:{lineno}: empty value in {column}")
        if fields.get("ntc", "") not in NTC_VALUES:
            raise SampleSheetError(f"sample sheet {path}:{lineno}: ntc must be yes, no or empty, got "
                                   f"{fields['ntc']!r}")
        for column in PATH_COLUMNS & set(header):
            value = fields[column]
            if value and not Path(value).is_absolute():
                raise SampleSheetError(
                    f"sample sheet {path}:{lineno}: {column} must be an absolute path: {value}"
                )
        if fields.get("v1_sample_name"):
            try:
                validate_sample_id(fields["v1_sample_name"])
            except SampleSheetError as exc:
                raise SampleSheetError(f"sample sheet {path}:{lineno}: v1_sample_name: {exc}") from exc
        rows.append(SampleRow(sample_id=sample_id, fields=fields, line=lineno))
    if not rows:
        raise SampleSheetError(f"sample sheet {path} has a header but no samples")
    return SampleSheet(path=path.absolute(), kind=kind, columns=tuple(header), rows=tuple(rows))
