"""Sample sheet failure handling (TASK A-4)."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from gma_core.errors import SampleSheetError
from gma_core.samplesheet import read_sample_sheet


def sheet(tmp_path: Path, text: str, name: str = "sheet.tsv") -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_valid_interpret_sheet(tmp_path: Path) -> None:
    p = sheet(tmp_path, f"sample_id\tv1_output_dir\nS_2\t{tmp_path}\nS-1.a\t{tmp_path}\n")
    s = read_sample_sheet(p, "interpret")
    assert s.sample_ids == ["S_2", "S-1.a"]
    assert s.rows[0].line == 2
    assert s.rows[0].get("v1_sample_name") is None


def test_missing_file(tmp_path: Path) -> None:
    with pytest.raises(SampleSheetError, match="not found"):
        read_sample_sheet(tmp_path / "absent.tsv", "interpret")


def test_directory_is_not_a_sheet(tmp_path: Path) -> None:
    with pytest.raises(SampleSheetError, match="not a regular file"):
        read_sample_sheet(tmp_path, "interpret")


@pytest.mark.skipif(os.geteuid() == 0, reason="root can read mode-000 files")
def test_unreadable_file(tmp_path: Path) -> None:
    p = sheet(tmp_path, f"sample_id\tv1_output_dir\nA\t{tmp_path}\n")
    p.chmod(0)
    try:
        with pytest.raises(SampleSheetError, match="cannot read"):
            read_sample_sheet(p, "interpret")
    finally:
        p.chmod(0o600)


def test_not_utf8(tmp_path: Path) -> None:
    p = tmp_path / "latin1.tsv"
    p.write_bytes(b"sample_id\tv1_output_dir\n\xe9\t/x\n")
    with pytest.raises(SampleSheetError, match="not UTF-8"):
        read_sample_sheet(p, "interpret")


def test_duplicate_sample(tmp_path: Path) -> None:
    p = sheet(tmp_path, f"sample_id\tv1_output_dir\nA\t{tmp_path}\nB\t{tmp_path}\nA\t{tmp_path}\n")
    with pytest.raises(SampleSheetError, match="duplicate sample_id A"):
        read_sample_sheet(p, "interpret")


def test_case_only_duplicate(tmp_path: Path) -> None:
    p = sheet(tmp_path, f"sample_id\tv1_output_dir\nabc\t{tmp_path}\nABC\t{tmp_path}\n")
    with pytest.raises(SampleSheetError, match="differs only in case"):
        read_sample_sheet(p, "interpret")


@pytest.mark.parametrize("bad", ["a b", "-x", ".x", "a/b", "a..b", "x" * 65, "é"])
def test_invalid_sample_id(tmp_path: Path, bad: str) -> None:
    p = sheet(tmp_path, f"sample_id\tv1_output_dir\n{bad}\t{tmp_path}\n")
    with pytest.raises(SampleSheetError, match="invalid sample_id"):
        read_sample_sheet(p, "interpret")


@pytest.mark.parametrize("text, message", [
    ("", "is empty"),
    ("sample_id\tv1_output_dir\n", "no samples"),
    ("sample_id\n", "missing required column"),
    ("sample_id\tv1_output_dir\textra\nA\t/x\ty\n", "unknown column"),
    ("sample_id\tsample_id\tv1_output_dir\n", "duplicate column"),
    ("sample_id\tv1_output_dir\nA\n", "expected 2 fields"),
    ("sample_id\tv1_output_dir\nA\trelative/dir\n", "absolute path"),
    ("sample_id\tv1_output_dir\nA\t\n", "empty value"),
    ("sample_id\tv1_output_dir\n\nA\t/x\n", "empty line"),
    ("sample_id\tv1_output_dir\r\nA\t/x\r\n", "CR characters"),
])
def test_malformed_sheets(tmp_path: Path, text: str, message: str) -> None:
    with pytest.raises(SampleSheetError, match=message):
        read_sample_sheet(sheet(tmp_path, text), "interpret")


def test_run_sheet_columns(tmp_path: Path) -> None:
    p = sheet(tmp_path, "sample_id\tfastq_r1\tfastq_r2\nA\t/r1.fq.gz\t/r2.fq.gz\n")
    assert read_sample_sheet(p, "run").sample_ids == ["A"]
    with pytest.raises(SampleSheetError, match="missing required column"):
        read_sample_sheet(p, "interpret")
