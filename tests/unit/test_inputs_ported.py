"""Input-manifest unit tests ported from the GMA v2 prototype (DECISIONS §74).

Source: the prototype tests/v2/gmaamp/test_batch1.py, class Batch1ManifestTests (file SHA-256
0e29dd8bf91b55cd25dc972d138b8e53579316322badaab35347b1b8bdb2996f).
Changes from the source:
  * unittest.TestCase methods became pytest functions using tmp_path.
  * Sample names are synthetic (SYN...) instead of the fixture-like names of
    the source; the cases and assertions are unchanged.
  * The module is gma_core.inputs (CLI: python -m gma_core.inputs).
The aggregation and launcher tests of the source exercise the v1-derived Amp
launcher and are not ported (historical record, DECISIONS §74).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from gma_core import inputs as INPUT_MANIFEST


def write_pair(input_dir: Path, sample: str, naming: str = "R") -> tuple[Path, Path]:
    input_dir.mkdir(parents=True, exist_ok=True)
    if naming == "R001":
        names = (f"{sample}_R1_001.fastq.gz", f"{sample}_R2_001.fastq.gz")
    elif naming == "simple":
        names = (f"{sample}_1.fastq.gz", f"{sample}_2.fastq.gz")
    else:
        names = (f"{sample}_R1.fastq.gz", f"{sample}_R2.fastq.gz")
    paths = (input_dir / names[0], input_dir / names[1])
    paths[0].write_bytes(f"{sample}-r1\n".encode())
    paths[1].write_bytes(f"{sample}-r2\n".encode())
    return paths


def make_manifest(input_dir: Path, results: Path, batch: str = "batch1") -> Path:
    return INPUT_MANIFEST.ensure_manifest(input_dir, results, batch)


def test_t1_launcher_fastq_derivation_is_retained() -> None:
    cases = {
        "SYN01_S4_L001_R1.fastq.gz": "SYN01_S4_L001",
        "SYN01_S4_L001_R1_001.fastq.gz": "SYN01_S4_L001",
        "SYN01_S4_L001_1.fastq.gz": "SYN01_S4_L001",
        "SYN01_S4_L001_Filtered_R1.fastq.gz": "SYN01_S4_L001_Filtered",
    }
    for basename, expected in cases.items():
        sample, read, *_ = INPUT_MANIFEST.parse_fastq_basename(basename)
        assert read == 1
        assert sample == expected


def test_t3_manifest_determinism_resume_and_immutability(tmp_path: Path) -> None:
    inputs = tmp_path / "inputs"
    write_pair(inputs, "Z")
    write_pair(inputs, "A", "R001")
    one = make_manifest(inputs, tmp_path / "jobs1")
    many = make_manifest(inputs, tmp_path / "jobs4")
    before = one.read_bytes()
    assert json.loads(before) == json.loads(many.read_bytes())
    assert [row["sample_id"] for row in json.loads(before)["samples"]] == ["A", "Z"]
    assert make_manifest(inputs, tmp_path / "jobs1") == one
    assert one.read_bytes() == before

    (inputs / "Z_R1.fastq.gz").write_bytes(b"changed")
    with pytest.raises(INPUT_MANIFEST.ManifestError, match="differ semantically"):
        make_manifest(inputs, tmp_path / "jobs1")
    assert one.read_bytes() == before


def test_targeted_existing_manifest_validates_only_requested_sample(tmp_path: Path) -> None:
    inputs = tmp_path / "inputs"
    a_r1, _ = write_pair(inputs, "A")
    b_r1, _ = write_pair(inputs, "B")
    manifest = make_manifest(inputs, tmp_path / "results")
    before = manifest.read_bytes()

    b_r1.write_bytes(b"unrelated sample changed")
    assert INPUT_MANIFEST.ensure_manifest(
        inputs, tmp_path / "results", "batch1", target_sample="A") == manifest
    assert manifest.read_bytes() == before

    a_r1.write_bytes(b"requested sample changed")
    with pytest.raises(INPUT_MANIFEST.ManifestError, match="R1 (size|hash) differs"):
        INPUT_MANIFEST.ensure_manifest(inputs, tmp_path / "results", "batch1", target_sample="A")


def test_tampered_manifest_derivation_rule_fails_without_fastq_rehash(tmp_path: Path) -> None:
    inputs = tmp_path / "inputs"
    write_pair(inputs, "SYN01_S4_L001")
    manifest_path = make_manifest(inputs, tmp_path / "results")
    manifest = json.loads(manifest_path.read_text())
    manifest["samples"][0]["sample_id"] = "FOO"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    with pytest.raises(INPUT_MANIFEST.ManifestError, match="does not derive the declared sample_id"):
        INPUT_MANIFEST.read_manifest(manifest_path)

    for command in (
        ["records", "--manifest", str(manifest_path), "--batch-id", "batch1"],
        ["ensure", "--input-dir", str(inputs), "--results-dir", str(tmp_path / "results"),
         "--batch-id", "batch1", "--sample", "FOO"],
    ):
        completed = subprocess.run([sys.executable, "-m", "gma_core.inputs", *command],
                                   text=True, capture_output=True, check=False)
        assert completed.returncode != 0
        assert "does not derive the declared sample_id" in completed.stderr


def test_duplicate_canonical_id_incomplete_pair_and_physical_reuse_fail(tmp_path: Path) -> None:
    duplicate = tmp_path / "duplicate"
    write_pair(duplicate, "S")
    write_pair(duplicate, "S", "R001")
    with pytest.raises(INPUT_MANIFEST.ManifestError, match="duplicate canonical sample ID"):
        INPUT_MANIFEST.discover_samples(duplicate, "b")

    incomplete = tmp_path / "incomplete"
    incomplete.mkdir()
    (incomplete / "S_R1.fastq.gz").write_bytes(b"r1")
    with pytest.raises(INPUT_MANIFEST.ManifestError, match="incomplete FASTQ pair"):
        INPUT_MANIFEST.discover_samples(incomplete, "b")

    reused = tmp_path / "reused"
    r1, r2 = write_pair(reused, "S")
    os.link(r1, reused / "T_R1.fastq.gz")
    os.link(r2, reused / "T_R2.fastq.gz")
    with pytest.raises(INPUT_MANIFEST.ManifestError, match="one physical FASTQ pair"):
        INPUT_MANIFEST.discover_samples(reused, "b")


def test_manifest_error_is_an_input_error() -> None:
    from gma_core.errors import InputError
    assert issubclass(INPUT_MANIFEST.ManifestError, InputError)
