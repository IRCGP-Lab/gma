"""Preflight: resource hash tampering, output-folder rule, tool versions (TASK A-4)."""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pytest

from gma_core import preflight
from gma_core.errors import OutputDirError, ResourceError
from gma_core.resources import BundlePin, Pins, load_pins, verify_all, verify_bundle


def make_bundle(root: Path, name: str = "toy_db_1.0.0", files: dict[str, str] | None = None) -> BundlePin:
    files = files or {"VERSION": "1.0.0\n", "data/a.tsv": "x\ty\n", "README.md": "toy\n"}
    bundle = root / name
    for rel, text in files.items():
        (bundle / rel).parent.mkdir(parents=True, exist_ok=True)
        (bundle / rel).write_text(text)
    lines = [f"{hashlib.sha256(text.encode()).hexdigest()}  {rel}" for rel, text in sorted(files.items())]
    (bundle / "MANIFEST.sha256").write_text("\n".join(lines) + "\n")
    digest = hashlib.sha256((bundle / "MANIFEST.sha256").read_bytes()).hexdigest()
    return BundlePin(name="toy_db", version="1.0.0", directory=name, manifest_file="MANIFEST.sha256",
                     manifest_sha256=digest, manifest_entries=len(files), source_repository="test",
                     source_commit="0" * 40, source_path=name)


def test_bundle_verifies(tmp_path: Path) -> None:
    pin = make_bundle(tmp_path)
    assert verify_bundle(tmp_path, pin).path == tmp_path / "toy_db_1.0.0"


@pytest.mark.parametrize("tamper, message", [
    ("file", "SHA-256 differs"),
    ("missing", "missing"),
    ("extra", "not in MANIFEST"),
    ("manifest", "differs from the engine pin"),
    ("nodir", "bundle directory not found"),
])
def test_bundle_tampering_fails(tmp_path: Path, tamper: str, message: str) -> None:
    pin = make_bundle(tmp_path)
    bundle = tmp_path / pin.directory
    if tamper == "file":
        (bundle / "data/a.tsv").write_text("x\tz\n")
    elif tamper == "missing":
        (bundle / "README.md").unlink()
    elif tamper == "extra":
        (bundle / "data/new.tsv").write_text("n\n")
    elif tamper == "manifest":
        with (bundle / "MANIFEST.sha256").open("a") as h:
            h.write("\n")
    elif tamper == "nodir":
        shutil.rmtree(bundle)
    with pytest.raises(ResourceError, match=message):
        verify_bundle(tmp_path, pin)


def test_bundle_version_mismatch(tmp_path: Path) -> None:
    pin = make_bundle(tmp_path, files={"VERSION": "1.0.1\n", "a": "x\n"})
    with pytest.raises(ResourceError, match="VERSION is 1.0.1"):
        verify_bundle(tmp_path, pin)


def test_engine_pins_load() -> None:
    pins = load_pins()
    assert set(pins.bundles) == {"gma_ldb", "gma_rdb"}
    assert pins.bundles["gma_rdb"].manifest_sha256 == (
        "cd21bed3cf5fcf5b25bea59b4dba14031de06972f4ebdd6e3fabe03ffceca38b")
    assert pins.bundles["gma_ldb"].manifest_sha256 == (
        "b443df9b11f2e6a4d6f852afd30396a453f1ad6033e1b6f77edb296ea69bc631")
    assert pins.tools["samtools"] == "1.23"


@pytest.mark.resources
def test_real_bundles_pass_and_tampered_copy_fails(resources_dir: Path, tmp_path: Path) -> None:
    """The pinned bundles verify; a copy in tmp with one changed byte does not."""
    pins = load_pins()
    bundles = verify_all(resources_dir, pins)
    assert set(bundles) == {"gma_ldb", "gma_rdb"}
    copy_root = tmp_path / "resources_copy"
    for pin in pins.bundles.values():
        shutil.copytree(resources_dir / pin.directory, copy_root / pin.directory)
    for p in copy_root.rglob("*"):  # copies of read-only files must be writable in tmp
        p.chmod(0o755 if p.is_dir() else 0o644)
    assert set(verify_all(copy_root, pins)) == {"gma_ldb", "gma_rdb"}
    target = copy_root / "gma_rdb_2.0.0-rc5" / "catalogue.tsv"
    data = bytearray(target.read_bytes())
    data[-2] = ord("X") if data[-2] != ord("X") else ord("Y")
    target.write_bytes(bytes(data))
    with pytest.raises(ResourceError, match="catalogue.tsv \\(SHA-256 differs\\)"):
        verify_all(copy_root, pins)
    checks, found = preflight.check_resources(copy_root, pins)
    assert not checks[0].ok and found == {}


def test_outdir_rule(tmp_path: Path) -> None:
    out = tmp_path / "out"
    preflight.validate_outdir(out, resume=False, assay="WGS")  # absent
    out.mkdir()
    preflight.validate_outdir(out, resume=False, assay="WGS")  # empty
    (out / "x.txt").write_text("x")
    with pytest.raises(OutputDirError, match="not empty"):
        preflight.validate_outdir(out, resume=False, assay="WGS")
    with pytest.raises(OutputDirError, match="not a GMA output folder"):
        preflight.validate_outdir(out, resume=True, assay="WGS")
    (out / "provenance").mkdir()
    (out / "provenance" / "run_manifest.json").write_text(json.dumps({"assay": "Hyb"}))
    with pytest.raises(OutputDirError, match="holds a Hyb run"):
        preflight.validate_outdir(out, resume=True, assay="WGS")
    preflight.validate_outdir(out, resume=True, assay="Hyb")
    f = tmp_path / "file"
    f.write_text("x")
    with pytest.raises(OutputDirError, match="not a directory"):
        preflight.validate_outdir(f, resume=False, assay="WGS")
    # v2.0.1 (§97): an existing run of the assay may continue without --resume (decided at the run start)
    check = preflight.check_outdir(out, resume=False, assay="Hyb")
    assert check.ok and "continued when its settings and inputs are the same" in check.detail
    assert not preflight.check_outdir(out, resume=False, assay="WGS").ok


def test_tool_version_check(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / "samtools"
    fake.write_text("#!/bin/sh\necho 'samtools 9.9'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}")
    pins = Pins(bundles={}, tools={"samtools": "1.23", "bcftools": "1.23"}, sha256="x")
    checks = {c.name: c for c in preflight.check_tools(["samtools", "bcftools", "nosuch"], pins)}
    assert not checks["tool:samtools"].ok and "found 9.9, expected 1.23" in checks["tool:samtools"].detail
    assert not checks["tool:bcftools"].ok and "not found on PATH" in checks["tool:bcftools"].detail
    assert not checks["tool:nosuch"].ok
    fake.write_text("#!/bin/sh\necho 'samtools 1.23'\n")
    assert preflight.check_tools(["samtools"], pins)[0].ok
