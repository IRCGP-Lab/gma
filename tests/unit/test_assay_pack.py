"""Assay pack (2.2.1): the Hyb and Amp files outside the public release, given on request. Hyb and Amp stop
with exit code 10 and the request message before any analysis when the pack is missing; WGS does not need it.
Synthetic packs only (fake coordinates); the real pack is read only by the test marked resources."""

from __future__ import annotations

import dataclasses
import hashlib
from pathlib import Path

import pytest

import gma_core.errors as errors
import gmaamp
import gmahyb
import gmawgs
from gma_core import resources as res
from gma_core.cli import ANALYSIS_COMMANDS, UPSTREAM_FILES, main
from gma_core.errors import ASSAY_PACK_MISSING, AssayPackError, ResourceError

MESSAGE = ("Hyb/Amp assay pack is not installed. Request it via GitHub Issues: "
           "https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).")
BED = b"NC_000962.3\t1000\t1150\tsynthetic_probe\n"
PANEL_UPSTREAM = {"spikein_fasta", "spikein_bed_hyb", "spikein_bed_amp", "amp_v1_bed",
                  *(f"spikein_index_{e}" for e in ("amb", "ann", "bwt", "pac", "sa"))}


@pytest.fixture(autouse=True)
def _forget_pack():
    res.forget_assay_pack()
    yield
    res.forget_assay_pack()


def synthetic_pack(root: Path, files: dict[str, bytes]) -> res.Pins:
    """A synthetic pack folder in root and engine pins that accept it (hyb_capture pinned to its BED)."""
    d = root / "gma_assay_pack_9.9.9"
    for rel, data in files.items():
        (d / rel).parent.mkdir(parents=True, exist_ok=True)
        (d / rel).write_bytes(data)
    manifest = "".join(f"{hashlib.sha256(files[r]).hexdigest()}  {r}\n" for r in sorted(files)).encode()
    (d / "MANIFEST.sha256").write_bytes(manifest)
    pins = res.load_pins()
    pack = res.AssayPackPin(version="9.9.9", directory=d.name, manifest_file="MANIFEST.sha256",
                            manifest_sha256=hashlib.sha256(manifest).hexdigest(), manifest_entries=len(files),
                            assays=("Hyb", "Amp"), source="test")
    bed = files.get("design/hyb_capture.bed", BED)
    design = {**pins.design, "hyb_capture": dataclasses.replace(
        pins.design["hyb_capture"], sha256=hashlib.sha256(bed).hexdigest(), lines=bed.count(b"\n"))}
    return dataclasses.replace(pins, assay_pack=pack, design=design)


def test_message_and_exit_code() -> None:
    assert ASSAY_PACK_MISSING == MESSAGE
    assert AssayPackError.exit_code == 10
    codes = {c.__name__: c.exit_code for c in vars(errors).values()
             if isinstance(c, type) and issubclass(c, errors.GmaError)}
    assert [n for n, c in codes.items() if c == 10] == ["AssayPackError"]


def test_pins() -> None:
    pins = res.load_pins()
    pack = pins.assay_pack
    assert pack is not None and pack.assays == ("Hyb", "Amp")
    assert pack.directory == f"gma_assay_pack_{pack.version}" and pack.manifest_file == "MANIFEST.sha256"
    for name in ("hyb_capture", "amp_primers", "amp_inserts"):
        assert pins.design[name].package == "assay_pack" and pins.design[name].file.startswith("design/")
    assert not any(p.package in ("gmahyb", "gmaamp") for p in pins.design.values())
    in_pack = {n for n, p in pins.upstream.items() if p.file.startswith(pack.directory + "/")}
    assert in_pack == PANEL_UPSTREAM
    assert not set(UPSTREAM_FILES["WGS"]) & in_pack
    assert res.assay_pack_required("Hyb", pins) and res.assay_pack_required("Amp", pins)
    assert not res.assay_pack_required("WGS", pins)


def test_synthetic_pack_accepted(tmp_path: Path) -> None:
    pins = synthetic_pack(tmp_path, {"design/hyb_capture.bed": BED, "VERSION": b"9.9.9\n"})
    pack = res.verify_assay_pack(tmp_path, pins)
    assert pack.path == tmp_path / "gma_assay_pack_9.9.9" and res.verified_assay_pack() is pack
    assert res.design_file("hyb_capture", pins) == pack.path / "design" / "hyb_capture.bed"


def test_missing_pack(tmp_path: Path) -> None:
    pins = synthetic_pack(tmp_path / "elsewhere", {"design/hyb_capture.bed": BED})
    with pytest.raises(AssayPackError) as exc:
        res.verify_assay_pack(tmp_path, pins)
    assert str(exc.value).splitlines()[0] == MESSAGE and exc.value.exit_code == 10
    assert res.verified_assay_pack() is None


@pytest.mark.parametrize("change", ["file", "extra", "manifest"])
def test_changed_pack_is_a_resource_error(tmp_path: Path, change: str) -> None:
    pins = synthetic_pack(tmp_path, {"design/hyb_capture.bed": BED})
    d = tmp_path / "gma_assay_pack_9.9.9"
    if change == "file":
        (d / "design" / "hyb_capture.bed").write_bytes(BED.replace(b"1150", b"1151"))
    elif change == "extra":
        (d / "notes.txt").write_text("x\n")
    else:
        (d / "MANIFEST.sha256").write_text((d / "MANIFEST.sha256").read_text() + "\n")
    with pytest.raises(ResourceError) as exc:
        res.verify_assay_pack(tmp_path, pins)
    assert not isinstance(exc.value, AssayPackError) and exc.value.exit_code == 4


def test_design_file_without_pack(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("GMA_V2_RESOURCES", raising=False)
    with pytest.raises(AssayPackError):
        res.design_file("hyb_capture")
    monkeypatch.setenv("GMA_V2_RESOURCES", str(tmp_path))  # a resources root without the pack
    with pytest.raises(AssayPackError):
        res.design_file("amp_primers")
    assert res.design_file("whodr_v2").name == "whodr_v2.bed"  # a gma_core design file: no pack needed


def _argv(command: str, tmp_path: Path) -> list[str]:
    sheet, out = tmp_path / "sheet.tsv", tmp_path / "out"  # the sheet is not read before the pack check
    argv = [command, "--samplesheet", str(sheet), "--outdir", str(out), "--resources", str(tmp_path)]
    if command.startswith("batch-"):
        argv += ["--exclusion-dir", str(tmp_path), "--exclusion-list-version", "0" * 64,
                 "--hold-sheet", str(sheet), "--hold-sheet-sha256", "0" * 64]
    return argv


@pytest.mark.parametrize("wrapper", [gmahyb, gmaamp], ids=["Hyb", "Amp"])
@pytest.mark.parametrize("command", ANALYSIS_COMMANDS)
def test_hyb_amp_stop_before_analysis(tmp_path: Path, capsys: pytest.CaptureFixture[str], wrapper,
                                      command: str) -> None:
    rc = main(_argv(command, tmp_path), wrapper)
    err = capsys.readouterr().err
    assert rc == 10 and MESSAGE in err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("wrapper", [gmahyb, gmaamp], ids=["Hyb", "Amp"])
@pytest.mark.parametrize("command", ["batch-evidence", "batch-interpret", "batch-run"])
def test_hyb_amp_batch_is_wgs_only_first(tmp_path: Path, capsys: pytest.CaptureFixture[str], wrapper,
                                         command: str) -> None:
    rc = main(_argv(command, tmp_path), wrapper)  # the WGS-only refusal, not the pack message
    err = capsys.readouterr().err
    assert rc == errors.ConfigError.exit_code and "WGS only" in err and MESSAGE not in err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("wrapper", [gmahyb, gmaamp], ids=["Hyb", "Amp"])
def test_preflight_without_pack(tmp_path: Path, capsys: pytest.CaptureFixture[str], wrapper) -> None:
    rc = main(["preflight", "--for", "run", "--resources", str(tmp_path)], wrapper)
    out = capsys.readouterr()
    assert rc == 10 and MESSAGE in out.err
    line = next(x for x in out.out.splitlines() if "resource:assay_pack" in x)
    assert MESSAGE in line


@pytest.mark.parametrize("command", ["run", "interpret"])
def test_wgs_does_not_need_the_pack(tmp_path: Path, capsys: pytest.CaptureFixture[str], command: str) -> None:
    rc = main(_argv(command, tmp_path), gmawgs)  # stops later, on the missing DB bundles (exit 4)
    err = capsys.readouterr().err
    assert rc == 4 and MESSAGE not in err and "AssayPackError" not in err


@pytest.mark.resources
def test_installed_pack(resources_dir: Path) -> None:
    pack = res.verify_assay_pack(resources_dir)
    assert pack.pin.version == "1.0.0" and pack.pin.manifest_entries == 16
    for name in ("hyb_capture", "amp_primers", "amp_inserts"):
        assert res.design_file(name).parent == pack.path / "design"
    paths = res.verify_upstream_files(resources_dir, sorted(PANEL_UPSTREAM))
    assert all(pack.path in p.parents for p in paths.values())
