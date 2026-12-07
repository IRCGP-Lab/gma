"""v2.1 (PI 11-30 pm 5, item 5): preflight tells beforehand when the v1 filtered reads (2_Filtered_Fastq) that
interpret and run --from-bam read are missing: FAIL when the stop is certain (Hyb, Amp with the species
module), WARN otherwise (WGS second round, the H1 tier alignment), nothing when neither the species module
nor the H1 tier is on. Synthetic folders only."""

from __future__ import annotations

import tomllib
from importlib import resources
from pathlib import Path

from gma_core.cli import filtered_fastq_check
from gma_core.config import resolve_config
from gma_core.samplesheet import read_sample_sheet


def _config(assay: str, cli_set=()):
    profile = tomllib.loads(resources.files(f"gma{assay.lower()}").joinpath("profile.toml").read_text())
    return resolve_config(assay=assay, profile=profile, rdb_parameters=[], cli_set=list(cli_set))


def _sheet(tmp_path: Path, with_reads: bool):
    rows = []
    for s in ("S1", "S2"):
        out = tmp_path / s / "output"
        (out / "2_Filtered_Fastq").mkdir(parents=True, exist_ok=True)
        if with_reads or s == "S1":
            for i in (1, 2):
                (out / "2_Filtered_Fastq" / f"{s}_Filtered_R{i}.fastq.gz").write_bytes(b"")
        rows.append(f"{s}\t{out}\n")
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("sample_id\tv1_output_dir\n" + "".join(rows))
    return read_sample_sheet(sheet, "interpret")


V21 = ["upstream.filtered_fastq_fallback=none"]  # v2.1 behaviour (keys off); v2.2 profiles: refilter


def test_filtered_fastq_check(tmp_path: Path) -> None:
    sheet = _sheet(tmp_path, with_reads=False)  # S2 without its filtered reads
    c = filtered_fastq_check(sheet, "Hyb", _config("Hyb", V21))
    assert c is not None and not c.ok and "S2" in c.detail
    assert c.line().startswith("FAIL\tv1_filtered_fastq\t1 samples")
    c = filtered_fastq_check(sheet, "WGS", _config("WGS", V21))
    assert c is not None and c.ok and c.line().startswith("WARN\tv1_filtered_fastq")
    # Hyb without the species module: the H1 tier alignment only (a candidate without a v1 BAM) -> WARN
    c = filtered_fastq_check(sheet, "Hyb", _config("Hyb", [*V21, "species.enabled=false"]))
    assert c is not None and c.ok and c.warn
    assert filtered_fastq_check(sheet, "Amp", _config("Amp", ["species.enabled=false"])) is None
    # v2.2 release default refilter (PI 12-04 morning 2): S2 has no raw reads in the sheet, so it is not
    # replaced and keeps the v2.1 result (Hyb with the species module FAIL, WGS WARN)
    c = filtered_fastq_check(sheet, "Hyb", _config("Hyb"))
    assert c is not None and not c.ok and c.detail == (
        "upstream.filtered_fastq_fallback refilter: 0 samples replaced, not replaced (no raw reads in the "
        "sheet columns fastq_r1 and fastq_r2): 1 samples without the v1 2_Filtered_Fastq reads (S2): the "
        "species stages stop for them (panels: every sample)")
    c = filtered_fastq_check(sheet, "WGS", _config("WGS"))
    assert c is not None and c.ok and c.warn
    assert c.detail.startswith("upstream.filtered_fastq_fallback refilter")
    c = filtered_fastq_check(sheet, "Hyb", _config("Hyb", ["upstream.filtered_fastq_fallback=bam"]))
    assert c is not None and not c.ok and c.detail.endswith("1 samples without the v1 BAM (S2)")
    ok = filtered_fastq_check(_sheet(tmp_path / "b", with_reads=True), "Hyb", _config("Hyb"))
    assert ok is not None and ok.line().startswith("PASS\tv1_filtered_fastq\t2 samples")
