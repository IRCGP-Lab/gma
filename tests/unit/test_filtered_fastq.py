"""v2.2 registration 3.6: reads in place of missing v1 filtered reads (upstream.filtered_fastq_fallback).

Synthetic v1 folders: one with its 2_Filtered_Fastq reads, one without (BAM only), one without (raw reads in
the sheet). The stage runs through the runner with samtools / cutadapt of the engine environment.
"""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest

from gma_core.config import ParamDef, resolve_config
from gma_core.errors import ConfigError
from gma_core.interpret.filtered_fastq import (
    FilteredFastqStage,
    filtered_reads,
    read_source,
    rel,
)
from gma_core.runner import RunContext, run_pipeline
from gma_core.samplesheet import read_sample_sheet

pysam = pytest.importorskip("pysam")
needs_tools = pytest.mark.skipif(not (shutil.which("samtools") and shutil.which("cutadapt")),
                                 reason="samtools and cutadapt of the engine environment")

RDB = [(ParamDef("interpretation.mode", "str", None, "", "gma_rdb:test", True,
                 choices=("whov3", "whov3_tbp_lit")), "whov3")]
SEQ = "ACGTTGCAAGCTTCGA" * 10  # 160 bases


def _fastq(path: Path, n: int) -> None:
    with gzip.open(path, "wt") as f:
        for i in range(n):
            f.write(f"@read{i}\n{SEQ[:100]}\n+\n{'I' * 100}\n")


def _bam(path: Path, pairs: int) -> None:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": 4411532}]}
    raw = path.with_suffix(".raw.bam")
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for i in range(pairs):
            for mate in (1, 2):
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"pair{i}"
                a.flag = 0x1 | 0x2 | (0x40 if mate == 1 else 0x80) | (0x20 if mate == 1 else 0x10)
                a.reference_id, a.reference_start, a.mapping_quality = 0, 1000 + 10 * i + 50 * (mate - 1), 60
                a.cigartuples = [(0, 100)]
                a.next_reference_id, a.next_reference_start = 0, 1000 + 10 * i + 50 * (2 - mate)
                a.query_sequence = SEQ[:100]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)
        s = pysam.AlignedSegment(out.header)  # a secondary record: not written to the FASTQ
        s.query_name, s.flag, s.reference_id, s.reference_start = "pair0", 0x1 | 0x40 | 0x100, 0, 5000
        s.mapping_quality, s.cigartuples, s.query_sequence = 0, [(0, 100)], SEQ[:100]
        s.query_qualities = pysam.qualitystring_to_array("I" * 100)
        out.write(s)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))


def _setup(tmp: Path, fallback: str) -> RunContext:
    rows = []
    for s in ("HAS", "BAMONLY", "RAWONLY"):
        root = tmp / "v1" / s
        (root / "4_Aligned_Bams").mkdir(parents=True)
        _bam(root / "4_Aligned_Bams" / f"{s}_dup_removed.bam", 5)
        if s == "HAS":
            (root / "2_Filtered_Fastq").mkdir()
            for r in (1, 2):
                _fastq(root / "2_Filtered_Fastq" / f"{s}_Filtered_R{r}.fastq.gz", 3)
        raw = ["", ""]
        if s == "RAWONLY":
            raw = [str(tmp / f"raw_R{r}.fastq.gz") for r in (1, 2)]
            for p in raw:
                _fastq(Path(p), 7)
        rows.append(f"{s}\t{root}\t{raw[0]}\t{raw[1]}\n")
    sheet = tmp / "sheet.tsv"
    sheet.write_text("sample_id\tv1_output_dir\tfastq_r1\tfastq_r2\n" + "".join(rows))
    config = resolve_config(assay="WGS", profile={}, rdb_parameters=RDB,
                            cli_options={"interpretation.mode": "whov3", "species.enabled": "true",
                                         "upstream.filtered_fastq_fallback": fallback, "run.threads": "1"})
    return RunContext(outdir=tmp / "out", assay="WGS", config=config,
                      sheet=read_sample_sheet(sheet, "interpret"), resume=False,
                      engine_tools={"gma-core": "test"},
                      extra={"tool_pins": {"samtools": "1.23", "cutadapt": "5.2"}})


def _pairs(path: Path) -> int:
    with gzip.open(path, "rt") as f:
        return sum(1 for _ in f) // 4


def test_default_none_is_v21(tmp_path) -> None:
    ctx = _setup(tmp_path, "none")
    stage = FilteredFastqStage()
    for s in ("HAS", "BAMONLY", "RAWONLY"):
        assert stage.not_applicable(ctx, s).startswith("upstream.filtered_fastq_fallback none")
        assert filtered_reads(ctx, s)[0].parent.name == "2_Filtered_Fastq"
        assert str(tmp_path / "v1" / s) in str(filtered_reads(ctx, s)[0])  # the v1 path, as v2.1


def test_bad_value_refused(tmp_path) -> None:
    with pytest.raises(ConfigError):
        _setup(tmp_path, "fastq")


@needs_tools
def test_bam_fallback(tmp_path) -> None:
    ctx = _setup(tmp_path, "bam")
    stage = FilteredFastqStage()
    assert stage.not_applicable(ctx, "HAS") == "v1 filtered reads present"
    run_pipeline(ctx, [stage], [], jobs=1)
    out = ctx.outdir
    assert not (out / rel("HAS", "r1")).exists()
    for s in ("BAMONLY", "RAWONLY"):
        src = read_source(out / rel(s, "source"))
        assert src["source"] == "bam" and src["read_pairs"] == "5"  # the secondary record left out
        assert src["note"] == "from the v1 BAM (duplicates removed)"
        assert _pairs(out / rel(s, "r1")) == _pairs(out / rel(s, "r2")) == 5
        assert filtered_reads(ctx, s) == (out / rel(s, "r1"), out / rel(s, "r2"))
    assert filtered_reads(ctx, "HAS")[0] == tmp_path / "v1/HAS/2_Filtered_Fastq/HAS_Filtered_R1.fastq.gz"
    first = (out / rel("BAMONLY", "r1")).read_bytes()
    shutil.rmtree(out)
    run_pipeline(_setup_again(tmp_path, "bam"), [FilteredFastqStage()], [], jobs=1)
    assert (out / rel("BAMONLY", "r1")).read_bytes() == first  # same bytes again


def _setup_again(tmp: Path, fallback: str) -> RunContext:
    config = resolve_config(assay="WGS", profile={}, rdb_parameters=RDB,
                            cli_options={"interpretation.mode": "whov3", "species.enabled": "true",
                                         "upstream.filtered_fastq_fallback": fallback, "run.threads": "1"})
    return RunContext(outdir=tmp / "out", assay="WGS", config=config,
                      sheet=read_sample_sheet(tmp / "sheet.tsv", "interpret"), resume=False,
                      engine_tools={"gma-core": "test"},
                      extra={"tool_pins": {"samtools": "1.23", "cutadapt": "5.2"}})


@needs_tools
def test_refilter_needs_raw_reads(tmp_path) -> None:
    ctx = _setup(tmp_path, "refilter")
    results = run_pipeline(ctx, [FilteredFastqStage()], [], jobs=1)  # each sample completes or not applicable
    out = ctx.outdir
    src = read_source(out / rel("RAWONLY", "source"))
    assert src["source"] == "refilter" and src["read_pairs"] == "7"
    assert src["command"].startswith("cutadapt -a ")
    # no raw reads in the sheet: not replaced, the v2.1 behaviour (PI 12-04 morning 2; was a stage failure)
    assert not (out / rel("BAMONLY", "source")).exists()
    assert any(r.sample == "BAMONLY" and r.status == "not_applicable"
               and "refilter: no raw reads" in r.message for r in results), results



def test_start_of_run_check(tmp_path) -> None:
    """PI 12-04 morning 2: with refilter or bam, a sample without what the setting reads fails before the
    start (interpret, run --from-bam); none keeps v2.1 (no start check)."""
    pytest.importorskip("pysam")
    from gma_core.cli import filtered_fastq_start_check
    ctx = _setup(tmp_path, "refilter")
    # WGS: BAMONLY has no raw reads -> not replaced, v2.1 behaviour (a warning, no start failure)
    assert filtered_fastq_start_check(ctx.sheet, "WGS", ctx.config) is None
    assert FilteredFastqStage().not_applicable(ctx, "BAMONLY").startswith("refilter: no raw reads")
    assert FilteredFastqStage().not_applicable(ctx, "RAWONLY") is None
    v1_r1 = tmp_path / "v1/BAMONLY/2_Filtered_Fastq/BAMONLY_Filtered_R1.fastq.gz"
    assert filtered_reads(ctx, "BAMONLY")[0] == v1_r1
    assert filtered_fastq_start_check(ctx.sheet, "WGS", _setup_again(tmp_path, "bam").config) is None
    (tmp_path / "v1/RAWONLY/4_Aligned_Bams/RAWONLY_dup_removed.bam").unlink()
    check = filtered_fastq_start_check(ctx.sheet, "WGS", _setup_again(tmp_path, "bam").config)
    assert check is not None and check.detail.endswith("1 samples without the v1 BAM (RAWONLY)")
    assert filtered_fastq_start_check(ctx.sheet, "WGS", _setup_again(tmp_path, "none").config) is None
