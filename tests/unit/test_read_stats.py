"""v2.2 item 24 (spec v2.6 8; PI 12-03 night (가)): the seven read and base QC columns (read_stats stage).

Synthetic v1 folders and raw reads; the stage runs through the runner. Exact counts: integer bp, percentages
with two decimals from the integers; a value that cannot be filled is N/A with its reason.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest
from conftest import write_fastqc

from gma_core.config import ParamDef, resolve_config
from gma_core.errors import InputError
from gma_core.interpret import read_stats as rs
from gma_core.interpret.species import read_kv
from gma_core.runner import RunContext, run_pipeline
from gma_core.samplesheet import read_sample_sheet

RDB = [(ParamDef("interpretation.mode", "str", None, "", "gma_rdb:test", True,
                 choices=("whov3", "whov3_tbp_lit")), "whov3")]
# R1 reads: 100 bases, 70 with quality >= 30 ('?' = Q30 counts, '>' = Q29 does not); R2 reads: 80 bases, 60
Q1 = "?" * 40 + ">" * 30 + "I" * 30
Q2 = "5" * 20 + "I" * 60
MARKDUP = ("COMMAND: samtools markdup -@ 16 -r -f x.out in.bam out.bam\nREAD: 2386180\nWRITTEN: 2383572\n"
           "EXCLUDED: 18805\nEXAMINED: 2367375\nPAIRED: 2366578\nSINGLE: 797\nDUPLICATE PAIR: 2318\n"
           "DUPLICATE SINGLE: 290\nDUPLICATE PAIR OPTICAL: 0\nDUPLICATE TOTAL: 2608\n")
KREPORT = (" 25.00\t25\t25\t0\t0\tU\t0\tunclassified\n 75.00\t75\t0\t1000\t50\tR\t1\troot\n"
           " 75.00\t75\t75\t900\t40\tS\t1773\t  Mycobacterium tuberculosis\n")


def _fastq(path: Path, n: int, qual: str, *, newline_at_end: bool = True) -> None:
    text = "".join(f"@r{i} x\n{'ACGT' * (len(qual) // 4)}\n+\n{qual}\n" for i in range(n))
    with gzip.open(path, "wt") as f:
        f.write(text if newline_at_end else text[:-1])


def _seqkit(path: Path, fastq: str, n: int, bases: int) -> None:
    path.write_text("file  format  type  num_seqs  sum_len  min_len  avg_len  max_len\n"
                    f"{fastq}  FASTQ  DNA  {n:,}  {bases:,}  80  90.0  100\n")


def _v1(tmp: Path, s: str, *, logs: bool = True, filtered: int | None = 3, markdup: bool = True,
        kreport: bool = True, raw_reads: int = 4, filtered_fastqc: int = 3) -> Path:
    root = tmp / "v1" / s
    for name, n in (("R1", raw_reads), ("R2", raw_reads), ("Filtered_R1", filtered_fastqc),
                    ("Filtered_R2", filtered_fastqc)):
        write_fastqc(root / "3_fastqc" / f"{s}_{name}_fastqc" / "fastqc_data.txt", {20: 1, 35: n - 1})
    if logs:
        (root / "1_fastq_validate").mkdir(parents=True)
        for r, length in ((1, 100), (2, 80)):
            _seqkit(root / "1_fastq_validate" / f"{s}_R{r}.log", f"/raw dir/x_{r}.fastq.gz", raw_reads,
                    length * raw_reads)
    if filtered is not None:
        (root / "2_Filtered_Fastq").mkdir(parents=True)
        _fastq(root / "2_Filtered_Fastq" / f"{s}_Filtered_R1.fastq.gz", filtered, Q1)
        _fastq(root / "2_Filtered_Fastq" / f"{s}_Filtered_R2.fastq.gz", filtered, Q2, newline_at_end=False)
    if markdup:
        (root / "4_Aligned_Bams").mkdir(parents=True)
        (root / "4_Aligned_Bams" / f"{s}_dup_removed.out").write_text(MARKDUP)
    if kreport:
        (root / "8_Kraken2").mkdir(parents=True)
        (root / "8_Kraken2" / f"{s}.kreport").write_text(KREPORT)
    return root


def _ctx(tmp: Path, rows: list[str], assay: str = "WGS", extra: dict | None = None,
         kind: str = "interpret") -> RunContext:
    """kind interpret: columns sample_id, v1_output_dir, fastq_r1, fastq_r2; batch: sample_id, v1_output_dir,
    bam."""
    tmp.mkdir(parents=True, exist_ok=True)
    sheet = tmp / "sheet.tsv"
    head = "sample_id\tv1_output_dir\t" + ("fastq_r1\tfastq_r2\n" if kind == "interpret" else "bam\n")
    sheet.write_text(head + "".join(rows))
    config = resolve_config(assay=assay, profile={}, rdb_parameters=RDB,
                            cli_options={"interpretation.mode": "whov3", "run.threads": "1"})
    return RunContext(outdir=tmp / "out", assay=assay, config=config,
                      sheet=read_sample_sheet(sheet, kind), resume=False,
                      engine_tools={"gma-core": "test"}, extra=extra or {})


def _stats(ctx: RunContext, sample: str) -> dict[str, str]:
    return read_kv(ctx.outdir / rs.stats_rel(sample), rs.FIELDS)


def test_fastq_counts_exact_and_chunked(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    p = tmp_path / "a.fastq.gz"
    _fastq(p, 7, Q1, newline_at_end=False)
    assert rs.fastq_counts(p) == rs.FastqCounts(7, 700, 490)
    monkeypatch.setattr(rs, "CHUNK_BYTES", 50)  # reads split across chunks: same counts
    assert rs.fastq_counts(p) == rs.FastqCounts(7, 700, 490)
    empty = tmp_path / "e.fastq.gz"
    _fastq(empty, 0, Q1)
    assert rs.fastq_counts(empty) == rs.FastqCounts(0, 0, 0)


@pytest.mark.parametrize("text, what", [
    ("@r\nACGT\n+\nIIII\n@r2\nACGT\n+\n", "truncated"),
    ("@r\nACGT\n+\nIII\n", "lengths"),
    ("r\nACGT\n+\nIIII\n", "header"),
    ("@r\nACGT\n-\nIIII\n", "header"),
    ("@r\nACGT\n+\nII I\n", "quality"),
])
def test_fastq_counts_refuses_malformed(tmp_path: Path, text: str, what: str) -> None:
    p = tmp_path / "bad.fastq.gz"
    with gzip.open(p, "wt") as f:
        f.write(text)
    with pytest.raises(InputError, match=what):
        rs.fastq_counts(p)
    p.write_bytes(b"not gzip")
    with pytest.raises(InputError, match="cannot read FASTQ"):
        rs.fastq_counts(p)


def test_readers(tmp_path: Path) -> None:
    log = tmp_path / "s.log"
    _seqkit(log, "/a b/x_1.fastq.gz", 1189848, 336554684)
    assert rs.seqkit_log(log) == (1189848, 336554684)
    log.write_text("file format type num_seqs\nx FASTQ DNA 1\n")
    with pytest.raises(InputError, match="columns"):
        rs.seqkit_log(log)
    md = tmp_path / "m.out"
    md.write_text(MARKDUP)
    assert rs.markdup_stats(md)["DUPLICATE PAIR"] == 2318 and rs.markdup_stats(md)["PAIRED"] == 2366578
    md.write_text("READ: 10\n")
    with pytest.raises(InputError, match="PAIRED"):
        rs.markdup_stats(md)
    k = tmp_path / "k.kreport"
    k.write_text(KREPORT)
    assert rs.kraken_counts(k) == (75, 25)
    k.write_text("100.00\t9\t0\tR\t1\troot\n")  # 6 columns, no unclassified line
    assert rs.kraken_counts(k) == (9, 0)
    assert rs.percent(2318, 2366578) == "0.10" and rs.percent(1, 8) == "12.50" and rs.percent(0, 0) == "-"


def test_interpret_values_and_reasons(tmp_path: Path) -> None:
    full = _v1(tmp_path, "FULL")
    bare = _v1(tmp_path, "BARE", logs=False, filtered=None, markdup=False, kreport=False)
    odd = _v1(tmp_path, "ODD", filtered=2, raw_reads=5)  # FastQC 3 filtered reads, seqkit 5 raw reads
    for log in ("R1", "R2"):  # seqkit says 6 reads: differs from FastQC (5)
        _seqkit(odd / "1_fastq_validate" / f"ODD_{log}.log", "x", 6, 600)
    other_bam = tmp_path / "other.bam"
    other_bam.write_bytes(b"")
    ctx = _ctx(tmp_path, [f"FULL\t{full}\t\n", f"BARE\t{bare}\t\n", f"ODD\t{odd}\t{other_bam}\n"],
               kind="batch")
    run_pipeline(ctx, [rs.ReadStatsStage()], [], jobs=1)
    f = _stats(ctx, "FULL")
    assert f["Total_bases_raw"] == "720"  # seqkit sum_len 400 + 320
    assert f["Total_bases_filtered"] == "540" and f["filtered_q30_bases"] == "390"  # 3 x 100 + 3 x 80
    assert f["Q30_bases_rate_filtered"] == "72.22"  # 390 / 540
    assert f["Duplicated_reads"] == "2318" and f["Duplication_rate"] == "0.10"  # v1 formula, no x2
    assert f["Classified_rate"] == "75.00"
    assert f["Q30_bases_rate_raw"] == "N/A" and f["na_reasons"] == f"Q30_bases_rate_raw: {rs.NO_RAW_READS}"
    b = _stats(ctx, "BARE")
    assert all(b[c] == "N/A" for c in rs.READ_STATS_COLUMNS)
    assert b["na_reasons"] == " | ".join([
        f"Classified_rate: {rs.NO_KREPORT}", f"Total_bases_raw: {rs.NO_SEQKIT}",
        f"Q30_bases_rate_raw: {rs.NO_RAW_READS}", f"Total_bases_filtered: {rs.NO_FILTERED}",
        f"Q30_bases_rate_filtered: {rs.NO_FILTERED}", f"Duplicated_reads: {rs.NO_MARKDUP}",
        f"Duplication_rate: {rs.NO_MARKDUP}"])
    o = _stats(ctx, "ODD")
    assert o["Total_bases_raw"] == o["Total_bases_filtered"] == o["Duplicated_reads"] == "N/A"
    assert "Total_bases_raw: seqkit raw reads 12 differ from FastQC 10" in o["na_reasons"]
    assert "Total_bases_filtered: filtered FASTQ reads 4 differ from FastQC 6" in o["na_reasons"]
    assert f"Duplication_rate: {rs.OTHER_BAM}" in o["na_reasons"]
    assert o["Classified_rate"] == "75.00"


def test_run_raw_reads_and_amp(tmp_path: Path) -> None:
    root = _v1(tmp_path, "RUN")
    raw = [tmp_path / f"raw_{r}.fastq.gz" for r in (1, 2)]
    _fastq(raw[0], 4, Q1)
    _fastq(raw[1], 4, "?" * 80)
    ctx = _ctx(tmp_path, [f"RUN\t{root}\t{raw[0]}\t{raw[1]}\n"], extra={"upstream_run": True})
    run_pipeline(ctx, [rs.ReadStatsStage()], [], jobs=1)
    r = _stats(ctx, "RUN")
    assert (r["raw_reads_scan"], r["raw_bases_scan"], r["raw_q30_bases"]) == ("8", "720", "600")
    assert r["Q30_bases_rate_raw"] == "83.33" and r["Total_bases_raw"] == "720" and r["na_reasons"] == "-"
    amp = _ctx(tmp_path / "amp", [f"RUN\t{root}\t\t\n"], assay="Amp")
    run_pipeline(amp, [rs.ReadStatsStage()], [], jobs=1)
    a = _stats(amp, "RUN")
    assert a["Duplicated_reads"] == "N/A" and f"Duplicated_reads: {rs.AMP_NO_MARKDUP}" in a["na_reasons"]
    frm = _ctx(tmp_path / "frombam", [f"RUN\t{root}\t{raw[0]}\t{raw[1]}\n"],
               extra={"upstream_run": True, "upstream_from_bam": True})
    run_pipeline(frm, [rs.ReadStatsStage()], [], jobs=1)
    assert _stats(frm, "RUN")["Q30_bases_rate_raw"] == "N/A"  # run --from-bam: no raw reads
