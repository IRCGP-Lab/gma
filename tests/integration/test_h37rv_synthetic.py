"""Integration: subprocess stages on synthetic reads from an H37Rv region (TASK A-4).

Reads are simulated with a fixed seed from tests/fixtures (public H37Rv
sequence, rpoB region) with one homozygous C>T at region position 2155
(genome 761155, rpoB p.Ser450Leu). The stage runs bwa, samtools and bcftools
through the engine runner. Two runs (threads 1 and 4) must give identical
alignments and calls.
"""

from __future__ import annotations

import gzip
import random
import subprocess
from pathlib import Path

import pytest
from conftest import FIXTURES, require_tools

from gma_core.config import ParamDef, resolve_config
from gma_core.runner import RunContext, Stage, StageExecution, StagePlan, run_stage
from gma_core.samplesheet import read_sample_sheet

pytestmark = pytest.mark.integration

REF = FIXTURES / "h37rv_NC_000962.3_759001-764000.fa"
CONTIG = "H37Rv_759001_764000"
SNP_POS = 2155  # 1-based region coordinate
SEED = 20261120
COMP = str.maketrans("ACGT", "TGCA")


def read_fasta(path: Path) -> str:
    return "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))


def simulate(ref: str, out_dir: Path, n_pairs: int = 1200, read_len: int = 150) -> tuple[Path, Path]:
    rng = random.Random(SEED)
    mutated = ref[: SNP_POS - 1] + "T" + ref[SNP_POS:]
    assert ref[SNP_POS - 1] == "C"
    r1_lines, r2_lines = [], []
    for i in range(n_pairs):
        frag = rng.randint(280, 360)
        start = rng.randint(0, len(mutated) - frag)
        fragment = mutated[start: start + frag]
        r1 = fragment[:read_len]
        r2 = fragment[-read_len:].translate(COMP)[::-1]
        qual = "I" * read_len
        r1_lines += [f"@syn{i}/1", r1, "+", qual]
        r2_lines += [f"@syn{i}/2", r2, "+", qual]
    paths = (out_dir / "syn_R1.fastq.gz", out_dir / "syn_R2.fastq.gz")
    for path, lines in zip(paths, (r1_lines, r2_lines), strict=True):
        with gzip.GzipFile(path, "wb", mtime=0) as handle:
            handle.write(("\n".join(lines) + "\n").encode())
    return paths


class AlignCallStage(Stage):
    name = "align_call"
    version = "1"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        reads = ctx.extra["reads"]
        return StagePlan(
            inputs={"reference": REF, "r1": reads[0], "r2": reads[1]},
            params={"run.threads": ctx.config.value("run.threads")},
            tools={"bwa": "0.7.19", "samtools": "1.23", "bcftools": "1.23"},
            outputs={"bam": f"4_Aligned_Bams/{sample}.bam", "vcf": f"6_Variant_Call/{sample}.vcf"},
        )

    def execute(self, exe: StageExecution) -> None:
        out = exe.ctx.outdir
        t = str(exe.plan.params["run.threads"])
        work = out / "work"
        work.mkdir(parents=True, exist_ok=True)
        (work / "ref.fa").write_text(REF.read_text())
        for d in ("4_Aligned_Bams", "6_Variant_Call"):
            (out / d).mkdir(exist_ok=True)
        r1, r2 = (str(p) for p in (exe.plan.inputs["r1"], exe.plan.inputs["r2"]))
        s = exe.sample
        # relative paths with cwd=outdir keep tool headers independent of the run folder
        exe.run_tool(["bwa", "index", "work/ref.fa"], log_name="bwa_index", cwd=out)
        exe.run_tool(["samtools", "faidx", "work/ref.fa"], log_name="faidx", cwd=out)
        exe.run_tool(["bwa", "mem", "-K", "10000000", "-t", t, "-R", f"@RG\\tID:{s}\\tSM:{s}",
                      "work/ref.fa", r1, r2], log_name="bwa_mem", stdout_output="bam", cwd=out)
        sam = exe.output_path("bam").with_suffix(".sam")
        exe.output_path("bam").rename(sam)
        exe.run_tool(["samtools", "sort", "--no-PG", "-@", t, "-o", f"4_Aligned_Bams/{s}.bam",
                      f"4_Aligned_Bams/{s}.sam"], log_name="sort", cwd=out)
        sam.unlink()
        exe.run_tool(["samtools", "index", f"4_Aligned_Bams/{s}.bam"], log_name="index", cwd=out)
        exe.run_tool(["bcftools", "mpileup", "--no-version", "-a", "FORMAT/AD,FORMAT/ADF,FORMAT/ADR",
                      "-f", "work/ref.fa", "-Ob", "-o", "work/pileup.bcf", f"4_Aligned_Bams/{s}.bam"],
                     log_name="mpileup", cwd=out)
        exe.run_tool(["bcftools", "call", "--no-version", "-mv", "--ploidy", "1", "-Ov",
                      "-o", f"6_Variant_Call/{s}.vcf", "work/pileup.bcf"], log_name="call", cwd=out)


def make_ctx(root: Path, reads: tuple[Path, Path], threads: int) -> RunContext:
    sheet = root / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nSYN1\t{root}\n")
    rdb = [(ParamDef("interpretation.mode", "str", None, "", "t", True), "whov3")]
    cfg = resolve_config(assay="WGS", profile={}, rdb_parameters=rdb,
                         cli_options={"run.threads": str(threads)})
    return RunContext(outdir=root / "out", assay="WGS", config=cfg,
                      sheet=read_sample_sheet(sheet, "interpret"), resume=False,
                      engine_tools={"gma-core": "test"}, extra={"reads": reads})


def records(bam: Path) -> str:
    """SAM text without @PG lines (bwa records its command line, including -t, in @PG)."""
    text = subprocess.run(["samtools", "view", "--no-PG", "-h", str(bam)], capture_output=True,
                          text=True, check=True).stdout
    return "".join(line for line in text.splitlines(keepends=True) if not line.startswith("@PG"))


def test_two_runs_identical_and_snp_called(tmp_path: Path) -> None:
    require_tools("bwa", "samtools", "bcftools")
    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    reads = simulate(read_fasta(REF), reads_dir)
    reads_again = simulate(read_fasta(REF), tmp_path)
    assert reads[0].read_bytes() == reads_again[0].read_bytes()  # fixed seed

    results = []
    for name, threads in (("run1", 1), ("run2", 4)):
        root = tmp_path / name
        root.mkdir()
        ctx = make_ctx(root, reads, threads)
        assert run_stage(ctx, AlignCallStage(), "SYN1").status == "executed"
        results.append(ctx)
    a, b = (ctx.outdir for ctx in results)
    assert records(a / "4_Aligned_Bams/SYN1.bam") == records(b / "4_Aligned_Bams/SYN1.bam")
    vcf_a = (a / "6_Variant_Call/SYN1.vcf").read_text()
    assert vcf_a == (b / "6_Variant_Call/SYN1.vcf").read_text()
    calls = [line.split("\t") for line in vcf_a.splitlines() if not line.startswith("#")]
    assert [(c[0], c[1], c[3], c[4]) for c in calls] == [(CONTIG, str(SNP_POS), "C", "T")]
    fmt = dict(zip(calls[0][8].split(":"), calls[0][9].split(":"), strict=True))
    ref_n, alt_n = (int(x) for x in fmt["AD"].split(","))
    assert ref_n == 0 and alt_n >= 30
