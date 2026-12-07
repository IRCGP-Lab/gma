"""Upstream stages of run: FASTQ to the v1-layout BAM, QC files and final VCF (§92 D1-D24).

The stages write inside the run folder in the v1 output layout and with the v1 file names, so that the
interpretation stages read the run folder as a v1 output folder (sample name = sample_id):
    fastq_check  gzip -t, seqkit stats -j T; R1 and R2 read counts must agree (D23)  1_fastq_validate/
    trim         cutadapt 5.2 with the assay adapters, -q 20 (or --nextseq-trim=20), -m      2_Filtered_Fastq/
    fastqc       FastQC 0.12.1 --extract -t 4 on the raw (named <s>_R1 / <s>_R2) and filtered reads in
                 one call (D9); per-base G > 60 % in the raw reads -> poly-G warning (E1, log and
                 1_fastq_validate/<s>.poly_g.tsv) unless the read names show a four-colour
                 instrument (v2.1 E6; poly_g_assessment)                                         3_fastqc/
    kraken       Kraken2 2.17.1 (--memory-mapping by kraken2.memory_mapping), then Bracken S and S1 (v1
                 options, engine kraken.py); a Bracken failure leaves the report only (v1: not critical);
                 the read-level output <s>.kraken is read by the WGS species second round       8_Kraken2/
    align        (MTBC gate passed) bwa mem -K 160000000 -M -R <RG> -t T | samtools sort -n | fixmate -m |
                 sort | markdup -r (Amp: no markdup) | index; pipes, --no-PG, -m 768M, -T <run tmp>; the final
                 header carries one v2 @PG line (no path, no thread count; D1-D3)              4_Aligned_Bams/
    align_qc     samtools stats -@ T -r REF (+ -t <assay QC BED> for Hyb / Amp), samtools depth -aa -H
                 (whole genome; Hyb / Amp the QC BED) summarised by the v1 awk program (header line in the
                 denominator, '%.6g'; D13, D14), MAPQ mean of every record                       5_QC/
    spikein      (Hyb / Amp) bwa mem -K ... Spike_In.fa | samtools view -u | sort; depth -aa -b SpikeIn.bed
                 -H; mean depth per spike-in contig (v1 awk); the spike-in BAM is not kept (D16)  5_QC/
    call         the v1 calling block (variants.recall port) over the whole reference: mpileup, call -v -c,
                 high-confidence filter, adjacent SNVs merged, call -A -c, alt reads >= 4 inside
                 WHODR_v2.bed and not overlapping a high-confidence record, first record per position,
                 final filter -> <s>_filtered.vcf with a fixed header (D5: the v1 path, two pileups)
                                                                                                6_Variant_Call/
    run_cleanup  (batch, last; after the batch tables) intermediate files by --keep-intermediates
                 (D12): audit (default) removes the filtered FASTQ, the FastQC zip files, the
                 Kraken2 read-level output and tmp/; minimal also the BAM and its index; all only tmp/
                 (the work folders of align_qc, spikein and call are then kept in intermediates/:
                 calling-block VCFs, pileup BCF, spike-in BAM). Every removed file is
                 recorded first (path, size, SHA-256, level) in provenance/cleanup/run_cleanup.tsv; a run
                 with a failed sample stage removes nothing (batch stages do not run).
Spoligotyping (SpoTyping 2.1, WGS and Hyb) runs in its fixed environment (pins.toml [environments.spotyping]).
BAM entry (run --from-bam): align and spikein are skipped; align_qc and call read the given BAM and write
the run folder; species, FastQC and spike-in values are read from the v1 output folder.
"""

from __future__ import annotations

import csv
import hashlib
import logging
import shlex
import shutil
from dataclasses import dataclass
from pathlib import Path

from ..errors import InputError, ToolError
from ..kraken import bracken_argv, kraken2_argv
from ..runner import RunContext, Stage, StageExecution, StagePlan
from ..variants import recall as rc

LOG = logging.getLogger(__name__)
BWA_K = 160000000  # D1: fixed, not user-overridable (H1, upstream_h1_precheck_v1)
SORT_MEM = "768M"  # samtools sort default per thread, written out (D3)
FASTQC_THREADS = 4  # D9
POLY_G_PERCENT = 60.0
BWA_INDEX = ("amb", "ann", "bwt", "pac", "sa")
TRUSEQ = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")
NEXTERA = ("CTGTCTCTTATACACATCT", "CTGTCTCTTATACACATCT")


@dataclass(frozen=True)
class AssayUpstream:
    adapters: tuple[str, str]
    min_length: int
    read_group: str  # '{s}' is the sample name
    markdup: bool
    qc_bed: str | None  # pin name of the v1 QC BED (target stats and depth); None: whole genome
    spikein_bed: str | None
    spikein_read_group: str | None
    block: rc.Block


# v1 launcher values (gmawgs v1.1.7, gmahyb v1.0.0, gmaamp v1.0.3)
ASSAYS = {
    "WGS": AssayUpstream(
        TRUSEQ,
        50,
        "@RG\\tID:WGS\\tLB:TruSeq\\tSM:{s}\\tPL:NextSeq\\tPI:300",
        True,
        None,
        None,
        None,
        rc.Block(8000, 30, 30, 30, "0.01"),
    ),
    "Hyb": AssayUpstream(
        TRUSEQ,
        50,
        "@RG\\tID:MycoChase\\tLB:MycoChaseHyb\\tSM:{s}\\tPL:MiSeq\\tPI:300",
        True,
        "design:hyb_capture",
        "spikein_bed_hyb",
        "@RG\\tID:MycoChase\\tLB:MycoChaseHyb\\tSM:{s}\\tPL:MiSeq\\tPI:300",
        rc.Block(8000, 100, 50, 20, "0.1"),
    ),
    "Amp": AssayUpstream(
        NEXTERA,
        150,
        "@RG\\tID:MycoChase\\tLB:MycoChase_Amp\\tSM:{s}\\tPL:MiSeq\\tPI:600",
        False,
        "amp_v1_bed",
        "spikein_bed_amp",
        "@RG\\tID:MycoChase\\tLB:MycoChaseAmp\\tSM:{s}\\tPL:MiSeq\\tPI:600",
        rc.Block(100000, 30, 50, 50, "0.03"),
    ),
}
# v1 awk of the depth summary (5_QC/<s>.depth.*): the 'samtools depth -H' header line counts in NR (D14)
DEPTH_AWK = (
    "{sum += $3; if ($3 >= 1) cov1++; if ($3 >= 50) cov50++; if ($3 >= 100) cov100++} "
    "END {if (NR > 0) {print sum / NR; print (cov1 / NR) * 100; print (cov50 / NR) * 100; "
    "print (cov100 / NR) * 100} else {print 0; print 0; print 0; print 0}}"
)
MAPQ_AWK = "{sum+=$5} END { if (NR>0) print sum/NR; else print 0 }"
SPIKEIN_AWK = '{if($1=="spikein_%d") {c++; s+=$3}} END {if(c>0) print s/c; else print 0}'
C_ENV = {"LC_ALL": "C", "LANG": "C", "LC_NUMERIC": "C"}


def rel(sample: str, kind: str) -> str:
    return {
        "r1_log": f"1_fastq_validate/{sample}_R1.log",
        "r2_log": f"1_fastq_validate/{sample}_R2.log",
        "poly_g": f"1_fastq_validate/{sample}.poly_g.tsv",
        "filt_r1": f"2_Filtered_Fastq/{sample}_Filtered_R1.fastq.gz",
        "filt_r2": f"2_Filtered_Fastq/{sample}_Filtered_R2.fastq.gz",
        "kreport": f"8_Kraken2/{sample}.kreport",
        "kraken_reads": f"8_Kraken2/{sample}.kraken",
        "bracken_status": f"8_Kraken2/{sample}.bracken_status.tsv",
        "bam": f"4_Aligned_Bams/{sample}_dup_removed.bam",
        "bai": f"4_Aligned_Bams/{sample}_dup_removed.bam.bai",
        "markdup": f"4_Aligned_Bams/{sample}_dup_removed.out",
        "whole_stats": f"5_QC/{sample}_dup_removed.whole.stats",
        "target_stats": f"5_QC/{sample}_dup_removed.target.stats",
        "depth_average": f"5_QC/{sample}.depth.average",
        "depth_001X": f"5_QC/{sample}.depth.001X",
        "depth_050X": f"5_QC/{sample}.depth.050X",
        "depth_100X": f"5_QC/{sample}.depth.100X",
        "mapq": f"5_QC/{sample}.MAPQ",
        "vcf": f"6_Variant_Call/{sample}_filtered.vcf",
    }[kind]


def fastqc_names(sample: str) -> list[str]:
    return [f"{sample}_R1", f"{sample}_R2", f"{sample}_Filtered_R1", f"{sample}_Filtered_R2"]


def _assay(ctx: RunContext) -> AssayUpstream:
    return ASSAYS[ctx.assay]


def _fastq(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    row = ctx.row(sample)
    return Path(row.fields["fastq_r1"]), Path(row.fields["fastq_r2"])


def _keep(ctx: RunContext) -> str:
    return str(ctx.extra.get("keep_intermediates", "audit"))


def _work(exe: StageExecution, name: str) -> Path:
    work = exe.ctx.outdir / "tmp" / f"{exe.sample}.{name}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    return work


def _nov(argv: list) -> list:
    """bcftools <command> --no-version: no version, command line (paths, threads) or date in the header of
    the files kept by --keep-intermediates all (determinism gate N4); records are unchanged."""
    return [argv[0], argv[1], "--no-version", *argv[2:]]


def _finish(exe: StageExecution, work: Path) -> None:
    """Remove a stage work folder; with --keep-intermediates all keep it in intermediates/ (for example
    calling block VCFs, pileup BCF, spike-in BAM)."""
    if _keep(exe.ctx) == "all":
        dest = exe.ctx.outdir / "intermediates" / work.name
        shutil.rmtree(dest, ignore_errors=True)
        dest.parent.mkdir(parents=True, exist_ok=True)
        work.rename(dest)
    else:
        shutil.rmtree(work)


def _bash(exe: StageExecution, script: str, log_name: str) -> None:
    env = {**_tool_env(exe), **C_ENV}
    exe.run_tool(["bash", "-o", "pipefail", "-c", script], log_name=log_name, env=env)


def _tool_env(exe: StageExecution) -> dict[str, str]:
    from ..runner import tool_env

    return tool_env(int(exe.ctx.config.value("run.threads")))


def _q(x: object) -> str:
    return shlex.quote(str(x))


def _gate(ctx: RunContext, sample: str | None) -> str | None:
    """Stages after the MTBC gate run for gate-passed samples and for v2.1 H1 competitive candidates (PI
    11-30: their tier needs the alignment, whatever the gate; interpret.species H1_CANDIDATE)."""
    from ..interpret.stages import _gate_reason

    return _gate_reason(ctx, sample, candidates=True)


def _from_bam(ctx: RunContext) -> bool:
    return bool(ctx.extra.get("upstream_from_bam"))


def _aligned(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    from ..interpret import v1files

    return v1files.V1Layout.from_row(ctx.row(sample)).aligned_bam()


def _reference(ctx: RunContext) -> Path:
    return ctx.extra["reference"].fasta


def _upstream(ctx: RunContext) -> dict[str, Path]:
    return ctx.extra["upstream_files"]


# ---------------------------------------------------------------------------------------------------------
class FastqCheckStage(Stage):
    name = "fastq_check"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        r1, r2 = _fastq(ctx, sample)
        return StagePlan(
            inputs={"r1": r1, "r2": r2},
            params={"threads": ctx.config.value("run.threads")},
            tools={t: ctx.extra["tool_pins"][t] for t in ("seqkit",)},
            outputs={"r1_log": rel(sample, "r1_log"), "r2_log": rel(sample, "r2_log")},
        )

    def execute(self, exe: StageExecution) -> None:
        counts = []
        for k in ("r1", "r2"):
            exe.run_tool(["gzip", "-t", exe.plan.inputs[k]], log_name=f"gzip_{k}")
            exe.run_tool(
                ["seqkit", "stats", "-j", str(exe.plan.params["threads"]), exe.plan.inputs[k]],
                log_name=f"seqkit_{k}",
                stdout_output=f"{k}_log",
            )
            lines = exe.output_path(f"{k}_log").read_text(encoding="utf-8").splitlines()
            fields = lines[1].split()
            counts.append(int(fields[3].replace(",", "")))
        if counts[0] != counts[1]:  # D23
            raise InputError(f"{exe.sample}: R1 and R2 read counts differ ({counts[0]} vs {counts[1]})")


def trim_params(ctx: RunContext) -> dict:
    """The trim settings of the assay (D4, D21); also the refilter of interpret (v2.2 registration 3.6)."""
    a = _assay(ctx)
    return {
        "adapter_r1": ctx.config.value("upstream.adapter_r1") or a.adapters[0],
        "adapter_r2": ctx.config.value("upstream.adapter_r2") or a.adapters[1],
        "min_length": int(ctx.config.value("upstream.min_length") or a.min_length),
        "nextseq_trim": bool(ctx.config.value("upstream.nextseq_trim")),
        "threads": ctx.config.value("run.threads"),
    }


def trim_argv(p: dict, r1: Path, r2: Path, out1: Path, out2: Path) -> list:
    trim = ["--nextseq-trim=20"] if p["nextseq_trim"] else ["-q", "20"]
    return ["cutadapt", "-a", p["adapter_r1"], "-A", p["adapter_r2"], *trim, "-m", str(p["min_length"]),
            "-j", str(p["threads"]), "-o", out1, "-p", out2, r1, r2]


class TrimStage(Stage):
    name = "trim"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        r1, r2 = _fastq(ctx, sample)
        return StagePlan(
            inputs={"r1": r1, "r2": r2},
            params=trim_params(ctx),
            tools={"cutadapt": ctx.extra["tool_pins"]["cutadapt"]},
            outputs={"filt_r1": rel(sample, "filt_r1"), "filt_r2": rel(sample, "filt_r2")},
        )

    def execute(self, exe: StageExecution) -> None:
        exe.run_tool(trim_argv(exe.plan.params, exe.plan.inputs["r1"], exe.plan.inputs["r2"],
                               exe.output_path("filt_r1"), exe.output_path("filt_r2")), log_name="cutadapt")


class FastqcStage(Stage):
    name = "fastqc"
    version = "2"  # 2: poly-G note by the instrument chemistry of the read names (v2.1 E6)
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        r1, r2 = _fastq(ctx, sample)
        inputs = {
            "r1": r1,
            "r2": r2,
            "filt_r1": ctx.path(rel(sample, "filt_r1")),
            "filt_r2": ctx.path(rel(sample, "filt_r2")),
        }
        outputs = {}
        for n in fastqc_names(sample):
            for f in ("fastqc_data.txt", "summary.txt", "fastqc_report.html"):
                outputs[f"{n}/{f}"] = f"3_fastqc/{n}_fastqc/{f}"
            outputs[f"{n}.html"] = f"3_fastqc/{n}_fastqc.html"
            outputs[f"{n}.zip"] = f"3_fastqc/{n}_fastqc.zip"  # removed by run_cleanup unless 'all' (D9)
        outputs["poly_g"] = rel(sample, "poly_g")
        return StagePlan(
            inputs=inputs,
            params={"threads": FASTQC_THREADS},
            tools={"fastqc": ctx.extra["tool_pins"]["fastqc"]},
            outputs=outputs,
        )

    def execute(self, exe: StageExecution) -> None:
        s = exe.sample
        work = _work(exe, "fastqc")
        links = []
        for k, n in (("r1", f"{s}_R1"), ("r2", f"{s}_R2")):
            link = work / f"{n}.fastq.gz"
            link.symlink_to(exe.plan.inputs[k])
            links.append(link)
        out = exe.ctx.path("3_fastqc")
        out.mkdir(parents=True, exist_ok=True)
        from ..runner import tool_env

        env = tool_env(FASTQC_THREADS)
        exe.run_tool(
            [
                "fastqc",
                "--extract",
                "-t",
                str(FASTQC_THREADS),
                "-o",
                out,
                *links,
                exe.plan.inputs["filt_r1"],
                exe.plan.inputs["filt_r2"],
            ],
            log_name="fastqc",
            env=env,
        )
        inst = instrument_of(first_read_name(exe.plan.inputs["r1"]))
        g_by_read = [(n, per_base_g_max(exe.output_path(f"{n}/fastqc_data.txt")))
                     for n in fastqc_names(s)[:2]]
        rows, notes = poly_g_assessment(g_by_read, inst)
        for note in notes:
            LOG.warning("%s: %s", s, note)
        exe.write_output("poly_g", "\n".join(rows) + "\n")
        shutil.rmtree(work)


# v2.1 E6 (PI 11-29): poly-G tails come from two-colour chemistry (no signal reads as G). The instrument is
# taken from the Illumina read name (@<instrument>:<run>:<flow cell>:...; also the second word of a renamed
# SRA read); the ID prefix gives the chemistry. A four-colour instrument gets no poly-G warning (high per-base
# G there is low base diversity, e.g. amplicons); an unknown instrument gets a neutral text.
INSTRUMENT_PREFIXES = (  # longest prefix first
    ("FS", "iSeq 100", "two-colour"), ("LH", "NovaSeq X", "two-colour"), ("MN", "MiniSeq", "two-colour"),
    ("NB", "NextSeq 500/550", "two-colour"), ("NS", "NextSeq 500/550", "two-colour"),
    ("VH", "NextSeq 1000/2000", "two-colour"), ("VL", "NextSeq 1000/2000", "two-colour"),
    ("SN", "HiSeq 2000/2500", "four-colour"), ("A", "NovaSeq 6000", "two-colour"),
    ("M", "MiSeq", "four-colour"), ("D", "HiSeq 2500", "four-colour"),
    ("C", "HiSeq 1500/2500", "four-colour"), ("E", "HiSeq X", "four-colour"),
    ("J", "HiSeq 3000", "four-colour"), ("K", "HiSeq 4000", "four-colour"),
)


@dataclass(frozen=True)
class Instrument:
    id: str  # instrument ID from the read name, '-' when not found
    model: str
    chemistry: str  # two-colour / four-colour / unknown


def first_read_name(fastq: Path) -> str:
    import gzip

    opener = gzip.open if str(fastq).endswith(".gz") else open
    try:
        with opener(fastq, "rt", encoding="utf-8", errors="replace") as h:
            return h.readline().strip()
    except (OSError, EOFError):
        return ""


def instrument_of(read_name: str) -> Instrument:
    import re

    for word in read_name.lstrip("@").split()[:2]:
        m = re.match(r"^([A-Z]{1,2})(\d{3,})(?::|$)", word)
        if m and ":" in word:
            for prefix, model, chem in INSTRUMENT_PREFIXES:
                if m.group(1) == prefix:
                    return Instrument(m.group(1) + m.group(2), model, chem)
    return Instrument("-", "unknown", "unknown")


def poly_g_assessment(g_by_read: list[tuple[str, float]], inst: Instrument
                      ) -> tuple[list[str], list[str]]:
    """poly_g.tsv rows and log notes: warning when a position has G above POLY_G_PERCENT in the raw reads of
    a two-colour or unknown instrument (v1 rule: any position above 60 %)."""
    rows = ["read\tmax_per_base_G_percent\tpoly_g_warning\tinstrument\tchemistry"]
    notes = []
    for n, g in g_by_read:
        high = g > POLY_G_PERCENT
        warn = high and inst.chemistry != "four-colour"
        if warn and inst.chemistry == "two-colour":
            notes.append(f"possible poly-G in {n} (per-base G {g:.1f}% > {POLY_G_PERCENT:g}%; two-colour "
                         f"instrument {inst.model}); consider upstream.nextseq_trim")
        elif warn:
            notes.append(f"high per-base G in {n} ({g:.1f}% > {POLY_G_PERCENT:g}%): poly-G of a two-colour "
                         "instrument or low base diversity (e.g. amplicons); instrument not found in the "
                         "read names")
        elif high:
            notes.append(f"high per-base G in {n} ({g:.1f}% > {POLY_G_PERCENT:g}%) from a four-colour "
                         f"instrument ({inst.model}): low base diversity, not poly-G")
        rows.append(f"{n}\t{g:.2f}\t{'yes' if warn else 'no'}\t{inst.id}\t{inst.chemistry}")
    return rows, notes


def per_base_g_max(fastqc_data: Path) -> float:
    """Largest G % of the 'Per base sequence content' module (v1: warning when a position is above 60)."""
    best, inside = 0.0, False
    for line in fastqc_data.read_text(encoding="utf-8").splitlines():
        if line.startswith(">>Per base sequence content"):
            inside = True
            continue
        if line.startswith(">>END_MODULE"):
            inside = False
        elif inside and not line.startswith("#"):
            best = max(best, float(line.split("\t")[1]))
    return best


class KrakenStage(Stage):
    name = "kraken"
    version = "1"
    scope = "sample"
    resource_class = "kraken2"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        db = ctx.extra["kraken2_db"]
        inputs = {
            "filt_r1": ctx.path(rel(sample, "filt_r1")),
            "filt_r2": ctx.path(rel(sample, "filt_r2")),
            **{
                f"db_{f.name}": db.path / f.name
                for f in db.pin.files
                if f.name.endswith(("opts.k2d", "taxo.k2d"))
            },
        }
        params = {
            "db": db.pin.database,
            "db_files": {f.name: f.sha256 for f in db.pin.files},
            "memory_mapping": bool(ctx.config.value("kraken2.memory_mapping")),
            "bracken_threshold": int(ctx.config.value("species.bracken_threshold")),
            "threads": ctx.config.value("run.threads"),
        }
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("kraken2", "bracken")},
            outputs={
                "kreport": rel(sample, "kreport"),
                "kraken_reads": rel(sample, "kraken_reads"),
                "bracken_status": rel(sample, "bracken_status"),
            },
        )

    def execute(self, exe: StageExecution) -> None:
        p, s = exe.plan.params, exe.sample
        db = exe.ctx.extra["kraken2_db"].path
        exe.run_tool(
            kraken2_argv(
                db,
                int(p["threads"]),
                exe.plan.inputs["filt_r1"],
                exe.plan.inputs["filt_r2"],
                exe.output_path("kreport"),
                exe.output_path("kraken_reads"),
                p["memory_mapping"],
            ),
            log_name="kraken2",
        )
        rows = ["level\tstatus\tfile"]
        for level in ("S", "S1"):
            out = exe.ctx.path(f"8_Kraken2/{s}.{level}.braken")
            try:
                exe.run_tool(
                    bracken_argv(db, exe.output_path("kreport"), out, level, p["bracken_threshold"]),
                    log_name=f"bracken_{level}",
                )
                rows.append(f"{level}\tok\t{out.name}")
            except ToolError:  # v1: Bracken is not critical (the report stays; species: not determined)
                out.unlink(missing_ok=True)
                rows.append(f"{level}\tfailed\t-")
        exe.write_output("bracken_status", "\n".join(rows) + "\n")


class AlignStage(Stage):
    name = "align"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if _from_bam(ctx):
            return "run --from-bam: the given BAM is used"
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        ref = _reference(ctx)
        a = _assay(ctx)
        inputs = {
            "filt_r1": ctx.path(rel(sample, "filt_r1")),
            "filt_r2": ctx.path(rel(sample, "filt_r2")),
            "reference": ref,
            **{f"bwa_index_{e}": _upstream(ctx)[f"bwa_index_{e}"] for e in BWA_INDEX},
        }
        outputs = {"bam": rel(sample, "bam"), "bai": rel(sample, "bai")}
        if a.markdup:
            outputs["markdup"] = rel(sample, "markdup")
        params = {
            "K": BWA_K,
            "read_group": a.read_group.format(s=sample),
            "markdup": a.markdup,
            "threads": ctx.config.value("run.threads"),
            "sort_mem": SORT_MEM,
            "engine": ctx.extra.get("engine_version", "-"),
        }
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("bwa", "samtools")},
            outputs=outputs,
        )

    def execute(self, exe: StageExecution) -> None:
        p, i = exe.plan.params, exe.plan.inputs
        work = _work(exe, "align")
        t = str(p["threads"])
        raw = work / "dedup.bam"
        _bash(exe, align_pipeline(p, i["reference"], i["filt_r1"], i["filt_r2"], work, raw,
                                  exe.output_path("markdup") if p["markdup"] else None), "bwa_samtools")
        # D2: the final header without bwa's @PG (paths, threads) and with one v2 @PG line
        header = work / "header.sam"
        exe.run_tool(["samtools", "view", "--no-PG", "-H", raw], log_name="header", stdout_path=header)
        lines = [x for x in header.read_text(encoding="utf-8").splitlines() if not x.startswith("@PG")]
        tv = exe.plan.tools
        lines.append(
            f"@PG\tID:gma-v2\tPN:gma-v2-run\tVN:{p['engine']}\tDS:bwa {tv['bwa']} mem -K {p['K']} -M; "
            f"samtools {tv['samtools']} sort -n, fixmate -m, sort{', markdup -r' if p['markdup'] else ''} "
            "(upstream stages)"
        )
        header.write_text("\n".join(lines) + "\n", encoding="utf-8")
        exe.run_tool(
            ["samtools", "reheader", "--no-PG", header, raw], log_name="reheader", stdout_output="bam"
        )
        exe.run_tool(
            ["samtools", "index", "-@", t, exe.output_path("bam"), exe.output_path("bai")], log_name="index"
        )
        shutil.rmtree(work)


def align_pipeline(p: dict, reference: Path, r1: Path, r2: Path, work: Path, out_bam: Path,
                   markdup_metrics: Path | None) -> str:
    """The v1 alignment block (p: K, read_group, threads, sort_mem, markdup): bwa mem -K -M -R
    | samtools sort -n | fixmate -m | sort (| markdup -r). Also the alignment of a v2.1 H1 competitive
    candidate without a v1 BAM (interpret.coinfection_stages, PI 11-30)."""
    t = str(p["threads"])
    sam = f"samtools %s --no-PG -@ {t}"
    steps = [
        f"bwa mem -K {p['K']} -M -R {_q(p['read_group'])} -t {t} {_q(reference)} {_q(r1)} {_q(r2)}",
        f"{sam % 'sort'} -n -m {p['sort_mem']} -T {_q(work / 'n')} -O BAM -l 0 -",
        f"{sam % 'fixmate'} -m -u - -",
    ]
    if p["markdup"]:
        metrics = _q(markdup_metrics) if markdup_metrics is not None else "/dev/null"
        steps += [
            f"{sam % 'sort'} -m {p['sort_mem']} -T {_q(work / 'c')} -O BAM -l 0 -",
            f"{sam % 'markdup'} -r -f {metrics} -T {_q(work / 'm')} - {_q(out_bam)}",
        ]
    else:
        steps += [f"{sam % 'sort'} -m {p['sort_mem']} -T {_q(work / 'c')} -o {_q(out_bam)} -"]
    return " | ".join(steps)


def align_params(assay: str, sample: str, threads: int) -> dict:
    """Parameters of align_pipeline for a sample (v1 launcher values of the assay)."""
    a = ASSAYS[assay]
    return {"K": BWA_K, "read_group": a.read_group.format(s=sample), "markdup": a.markdup,
            "threads": threads, "sort_mem": SORT_MEM}


def bash_argv(script: str) -> list:
    return ["bash", "-o", "pipefail", "-c", script]


def _bam_inputs(ctx: RunContext, sample: str) -> dict[str, Path]:
    if _from_bam(ctx):
        bam, bai = _aligned(ctx, sample)
    else:
        bam, bai = ctx.path(rel(sample, "bam")), ctx.path(rel(sample, "bai"))
    return {"bam": bam, "bai": bai}


class AlignQcStage(Stage):
    name = "align_qc"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        a = _assay(ctx)
        inputs = {**_bam_inputs(ctx, sample), "reference": _reference(ctx)}
        if a.qc_bed is not None:
            inputs["qc_bed"] = _qc_bed(ctx, a.qc_bed)
        outputs = {
            k: rel(sample, k)
            for k in ("whole_stats", "depth_average", "depth_001X", "depth_050X", "depth_100X", "mapq")
        }
        if a.qc_bed is not None:
            outputs["target_stats"] = rel(sample, "target_stats")
        return StagePlan(
            inputs=inputs,
            params={"threads": ctx.config.value("run.threads")},
            tools={"samtools": ctx.extra["tool_pins"]["samtools"]},
            outputs=outputs,
        )

    def execute(self, exe: StageExecution) -> None:
        i, t = exe.plan.inputs, str(exe.plan.params["threads"])
        exe.run_tool(
            ["samtools", "stats", "-@", t, "-r", i["reference"], i["bam"]],
            log_name="stats_whole",
            stdout_output="whole_stats",
        )
        if "qc_bed" in i:
            exe.run_tool(
                ["samtools", "stats", "-@", t, "-r", i["reference"], "-t", i["qc_bed"], i["bam"]],
                log_name="stats_target",
                stdout_output="target_stats",
            )
        work = _work(exe, "align_qc")
        bed = f"-b {_q(i['qc_bed'])} " if "qc_bed" in i else ""
        summary = work / "depth_summary.txt"
        _bash(
            exe, f"samtools depth -aa {bed}-H {_q(i['bam'])} | awk {_q(DEPTH_AWK)} > {_q(summary)}", "depth"
        )
        values = summary.read_text(encoding="ascii").splitlines()
        for k, v in zip(("depth_average", "depth_001X", "depth_050X", "depth_100X"), values, strict=True):
            exe.write_output(k, v + "\n")
        _bash(
            exe, f"samtools view {_q(i['bam'])} | awk {_q(MAPQ_AWK)} > {_q(exe.output_path('mapq'))}", "mapq"
        )
        _finish(exe, work)


def _qc_bed(ctx: RunContext, name: str) -> Path:
    if name.startswith("design:"):
        from ..resources import design_file

        return design_file(name.split(":", 1)[1])
    return _upstream(ctx)[name]


class SpikeinStage(Stage):
    name = "spikein"
    version = "2"  # 2: bwa @PG line removed from the spike-in BAM (kept by --keep-intermediates all)
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if _assay(ctx).spikein_bed is None:
            return "no spike-in for WGS"
        if _from_bam(ctx):
            return "run --from-bam: no reads"
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        a = _assay(ctx)
        up = _upstream(ctx)
        inputs = {
            "filt_r1": ctx.path(rel(sample, "filt_r1")),
            "filt_r2": ctx.path(rel(sample, "filt_r2")),
            "spikein_fasta": up["spikein_fasta"],
            "spikein_bed": up[a.spikein_bed],
            **{f"spikein_index_{e}": up[f"spikein_index_{e}"] for e in BWA_INDEX},
        }
        params = {
            "K": BWA_K,
            "read_group": (a.spikein_read_group or "").format(s=sample),
            "threads": ctx.config.value("run.threads"),
            "sort_mem": SORT_MEM,
        }
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("bwa", "samtools")},
            outputs={f"spikein{k}": f"5_QC/{sample}_SpikeIn{k}.depth" for k in (1, 2, 3)},
        )

    def execute(self, exe: StageExecution) -> None:
        p, i = exe.plan.params, exe.plan.inputs
        work = _work(exe, "spikein")
        t = str(p["threads"])
        bam, depth = work / "si.bam", work / "si.depth"
        _bash(
            exe,
            f"bwa mem -K {p['K']} -M -R {_q(p['read_group'])} -t {t} {_q(i['spikein_fasta'])} "
            f"{_q(i['filt_r1'])} {_q(i['filt_r2'])} | grep -v '^@PG' | samtools view --no-PG -u -@ {t} - | "
            f"samtools sort --no-PG -@ {t} -m {p['sort_mem']} -T {_q(work / 's')} -o {_q(bam)} -",
            "bwa_samtools",
        )
        exe.run_tool(
            ["samtools", "depth", "-aa", "-b", i["spikein_bed"], "-H", "-o", depth, bam], log_name="depth"
        )
        for k in (1, 2, 3):
            _bash(
                exe,
                f"awk {_q(SPIKEIN_AWK % k)} {_q(depth)} > {_q(exe.output_path(f'spikein{k}'))}",
                f"mean_{k}",
            )
        _finish(exe, work)  # the spike-in BAM is not kept (v1, D16) unless 'all'


def canonical_vcf(body: list[str], head: list[str], assay: str, path: str) -> str:
    """Final VCF: the header of the last bcftools step made portable (variants.recall.portable_header: the
    definitions kept, path-free `##reference`, no `##bcftools*` / `##fileDate` lines, a `##source` line after
    `##fileformat`) and the records unchanged, so equal inputs still give equal files. (Before stage version
    3 the header was replaced by three fixed lines and the definitions were lost: `bcftools norm` refused
    the file.)"""
    source = f"##source=gma-core run: v1 {assay} calling block, whole reference, {path}\n"
    return "".join(rc.portable_header(head, source) + body)


class CallStage(Stage):
    """v1 calling block (variants.recall port). upstream.single_mpileup false (default, D5 not yet shown
    byte-equal): the two v1 pileups ('mpileup -Ou | call'); true: one pileup BCF for both calls."""

    name = "call"
    # 2: bcftools --no-version (the intermediate VCFs kept by --keep-intermediates all)
    # 3: the final VCF keeps the bcftools header definitions (path-free ##reference; the TB-GPDB evaluation
    #    found that bcftools norm refused the three-line header)
    # 4: the removed work-folder files recorded (provenance/cleanup/<s>.call_work.tsv); v2.0.1 has 3 and 4
    #    (item branches v201-vcfhdr and v201-prov each had 3)
    version = "4"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        from ..resources import design_file

        inputs = {
            **_bam_inputs(ctx, sample),
            "reference": _reference(ctx),
            "reference_fai": ctx.extra["reference"].fai,
            "whodr": design_file("whodr_v2"),
        }
        b = rc.call_block(ctx.config, _assay(ctx).block.max_depth)  # upstream.call_* (v2.0.1, §92 D4)
        params = {
            "block": [b.max_depth, b.qual_max, b.first_dp_max, b.final_dp_max, b.final_min_vaf],
            "block_filters": b.filters(),
            "merge_adjacent_snvs": bool(ctx.config.value("upstream.merge_adjacent_snvs")),
            "single_mpileup": bool(ctx.config.value("upstream.single_mpileup")),
            "threads": ctx.config.value("run.threads"),
        }
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("bcftools", "bedtools")},
            outputs={"vcf": rel(sample, "vcf"), "work_record": call_work_rel(sample)},
        )

    def execute(self, exe: StageExecution) -> None:
        i, p = exe.plan.inputs, exe.plan.params
        b = rc.Block(*p["block"], *p["block_filters"])
        work = _work(exe, "call")
        env = {**_tool_env(exe), **C_ENV}
        raw, allpos = work / "raw.vcf", work / "A.vcf"
        t, n = str(p["threads"]), str(b.max_depth)
        if p["single_mpileup"]:
            bcf = work / "pileup.bcf"
            exe.run_tool(_nov(rc.mpileup_argv(b, i["reference"], i["bam"], bcf)), log_name="mpileup", env=env)
            exe.run_tool(_nov(rc.call_argv(bcf, raw, keep_alts=False)), log_name="call_v", env=env)
            exe.run_tool(_nov(rc.call_argv(bcf, allpos, keep_alts=True)), log_name="call_A", env=env)
            path = "one pileup"
        else:  # the v1 commands: two pileups piped into call (--threads as v1)
            mp = (
                f"bcftools mpileup --no-version -B -d {n} -L {n} -Ou --threads {t} -f {_q(i['reference'])} "
                f"{_q(i['bam'])}"
            )
            for flag, out in (("-v", raw), ("-A", allpos)):
                _bash(
                    exe,
                    f"{mp} | bcftools call --no-version -Ov --ploidy 1 --threads {t} {flag} -c -o {_q(out)}",
                    f"mpileup_call{flag}",
                )
            path = "two pileups"
        high1 = work / "filtered_1.vcf"
        exe.run_tool(
            _nov(rc.view_exclude_argv(b.first_filter(nodp=False), raw, high1)),
            log_name="filter_high",
            env=env,
        )
        text = high1.read_text(encoding="utf-8")
        if p["merge_adjacent_snvs"]:
            text = rc.merge_adjacent_snvs(text)
        high = work / "filtered_1_sum.vcf"
        high.write_text(text, encoding="utf-8")
        nalt = work / "N_ALT.vcf"
        exe.run_tool(
            _nov(rc.view_exclude_argv(b.low_filter(), allpos, nalt)), log_name="filter_nalt", env=env
        )
        low = work / "1_3.vcf"
        exe.run_tool(
            rc.intersect_argv(nalt, i["whodr"], invert=False),
            log_name="intersect_who",
            stdout_path=low,
            env=env,
        )
        head, high_body = rc.split_vcf(high.read_text(encoding="utf-8"))
        _, low_body = rc.split_vcf(low.read_text(encoding="utf-8"))
        if high_body and low_body:
            cleaned = work / "1_3_cleaned.vcf"
            exe.run_tool(
                rc.intersect_argv(low, high, invert=True),
                log_name="intersect_high",
                stdout_path=cleaned,
                env=env,
            )
            _, clean = rc.split_vcf(cleaned.read_text(encoding="utf-8"))
        else:
            clean = low_body
        merged = work / "sorted_merge.vcf"
        merged.write_text("".join(head + rc.union_first_per_position(high_body, clean)), encoding="utf-8")
        final = work / "final.vcf"
        exe.run_tool(
            _nov(rc.view_exclude_argv(b.final_filter(nodp=False), merged, final)),
            log_name="filter_final",
            env=env,
        )
        fhead, body = rc.split_vcf(final.read_text(encoding="utf-8"))
        exe.write_output("vcf", canonical_vcf(body, fhead, exe.ctx.assay, path))
        # v2.0.1: the files the call stage removes with its work folder are recorded first (path, size,
        # SHA-256; header only with --keep-intermediates all, which keeps the folder in intermediates/);
        # run_cleanup copies the rows into run_cleanup.tsv
        exe.write_output("work_record", work_record(exe.ctx, work, CALL_WORK_REASON))
        _finish(exe, work)


CLEANUP_REL = "provenance/cleanup/run_cleanup.tsv"
CLEANUP_COLUMNS = ("path", "size", "sha256", "level", "reason")
LEVELS = ("audit", "minimal", "all")
CALL_WORK_REASON = "call work folder (removed at the end of the call stage)"


def call_work_rel(sample: str) -> str:
    return f"provenance/cleanup/{sample}.call_work.tsv"


def work_record(ctx: RunContext, work: Path, reason: str) -> str:
    """Rows (CLEANUP_COLUMNS) of the files of a stage work folder that _finish removes (none with 'all')."""
    level = _keep(ctx)
    rows = []
    if level != "all":
        for f in sorted(p for p in work.rglob("*") if p.is_file() or p.is_symlink()):
            h = hashlib.sha256()
            with f.open("rb") as fh:
                for block in iter(lambda fh=fh: fh.read(1 << 20), b""):
                    h.update(block)
            rows.append([f.relative_to(ctx.outdir).as_posix(), str(f.stat().st_size), h.hexdigest(), level,
                         reason])
    return "\t".join(CLEANUP_COLUMNS) + "\n" + "".join("\t".join(r) + "\n" for r in rows)


def cleanup_candidates(ctx: RunContext, level: str) -> dict[str, str]:
    """{path relative to the output folder: reason} of the files the level removes."""
    out: dict[str, str] = {}
    if level != "all":
        for s in ctx.sheet.sample_ids:
            for k in ("filt_r1", "filt_r2"):
                out[rel(s, k)] = "filtered FASTQ (cutadapt again from the input FASTQ)"
            for n in fastqc_names(s):
                out[f"3_fastqc/{n}_fastqc.zip"] = "FastQC zip (the extracted folder is kept)"
            out[rel(s, "kraken_reads")] = "Kraken2 read-level output (Kraken2 again)"
            if level == "minimal" and not _from_bam(ctx):
                out[rel(s, "bam")] = "BAM (minimal)"
                out[rel(s, "bai")] = "BAM index (minimal)"
    tmp = ctx.outdir / "tmp"
    if tmp.is_dir():
        for f in sorted(tmp.rglob("*")):
            if f.is_file() or f.is_symlink():
                out[f.relative_to(ctx.outdir).as_posix()] = "tmp/ (all levels)"
    return out


def read_cleanup_record(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8", newline="") as h:
        return {r["path"]: dict(r) for r in csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)}


class RunCleanupStage(Stage):
    """Intermediate files by --keep-intermediates (D12), after every other stage succeeded.
    The record is written before anything is removed; rows of an earlier invocation of the same run
    folder are kept (a resumed run that made a file again records its new hash). Only files of this run
    folder are removed (the run made them); the input FASTQ and a --from-bam BAM are never touched.
    v2.0.1: the rows of provenance/cleanup/<s>.call_work.tsv (files the call stage removed with its work
    folder) are copied into the record."""

    name = "run_cleanup"
    version = "1"
    scope = "batch"
    always_run = True  # a resumed run may have made removed files again (same key, same record)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        level = _keep(ctx)
        present = {r: ctx.path(r) for r in cleanup_candidates(ctx, level) if ctx.path(r).is_file()}
        return StagePlan(
            inputs=present,
            params={"level": level},
            tools={},
            outputs={"record": CLEANUP_REL},
            data={"reasons": cleanup_candidates(ctx, level)},
        )

    def execute(self, exe: StageExecution) -> None:
        level = exe.plan.params["level"]
        rows = read_cleanup_record(exe.output_path("record"))
        for r, rec in exe.input_records.items():
            rows[r] = {
                "path": r,
                "size": str(rec["size"]),
                "sha256": rec["sha256"],
                "level": level,
                "reason": exe.plan.data["reasons"][r],
            }
        for s in exe.ctx.sheet.sample_ids:  # v2.0.1: the files the call stage removed with its work folder
            rows.update(read_cleanup_record(exe.ctx.path(call_work_rel(s))))
        text = (
            "\t".join(CLEANUP_COLUMNS)
            + "\n"
            + "".join("\t".join(rows[r][c] for c in CLEANUP_COLUMNS) + "\n" for r in sorted(rows))
        )
        exe.write_output("record", text)
        for r in sorted(exe.input_records):
            exe.ctx.path(r).unlink()
        tmp = exe.ctx.outdir / "tmp"
        if tmp.is_dir():
            for d in sorted((x for x in tmp.rglob("*") if x.is_dir()), key=lambda x: -len(x.parts)):
                d.rmdir()
            tmp.rmdir()
        LOG.info(
            "run_cleanup (%s): %d files removed, recorded in %s", level, len(exe.input_records), CLEANUP_REL
        )


SPOTYPING_OPTIONS = ("--noQuery", "--sorted")  # v1 launcher: --sorted; --noQuery: no SITVIT query (D11)


def spoligotype_rel(sample: str) -> str:
    return f"7_spoligotyping/{sample}.spologityping.out"


class SpoligotypeStage(Stage):
    """SpoTyping 2.1 in the pinned environment (§96 A, D11) on the filtered reads, as the v1 launcher
    ('SpoTyping.py --sorted -o <s>.spologityping.out -O <scratch> R1 R2') with --noQuery. The reads are linked
    into the work folder and named relatively, so the output (its first column names the inputs) carries no
    path of the run folder. WGS and Hyb (Amp: none, §76); samples past the MTBC gate (as v1)."""

    name = "spoligotype"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if ctx.assay == "Amp":
            return "no spoligotyping for Amp"
        if _from_bam(ctx):
            return "run --from-bam: no reads (the v1 spoligotype output is read)"
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        env = ctx.extra["spotyping"]
        return StagePlan(
            inputs={"filt_r1": ctx.path(rel(sample, "filt_r1")), "filt_r2": ctx.path(rel(sample, "filt_r2"))},
            params={"options": list(SPOTYPING_OPTIONS), "environment_lock_sha256": env["lock_sha256"]},
            tools={"spotyping": env["version"]},
            outputs={"spoligotype": spoligotype_rel(sample)},
        )

    def execute(self, exe: StageExecution) -> None:
        s, env = exe.sample, exe.ctx.extra["spotyping"]
        work = _work(exe, "spoligotype")
        names = []
        for k in ("filt_r1", "filt_r2"):
            link = work / exe.plan.inputs[k].name
            link.symlink_to(exe.plan.inputs[k])
            names.append(link.name)
        prefix = Path(env["prefix"])
        out = f"{s}.spologityping.out"
        run_env = {
            "PATH": f"{prefix / 'bin'}:/usr/bin:/bin",
            "PYTHONNOUSERSITE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
            "LC_ALL": "C",
            "LANG": "C",
            "OMP_NUM_THREADS": "1",
            "HOME": str(work),
        }
        exe.run_tool(
            [
                prefix / "bin" / "python2.7",
                prefix / "bin" / "SpoTyping.py",
                *SPOTYPING_OPTIONS,
                "-o",
                out,
                "-O",
                ".",
                *names,
            ],
            log_name="spotyping",
            cwd=work,
            env=run_env,
        )
        exe.write_output("spoligotype", (work / out).read_text(encoding="utf-8"))
        shutil.rmtree(work)  # SpoTyping scratch (v1: removed; every level)


def upstream_stages() -> list[Stage]:
    """In order: before the MTBC gate (reads, trimming, FastQC, Kraken2), after it (alignment, QC, calls)."""
    return [FastqCheckStage(), TrimStage(), FastqcStage(), KrakenStage()]


def post_gate_stages() -> list[Stage]:
    return [AlignStage(), AlignQcStage(), SpikeinStage(), CallStage(), SpoligotypeStage()]
