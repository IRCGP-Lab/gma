"""Filtered reads in place of missing v1 reads (v2.2 registration 3.6; upstream.filtered_fastq_fallback).

interpret and run --from-bam read the v1 filtered reads (2_Filtered_Fastq/<v1 name>_Filtered_R1/R2.fastq.gz)
in the species stages and in the H1 tier alignment of a candidate without a v1 BAM; without them those stages
stop (v2.1). With the setting other than none, the stage filtered_fastq writes reads in their place into the
run folder when the v1 reads are missing:
    2_Filtered_Fastq/<s>_Filtered_R1.fastq.gz, <s>_Filtered_R2.fastq.gz
    2_Filtered_Fastq/<s>.filtered_fastq_source.tsv   field/value: sample_id, source, input, input_sha256,
                                                      command, read_pairs, note
  refilter  the trim command of run (cutadapt with the assay adapters, -q 20 or --nextseq-trim=20, -m;
            upstream.trim_argv) on the raw reads of the sheet columns fastq_r1 / fastq_r2
  bam       samtools sort -n | samtools fastq -F 0x900 from the v1 BAM (unmapped reads included; the WGS and
            Hyb BAMs are after duplicate removal, so they hold fewer pairs than the original reads)
The stage runs only when a stage reads the filtered reads (species module on, or the H1 tier alignment). The
species and H1 stages read the v1 reads when present, else these (filtered_reads).
Engine default none; the v2.2 assay profiles set refilter (PI 12-04 morning 2); bam is optional and only for
samples with a v1 BAM. Before the start (cli.filtered_fastq_start_check, interpret and run --from-bam): bam
fails for a sample without its v1 reads and without a v1 BAM; refilter replaces the reads of the samples with
raw reads in the sheet, and a sample without them is treated as in v2.1 (the run fails before the start when a
stage certainly reads them: panels with the species module; otherwise a warning, and a stage that then reads
them stops).
"""

from __future__ import annotations

import gzip
import hashlib
import shutil
from pathlib import Path

from ..errors import InputError
from ..runner import RunContext, Stage, StageExecution, StagePlan
from . import v1files

KEY = "upstream.filtered_fastq_fallback"
DIR = "2_Filtered_Fastq"
BAM_NOTE = {"WGS": "from the v1 BAM (duplicates removed)", "Hyb": "from the v1 BAM (duplicates removed)",
            "Amp": "from the v1 BAM"}


def rel(sample: str, kind: str) -> str:
    return {"r1": f"{DIR}/{sample}_Filtered_R1.fastq.gz", "r2": f"{DIR}/{sample}_Filtered_R2.fastq.gz",
            "source": f"{DIR}/{sample}.filtered_fastq_source.tsv"}[kind]


def v1_reads(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    layout = v1files.V1Layout.from_row(ctx.row(sample))
    base = layout.root / DIR
    return base / f"{layout.v1_name}_Filtered_R1.fastq.gz", base / f"{layout.v1_name}_Filtered_R2.fastq.gz"


def reads_needed(config) -> bool:
    """A stage reads the filtered reads: the species module, or the H1 tier alignment (v2.1 option 2)."""
    from .species import TIER_COMPETITIVE
    return bool(config.value("species.enabled")) or (
        bool(config.value("species.coinfection_rule"))
        and config.value("species.coinfection_tier_basis") == TIER_COMPETITIVE)


def has_raw_reads(row) -> bool:
    return bool(row.get("fastq_r1") and row.get("fastq_r2"))


def replaced(ctx: RunContext, sample: str) -> bool:
    """The v1 reads are missing and the setting replaces them. refilter without raw reads in the sheet does
    not replace them (PI 12-04 morning 2: the v2.1 behaviour for that sample; preflight says so)."""
    how = str(ctx.config.value(KEY))
    if how == "none":
        return False
    r1, r2 = v1_reads(ctx, sample)
    if r1.is_file() and r2.is_file():
        return False
    return how != "refilter" or has_raw_reads(ctx.row(sample))


def filtered_reads(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    """The filtered reads the species and H1 stages read: the v1 reads, or the reads of this stage."""
    if replaced(ctx, sample):
        return ctx.path(rel(sample, "r1")), ctx.path(rel(sample, "r2"))
    return v1_reads(ctx, sample)


def read_source(path: Path) -> dict[str, str]:
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines()[1:]:
        k, _, v = line.partition("\t")
        out[k] = v
    return out


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _pairs(r1: Path) -> int:
    with gzip.open(r1, "rb") as f:
        return sum(1 for _ in f) // 4


class FilteredFastqStage(Stage):
    name = "filtered_fastq"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        assert sample is not None
        if str(ctx.config.value(KEY)) == "none":
            return "upstream.filtered_fastq_fallback none (v2.1: the v1 filtered reads only)"
        if not reads_needed(ctx.config):
            return "no stage reads the filtered reads (species module and H1 tier alignment off)"
        if not replaced(ctx, sample):
            r1, r2 = v1_reads(ctx, sample)
            if r1.is_file() and r2.is_file():
                return "v1 filtered reads present"
            return ("refilter: no raw reads in the sheet columns fastq_r1 / fastq_r2 (v2.1 behaviour: a "
                    "stage that reads the missing v1 filtered reads stops)")
        return None

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        how = str(ctx.config.value(KEY))
        outputs = {k: rel(sample, k) for k in ("r1", "r2", "source")}
        row = ctx.row(sample)
        if how == "refilter":
            from ..upstream import trim_params
            if not (row.get("fastq_r1") and row.get("fastq_r2")):
                raise InputError(f"{sample}: upstream.filtered_fastq_fallback refilter needs the raw reads "
                                 "in the sheet columns fastq_r1 and fastq_r2")
            return StagePlan(inputs={"r1": row.path("fastq_r1"), "r2": row.path("fastq_r2")},
                             params={"fallback": how, **trim_params(ctx)},
                             tools={"cutadapt": ctx.extra["tool_pins"]["cutadapt"]}, outputs=outputs)
        bam, _ = v1files.V1Layout.from_row(row).aligned_bam()
        return StagePlan(inputs={"bam": bam},
                         params={"fallback": how, "threads": ctx.config.value("run.threads"),
                                 "sort_mem": "768M", "note": BAM_NOTE[ctx.assay]},
                         tools={"samtools": ctx.extra["tool_pins"]["samtools"]}, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        from ..upstream import _bash, _q, trim_argv
        p, i = exe.plan.params, exe.plan.inputs
        o1, o2 = exe.output_path("r1"), exe.output_path("r2")
        o1.parent.mkdir(parents=True, exist_ok=True)
        if p["fallback"] == "refilter":
            argv = trim_argv(p, i["r1"], i["r2"], o1, o2)
            exe.run_tool(argv, log_name="cutadapt")
            inputs = [i["r1"], i["r2"]]
            note = "raw reads trimmed again with the run trim command"
            command = " ".join(str(a) for a in argv[:-4])
        else:
            work = exe.ctx.outdir / "tmp" / f"{exe.sample}.filtered_fastq"
            shutil.rmtree(work, ignore_errors=True)
            work.mkdir(parents=True)
            t = str(p["threads"])
            command = (f"samtools sort --no-PG -@ {t} -n -m {p['sort_mem']} -O BAM -l 0 | "
                       f"samtools fastq -@ {t} -F 0x900 -n")
            _bash(exe, f"samtools sort --no-PG -@ {t} -n -m {p['sort_mem']} -T {_q(work / 'n')} -O BAM -l 0 "
                       f"{_q(i['bam'])} | samtools fastq -@ {t} -F 0x900 -n -1 {_q(o1)} -2 {_q(o2)} "
                       "-0 /dev/null -s /dev/null -", log_name="samtools_fastq")
            shutil.rmtree(work, ignore_errors=True)  # empty: samtools removes its own sort files
            inputs = [i["bam"]]
            note = p["note"]
        fields = {"sample_id": exe.sample, "source": p["fallback"],
                  "input": ";".join(str(x) for x in inputs),
                  "input_sha256": ";".join(_sha256(x) for x in inputs),
                  "command": command, "read_pairs": str(_pairs(o1)), "note": note}
        exe.output_path("source").write_text(
            "field\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items()), encoding="utf-8")
