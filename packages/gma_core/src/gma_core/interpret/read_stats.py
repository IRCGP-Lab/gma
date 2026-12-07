"""Read and base statistics of seven summary QC columns (v2.2; spec v2.6 8 item 24, PI 12-03 night (가) after
the 11-29 decision). Values only: no judgement, QC_Status or Note reads them.

    Classified_rate          Kraken2 report 8_Kraken2/<s>.kreport: root clade reads / (root + unclassified)
                             x 100, two decimals. run: the engine's report. A v1 output folder keeps the
                             report for Hyb and Amp, and for WGS only when Bracken failed (otherwise N/A)
    Total_bases_raw          seqkit stats of the raw reads, 1_fastq_validate/<s>_R1.log + _R2.log (sum_len,
                             integer bp; v1 and run folders)
    Q30_bases_rate_raw       bases with quality >= 30 / bases x 100 of the raw FASTQ, two decimals. run only
                             (the sheet's fastq_r1 / fastq_r2); interpret, batch mode and run --from-bam: N/A
                             (no raw reads in a v1 output folder)
    Total_bases_filtered,    the filtered FASTQ 2_Filtered_Fastq/<s>_Filtered_R1/R2.fastq.gz (integer bp;
    Q30_bases_rate_filtered  two decimals); N/A when the v1 output folder has no filtered reads (the reads of
                             upstream.filtered_fastq_fallback are not used here)
    Duplicated_reads,        samtools markdup statistics 4_Aligned_Bams/<s>_dup_removed.out (WGS, Hyb):
    Duplication_rate         DUPLICATE PAIR as is (reads; v1 WGS doubled it, §17 v1 defect 1) and DUPLICATE
                             PAIR / PAIRED x 100, two decimals (the v1 WGS formula; Hyb the same calculation,
                             v1 Hyb read 'reads duplicated' of the duplicate-removed BAM). Amp: no duplicate
                             marking (N/A). With a sheet BAM other than the v1 folder's BAM: N/A
Quality: Phred+33 (Q >= 30 is a quality byte >= '?'). Every count is exact (integers; the percentages are
rounded once, from the integer counts). The read counts are checked against FastQC (the Total_reads_raw /
Total_reads_filtered source) and, in run, the raw-read scan against seqkit; a difference leaves the value N/A
with the reason. Output 5_QC/<s>.read_stats.tsv (field / value): the seven values, na_reasons
('<column>: <reason>' joined by ' | ', '-' when none) and the counts they come from ('-' when not read).
"""

from __future__ import annotations

import gzip
import io
from dataclasses import dataclass
from pathlib import Path

from ..errors import InputError
from ..runner import RunContext, Stage, StageExecution, StagePlan, present
from . import v1files

NA = "N/A"
READ_STATS_COLUMNS = ["Classified_rate", "Total_bases_raw", "Q30_bases_rate_raw", "Total_bases_filtered",
                      "Q30_bases_rate_filtered", "Duplicated_reads", "Duplication_rate"]
COUNT_FIELDS = ["raw_reads_seqkit", "raw_bases_seqkit", "raw_reads_fastqc", "raw_reads_scan",
                "raw_bases_scan", "raw_q30_bases", "filtered_reads_fastqc", "filtered_reads_scan",
                "filtered_bases", "filtered_q30_bases", "kraken2_classified", "kraken2_unclassified",
                "markdup_paired", "markdup_duplicate_pair"]
FIELDS = ["sample_id", *READ_STATS_COLUMNS, "na_reasons", *COUNT_FIELDS]
LOW_OR_EOL = bytes(range(0, 63))  # line ends and Phred+33 qualities 0-29 ('!' .. '>')
QUALITY_CHARS = b"\r\n" + bytes(range(33, 127))
LINES_PER_READ = 4
CHUNK_BYTES = 1 << 24

NO_RAW_READS = "no raw reads (a v1 output folder or run --from-bam has no raw FASTQ)"
NO_FILTERED = "no filtered reads in the v1 output folder"
NO_SEQKIT = "no seqkit log of the raw reads (1_fastq_validate) in the v1 output folder"
NO_KREPORT = "no Kraken2 report in the v1 output folder (v1 WGS keeps it only when Bracken failed)"
NO_MARKDUP = ("no markdup statistics 4_Aligned_Bams/<s>_dup_removed.out (written for samples that passed the "
              "MTBC gate)")
WGS_NO_KREPORT_RUN = ("WGS from a v1 output folder: N/A for a sample whose folder has no Kraken2 report "
                      "(v1 keeps it only when Bracken failed; 5_QC/<s>.read_stats.tsv na_reasons)")
AMP_NO_MARKDUP = "Amp: no duplicate marking (amplicons)"
OTHER_BAM = "the sheet BAM is not the v1 output folder's BAM (its markdup statistics are not known)"


@dataclass(frozen=True)
class FastqCounts:
    reads: int
    bases: int
    q30_bases: int


def fastq_counts(path: Path) -> FastqCounts:
    """Reads, bases and bases with quality >= 30 of a gzip FASTQ (four lines per read, strict)."""
    reads = bases = q30 = 0
    carry: list[bytes] = []
    try:
        with open(path, "rb") as raw, gzip.GzipFile(fileobj=raw) as gz:
            reader = io.BufferedReader(gz, 1 << 22)  # type: ignore[arg-type]
            while True:
                lines = reader.readlines(CHUNK_BYTES)
                if not lines:
                    break
                if not lines[-1].endswith(b"\n"):
                    lines[-1] += b"\n"  # last line of the file without a line end
                if carry:
                    lines = carry + lines
                n = len(lines) // LINES_PER_READ * LINES_PER_READ
                carry = lines[n:]
                heads, seqs, plus, quals = (lines[i:n:LINES_PER_READ] for i in range(LINES_PER_READ))
                k = len(heads)
                if not k:
                    continue
                hj, pj, qj = b"".join(heads), b"".join(plus), b"".join(quals)
                if hj[:1] != b"@" or hj.count(b"\n@") < k - 1 or pj[:1] != b"+" or pj.count(b"\n+") < k - 1:
                    raise InputError(f"malformed FASTQ (header or '+' line) near read {reads + 1}: {path}")
                if list(map(len, seqs)) != list(map(len, quals)):
                    raise InputError(f"malformed FASTQ (sequence and quality lengths) near read {reads + 1}: "
                                     f"{path}")
                if qj.translate(None, QUALITY_CHARS):
                    raise InputError(f"malformed FASTQ (quality characters) near read {reads + 1}: {path}")
                reads += k
                bases += len(qj) - qj.count(b"\n") - qj.count(b"\r")
                q30 += len(qj.translate(None, LOW_OR_EOL))
    except (OSError, EOFError) as exc:  # gzip errors are OSError (BadGzipFile) or EOFError (truncated)
        raise InputError(f"cannot read FASTQ {path}: {exc}") from exc
    if carry:
        raise InputError(f"malformed FASTQ (truncated read, {len(carry)} lines left): {path}")
    return FastqCounts(reads, bases, q30)


def seqkit_log(path: Path) -> tuple[int, int]:
    """(num_seqs, sum_len) of a 'seqkit stats' log of one file (space-aligned table, numbers with thousands
    separators; the columns are found by name)."""
    lines = [x for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]
    if len(lines) != 2:
        raise InputError(f"malformed seqkit stats log ({len(lines)} lines): {path}")
    head, values = lines[0].split(), lines[1].split()
    if head[:1] != ["file"] or "num_seqs" not in head or "sum_len" not in head or len(values) < len(head):
        raise InputError(f"malformed seqkit stats log (columns): {path}")
    shift = len(values) - len(head)  # the file name may hold spaces: the other values counted from the right
    num, total = (values[head.index(c) + shift].replace(",", "") for c in ("num_seqs", "sum_len"))
    if not (num.isdigit() and total.isdigit()):
        raise InputError(f"malformed seqkit stats log (num_seqs / sum_len): {path}")
    return int(num), int(total)


def markdup_stats(path: Path) -> dict[str, int]:
    """'LABEL: number' lines of a samtools markdup -s / -f statistics file (the COMMAND line is skipped)."""
    out: dict[str, int] = {}
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip() or line.startswith("COMMAND:"):
            continue
        label, sep, value = line.partition(":")
        if not sep or not value.strip().isdigit():
            raise InputError(f"malformed markdup statistics line: {path}:{lineno}")
        out[label.strip()] = int(value.strip())
    for label in ("PAIRED", "DUPLICATE PAIR"):
        if label not in out:
            raise InputError(f"markdup statistics have no '{label}': {path}")
    return out


def kraken_counts(path: Path) -> tuple[int, int]:
    """(classified, unclassified) reads of a Kraken2 report: the clade reads of root (taxid 1) and of
    'unclassified' (taxid 0); 0 when the line is absent."""
    v1files.validate_kraken_report(path)
    found = {"0": 0, "1": 0}
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        cells = line.split("\t")
        if len(cells) not in (6, 8):
            raise InputError(f"malformed Kraken2 report ({len(cells)} fields): {path}:{lineno}")
        if cells[-2] in found:
            if not cells[1].isdigit():
                raise InputError(f"malformed Kraken2 report (clade reads): {path}:{lineno}")
            found[cells[-2]] = int(cells[1])
    return found["1"], found["0"]


def percent(part: int, whole: int) -> str:
    """part / whole x 100 with two decimals from the integers ('-' when whole is 0, as the v1 QC values)."""
    return f"{part * 100 / whole:.2f}" if whole > 0 else "-"


def _v1_bam(layout: v1files.V1Layout) -> bool:
    """The BAM of the sample is the v1 folder's BAM (no sheet BAM, or the sheet names that file)."""
    if layout.bam is None:
        return True
    own = layout.root / "4_Aligned_Bams" / f"{layout.v1_name}_dup_removed.bam"
    return own.is_file() and layout.bam.resolve() == own.resolve()


def stats_rel(sample: str) -> str:
    return f"5_QC/{sample}.read_stats.tsv"


class ReadStatsStage(Stage):
    """The seven read and base QC values (module docstring)."""

    name = "read_stats"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        root, name = layout.root, layout.v1_name
        raw_r1, raw_r2 = layout.fastqc_raw()
        filt_r1, filt_r2 = layout.fastqc_filtered()
        inputs: dict[str, Path] = {"fastqc_raw_r1": raw_r1, "fastqc_raw_r2": raw_r2,
                                   "fastqc_filtered_r1": filt_r1, "fastqc_filtered_r2": filt_r2}
        reasons: dict[str, str] = {}
        logs = {k: root / "1_fastq_validate" / f"{name}_{k.upper()}.log" for k in ("r1", "r2")}
        if all(present(ctx, p) for p in logs.values()):
            inputs.update({f"seqkit_{k}": p for k, p in logs.items()})
        else:
            reasons["Total_bases_raw"] = NO_SEQKIT
        if ctx.extra.get("upstream_run") and not ctx.extra.get("upstream_from_bam"):
            row = ctx.row(sample)
            inputs["raw_r1"], inputs["raw_r2"] = Path(row.fields["fastq_r1"]), Path(row.fields["fastq_r2"])
        else:
            reasons["Q30_bases_rate_raw"] = NO_RAW_READS
        filtered = [root / "2_Filtered_Fastq" / f"{name}_Filtered_{r}.fastq.gz" for r in ("R1", "R2")]
        if all(present(ctx, p) for p in filtered):
            inputs["filtered_r1"], inputs["filtered_r2"] = filtered
        else:
            reasons["Total_bases_filtered"] = reasons["Q30_bases_rate_filtered"] = NO_FILTERED
        if present(ctx, layout.kraken_report):
            inputs["kraken2_report"] = layout.kraken_report
        else:
            reasons["Classified_rate"] = NO_KREPORT
        markdup = root / "4_Aligned_Bams" / f"{name}_dup_removed.out"
        if ctx.assay == "Amp":
            reasons["Duplicated_reads"] = reasons["Duplication_rate"] = AMP_NO_MARKDUP
        elif not _v1_bam(layout):
            reasons["Duplicated_reads"] = reasons["Duplication_rate"] = OTHER_BAM
        elif present(ctx, markdup):
            inputs["markdup"] = markdup
        else:
            reasons["Duplicated_reads"] = reasons["Duplication_rate"] = NO_MARKDUP
        return StagePlan(inputs=inputs, params={"assay": ctx.assay, "reasons": dict(sorted(reasons.items()))},
                         tools={}, outputs={"read_stats": stats_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        inp = p.inputs
        values = dict.fromkeys(FIELDS, "-")
        values["sample_id"] = exe.sample
        for col in READ_STATS_COLUMNS:
            values[col] = NA
        reasons = dict(p.params["reasons"])
        fastqc_raw = sum(v1files.fastqc_quality_counts(inp[f"fastqc_raw_{r}"])[0] for r in ("r1", "r2"))
        fastqc_filt = sum(v1files.fastqc_quality_counts(inp[f"fastqc_filtered_{r}"])[0] for r in ("r1", "r2"))
        values["raw_reads_fastqc"], values["filtered_reads_fastqc"] = str(fastqc_raw), str(fastqc_filt)

        if "seqkit_r1" in inp:
            logs = [seqkit_log(inp[f"seqkit_{r}"]) for r in ("r1", "r2")]
            reads, bases = sum(x[0] for x in logs), sum(x[1] for x in logs)
            values["raw_reads_seqkit"], values["raw_bases_seqkit"] = str(reads), str(bases)
            if reads != fastqc_raw:
                reasons["Total_bases_raw"] = f"seqkit raw reads {reads} differ from FastQC {fastqc_raw}"
            else:
                values["Total_bases_raw"] = str(bases)
        if "raw_r1" in inp:
            raw = [fastq_counts(inp[r]) for r in ("raw_r1", "raw_r2")]
            reads, bases, q30 = (sum(getattr(c, f) for c in raw) for f in ("reads", "bases", "q30_bases"))
            values["raw_reads_scan"], values["raw_bases_scan"], values["raw_q30_bases"] = map(
                str, (reads, bases, q30))
            seqkit = (values["raw_reads_seqkit"], values["raw_bases_seqkit"])
            if seqkit != (str(reads), str(bases)) or reads != fastqc_raw:
                reasons["Q30_bases_rate_raw"] = (f"raw FASTQ reads {reads} / bases {bases} differ from "
                                                 f"seqkit {seqkit[0]} / {seqkit[1]} or FastQC {fastqc_raw}")
            else:
                values["Q30_bases_rate_raw"] = percent(q30, bases)
        if "filtered_r1" in inp:
            filt = [fastq_counts(inp[r]) for r in ("filtered_r1", "filtered_r2")]
            reads, bases, q30 = (sum(getattr(c, f) for c in filt) for f in ("reads", "bases", "q30_bases"))
            values["filtered_reads_scan"], values["filtered_bases"], values["filtered_q30_bases"] = map(
                str, (reads, bases, q30))
            if reads != fastqc_filt:
                why = f"filtered FASTQ reads {reads} differ from FastQC {fastqc_filt}"
                reasons["Total_bases_filtered"] = reasons["Q30_bases_rate_filtered"] = why
            else:
                values["Total_bases_filtered"] = str(bases)
                values["Q30_bases_rate_filtered"] = percent(q30, bases)
        if "kraken2_report" in inp:
            classified, unclassified = kraken_counts(inp["kraken2_report"])
            values["kraken2_classified"], values["kraken2_unclassified"] = str(classified), str(unclassified)
            values["Classified_rate"] = percent(classified, classified + unclassified)
        if "markdup" in inp:
            md = markdup_stats(inp["markdup"])
            values["markdup_paired"], values["markdup_duplicate_pair"] = (str(md["PAIRED"]),
                                                                          str(md["DUPLICATE PAIR"]))
            values["Duplicated_reads"] = str(md["DUPLICATE PAIR"])
            values["Duplication_rate"] = percent(md["DUPLICATE PAIR"], md["PAIRED"])
        values["na_reasons"] = " | ".join(f"{c}: {reasons[c]}" for c in READ_STATS_COLUMNS
                                          if c in reasons) or "-"
        for k, v in values.items():
            if "\t" in v or "\n" in v:
                raise InputError(f"read_stats {k}: tab or line end in the value")
        exe.write_output("read_stats", "field\tvalue\n" + "".join(f"{k}\t{values[k]}\n" for k in FIELDS))
