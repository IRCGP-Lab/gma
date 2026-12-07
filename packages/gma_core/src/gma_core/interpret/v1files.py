"""Layout and strict readers of the v1 output files used by the interpret path.

v1 results folder (one folder per v1 run; file names use the v1 sample name):
    3_fastqc/<s>_R1_fastqc/fastqc_data.txt   (or <s>_1_fastqc, v1 fallback)
    3_fastqc/<s>_Filtered_R1_fastqc/fastqc_data.txt
    4_Aligned_Bams/<s>_dup_removed.bam(.bai)  (gate-passed samples; F13 depth)
    5_QC/<s>_dup_removed.whole.stats, <s>.depth.average, ...
    8_Kraken2/<s>.S.braken                   (Bracken species level)
    8_Kraken2/<s>.kreport                    (kept by v1 only when Bracken failed)

The readers are strict: a malformed file raises InputError instead of being
skipped (v1 used broad except clauses; DECISIONS §7).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from ..errors import InputError
from ..samplesheet import SampleRow

BRACKEN_HEADER = [
    "name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads", "added_reads",
    "new_est_reads", "fraction_total_reads",
]


@dataclass(frozen=True)
class BrackenRow:
    line: int
    name: str
    taxonomy_id: str
    taxonomy_lvl: str
    kraken_assigned_reads: str
    added_reads: str
    new_est_reads: str
    fraction_total_reads: str
    fraction: float


@dataclass(frozen=True)
class V1Layout:
    sample_id: str
    v1_name: str
    root: Path
    bam: Path | None = None  # batch sheet: BAM in place of 4_Aligned_Bams/<s>_dup_removed.bam
    bai: Path | None = None
    upstream: Path | None = None  # run --from-bam: 5_QC and 6_Variant_Call of the v2 upstream (run folder)

    @classmethod
    def from_row(cls, row: SampleRow) -> V1Layout:
        root = Path(row.fields["v1_output_dir"])
        if not root.is_dir():
            raise InputError(f"{row.sample_id}: v1_output_dir not found or not a directory: {root}")
        bam = Path(row.fields["bam"]) if row.get("bam") else None
        bai = Path(row.fields["bai"]) if row.get("bai") else None
        if bam is not None and bai is None:
            bai = bam.with_name(bam.name + ".bai")
        up = Path(row.fields["v2_upstream_dir"]) if row.get("v2_upstream_dir") else None
        return cls(sample_id=row.sample_id, v1_name=row.get("v1_sample_name") or row.sample_id,
                   root=root, bam=bam, bai=bai, upstream=up)

    @property
    def bracken_species(self) -> Path:
        return self.root / "8_Kraken2" / f"{self.v1_name}.S.braken"

    @property
    def kraken_report(self) -> Path:
        return self.root / "8_Kraken2" / f"{self.v1_name}.kreport"

    def fastqc_raw(self) -> tuple[Path, Path]:
        base = self.root / "3_fastqc"
        r1 = base / f"{self.v1_name}_R1_fastqc" / "fastqc_data.txt"
        if r1.exists():
            return r1, base / f"{self.v1_name}_R2_fastqc" / "fastqc_data.txt"
        return (base / f"{self.v1_name}_1_fastqc" / "fastqc_data.txt",
                base / f"{self.v1_name}_2_fastqc" / "fastqc_data.txt")

    def fastqc_filtered(self) -> tuple[Path, Path]:
        base = self.root / "3_fastqc"
        return (base / f"{self.v1_name}_Filtered_R1_fastqc" / "fastqc_data.txt",
                base / f"{self.v1_name}_Filtered_R2_fastqc" / "fastqc_data.txt")

    def qc_file(self, suffix: str) -> Path:
        if self.upstream is not None:  # run --from-bam: the run folder, files named by sample_id
            return self.upstream / "5_QC" / f"{self.sample_id}{suffix}"
        return self.root / "5_QC" / f"{self.v1_name}{suffix}"

    def final_vcf(self) -> Path:
        """v1 final variant calls (6_Variant_Call/<s>_filtered.vcf; F9 fast path)."""
        if self.upstream is not None:
            return self.upstream / "6_Variant_Call" / f"{self.sample_id}_filtered.vcf"
        return self.root / "6_Variant_Call" / f"{self.v1_name}_filtered.vcf"

    def aligned_bam(self) -> tuple[Path, Path]:
        """v1 BAM used for variant calling (4_Aligned_Bams/<s>_dup_removed.bam) and its index."""
        if self.bam is not None:
            assert self.bai is not None
            return self.bam, self.bai
        bam = self.root / "4_Aligned_Bams" / f"{self.v1_name}_dup_removed.bam"
        return bam, bam.with_name(bam.name + ".bai")

    def species_input(self) -> tuple[str, Path]:
        """The Kraken2/Bracken file to read: S.braken, or kreport if Bracken failed."""
        if self.bracken_species.is_file():
            return "bracken_species", self.bracken_species
        if self.kraken_report.is_file():
            return "kraken2_report", self.kraken_report
        raise InputError(
            f"{self.sample_id}: no Kraken2/Bracken output in {self.root / '8_Kraken2'} "
            f"(expected {self.bracken_species.name}, or {self.kraken_report.name} when v1 Bracken failed)"
        )

    def required_inputs(self) -> dict[str, Path]:
        name, path = self.species_input()
        raw_r1, raw_r2 = self.fastqc_raw()
        filt_r1, filt_r2 = self.fastqc_filtered()
        return {name: path, "fastqc_raw_r1": raw_r1, "fastqc_raw_r2": raw_r2,
                "fastqc_filtered_r1": filt_r1, "fastqc_filtered_r2": filt_r2}


def _read_lines(path: Path) -> list[str]:
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise InputError(f"file not found: {path}") from exc
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def _is_int(text: str) -> bool:
    return text.isdigit()


def parse_bracken(path: Path) -> list[BrackenRow]:
    """Read a Bracken species file strictly. Raises InputError on any defect."""
    lines = _read_lines(path)
    if not lines:
        raise InputError(f"malformed Bracken output (empty file): {path}")
    if lines[0].split("\t") != BRACKEN_HEADER:
        raise InputError(f"malformed Bracken output (unexpected header): {path}")
    rows: list[BrackenRow] = []
    for lineno, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != len(BRACKEN_HEADER):
            raise InputError(f"malformed Bracken output ({len(cells)} fields): {path}:{lineno}")
        name, taxid, lvl, assigned, added, new_est, frac_text = cells
        if not name or not _is_int(taxid) or not _is_int(assigned) or not _is_int(added) \
                or not _is_int(new_est):
            raise InputError(f"malformed Bracken output (field values): {path}:{lineno}")
        try:
            frac = float(frac_text)
        except ValueError as exc:
            raise InputError(f"malformed Bracken output (fraction): {path}:{lineno}") from exc
        if not math.isfinite(frac) or frac < 0.0 or frac > 1.0:
            raise InputError(f"malformed Bracken output (fraction out of range): {path}:{lineno}")
        rows.append(BrackenRow(lineno, name, taxid, lvl, assigned, added, new_est, frac_text, frac))
    return rows


def validate_kraken_report(path: Path) -> None:
    lines = _read_lines(path)
    if not lines:
        raise InputError(f"malformed Kraken2 report (empty file): {path}")
    for lineno, line in enumerate(lines, start=1):
        cells = line.split("\t")
        if len(cells) < 6:
            raise InputError(f"malformed Kraken2 report ({len(cells)} fields): {path}:{lineno}")
        try:
            float(cells[0])
        except ValueError as exc:
            raise InputError(f"malformed Kraken2 report (percentage): {path}:{lineno}") from exc


def kraken_classified_reads(path: Path) -> int:
    """Reads classified by Kraken2: clade count of the root line (taxid 1) of a report.

    Standard (6 columns) and --report-minimizer-data (8 columns) reports; the taxid is the
    second-to-last column. A report with only the 'unclassified' line has 0 classified reads.
    """
    validate_kraken_report(path)
    classified = 0
    for lineno, line in enumerate(_read_lines(path), start=1):
        cells = line.split("\t")
        if len(cells) not in (6, 8):
            raise InputError(f"malformed Kraken2 report ({len(cells)} fields): {path}:{lineno}")
        if cells[-2] == "1":
            if not cells[1].isdigit():
                raise InputError(f"malformed Kraken2 report (clade reads): {path}:{lineno}")
            classified = int(cells[1])
    return classified


def validate_fastqc_data(path: Path) -> None:
    lines = _read_lines(path)
    if not lines or not lines[0].startswith("##FastQC\t"):
        raise InputError(f"malformed FastQC data file (no ##FastQC header): {path}")
    if lines[-1] != ">>END_MODULE":
        raise InputError(f"malformed FastQC data file (truncated): {path}")


def validate_input(name: str, path: Path) -> None:
    if name == "bracken_species":
        parse_bracken(path)
    elif name == "kraken2_report":
        validate_kraken_report(path)
    elif name.startswith("fastqc_"):
        validate_fastqc_data(path)
    else:
        raise InputError(f"no validator for input {name}")


# ---------------------------------------------------------------------------
# v1 QC files (values formatted exactly as the v1 summary scripts do)
# ---------------------------------------------------------------------------
def fastqc_quality_counts(path: Path) -> tuple[int, int]:
    """(reads, reads with mean quality >= 30) from 'Per sequence quality scores'.

    Same arithmetic as v1 parse_fastqc_pair: int(float(count)) per line.
    """
    lines = _read_lines(path)
    in_module = False
    seen = False
    total = q30 = 0
    for lineno, raw in enumerate(lines, start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">>"):
            module = line[2:].split("\t")[0]
            if module == "Per sequence quality scores":
                in_module = seen = True
            elif module == "END_MODULE":
                in_module = False
            continue
        if not in_module or line.startswith("#"):
            continue
        cells = line.split("\t")
        try:
            qual = int(cells[0])
            count = int(float(cells[1]))
        except (IndexError, ValueError) as exc:
            raise InputError(f"malformed FastQC quality line: {path}:{lineno}") from exc
        total += count
        if qual >= 30:
            q30 += count
    if not seen:
        raise InputError(f"FastQC data has no 'Per sequence quality scores' module: {path}")
    return total, q30


def fastqc_pair_reads(r1: Path, r2: Path) -> tuple[str, str]:
    """(Total_reads, Q30_reads_rate) of a read pair, v1 format ('-' if no reads)."""
    t1, q1 = fastqc_quality_counts(r1)
    t2, q2 = fastqc_quality_counts(r2)
    total, q30 = t1 + t2, q1 + q2
    if total == 0:
        return "-", "-"
    return str(total), f"{(q30 / total) * 100:.2f}"


def samtools_stats_sn(path: Path) -> dict[str, str]:
    """'SN' section of samtools stats: label (without ':') -> value text."""
    values: dict[str, str] = {}
    for lineno, line in enumerate(_read_lines(path), start=1):
        if not line.startswith("SN"):
            continue
        cells = line.strip().split("\t")
        if len(cells) < 3:
            raise InputError(f"malformed samtools stats line: {path}:{lineno}")
        values[cells[1].replace(":", "")] = cells[2]
    return values


def _number(path: Path, text: str) -> float:
    try:
        value = float(text)
    except ValueError as exc:
        raise InputError(f"not a number in {path}: {text!r}") from exc
    if not math.isfinite(value):
        raise InputError(f"not a finite number in {path}: {text!r}")
    return value


def single_value(path: Path) -> str:
    """A one-number v1 QC file (.depth.average, .MAPQ, .depth.001X, SpikeIn depth), '%.2f'."""
    lines = [line for line in _read_lines(path) if line.strip()]
    if len(lines) != 1:
        raise InputError(f"expected one value in {path}, found {len(lines)} lines")
    return f"{_number(path, lines[0].strip()):.2f}"


QC_SINGLE_FILES = {
    "Coverage_depth": ".depth.average",
    "Mapping_quality": ".MAPQ",
    "1X_coverage_rate": ".depth.001X",
    "50X_coverage_rate": ".depth.050X",
    "100X_coverage_rate": ".depth.100X",
}
SPIKEIN_FILES = {f"SpikeIn_{i}_Depth": f"_SpikeIn{i}.depth" for i in (1, 2, 3)}
WHOLE_STATS = "_dup_removed.whole.stats"
TARGET_STATS = "_dup_removed.target.stats"


def mapping_qc_inputs(layout: V1Layout, assay: str) -> dict[str, Path]:
    """5_QC files read for a sample that passed the MTBC gate."""
    files = {"qc_whole_stats": layout.qc_file(WHOLE_STATS)}
    files.update({f"qc_{col}": layout.qc_file(sfx) for col, sfx in QC_SINGLE_FILES.items()})
    if assay in ("Hyb", "Amp"):
        files["qc_target_stats"] = layout.qc_file(TARGET_STATS)
        # spike-in depth: v1 output folder (run --from-bam has no reads to align to the spike-ins)
        files.update({f"qc_{col}": layout.root / "5_QC" / f"{layout.v1_name}{sfx}"
                      for col, sfx in SPIKEIN_FILES.items()})
    return files


def mapping_qc_values(inputs: dict[str, Path], assay: str) -> dict[str, str]:
    """v1 read_extended_qc_stats values (without the duplication columns)."""
    sn_path = inputs["qc_whole_stats"]
    sn = samtools_stats_sn(sn_path)
    for label in ("raw total sequences", "reads mapped", "average length", "insert size average",
                  "average quality"):
        if label not in sn:
            raise InputError(f"samtools stats has no '{label}': {sn_path}")
    raw_total = int(_number(sn_path, sn["raw total sequences"]))
    mapped = int(_number(sn_path, sn["reads mapped"]))
    out = {
        "Mapped_reads": str(mapped),
        "Mapped_rate": f"{(mapped / raw_total) * 100:.2f}" if raw_total > 0 else "-",
        "Read_length": f"{_number(sn_path, sn['average length']):.2f}",
        "Insert_size": f"{_number(sn_path, sn['insert size average']):.2f}",
        "Base_quality": f"{_number(sn_path, sn['average quality']):.2f}",
    }
    for col in QC_SINGLE_FILES:
        out[col] = single_value(inputs[f"qc_{col}"])
    if assay in ("Hyb", "Amp"):
        target_path = inputs["qc_target_stats"]
        target_mapped = None
        for line in _read_lines(target_path):
            if "reads mapped:" in line:  # v1: last matching line wins
                target_mapped = int(_number(target_path, line.strip().split("\t")[2]))
        if target_mapped is None:
            raise InputError(f"target stats has no 'reads mapped:': {target_path}")
        out["On_Target_Rate"] = f"{(target_mapped / mapped) * 100:.2f}" if mapped > 0 else "-"
        for col in SPIKEIN_FILES:
            out[col] = single_value(inputs[f"qc_{col}"])
    return out


def judge_qc(q30_filtered: str, depth: str, species_fraction: str, *, min_q30: float,
             min_depth: float, min_fraction: float) -> str:
    """v1 judge_wgs_qc on the formatted values ('-' counts as 0)."""
    def as_float(text: str) -> float:
        return float(text) if text not in ("-", "") else 0.0
    ok = (as_float(q30_filtered) > min_q30 and as_float(depth) > min_depth
          and as_float(species_fraction) > min_fraction)
    return "PASS" if ok else "FAIL"
