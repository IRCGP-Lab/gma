"""Shared fixtures. Test data in the repository is synthetic only.

Environment variables:
    GMA_V2_RESOURCES         resource root with the pinned DB bundles (tests marked
                             'resources' are skipped without it)
    GMA_V2_REGRESSION_ROOT   folder outside git with development-set sample lists
                             (tests marked 'regression' are skipped without it)
GMA_V2_ALLOW_TRACKED_CHANGES=1 is set for every test (§91 run records: a run from a work tree with tracked
changes is refused otherwise).
Isolation (§85 step 8, 3-6): the tool thread variables that the engine reads or sets
(OMP_NUM_THREADS, JAVA_TOOL_OPTIONS, _JAVA_OPTIONS, JDK_JAVA_OPTIONS) are removed for every test,
so a calling script's environment does not change the results.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
FIXTURES = REPO / "tests" / "fixtures"

BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\t"
                  "new_est_reads\tfraction_total_reads")


THREAD_VARIABLES = ("OMP_NUM_THREADS", "JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS", "JDK_JAVA_OPTIONS")


# Fixed thread cap for the engine commands that the tests run as subprocesses (PI 2026-12-05). Without
# run.max_threads the cap is the DECISIONS §82 formula at start, which depends on the server load: at a
# 1-minute load above about 163 on 224 CPUs it falls below 16 and the CLI tests fail. run.max_threads is a
# scheduling key (not in Non_default_parameters, not in the evidence settings check), so the outputs the tests
# check do not change. 16 = the largest jobs x threads (chunks x jobs x threads for batch-run) that a test
# asks for.
TEST_MAX_THREADS = 16
ENGINE_COMMANDS = ("run", "interpret", "preflight", "batch-evidence", "batch-interpret", "batch-run")


def pin_threads(cmd: list[str]) -> list[str]:
    """cmd with --set run.max_threads=TEST_MAX_THREADS appended when cmd[1] is an engine command and the test
    does not set run.max_threads itself."""
    if len(cmd) > 1 and cmd[1] in ENGINE_COMMANDS and not any(
            str(a).replace(" ", "").startswith("run.max_threads=") for a in cmd):
        return [*cmd, "--set", f"run.max_threads={TEST_MAX_THREADS}"]
    return cmd


@pytest.fixture(autouse=True)
def _isolated_thread_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    for name in THREAD_VARIABLES:
        monkeypatch.delenv(name, raising=False)


@pytest.fixture(autouse=True)
def _allow_tracked_changes(monkeypatch: pytest.MonkeyPatch) -> None:
    """Tests run from a development work tree: the §91 refusal of tracked changes is switched off (and
    recorded) except where a test checks the refusal itself."""
    monkeypatch.setenv("GMA_V2_ALLOW_TRACKED_CHANGES", "1")


@pytest.fixture
def repo_root() -> Path:
    return REPO


@pytest.fixture
def resources_dir() -> Path:
    value = os.environ.get("GMA_V2_RESOURCES")
    if not value or not Path(value).is_dir():
        pytest.skip("GMA_V2_RESOURCES not set")
    return Path(value)


@pytest.fixture(scope="module")
def resources_dir_module() -> Path:
    value = os.environ.get("GMA_V2_RESOURCES")
    if not value or not Path(value).is_dir():
        pytest.skip("GMA_V2_RESOURCES not set")
    return Path(value)


@pytest.fixture
def regression_root() -> Path:
    value = os.environ.get("GMA_V2_REGRESSION_ROOT")
    if not value or not Path(value).is_dir():
        pytest.skip("GMA_V2_REGRESSION_ROOT not set")
    return Path(value)


def require_tools(*names: str) -> None:
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        pytest.skip(f"tools not on PATH: {', '.join(missing)}")


def require_command(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        pytest.skip(f"{name} not installed on PATH")
    return path


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_bracken(path: Path, rows: list[tuple[str, int, int, float]]) -> Path:
    """Write a synthetic Bracken S-level file: (name, taxid, new_est_reads, fraction)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [BRACKEN_HEADER]
    for name, taxid, reads, frac in rows:
        lines.append(f"{name}\t{taxid}\tS\t{reads}\t0\t{reads}\t{frac:.5f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_fastqc(path: Path, quality_counts: dict[int, int], total_bases: str = "1 Mbp") -> Path:
    """Write a minimal synthetic fastqc_data.txt with the modules v1 parses."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["##FastQC\t0.12.1", ">>Basic Statistics\tpass", "#Measure\tValue",
             "Filename\tsynthetic.fastq.gz", f"Total Bases\t{total_bases}", ">>END_MODULE",
             ">>Per sequence quality scores\tpass", "#Quality\tCount"]
    lines += [f"{q}\t{float(c)}" for q, c in sorted(quality_counts.items())]
    lines.append(">>END_MODULE")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


QC_MTBC = {".depth.average": "70.1738", ".MAPQ": "46.9745", ".depth.001X": "99.91",
           ".depth.050X": "80.5", ".depth.100X": "10.25"}


def make_v1_sample(root: Path, sample: str, bracken_rows: list[tuple[str, int, int, float]] | None,
                   *, kreport: bool = False, qc: dict[str, str] | None = None,
                   assay: str = "WGS") -> Path:
    """Create a synthetic v1 results folder for one sample."""
    out = root / sample / "output"
    if bracken_rows is not None:
        write_bracken(out / "8_Kraken2" / f"{sample}.S.braken", bracken_rows)
    if kreport:
        (out / "8_Kraken2").mkdir(parents=True, exist_ok=True)
        (out / "8_Kraken2" / f"{sample}.kreport").write_text(
            "100.00\t100\t100\t0\t0\tU\t0\tunclassified\n", encoding="utf-8")
    for name in ("R1", "R2", "Filtered_R1", "Filtered_R2"):
        write_fastqc(out / "3_fastqc" / f"{sample}_{name}_fastqc" / "fastqc_data.txt",
                     {20: 10, 35: 90})
    if qc is not None:
        qc_dir = out / "5_QC"
        qc_dir.mkdir(parents=True, exist_ok=True)
        stats = ["SN\traw total sequences:\t1000", "SN\treads mapped:\t900",
                 "SN\treads duplicated:\t10", "SN\taverage length:\t150",
                 "SN\tinsert size average:\t300.5", "SN\taverage quality:\t35.2"]
        (qc_dir / f"{sample}_dup_removed.whole.stats").write_text("\n".join(stats) + "\n")
        for suffix, value in qc.items():
            (qc_dir / f"{sample}{suffix}").write_text(value + "\n")
        if assay in ("Hyb", "Amp"):
            (qc_dir / f"{sample}_dup_removed.target.stats").write_text("SN\treads mapped:\t450\n")
            for i in (1, 2, 3):
                (qc_dir / f"{sample}_SpikeIn{i}.depth").write_text(f"{i}0.0\n")
    return out


def keys_off(assay: str) -> list[str]:
    """--config of the keys-off = v2.1.0 behaviour (PI 12-03 night 19: the v2.2 approved values are the
    profile defaults): tests of a v2.1 feature, and of one v2.2 key at a time, start from it."""
    return ["--config", str(REPO / "tests" / "configs" / f"keys_off_v2_1_{assay.lower()}.toml")]


def python_exe() -> str:
    return sys.executable


def read_reference(fasta: Path) -> str:
    return "".join(line.strip() for line in fasta.read_text().splitlines()
                   if not line.startswith(">"))


def write_v1_bam(out: Path, sample: str, reference: Path, *, start: int = 761050, n_reads: int = 40,
                 length: int = 100, snvs: dict[int, str] | None = None) -> Path:
    """Synthetic v1 BAM (4_Aligned_Bams/<s>_dup_removed.bam + .bai): n_reads unpaired reads
    matching the reference at 1-based start (so depth n_reads at start..start+length-1),
    with the alt bases of snvs ({pos: base}) in every read; also writes the v1 final VCF
    (6_Variant_Call/<s>_filtered.vcf) with those SNVs and the v1 depth table
    (5_QC/<s>_dup_removed.depth, covered positions only)."""
    import pysam

    seq = read_reference(reference)
    snvs = snvs or {}
    vcf = out / "6_Variant_Call" / f"{sample}_filtered.vcf"
    vcf.parent.mkdir(parents=True, exist_ok=True)
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=NC_000962.3,length=4411532>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample"]
    for pos, alt in sorted(snvs.items()):
        lines.append(f"NC_000962.3\t{pos}\t.\t{seq[pos - 1]}\t{alt}\t200\t.\t"
                     f"DP={n_reads};DP4=0,0,{n_reads},0\tGT\t1")
    vcf.write_text("\n".join(lines) + "\n")
    seq = "".join(snvs.get(i + 1, b) for i, b in enumerate(seq[:start + length])) + seq[start + length:]
    bam = out / "4_Aligned_Bams" / f"{sample}_dup_removed.bam"
    bam.parent.mkdir(parents=True, exist_ok=True)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "NC_000962.3", "LN": len(seq)}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as handle:
        for i in range(n_reads):
            a = pysam.AlignedSegment(handle.header)
            a.query_name = f"r{i}"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = start - 1
            a.mapping_quality = 60
            a.cigarstring = f"{length}M"
            a.query_sequence = seq[start - 1:start - 1 + length]
            a.query_qualities = pysam.qualitystring_to_array("I" * length)
            handle.write(a)
    pysam.index(str(bam))
    depth = out / "5_QC" / f"{sample}_dup_removed.depth"
    depth.parent.mkdir(parents=True, exist_ok=True)
    depth.write_text("#CHROM\tPOS\tdepth\n" + "".join(
        f"NC_000962.3\t{p}\t{n_reads}\n" for p in range(start, start + length)))
    return bam
