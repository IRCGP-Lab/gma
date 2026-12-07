"""Final VCF of run (upstream CallStage, stage version 3) and recall VCFs (interpret PileupStage, stage
version 2; v2.0.1): the bcftools header definitions are kept, the lines that differ between installations
or runs are removed or made path-free, records are unchanged (TB-GPDB TASK09: `bcftools norm` refused the
earlier three-line header; limitation L18 of v2.0)."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from gma_core.interpret import PileupStage
from gma_core.upstream import CallStage, canonical_vcf
from gma_core.variants import recall as rc

CHROM = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN01\n"
BODY = [
    "NC_000962.3\t5\t.\tA\tG\t50\t.\tDP=40;DP4=0,0,20,20;MQ=60\tGT:PL\t1:60,0\n",
    "NC_000962.3\t9\t.\tAC\tA\t40\t.\tINDEL;DP=35;DP4=1,0,17,17;MQ=60\tGT:PL\t1:55,0\n",
]


def bcftools_head(reference: str) -> list[str]:
    return [
        "##fileformat=VCFv4.2\n",
        '##FILTER=<ID=PASS,Description="All filters passed">\n',
        f"##reference=file://{reference}\n",
        "##contig=<ID=NC_000962.3,length=4411532>\n",
        '##ALT=<ID=*,Description="Represents allele(s) other than observed.">\n',
        '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">\n',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw read depth">\n',
        '##INFO=<ID=DP4,Number=4,Type=Integer,Description="Number of high-quality ref-forward , ref-reverse, '
        'alt-forward and alt-reverse bases">\n',
        '##INFO=<ID=MQ,Number=1,Type=Integer,Description="Root-mean-square mapping quality">\n',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="List of Phred-scaled genotype likelihoods">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        "##bcftools_viewVersion=1.23+htslib-1.23\n",
        f"##bcftools_viewCommand=view -e 'DP <= 30' {reference}; Date=Thu Nov 27 01:02:03 2026\n",
        "##fileDate=20261127\n",
        CHROM,
    ]


def test_definitions_kept_varying_lines_removed() -> None:
    text = canonical_vcf(BODY, bcftools_head("/a/ref/NC_000962.3.fasta"), "WGS", "two pileups")
    head = [x for x in text.splitlines(keepends=True) if x.startswith("#")]
    assert head[0] == "##fileformat=VCFv4.2\n"
    assert head[1].startswith("##source=gma-core run: v1 WGS calling block, whole reference, two pileups")
    assert "##reference=NC_000962.3.fasta\n" in head
    kinds = [x.split("=", 1)[0] for x in head]
    assert kinds.count("##INFO") == 4 and kinds.count("##FORMAT") == 2
    assert {"##FILTER", "##ALT", "##contig"} <= set(kinds)
    assert not any(x.startswith(("##bcftools", "##fileDate")) for x in head)
    assert head[-1] == CHROM
    assert text.endswith("".join(BODY))  # records unchanged


def test_same_file_for_other_installation_paths() -> None:
    a = canonical_vcf(BODY, bcftools_head("/a/ref/NC_000962.3.fasta"), "Hyb", "one pileup")
    b = canonical_vcf(BODY, bcftools_head("/elsewhere/x/NC_000962.3.fasta"), "Hyb", "one pileup")
    assert a == b


def test_stage_version_bumped() -> None:
    assert CallStage.version == "4"  # v2.0.1: 3 header definitions (this item), 4 work-folder record


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_bcftools_norm_reads_the_final_vcf(tmp_path: Path) -> None:
    new = tmp_path / "new.vcf"
    new.write_text(canonical_vcf(BODY, bcftools_head("/a/NC_000962.3.fasta"), "WGS", "two pileups"))
    old = tmp_path / "old.vcf"  # the earlier three-line header
    old.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=NC_000962.3,length=4411532>\n##source=x\n" + CHROM + "".join(BODY)
    )
    env = {"OMP_NUM_THREADS": "1", "PATH": str(Path(shutil.which("bcftools")).parent)}

    def norm(path: Path) -> subprocess.CompletedProcess:
        return subprocess.run(
            ["bcftools", "norm", "-m", "-any", "-Ov", "-o", str(path) + ".norm", str(path)],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )

    assert norm(new).returncode == 0
    assert norm(old).returncode != 0
    got = [x for x in Path(str(new) + ".norm").read_text().splitlines(keepends=True) if not x.startswith("#")]
    assert got == BODY


# ---------------------------------------------------------------- recall VCFs (v2.0.1)


def recall_head(reference: str) -> list[str]:
    """bcftools call / view header of the recall (mpileup, view -R, call, view -e; no --no-version)."""
    head = bcftools_head(reference)
    return [*head[:-1], f"##bcftools_mpileupCommand=mpileup -B -d 8000 -f {reference} /x/s.bam\n",
            "##bcftools_callVersion=1.23+htslib-1.23\n",
            "##bcftools_callCommand=call --ploidy 1 -v -c -o /x/raw.vcf /x/p.bcf; Date=Fri Nov 28 2026\n",
            head[-1]]


@pytest.mark.parametrize("mode", ["v1filters", "nodp", "candidates"])
def test_recall_definitions_kept_and_portable(mode: str) -> None:
    a = rc.canonical_vcf(BODY, recall_head("/a/ref/NC_000962.3.fasta"), "WGS", mode)
    b = rc.canonical_vcf(BODY, recall_head("/b/other/NC_000962.3.fasta"), "WGS", mode)
    assert a == b  # other installation paths: same file
    head = [x for x in a.splitlines(keepends=True) if x.startswith("#")]
    assert head[0] == "##fileformat=VCFv4.2\n"
    assert head[1] == f"##source=gma-core recall: v1 WGS calling block in the Group 1-2 windows, {mode}\n"
    kinds = [x.split("=", 1)[0] for x in head]
    assert kinds.count("##INFO") == 4 and kinds.count("##FORMAT") == 2
    assert {"##FILTER", "##ALT", "##contig", "##reference"} <= set(kinds)
    assert not any(x.startswith(("##bcftools", "##fileDate")) or "/" in x for x in head[:-1])
    assert head[-1] == CHROM and a.endswith("".join(BODY))


def test_call_and_recall_share_the_header_rule() -> None:
    final = canonical_vcf(BODY, bcftools_head("/a/NC_000962.3.fasta"), "WGS", "two pileups")
    recall = rc.canonical_vcf(BODY, bcftools_head("/a/NC_000962.3.fasta"), "WGS", "nodp")
    strip = [x for x in final.splitlines() if not x.startswith("##source")]
    assert strip == [x for x in recall.splitlines() if not x.startswith("##source")]


def test_pileup_stage_version_bumped() -> None:
    assert int(PileupStage.version) >= 2  # 2: header definitions (L18); 3: v2.1 E2 amplicon depth


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_bcftools_norm_reads_the_recall_vcf(tmp_path: Path) -> None:
    new = tmp_path / "recall_nodp.vcf"
    new.write_text(rc.canonical_vcf(BODY, recall_head("/a/NC_000962.3.fasta"), "WGS", "nodp"))
    env = {"OMP_NUM_THREADS": "1", "PATH": str(Path(shutil.which("bcftools")).parent)}
    cp = subprocess.run(["bcftools", "norm", "-m", "-any", "-Ov", "-o", str(new) + ".norm", str(new)],
                        capture_output=True, text=True, env=env, check=False)
    assert cp.returncode == 0, cp.stderr
    got = [x for x in Path(str(new) + ".norm").read_text().splitlines(keepends=True) if not x.startswith("#")]
    assert got == BODY
