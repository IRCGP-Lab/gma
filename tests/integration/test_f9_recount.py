"""F9 step 4-2: allele recount and fragments on a synthetic BAM (pinned reference).

Pairs of overlapping mates (fragment = one query name) over rpoB codon 450
(761154-761156): fragments 0-9 carry 761155 C>T and 761156 G>C together (one
codon), fragments 10-14 carry only 761155 C>T, fragments 15-29 are reference.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from conftest import read_reference, require_tools

from gma_core.variants import recount as rc
from gma_core.variants.normalize import Key
from gma_core.variants.reference import Genome

pytestmark = [pytest.mark.integration, pytest.mark.resources]
START = 761100  # 1-based first base of both mates (100 bp, fully overlapping)


def make_bam(tmp: Path, seq: str) -> Path:
    import pysam

    bam = tmp / "s.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": len(seq)}]}
    reads = []
    for i in range(30):
        frag = list(seq[START - 1:START - 1 + 100])
        if i < 15:
            frag[761155 - START] = "T"
        if i < 10:
            frag[761156 - START] = "C"
        for mate, flag in ((1, 99), (2, 147)):
            reads.append((f"f{i}", flag, "".join(frag), mate))
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for name, flag, s, mate in reads:
            a = pysam.AlignedSegment(h.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, START - 1
            a.mapping_quality, a.cigarstring, a.query_sequence = 60, "100M", s
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.next_reference_id, a.next_reference_start = 0, START - 1
            a.template_length = 100 if mate == 1 else -100
            h.write(a)
    sorted_bam = tmp / "s.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam))
    pysam.index(str(sorted_bam))
    return sorted_bam


def test_recount_and_fragments(resources_dir: Path, tmp_path: Path) -> None:
    require_tools("bcftools")
    import pysam

    fasta = resources_dir / "reference/NC_000962.3/NC_000962.3.fasta"
    genome = Genome(fasta)
    bam = make_bam(tmp_path, read_reference(fasta))
    targets = [761155, 761156]
    (tmp_path / "t.tsv").write_text(rc.regions_text((p, p) for p in targets))
    (tmp_path / "w.tsv").write_text(rc.regions_text(rc.windows((p, p) for p in targets)))
    for argv in (rc.recount_argv(8000, fasta, tmp_path / "w.tsv", tmp_path / "p.bcf", bam),
                 rc.view_targets_argv(tmp_path / "p.bcf", tmp_path / "t.tsv", tmp_path / "t.vcf")):
        subprocess.run([str(x) for x in argv], check=True, capture_output=True)
    snv, indel = rc.parse_pileup(tmp_path / "t.vcf")
    assert sorted(snv) == targets
    c = rc.lookup(Key(761155, "C", "T"), None, snv, indel, genome)
    # overlapping mates: bcftools counts one base per fragment pair (overlap detection)
    assert c.found and c.ad_alt + c.ad_ref == c.depth
    assert c.ad_alt in (15, 30) and c.adf_alt + c.adr_alt == c.ad_alt
    assert not rc.lookup(Key(761155, "C", "A"), None, snv, indel, genome).found
    with pysam.AlignmentFile(str(bam)) as h:
        assert rc.alt_fragments(h, Key(761155, "C", "T"), genome) == 15   # mates once
        assert rc.alt_fragments(h, Key(761156, "G", "C"), genome) == 10
        co = rc.cooccurrence(h, [(761155, "C", "T"), (761156, "G", "C")])
        assert (co.joint, co.partial, co.ref) == (10, 5, 15)
        assert co.fraction == pytest.approx(10 / 30)


def test_windows_merge() -> None:
    assert rc.windows([(100, 100), (6000, 6000), (20000, 20001)]) == [(1, 11000), (15000, 25001)]
