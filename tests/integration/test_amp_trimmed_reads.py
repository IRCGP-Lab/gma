"""Amp primer note (§84): reads of a samtools ampliconclip BAM lose NM/MD when clipped; the
primer-trimmed allele counts of non-SNV changes do not need NM (step 7 fix)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.judge.evidence import collect
from gma_core.variants.reference import Genome

pytestmark = [pytest.mark.integration, pytest.mark.resources]
POS = 2154229  # katG: AC -> A deletes 2154230


def test_deletion_counted_without_nm(resources_dir_module: Path, tmp_path: Path) -> None:
    import pysam

    genome = Genome(resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta")
    start, length = 2154150, 120
    seq = genome.fetch(start, start + length)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": 4411532}]}
    bam = tmp_path / "c.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for i in range(6):
            a = pysam.AlignedSegment(h.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = f"r{i}", 0, 0, start - 1
            off = POS - start + 1  # first base after the anchor
            a.query_sequence = seq[:off] + seq[off + 1:]
            a.cigarstring = f"{off}M1D{length - off}M"
            a.mapping_quality = 60
            a.query_qualities = pysam.qualitystring_to_array("I" * length)
            if i < 2:
                a.set_tag("NM", 1)  # unclipped read; clipped ones have no NM
            h.write(a)
    pysam.index(str(bam))
    with pysam.AlignmentFile(str(bam)) as b:
        assert len(collect(b, POS, "AC", "A", genome)) == 2
        reads = collect(b, POS, "AC", "A", genome, require_nm=False)
    assert len(reads) == 6 and {r[1] for r in reads} == {"alt"} and reads[-1][4] is None
