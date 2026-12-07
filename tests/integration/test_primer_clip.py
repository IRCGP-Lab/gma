"""Integration: Amp effective depth with primer-derived bases removed (DECISIONS §81).

A synthetic 1,000-bp reference named NC_000962.3 (fixed seed) and one amplicon:
forward primer 101-120, insert 121-200, reverse primer 201-220. Reads span the
whole amplicon (primer + insert + primer), both strands. Without clipping every
amplicon position has depth N; after `samtools ampliconclip --both-ends` (the
engine's command) the primer positions have depth 0 and the insert keeps N.
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest
from conftest import require_tools

from gma_core.interpret import assessability as asm

pytestmark = pytest.mark.integration
N_READS = 30


def make_inputs(tmp: Path) -> tuple[Path, Path, Path]:
    import pysam

    rng = random.Random(20261121)
    seq = "".join(rng.choice("ACGT") for _ in range(1000))
    ref = tmp / "ref.fa"
    ref.write_text(">NC_000962.3\n" + "\n".join(seq[i:i + 70] for i in range(0, 1000, 70)) + "\n")
    pysam.faidx(str(ref))
    bam = tmp / "amp.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": 1000}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for i in range(N_READS):
            a = pysam.AlignedSegment(h.header)
            a.query_name = f"r{i}"
            a.flag = 16 if i % 2 else 0
            a.reference_id = 0
            a.reference_start = 100
            a.mapping_quality = 60
            a.cigarstring = "120M"
            a.query_sequence = seq[100:220]
            a.query_qualities = pysam.qualitystring_to_array("I" * 120)
            h.write(a)
    pysam.index(str(bam))
    bed = tmp / "primers.bed"
    bed.write_text("NC_000962.3\t100\t120\tamp1_LEFT\t1\t+\nNC_000962.3\t200\t220\tamp1_RIGHT\t1\t-\n")
    return ref, bam, bed


def depth(tmp: Path, ref: Path, bam: Path, tag: str) -> dict[int, int]:
    regions = tmp / f"{tag}.regions.tsv"
    regions.write_text(asm.regions_text([(95, 230)]))
    bcf, query = tmp / f"{tag}.bcf", tmp / f"{tag}.tsv"
    for argv in (asm.mpileup_argv(8000, ref, regions, bcf, bam), asm.query_argv(query, bcf)):
        subprocess.run([str(x) for x in argv], check=True, capture_output=True)
    return asm.parse_query(query)


def test_primer_bases_do_not_count(tmp_path: Path) -> None:
    require_tools("samtools", "bcftools")
    ref, bam, bed = make_inputs(tmp_path)
    before = depth(tmp_path, ref, bam, "before")
    assert before.get(110) == N_READS and before.get(150) == N_READS and before.get(210) == N_READS
    clipped, srt = tmp_path / "clipped.bam", tmp_path / "clipped.sorted.bam"
    for argv in (asm.ampliconclip_argv(bed, bam, clipped), asm.sort_argv(clipped, srt),
                 asm.index_argv(srt)):
        subprocess.run([str(x) for x in argv], check=True, capture_output=True)
    after = depth(tmp_path, ref, srt, "after")
    assert all(after.get(p, 0) == 0 for p in range(101, 121))   # forward primer
    assert all(after.get(p, 0) == 0 for p in range(201, 221))   # reverse primer
    assert all(after.get(p) == N_READS for p in range(121, 201))  # insert unchanged
