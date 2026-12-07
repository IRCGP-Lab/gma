"""Notation normalisation of the evidence layer (§92 draft acceptance criterion 6; output map r6.9).

The same variant written differently (VCFs of other bcftools versions or callers) must give the same
normalised (Position, REF, ALT) in the evidence layer: v1 record -> components (variants.v1vcf.decompose) ->
bcftools norm -m- -c w + positional trimming + left shift (variants.normalize). Cases:
  N1  deletion in a homopolymer, every anchored position of the run
  N2  insertion (duplication) in a dinucleotide repeat, every position and rotation of the unit
  N3  REF / ALT with extra leading or trailing reference bases
  N4  two SNVs written as one MNV record (v1 merge product, other callers) vs two SNV records
  N5  multi-allelic record vs one record per ALT
  N6  SNV next to an indel written as one complex record vs two records: NOT the same key set
      (normalisation does not split it; the evidence layer splits only an indel followed by SNVs, when the
      reads show the parts)
"""

from __future__ import annotations

from pathlib import Path

import pytest
from conftest import require_tools

from gma_core.variants.normalize import Key, bcftools_normalize, left_normalize
from gma_core.variants.reference import Genome
from gma_core.variants.v1vcf import V1Record, decompose

pytestmark = pytest.mark.resources


@pytest.fixture
def genome(resources_dir: Path) -> Genome:
    return Genome(resources_dir / "reference/NC_000962.3/NC_000962.3.fasta")


def hap(genome: Genome, start: int, end: int, pos: int, ref: str, alt: str) -> str:
    """Sequence of start..end with REF at pos replaced by ALT."""
    assert genome.fetch(pos, pos + len(ref) - 1) == ref
    return genome.fetch(start, pos - 1) + alt + genome.fetch(pos + len(ref), end)


def forms(genome: Genome, key: Key, lo: int, hi: int) -> list[tuple[int, str, str]]:
    """Every anchored indel representation (one anchor base, the unit length) inside lo..hi with the same
    haplotype as key, plus forms with one extra leading / trailing reference base."""
    n = abs(len(key.alt) - len(key.ref))
    target = hap(genome, lo - 5, hi + 5, key.pos, key.ref, key.alt)
    out = []
    for p in range(lo, hi + 1):
        r = genome.fetch(p, p + (n if len(key.ref) > len(key.alt) else 0))
        if len(key.ref) > len(key.alt):
            cands = [(p, r, r[0])]
        else:
            seq = genome.fetch(lo, hi + n)
            units = {seq[i:i + n] for i in range(len(seq) - n + 1)}
            cands = [(p, r, r + u) for u in sorted(units)]
        for c in cands:
            if hap(genome, lo - 5, hi + 5, *c) == target:
                out.append(c)
    extra = []
    for p, r, a in out[:1]:
        extra.append((p - 1, genome.base(p - 1) + r, genome.base(p - 1) + a))   # leading base
        nxt = genome.base(p + len(r))
        extra.append((p, r + nxt, a + nxt))                                      # trailing base
    return out + extra


def norm_keys(genome: Genome, records: list[tuple[int, str, str]], tmp: Path) -> set[Key]:
    out = bcftools_normalize([(f"r{i}", p, r, a) for i, (p, r, a) in enumerate(records)], genome, tmp)
    assert all(x.python_agrees for x in out)
    return {x.key for x in out}


def find_run(genome: Genome, unit: str, times: int, start: int = 761000) -> int:
    """First position >= start of a run of 'unit' repeated at least 'times' (preceded by another base)."""
    seq = genome.fetch(start, start + 200000)
    i = seq.find(unit * times)
    assert i > 0
    while seq[i - len(unit):i] == unit:
        i -= len(unit)
    return start + i


def test_n1_deletion_in_homopolymer(genome: Genome, tmp_path: Path) -> None:
    require_tools("bcftools")
    run = find_run(genome, "C", 5)
    end = run
    while genome.base(end + 1) == "C":
        end += 1
    key = left_normalize(run - 1, genome.fetch(run - 1, run), genome.base(run - 1), genome)
    fs = forms(genome, key, run - 1, end)
    assert len(fs) >= 6
    for i, f in enumerate(fs):
        assert left_normalize(*f, genome) == key, f
        assert norm_keys(genome, [f], tmp_path / f"n1_{i}") == {key}, f


def test_n2_duplication_in_dinucleotide_repeat(genome: Genome, tmp_path: Path) -> None:
    require_tools("bcftools")
    run = find_run(genome, "GC", 3)
    end = run
    while genome.fetch(end + 2, end + 3) == "GC":
        end += 2
    ref = genome.base(run - 1)
    key = left_normalize(run - 1, ref, ref + "GC", genome)
    fs = forms(genome, key, run - 1, end + 1)
    assert len({f[0] for f in fs}) >= 3   # several positions
    for i, f in enumerate(fs):
        assert left_normalize(*f, genome) == key, f
        assert norm_keys(genome, [f], tmp_path / f"n2_{i}") == {key}, f


def test_n3_extra_context_bases(genome: Genome, tmp_path: Path) -> None:
    require_tools("bcftools")
    p = 761155
    b = genome.fetch(p - 2, p + 2)
    snv = Key(p, b[2], "T" if b[2] != "T" else "G")
    padded = (p - 2, b, b[:2] + snv.alt + b[3:])
    assert left_normalize(*padded, genome) == snv
    assert norm_keys(genome, [padded], tmp_path) == {snv}


def test_n4_mnv_record_vs_two_snvs(genome: Genome, tmp_path: Path) -> None:
    require_tools("bcftools")
    p = 761155
    r = genome.fetch(p, p + 1)
    alt = "".join("T" if x != "T" else "G" for x in r)
    rec = V1Record(p, r, [alt], False, 100, (0, 0, 50, 50))
    comps = [c for d in decompose(rec, {}, {}, genome) for c in d.components]
    singles = {Key(p, r[0], alt[0]), Key(p + 1, r[1], alt[1])}
    assert set(comps) == singles
    assert norm_keys(genome, [(c.pos, c.ref, c.alt) for c in comps], tmp_path / "a") == \
        norm_keys(genome, [(k.pos, k.ref, k.alt) for k in singles], tmp_path / "b")


def test_n5_multiallelic_vs_records(genome: Genome, tmp_path: Path) -> None:
    require_tools("bcftools")
    p = 761155
    b = genome.base(p)
    alts = [x for x in "ACGT" if x != b][:2]
    joint = norm_keys(genome, [(p, b, ",".join(alts))], tmp_path / "a")
    split = norm_keys(genome, [(p, b, a) for a in alts], tmp_path / "b")
    assert joint == split == {Key(p, b, a) for a in alts}


def test_n6_complex_record_is_not_split(genome: Genome, tmp_path: Path) -> None:
    """Listed as a case that normalisation does not unify (output columns specification v2)."""
    require_tools("bcftools")
    p = 761155
    x, y, z = genome.fetch(p, p + 2)
    w = "T" if x != "T" else "G"
    complex_rec = (p, x + y + z, w + z)                    # SNV x>w at p and deletion of y
    separate = [(p, x, w), (p, x + y, x)]
    one = norm_keys(genome, [complex_rec], tmp_path / "a")
    two = norm_keys(genome, separate, tmp_path / "b")
    assert one != two and len(one) == 1 and len(two) == 2
    rec = V1Record(p, x + y + z, [w + z], True, 100, (0, 0, 50, 50))
    comps = [c for d in decompose(rec, {}, {}, genome) for c in d.components]
    assert len(comps) == 1   # without reads showing the parts, one complex allele
