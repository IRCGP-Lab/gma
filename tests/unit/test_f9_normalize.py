"""F9 step 4-1: normalisation (bcftools norm -m- + position-based trimming; DECISIONS §52, §71).

Caller representations from §71 (non-minimal forms inside repeats) and the §52 F9
examples must normalise to the same key as the WHO name of the variant.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from conftest import require_tools

from gma_core.variants.genes import GeneModels
from gma_core.variants.hgvs import convert_nuc
from gma_core.variants.normalize import Key, bcftools_normalize, left_normalize, trim
from gma_core.variants.reference import Genome

pytestmark = pytest.mark.resources


def test_trim_is_positional_not_rstrip() -> None:
    # v1 RAV_v1.1.py: 'GCC'.rstrip('C') style trimming gave G>G (DECISIONS §52, F9 cause 2)
    assert trim(781406, "GC", "GCC") == (781406, "G", "GC")
    assert trim(100, "CGGGG", "CGGG") == (100, "CG", "C")
    assert trim(100, "ACG", "ATG") == (101, "C", "T")      # MNV-like record with common flanks
    assert trim(100, "GGTG", "GGTGTG") == (100, "G", "GGT")  # left alignment comes after


@pytest.fixture
def ref(resources_dir: Path):
    genome = Genome(resources_dir / "reference/NC_000962.3/NC_000962.3.fasta")
    genes = GeneModels(resources_dir / "gma_rdb_2.0.0-rc5/regions/gene_regions.tsv")
    return genome, genes


def who_key(ref, name: str) -> Key:
    genome, genes = ref
    gene, rest = name.split("_", 1)
    conv = convert_nuc(genes.genes[gene], rest[2:], genome)
    assert conv["status"] == "ok", conv
    return left_normalize(conv["pos"], conv["ref"], conv["alt"], genome)


def norm_one(ref, pos: int, r: str, a: str, tmp: Path) -> Key:
    genome, _ = ref
    out = bcftools_normalize([("x", pos, r, a)], genome, tmp)
    assert len(out) == 1 and out[0].python_agrees
    return out[0].key


def repeat_context(genome: Genome, key: Key) -> tuple[int, str, str]:
    """Caller-style form: REF/ALT extended right over the whole repeat run after the anchor."""
    ins = key.alt[1:] if len(key.alt) > len(key.ref) else ""
    dele = key.ref[1:] if len(key.ref) > len(key.alt) else ""
    unit = ins or dele
    end = key.pos + len(key.ref) - 1
    while genome.fetch(end + 1, end + len(unit)) == unit:
        end += len(unit)
    ref_seq = genome.fetch(key.pos, end)
    if ins:
        return key.pos, ref_seq, ref_seq[0] + ins + ref_seq[1:]
    return key.pos, ref_seq, ref_seq[0] + ref_seq[1 + len(dele):]


@pytest.mark.parametrize("pos, r, a, who", [
    (4408087, "CGGGG", "CGGG", "gid_c.115delC"),        # §71 caller form
    (4407909, "GGTG", "GGTGTG", "gid_c.292_293dupAC"),  # §71 caller form
])
def test_section71_caller_forms(ref, tmp_path: Path, pos, r, a, who) -> None:
    require_tools("bcftools")
    assert norm_one(ref, pos, r, a, tmp_path) == who_key(ref, who)


@pytest.mark.parametrize("who", ["gid_c.102delG", "gid_c.351delG", "pncA_c.-5delG"])
def test_repeat_context_forms(ref, tmp_path: Path, who: str) -> None:
    """GCCCCC>GCCCC-style forms (§71) and pncA c.-5delG (§52): minimal, one trailing reference
    base, and the whole repeat run as context all normalise to the WHO key."""
    require_tools("bcftools")
    genome, _ = ref
    key = who_key(ref, who)
    trailing = (key.pos, key.ref + genome.base(key.pos + len(key.ref)),
                key.alt + genome.base(key.pos + len(key.ref)))
    context = repeat_context(genome, key)
    assert len(context[1]) > len(key.ref)  # really inside a repeat
    for i, (p, r, a) in enumerate([(key.pos, key.ref, key.alt), trailing, context]):
        assert norm_one(ref, p, r, a, tmp_path / str(i)) == key, (who, p, r, a)
    if who == "gid_c.102delG":
        assert context[1] == "GCCCCC" and context[2] == "GCCCC"


def test_rpsL_insertion_not_destroyed(ref, tmp_path: Path) -> None:
    require_tools("bcftools")
    k = norm_one(ref, 781406, "GC", "GCC", tmp_path)
    assert k.kind == "INDEL" and len(k.alt) == len(k.ref) + 1 and k.alt[1:] == "C"


def test_multiallelic_split(ref, tmp_path: Path) -> None:
    require_tools("bcftools")
    genome, _ = ref
    base = genome.base(761155)
    out = bcftools_normalize([("m", 761155, base, "T,G")], genome, tmp_path)
    assert sorted(r.key.text() for r in out) == [f"761155:{base}:G", f"761155:{base}:T"]
    assert all(r.id == "m" for r in out)
