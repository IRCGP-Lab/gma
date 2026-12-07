"""csq rounds of the variants pipeline (§84(draft); step 6 fix): each round is one csq haplotype."""

from __future__ import annotations

from gma_core.variants.haplotype import Record
from gma_core.variants.normalize import Key
from gma_core.variants.pipeline import csq_rounds


def rec(pos, ref, alt, mnv="-", group="-", comps=None):
    k = Key(pos, ref, alt)
    return Record(key=k, components=comps or [k], mnv=mnv, group=group)


def where(rounds):
    return {d["id"].rsplit("_", 1)[0]: k for k, recs in rounds.items() for d in recs}


def test_independent_records_share_round_zero() -> None:
    r = csq_rounds([rec(100, "C", "T"), rec(200, "G", "A"), rec(300, "AC", "A")])
    assert list(r) == [0] and len(r[0]) == 3


def test_two_alleles_at_one_position_are_kept_apart() -> None:
    w = where(csq_rounds([rec(763884, "C", "T"), rec(763886, "C", "A"), rec(763886, "C", "G")]))
    assert w == {"763884_C_T": 0, "763886_C_A": 0, "763886_C_G": 1}


def test_haplotypes_of_one_codon_are_kept_apart() -> None:
    t1, g3 = Key(761154, "T", "C"), Key(761156, "G", "A")
    recs = [rec(761154, "T", "C", "haplotype:snv", "Rv0667:450"),
            rec(761156, "G", "A", "haplotype:snv", "Rv0667:450"),            # trans: no shared position
            rec(761154, "TCG", "CCA", "haplotype:merged", "Rv0667:450", [t1, g3]),
            rec(761160, "C", "T")]
    w = where(csq_rounds(recs))
    assert w == {"761154_T_C": 0, "761156_G_A": 1, "761154_TCG_CCA": 2, "761160_C_T": 0}


def test_overlapping_deletion_and_snv_are_kept_apart() -> None:
    w = where(csq_rounds([rec(2154999, "TGA", "T"), rec(2155000, "G", "C"), rec(2155010, "A", "G")]))
    assert w == {"2154999_TGA_T": 0, "2155000_G_C": 1, "2155010_A_G": 0}


def test_fallback_snv_of_a_codon_group_is_kept_apart() -> None:
    # step 7 fix: a fallback SNV (Phase not resolved) and a haplotype SNV of one codon in one round
    # were read by csq as one haplotype
    recs = [rec(656190, "G", "C", "haplotype:snv", "Rv0565c:427"),
            rec(656191, "T", "C", "phase_not_resolved:haplotypes_below_floor", "Rv0565c:427"),
            rec(656193, "G", "C")]
    w = where(csq_rounds(recs))
    assert w == {"656190_G_C": 0, "656191_T_C": 1, "656193_G_C": 0}
