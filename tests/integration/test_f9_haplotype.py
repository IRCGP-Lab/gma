"""Same-codon variants by haplotype counting (§84) on synthetic BAMs (pinned reference,
rpoB codon 450 = 761154-761156 'TCG' Ser, codon 451 = 761157-761159).

(a) fixed SNV + minority SNV (15%) in one codon -> SNV (0.85) and merged change (0.15)
(b) two minority SNVs on different fragments (trans) -> two SNVs
(c) two fixed SNVs on the same fragments -> one merged change
(d) too few fragments over every position -> per-position SNVs, 'Phase not resolved'
(e) two haplotypes giving the same amino-acid change -> the call uses the VAF sum
(f) all three positions changed -> one merged change over the codon
(g) alt with 6 fragments at its position split 3 + 3 over two haplotypes -> one per-position SNV
    with 'Phase not resolved' (fallback, §84)
(h) alt only in fragments with a non-candidate base at the other codon position -> those fragments
    leave the haplotype count; the alt is a per-position SNV with 'Phase not resolved' (§85)
Silent codon change (AGC -> TCG style, Ser -> Ser) stays one merged record (no split back).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from conftest import read_reference

from gma_core.variants.genes import GeneModels
from gma_core.variants.haplotype import (
    FALLBACK_MNV,
    PHASE_NOTE,
    HaplotypeThresholds,
    codon_records,
    count_codon,
)
from gma_core.variants.normalize import Key
from gma_core.variants.reference import Genome

pytestmark = [pytest.mark.integration, pytest.mark.resources]
START = 761100


def make_bam(tmp: Path, seq: str, n: int, edits, start=lambda i: START, length=100) -> Path:
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": len(seq)}]}
    bam = tmp / "h.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for i in range(n):
            s0 = start(i)
            frag = list(seq[s0 - 1:s0 - 1 + length])
            for pos, base in edits(i):
                if s0 <= pos < s0 + length:
                    frag[pos - s0] = base
            for flag in (99, 147):
                a = pysam.AlignedSegment(h.header)
                a.query_name, a.flag, a.reference_id, a.reference_start = f"f{i}", flag, 0, s0 - 1
                a.mapping_quality, a.cigarstring, a.query_sequence = 60, f"{length}M", "".join(frag)
                a.query_qualities = pysam.qualitystring_to_array("I" * length)
                a.next_reference_id, a.next_reference_start = 0, s0 - 1
                a.template_length = length if flag == 99 else -length
                h.write(a)
    out = tmp / "h.sorted.bam"
    pysam.sort("-o", str(out), str(bam))
    pysam.index(str(out))
    return out


@pytest.fixture(scope="module")
def env(resources_dir_module: Path):
    fasta = resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta"
    return dict(seq=read_reference(fasta), genome=Genome(fasta),
                genes=GeneModels(resources_dir_module / "gma_rdb_2.0.0-rc5/regions/gene_regions.tsv"))


def run(env, tmp_path, n, edits, keys, **kw):
    import pysam

    bam = make_bam(tmp_path, env["seq"], n, edits, **kw)
    with pysam.AlignmentFile(str(bam)) as h:
        return codon_records(keys, h, env["genes"], env["genome"], HaplotypeThresholds())


T1, C2, G3 = Key(761154, "T", "C"), Key(761155, "C", "T"), Key(761156, "G", "A")


def test_a_fixed_and_minority_snv(env, tmp_path) -> None:
    recs, summ = run(env, tmp_path, 100, lambda i: [(761154, "C")] + ([(761156, "A")] if i < 15 else []),
                     [T1, G3])
    by = {(r.key.pos, r.key.ref, r.key.alt): r for r in recs}
    snv = by[(761154, "T", "C")]
    mer = by[(761154, "TCG", "CCA")]
    assert (snv.ad_alt, snv.depth, snv.mnv) == (85, 100, "haplotype:snv")
    assert (mer.ad_alt, mer.depth, mer.mnv, mer.components) == (15, 100, "haplotype:merged", [T1, G3])
    assert snv.adf_alt == 85 and snv.adr_alt == 85 and mer.window == "761154:TCG>CCA"
    assert len(recs) == 2 and summ[0]["spanning"] == 100


def test_b_trans_minority_snvs(env, tmp_path) -> None:
    edits = lambda i: [(761154, "C")] if i < 10 else ([(761156, "A")] if i < 20 else [])  # noqa: E731
    recs, _ = run(env, tmp_path, 100, edits, [T1, G3])
    assert sorted((r.key.text(), r.ad_alt, r.mnv) for r in recs) == [
        ("761154:T:C", 10, "haplotype:snv"), ("761156:G:A", 10, "haplotype:snv")]


def test_c_cis_fixed_snvs(env, tmp_path) -> None:
    recs, _ = run(env, tmp_path, 60, lambda i: [(761154, "C"), (761156, "A")], [T1, G3])
    assert [(r.key.text(), r.ad_alt, r.depth) for r in recs] == [("761154:TCG:CCA", 60, 60)]


def test_d_too_few_spanning_fragments(env, tmp_path) -> None:
    # reads end at 761155: only 3 fragments (started later) cover 761156
    recs, summ = run(env, tmp_path, 40, lambda i: [(761154, "C"), (761156, "A")], [T1, G3],
                     start=lambda i: 761060 if i < 37 else START, length=96)
    assert summ[0]["status"] == "phase_not_resolved" and summ[0]["spanning"] == 3
    assert sorted(r.key.text() for r in recs) == ["761154:T:C", "761156:G:A"]
    assert {r.note for r in recs} == {PHASE_NOTE} and {r.depth for r in recs} == {None}


def test_e_same_amino_acid_from_two_haplotypes(env, tmp_path) -> None:
    # TCG (Ser) -> TTG (Leu, 761155 C>T) in 40, -> CTG (Leu, 761154 T>C + 761155 C>T) in 40
    def edits(i):
        if i < 40:
            return [(761155, "T")]
        if i < 80:
            return [(761154, "C"), (761155, "T")]
        return []
    recs, _ = run(env, tmp_path, 100, edits, [T1, C2])
    assert sorted((r.key.text(), r.ad_alt) for r in recs) == [("761154:TC:CT", 40), ("761155:C:T", 40)]
    from gma_core.judge.calls import Judge
    from gma_core.judge.lookup import Record as JRecord
    from gma_core.variants.annotate import Selected

    def jr(r):
        s = Selected(gene="rpoB", locus_tag="Rv0667", who_region="body", effect_raw="missense_variant",
                     effect="missense_variant", hgvs_c="c.x", hgvs_p="p.Ser450Leu", name="rpoB_p.Ser450Leu",
                     is_silent=False, is_lof=False)
        return JRecord(pos=r.key.pos, ref=r.key.ref, alt=r.key.alt, kind=r.key.kind, components=[],
                       depth=r.depth, ad_ref=0, ad_alt=r.ad_alt, adf_alt=0, adr_alt=0, vaf=r.ad_alt / r.depth,
                       alt_fragments=r.ad_alt, mnv=r.mnv, note="-", selected=[s], other_names=[],
                       csq_check="agree", group=r.group, window=r.window)
    js = [jr(r) for r in recs]
    assert Judge.sum_haplotypes(js) == 2 and {j.call_vaf for j in js} == {0.8}


def test_f_three_positions_and_silent_codon(env, tmp_path) -> None:
    recs, _ = run(env, tmp_path, 50, lambda i: [(761154, "A"), (761155, "G"), (761156, "C")],
                  [Key(761154, "T", "A"), Key(761155, "C", "G"), Key(761156, "G", "C")])
    assert [(r.key.text(), r.mnv) for r in recs] == [("761154:TCG:AGC", "haplotype:merged")]
    # TCG -> AGC is Ser -> Ser: one silent record, not split back into missense SNVs


def test_consistency_check(env, tmp_path) -> None:
    import pysam

    bam = make_bam(tmp_path, env["seq"], 30, lambda i: [(761154, "C")] if i % 2 else [])
    with pysam.AlignmentFile(str(bam)) as h:
        cc = count_codon(h, [761154, 761156], ["T", "G"])
    assert cc.spanning == 30 and {h.bases: h.fragments for h in cc.haps} == {("C", "G"): 15, ("T", "G"): 15}


def test_g_alt_split_over_haplotypes_below_floor(env, tmp_path) -> None:
    # 761154 T>C in 6 fragments: 3 with 761156 G (ref), 3 with 761156 A; 761156 G>A also alone in 10
    def edits(i):
        if i < 3:
            return [(761154, "C")]
        if i < 6:
            return [(761154, "C"), (761156, "A")]
        if i < 16:
            return [(761156, "A")]
        return []
    recs, summ = run(env, tmp_path, 100, edits, [T1, G3])
    by = {r.key.text(): r for r in recs}
    assert sorted(by) == ["761154:T:C", "761156:G:A"]
    fb, snv = by["761154:T:C"], by["761156:G:A"]
    assert (fb.mnv, fb.note, fb.depth) == (FALLBACK_MNV, PHASE_NOTE, None)  # recount counts in the table
    assert (snv.mnv, snv.ad_alt, snv.depth) == ("haplotype:snv", 10, 100)
    assert summ[0]["fallback"] == 1 and summ[0]["recorded"] == 1


def test_h_alt_only_with_a_non_candidate_base(env, tmp_path) -> None:
    # 761154 T>C in 6 fragments that all carry T at 761156 (neither the reference G nor the candidate
    # alt A); 761156 G>A alone in 10. Before §85 the 6 fragments formed a haplotype of their own and
    # the alt was dropped (step 7 boundary case).
    def edits(i):
        if i < 6:
            return [(761154, "C"), (761156, "T")]
        if i < 16:
            return [(761156, "A")]
        return []
    recs, summ = run(env, tmp_path, 100, edits, [T1, G3])
    by = {r.key.text(): r for r in recs}
    assert sorted(by) == ["761154:T:C", "761156:G:A"]
    fb, snv = by["761154:T:C"], by["761156:G:A"]
    assert (fb.mnv, fb.note) == (FALLBACK_MNV, PHASE_NOTE)
    assert (snv.mnv, snv.ad_alt, snv.depth) == ("haplotype:snv", 10, 94)  # 6 fragments not spanning
    assert summ[0]["noncandidate"] == 6 and summ[0]["spanning"] == 94 and summ[0]["fallback"] == 1
    assert summ[0]["other_base_fragments"] == 0
