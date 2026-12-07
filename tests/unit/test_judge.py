"""Resistance judgement on gma_rdb rc3 (DECISIONS §75, §77, §83): matching, VAF rules, drug calls,
DR type, lineage abstention, large-deletion runs."""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.judge import largedel
from gma_core.judge import lineage as ln
from gma_core.judge.calls import DrugCall, Judge, dr_type_of
from gma_core.judge.lookup import Record, aa_key, lookup
from gma_core.judge.rdb import Rdb
from gma_core.variants.annotate import Selected

pytestmark = pytest.mark.resources
PARAMS = {"mode": "whov3", "r_vaf_threshold": 0.75, "heteroresistance_lower_bound_WGS": 0.10,
          "heteroresistance_lower_bound_Amp": 0.10,
          "u_min_vaf": 0.75, "seqless_deletion_min_reciprocal_overlap": 0.90,
          "additive_vaf_sum_excess": 0.01, "u_from_lineage_marker_g3": "false",
          "epistasis_min_spanning_reads": 30, "epistasis_max_reads_without_lof": 0,
          "epistasis_lof_vaf": 0.99, "minor_evidence_min_allele_vaf": 0.10,
          "minor_evidence_min_alt_fragments": 4, "minor_evidence_strand_fisher_min_p": 0.02,
          "minor_evidence_max_bq_difference": 11, "minor_evidence_max_extra_mismatch_difference": 4}


@pytest.fixture(scope="module")
def rdb(resources_dir_module: Path) -> Rdb:
    return Rdb.load(resources_dir_module / "gma_rdb_2.0.0-rc5", PARAMS)


def rec(pos, ref, alt, vaf, gene, lt, region, effect, hgvs_c, hgvs_p, name, lof=False, silent=False):
    s = Selected(gene=gene, locus_tag=lt, who_region=region, effect_raw=effect, effect=effect,
                 hgvs_c=hgvs_c, hgvs_p=hgvs_p, name=name, is_silent=silent, is_lof=lof)
    return Record(pos=pos, ref=ref, alt=alt, kind="SNV", components=[f"{pos}:{ref}:{alt}"], depth=100,
                  ad_ref=int(100 * (1 - vaf)), ad_alt=int(100 * vaf), adf_alt=10, adr_alt=10, vaf=vaf,
                  alt_fragments=20, mnv="-", note="-", selected=[s], other_names=[], csq_check="agree")


KATG_315 = dict(pos=2155168, ref="C", alt="G", gene="katG", lt="Rv1908c", region="body",
                effect="missense_variant", hgvs_c="c.944G>C", hgvs_p="p.Ser315Thr",
                name="katG_p.Ser315Thr")


def test_aa_key() -> None:
    assert aa_key("Rv0667", "p.Ser450Leu") == "Rv0667:450:Ser>Leu"
    assert aa_key("Rv2043c", "p.His57Asp") == "Rv2043c:57:His>Asp"
    assert aa_key("Rv1908c", "") == ""


def test_amino_acid_match_and_derived_drug(rdb: Rdb) -> None:
    r = rec(761155, "C", "T", 1.0, "rpoB", "Rv0667", "body", "missense_variant", "c.1349C>T",
            "p.Ser450Leu", "rpoB_p.Ser450Leu")
    hits, excl = lookup(rdb, r, "whov3")
    assert excl is None
    rif = next(h for h in hits if h.drug == "RIF")
    assert (rif.overlap_level, rif.grade, rif.call, rif.evidence) == ("Amino acid", "1", "R", "WHO v3")
    rpt = next(h for h in hits if h.drug == "RPT")
    assert rpt.inherited_from == "RIF" and rpt.call == "R"


def test_heteroresistance_u_rule_and_reporting(rdb: Rdb) -> None:
    j = Judge(rdb, "WGS", "whov3")
    hetero = j.record(rec(vaf=0.30, **KATG_315))
    inh = next(h for h in hetero.hits if h.drug == "INH")
    assert inh.call == "R" and "Heteroresistance" in inh.notes  # no BAM: evidence not evaluated
    low = j.record(rec(vaf=0.05, **KATG_315))
    assert not low.reported and "Below reporting threshold" in low.notes
    assert all(h.call != "R" for h in low.hits)


def test_pas_not_judged_in_whov3(rdb: Rdb) -> None:
    j = Judge(rdb, "WGS", "whov3")
    sj = j.judge([rec(vaf=1.0, **KATG_315)], {}, [], None)
    assert sj.calls["PAS"].value == "N/A"
    assert sj.calls["INH"].value == "R" and sj.calls["INH"].level == "High-level"
    assert sj.calls["INH"].mutation == "katG_p.Ser315Thr_100.00"
    assert sj.dr_type == "Hr-TB"
    j2 = Judge(rdb, "WGS", "whov3_tbp_lit")
    assert j2.judge([rec(vaf=1.0, **KATG_315)], {}, [], None).calls["PAS"].value == "S"


def test_f13_and_call_precedence(rdb: Rdb) -> None:
    j = Judge(rdb, "WGS", "whov3")
    f13 = {"INH": ("Not assessable (low depth)", ""), "RIF": ("Not assessable (low depth)", ""),
           "EMB": ("Assessable", "Partial low depth: embB"), "LZD": ("Not targeted", "")}
    sj = j.judge([rec(vaf=1.0, **KATG_315)], f13, [], None)
    assert sj.calls["INH"].value == "R"  # an R call stands whatever the depth
    assert sj.calls["RIF"].value == "Not assessable (low depth)"
    assert sj.calls["RPT"].value == "Not assessable (low depth)"  # derived drug follows RIF's F13
    assert sj.calls["EMB"].value == "S" and sj.calls["EMB"].notes == ["Partial low depth: embB"]
    assert sj.calls["LZD"].value == "Not assessable (not targeted)"
    assert "DR type incomplete: RIF, LZD not assessable" in sj.sample_notes


def test_dr_type_definitions() -> None:
    def calls(**kw):
        base = {d: DrugCall(d, "S") for d in ("RIF", "INH", "LFX", "MFX", "BDQ", "LZD", "STM", "RPT")}
        for d, v in kw.items():
            base[d] = DrugCall(d, v)
        return base
    assert dr_type_of(calls())[0] == "DS-TB"
    assert dr_type_of(calls(RIF="R"))[0] == "RR-TB"
    assert dr_type_of(calls(RIF="R", INH="R"))[0] == "MDR-TB"
    assert dr_type_of(calls(RIF="R", MFX="R"))[0] == "pre-XDR-TB"
    assert dr_type_of(calls(RIF="R", LFX="R", BDQ="R"))[0] == "XDR-TB"
    t, notes = dr_type_of(calls(INH="R", STM="R", RPT="R", BDQ="U"), {"RPT"})
    assert t == "Hr-TB" and notes == ["Uncertain: BDQ", "Other resistance: STM"]


def test_dr_type_rif_inh_combinations() -> None:
    """§92 draft output rule 1: every RIF x INH combination of S, U, R and not assessable (low depth, not
    targeted). Types that need a drug to be not R (DS-TB: RIF and INH, Hr-TB: RIF) only when it is S or U."""
    na, nt = "Not assessable (low depth)", "Not assessable (not targeted)"
    inc = "Not determined (incomplete)"

    def dr(rif: str, inh: str, **kw) -> tuple[str, list[str]]:
        base = {d: DrugCall(d, "S") for d in ("RIF", "INH", "LFX", "MFX", "BDQ", "LZD", "STM")}
        base["RIF"], base["INH"] = DrugCall("RIF", rif), DrugCall("INH", inh)
        for d, v in kw.items():
            base[d] = DrugCall(d, v)
        return dr_type_of(base)

    expected = {
        ("S", "S"): "DS-TB", ("S", "U"): "DS-TB", ("U", "S"): "DS-TB", ("U", "U"): "DS-TB",
        ("S", "R"): "Hr-TB", ("U", "R"): "Hr-TB", (na, "R"): inc, (nt, "R"): inc,
        ("R", "S"): "RR-TB", ("R", "U"): "RR-TB", ("R", na): "RR-TB", ("R", nt): "RR-TB",
        ("R", "R"): "MDR-TB",
        ("S", na): inc, ("U", na): inc, (na, "S"): inc, (na, "U"): inc, (na, na): inc,
        ("S", nt): inc, (nt, "S"): inc, (nt, nt): inc, (na, nt): inc, (nt, na): inc, ("U", nt): inc,
        (nt, "U"): inc,
    }
    for (rif, inh), want in expected.items():
        t, notes = dr(rif, inh)
        assert t == want, (rif, inh, t)
        missing = [d for d, v in (("RIF", rif), ("INH", inh)) if v.startswith("Not assessable")]
        if missing:  # the incomplete note stays (§92 draft output rule 1)
            assert f"DR type incomplete: {', '.join(missing)} not assessable" in notes
    # R types are decided by R calls only (unchanged): FQ / group A not assessable does not change them
    assert dr("R", "R", LFX=na, MFX=na)[0] == "MDR-TB"
    assert dr("R", "S", MFX="R", BDQ=na, LZD=na)[0] == "pre-XDR-TB"
    assert dr("R", na, LFX="R", BDQ="R")[0] == "XDR-TB"


def test_lineage_abstention(resources_dir_module: Path) -> None:
    bc = ln.Barcode(resources_dir_module / "gma_ldb_2.0.0-rc2")
    depth = dict.fromkeys(bc.pos, 50)
    h37rv = ln.call(bc, {}, depth, 172, 0.0)  # every marker the H37Rv allele
    assert h37rv.markers_used == 178 and h37rv.status in ("called", "tie")
    few = ln.call(bc, {}, {p: 50 for p in bc.pos[:100]}, 172, 0.0)
    assert few.status == "insufficient_markers" and few.main == ln.INSUFFICIENT
    tie = ln.call(bc, {}, depth, None, None)
    if tie.gap == 0:
        assert tie.status == "tie" and tie.main.startswith("Not determined (ambiguous: ")


def test_large_deletion_runs() -> None:
    depth = {p: (0 if 1000 <= p < 1060 else 30) for p in range(900, 1200)}
    assert largedel.low_runs(depth, 900, 1199, 50, 10) == [(1000, 1059)]
    assert largedel.low_runs(depth, 900, 1199, 61, 10) == []


def test_amp_dropout_is_a_note_only(rdb: Rdb) -> None:
    from gma_core.judge.largedel import Deletion
    d = Deletion("katG", [(2154665, 2154967)], False, ["INH"], "", "",
                 ["Amplicon dropout: katG, deletion not excluded"])
    j = Judge(rdb, "Amp", "whov3")
    sj = j.judge([], {"INH": ("Assessable", "")}, [d], None)
    assert sj.calls["INH"].value == "S"  # §84(draft): F13 alone decides assessability
    assert "Amplicon dropout: katG, deletion not excluded" in sj.calls["INH"].notes
    sj = j.judge([], {"INH": ("Not assessable (low depth)", "")}, [d], None)
    assert sj.calls["INH"].value == "Not assessable (low depth)"


def test_amp_primer_classes_and_note(tmp_path: Path) -> None:
    from gma_core.judge.amp import PositionClasses, note_text
    (tmp_path / "p.bed").write_text("NC_000962.3\t99\t110\tA1|F\t0\t+\nNC_000962.3\t199\t210\tA1|R\t0\t-\n"
                                    "NC_000962.3\t149\t160\tA2|F\t0\t+\n")
    (tmp_path / "i.bed").write_text("NC_000962.3\t110\t199\tA1\tPool1\nNC_000962.3\t160\t300\tA2\tPool2\n")
    pc = PositionClasses(tmp_path / "p.bed", tmp_path / "i.bed")
    assert pc.cls(105) == "c"           # primer of A1 only
    assert pc.cls(120) == "a"           # insert of A1 only
    assert pc.cls(155) == "b"           # primer of A2 inside the insert of A1
    assert pc.cls(205) == "b"           # primer of A1 inside the insert of A2
    assert pc.overlaps_primer(155, "C", "T") == ["b"] and pc.overlaps_primer(120, "C", "T") == []
    assert note_text(0.1234, 8) == ("VAF may be underestimated (primer overlap, primer-trimmed VAF "
                                    "12.34%, DP 8)")
    assert note_text(None, 0) == "VAF may be underestimated (primer overlap, no reads without primer bases)"


def test_lof_deletion_exclusion_wgs_and_hyb(rdb: Rdb) -> None:
    """§85: a LoF gene with a large deletion of the module is left out of the LoF supplement for WGS
    and Hyb; Amp has dropout notes only."""
    from gma_core.interpret.judge_stages import deletion_genes_for_lof, f13_value
    from gma_core.judge.largedel import Deletion
    d = [Deletion("ddn", [(3986844, 3987299)], True, ["DLM", "PMD"], "R", "WHO v3")]
    assert deletion_genes_for_lof("WGS", d) == deletion_genes_for_lof("Hyb", d) == {"ddn"}
    assert deletion_genes_for_lof("Amp", d) == set()
    row = {"result": "Not assessable (low depth)", "note": "LoF gene low depth: ddn 400/456",
           "lof_genes_over": "ddn", "lof_genes_below": "ddn:400/456", "rule": "B+",
           "rule_Bplus": "Assessable", "b_partial": "no", "b_genes_below": "-"}
    assert f13_value(row, {"ddn"}) == ("Assessable", "")
    assert f13_value(row, set()) == ("Not assessable (low depth)", "LoF gene low depth: ddn 400/456")


def test_hyb_large_deletion_only_inside_the_capture(rdb: Rdb, tmp_path) -> None:
    """Hyb depth is 0 outside the capture; those positions are not deletion evidence, while WGS judges every
    position. Synthetic capture tables (2.2.1: no panel coordinates in the tests), made from the gene spans:
    ald 0 bp captured, thyA only a 151-bp probe 100 bp into the gene, katG the whole gene."""
    from gma_core.interpret.judge_stages import large_deletion_targets
    spans = largedel.gene_spans(rdb, "Hyb")
    ald, thy, kat = spans["ald"], spans["thyA"], spans["katG"]
    probe = (thy.start + 100, thy.start + 250)
    table = tmp_path / "drug_assessability_synthetic.tsv"
    table.write_text("drug\tgene\tstart\tend\tuncovered_intervals\n"
                     f"X\tald\t{ald.start}\t{ald.end}\t{ald.start}-{ald.end}\n"
                     f"X\tthyA\t{thy.start}\t{thy.end}\t{thy.start}-{probe[0] - 1};{probe[1] + 1}-{thy.end}\n"
                     f"X\tkatG\t{kat.start}\t{kat.end}\t-\n")
    hyb = large_deletion_targets("Hyb", tmp_path / "unused.tsv", table)  # Hyb: the literature table
    assert large_deletion_targets("WGS", tmp_path / "x", tmp_path / "y") is None
    depth: dict[int, int] = {}  # every position depth 0
    found_wgs = largedel.detect(rdb, "WGS", depth, 50, 10, None)
    found_hyb = largedel.detect(rdb, "Hyb", depth, 50, 10, hyb)
    assert {"thyA", "ald"} <= set(found_wgs)
    assert "ald" not in found_hyb
    assert found_hyb["thyA"] == [probe]  # the captured probe only (WGS: whole window)
    assert found_wgs["thyA"] != found_hyb["thyA"]
    assert "katG" in found_hyb  # captured gene with no reads: still a deletion region


def test_position_list_notes(tmp_path) -> None:
    """v2.1 (PI 11-29 pm): position lists from terminal 1 add notes only (no judgement change)."""
    from types import SimpleNamespace

    from gma_core.interpret.judge_stages import position_list_notes

    lst = tmp_path / "homologous.tsv"
    lst.write_text("chrom\tstart\tend\tgene\tnote\nNC_000962.3\t761100\t761120\trpoB\thomologous\n")
    noise = tmp_path / "noise.tsv"
    noise.write_text("chrom\tstart\tend\tgene\tnote\nNC_000962.3\t761110\t761110\trpoB\tnoise\n")
    recs = [SimpleNamespace(pos=761110, ref="C", alt="T", extra_notes=[]),
            SimpleNamespace(pos=761200, ref="A", alt="G", extra_notes=[])]
    position_list_notes(recs, {"homologous_positions": lst, "noise_positions": noise})
    assert recs[0].extra_notes == ["NTM-homologous position (list)", "Listed noise position"]
    assert recs[1].extra_notes == []
    position_list_notes(recs, {})
    assert len(recs[0].extra_notes) == 2
