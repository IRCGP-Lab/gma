"""v2.1 LoF partial deletions (PI 11-30 registration approval; definition PI 11-30 pm 3): a partial deletion
of a WHO LoF gene gives R by the WHO LoF rule only when its region overlaps the start codon (the frame is not
judged from the depth run); in whov3 the deletion decides a drug only where it made the drug 'Not assessable
(low depth)' (start codon: R, else U), other drugs keep their result with the note 'Partial deletion detected:
<gene> <a>-<b>'; the literature mode keeps its rule. Token <gene>_deletion and the deletion row as before
(GPDB 046-1). gma_rdb rc5 tables."""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.interpret.judge_stages import low_depth_from_deletion, partial_deletion_calls
from gma_core.judge import largedel
from gma_core.judge.calls import Judge
from gma_core.judge.largedel import Deletion, GeneSpan, start_codon_deleted
from gma_core.judge.rdb import Rdb
from gma_core.judge.tables import variant_rows

PARAMS = {"mode": "whov3", "r_vaf_threshold": 0.75, "heteroresistance_lower_bound_WGS": 0.10,
          "heteroresistance_lower_bound_Amp": 0.10,
          "u_min_vaf": 0.75, "seqless_deletion_min_reciprocal_overlap": 0.90,
          "additive_vaf_sum_excess": 0.01, "u_from_lineage_marker_g3": "false",
          "epistasis_min_spanning_reads": 30, "epistasis_max_reads_without_lof": 0,
          "epistasis_lof_vaf": 0.99, "minor_evidence_min_allele_vaf": 0.10,
          "minor_evidence_min_alt_fragments": 4, "minor_evidence_strand_fisher_min_p": 0.02,
          "minor_evidence_max_bq_difference": 11, "minor_evidence_max_extra_mismatch_difference": 4}
PNCA = GeneSpan("pncA", "Rv2043c", 2288681, 2289241, "-")   # start codon 2289239-2289241
RV0678 = GeneSpan("Rv0678", "Rv0678", 778990, 779487, "+")  # start codon 778990-778992
LOW = "Not assessable (low depth)"
INSIDE, START = [(2288800, 2288849)], [(2289200, 2289300)]  # pncA: 50 bp in the body; over the start codon


@pytest.fixture(scope="module")
def rdb(resources_dir_module: Path) -> Rdb:
    return Rdb.load(resources_dir_module / "gma_rdb_2.0.0-rc5", PARAMS)


def test_start_codon_by_strand() -> None:
    assert start_codon_deleted(PNCA, START)
    assert not start_codon_deleted(PNCA, INSIDE)                  # length 50: no frameshift call any more
    assert not start_codon_deleted(PNCA, [(2288600, 2288700)])    # past the stop codon (3' end)
    assert start_codon_deleted(RV0678, [(778900, 778991)])
    assert not start_codon_deleted(RV0678, [(779000, 779099)])
    assert not start_codon_deleted(GeneSpan("thyA", "Rv2764c", 1, 100, ""), [(1, 60)])  # no strand


def _one(rdb: Rdb, mode: str, regs: list[tuple[int, int]], gene: str = "pncA") -> Deletion:
    (d,) = largedel.judge(rdb, "WGS", mode, {gene: regs})
    return d


def test_whov3_partial_deletion_is_judged_per_drug(rdb: Rdb) -> None:
    d = _one(rdb, "whov3", INSIDE)
    assert (d.call, d.lof_partial, d.start_lost, d.lof_r, d.reference_only) == ("", True, False, True, False)
    assert d.notes == ["Partial deletion detected: pncA 2288800-2288849"] and d.drug_calls == {}
    assert d.call_for("PZA") == "" and d.evidence_for("PZA") == "-"
    d = _one(rdb, "whov3", START)
    assert d.lof_partial and d.start_lost and d.call == ""
    d = _one(rdb, "whov3", [(779000, 779099), (779200, 779260)], "Rv0678")
    assert d.notes == ["Partial deletion detected: Rv0678 779000-779099,779200-779260"]
    d = _one(rdb, "whov3", [(2859400, 2859449)], "pepQ")
    assert d.notes == ["Low evidence", "Partial deletion detected: pepQ 2859400-2859449"]


def test_literature_mode_and_whole_gene(rdb: Rdb) -> None:
    d = _one(rdb, "whov3_tbp_lit", INSIDE)  # as v2.0: literature R, now with the note
    assert (d.call, d.evidence, d.lof_partial) == ("R", "Literature", False)
    assert "Partial deletion detected: pncA 2288800-2288849" in d.notes
    d = _one(rdb, "whov3_tbp_lit", START)  # start codon: the WHO LoF rule
    assert (d.call, d.evidence) == ("R", "WHO v3")
    for mode in ("whov3", "whov3_tbp_lit"):  # whole gene: R as before, no partial note
        d = _one(rdb, mode, [(2288000, 2290000)])
        assert (d.call, d.whole, d.lof_partial) == ("R", True, False)
        assert not any(n.startswith("Partial") for n in d.notes)


def test_genes_without_the_lof_rule_and_mmpl5_unchanged(rdb: Rdb) -> None:
    (d,) = largedel.judge(rdb, "WGS", "whov3", {"mshA": [(575400, 575460)]})
    assert d.reference_only and d.call == "" and not d.lof_partial
    assert not any(n.startswith("Partial") for n in d.notes)
    (d,) = largedel.judge(rdb, "WGS", "whov3", {"Rv0678": [(778800, 779100)]})
    assert d.call == "" and d.notes == ["Deletion extends into mmpS5/mmpL5: not R (efflux pump lost)"]


def _row(drug: str, result: str, genes_below: str, note: str = "-", over: str = "-",
         lof_below: str = "-") -> dict[str, str]:
    return {"drug": drug, "result": result, "note": note, "rule": "B+", "rule_Bplus": result,
            "b_partial": "no", "b_genes_below": genes_below, "lof_genes_over": over,
            "lof_genes_below": lof_below}


def test_low_depth_from_the_deletion() -> None:
    deleted = {"pncA"}
    assert low_depth_from_deletion(_row("PZA", LOW, "pncA:12/120"), deleted, "pncA")
    assert not low_depth_from_deletion(_row("PZA", "Assessable", "pncA:12/120"), deleted, "pncA")
    # another gene is also below: not (only) the deletion
    assert not low_depth_from_deletion(_row("INH", LOW, "inhA:3/40,katG:30/700"), {"katG"}, "katG")
    # a LoF gene without a deletion over the supplement limit
    row = _row("DLM", LOW, "ddn:200/456,fbiA:20/900", "LoF gene low depth: ddn 200/456", "ddn",
               "ddn:200/456")
    assert not low_depth_from_deletion(row, {"fbiA"}, "fbiA")
    # the deleted LoF gene over the limit is left out; the rule result decides
    row = _row("PZA", LOW, "pncA:400/561", "LoF gene low depth: pncA 400/561", "pncA", "pncA:400/561")
    row["rule_Bplus"] = "Assessable"
    assert not low_depth_from_deletion(row, deleted, "pncA")
    row["rule_Bplus"] = LOW
    assert low_depth_from_deletion(row, deleted, "pncA")
    assert not low_depth_from_deletion(_row("PZA", LOW, "-"), deleted, "pncA")


def test_partial_deletion_calls(rdb: Rdb) -> None:
    rows = [_row("PZA", LOW, "pncA:12/120")]
    d = _one(rdb, "whov3", INSIDE)
    partial_deletion_calls([d], rows, {"pncA"})
    assert d.drug_calls == {"PZA": "U"}
    d = _one(rdb, "whov3", START)
    partial_deletion_calls([d], rows, {"pncA"})
    assert d.drug_calls == {"PZA": "R"} and d.evidence_for("PZA") == "WHO v3"
    d = _one(rdb, "whov3", INSIDE)
    partial_deletion_calls([d], [_row("PZA", "Assessable", "pncA:12/120")], {"pncA"})
    assert d.drug_calls == {}
    lit = _one(rdb, "whov3_tbp_lit", INSIDE)  # the literature mode has its own call
    partial_deletion_calls([lit], rows, {"pncA"})
    assert lit.drug_calls == {}


def test_drug_calls_and_the_deletion_row(rdb: Rdb) -> None:
    j = Judge(rdb, "WGS", "whov3")
    note = "Partial deletion detected: pncA 2288800-2288849"
    u = _one(rdb, "whov3", INSIDE)
    u.drug_calls["PZA"] = "U"
    sj = j.judge([], {"PZA": (LOW, "")}, [u], None)
    c = sj.calls["PZA"]
    assert (c.value, c.mutation, c.notes) == ("U", "pncA_deletion", [note])
    (row,) = variant_rows("S1", sj, rdb)
    assert (row["Variant"], row["NC_Change"], row["Drug"], row["RAV"], row["Evidence_level"],
            row["WHO_group"], row["Note"]) == ("pncA_deletion", "2288800-2288849", "PZA", "-", "-", "-", note)
    r = _one(rdb, "whov3", START)
    r.drug_calls["PZA"] = "R"
    sj = j.judge([], {"PZA": (LOW, "")}, [r], None)
    assert (sj.calls["PZA"].value, sj.calls["PZA"].evidence, sj.calls["PZA"].mutation) == (
        "R", "WHO v3", "pncA_deletion")
    (row,) = variant_rows("S1", sj, rdb)
    assert (row["RAV"], row["Evidence_level"], row["WHO_group"]) == ("Yes", "WHO v3", "2")
    # a drug the deletion did not make low depth keeps its result (S), with the note only
    s = _one(rdb, "whov3", INSIDE)
    sj = j.judge([], {"PZA": ("Assessable", "Partial low depth: pncA")}, [s], None)
    assert (sj.calls["PZA"].value, sj.calls["PZA"].mutation) == ("S", "-")
    assert sj.calls["PZA"].notes == ["Partial low depth: pncA", note]
    # low depth not explained by the deletion stays low depth, with the note
    sj = j.judge([], {"PZA": (LOW, "")}, [s], None)
    assert sj.calls["PZA"].value == LOW and sj.calls["PZA"].notes == [note]
    sj = j.judge([], {"PZA": (LOW, "")}, [], None)  # no deletion: low depth as before
    assert sj.calls["PZA"].value == LOW


def test_definite_deletion_only(rdb: Rdb) -> None:
    """PI 11-30 pm 5: the new rule and its note apply to a definite deletion only (region median depth <=
    sample
    median x large_deletion.partial_max_depth_ratio); other partial deletions keep the v2.0 rule."""
    depth = {p: 2 for p in range(2288800, 2288850)}
    assert largedel.region_median_depth(depth, INSIDE) == 2.0
    assert largedel.region_median_depth({2288800: 1, 2288801: 3}, [(2288800, 2288801)]) == 2.0
    assert largedel.definite_deletion(depth, INSIDE, 30.0, 0.1)          # 2 <= 3
    assert not largedel.definite_deletion(depth, INSIDE, 15.0, 0.1)      # 2 > 1.5
    assert not largedel.definite_deletion(depth, INSIDE, None, 0.1)      # no sample median
    no = lambda regs: False  # noqa: E731
    (d,) = largedel.judge(rdb, "WGS", "whov3", {"pncA": INSIDE}, None, no)  # v2.0: reference only
    assert (d.call, d.lof_partial, d.reference_only, d.evidence) == ("", False, True, "Literature")
    assert d.notes == ["Reference only (not used in WHO v3 mode)"]
    (d,) = largedel.judge(rdb, "WGS", "whov3_tbp_lit", {"pncA": START}, None, no)  # v2.0 literature R
    assert (d.call, d.evidence, d.notes) == ("R", "Literature", [])
    (d,) = largedel.judge(rdb, "WGS", "whov3", {"pncA": [(2288000, 2290000)]}, None, no)  # whole gene
    assert (d.call, d.whole, d.evidence) == ("R", True, "WHO v3")
    yes = lambda regs: True  # noqa: E731
    (d,) = largedel.judge(rdb, "WGS", "whov3", {"pncA": INSIDE}, None, yes)
    assert d.lof_partial and d.notes == ["Partial deletion detected: pncA 2288800-2288849"]


def test_sample_median_depth(tmp_path: Path) -> None:
    from gma_core.interpret.judge_stages import sample_median_depth
    p = tmp_path / "S1.sample_depth.tsv"
    p.write_text("field\tvalue\nscope\tgenome\nmedian_depth\t45.5\n")
    assert sample_median_depth(p) == 45.5
    p.write_text("field\tvalue\nscope\tgenome\nmedian_depth\t-\n")
    assert sample_median_depth(p) is None
