"""Lineage hierarchy rules (§84) on a synthetic barcode: ancestor/descendant candidates are not
competitors (caller result kept), branch competitors (same main lineage, other branch) lower
Sub_lineage on a tie or a gap below the minimum, a tie with another main lineage abstains, M. bovis
note only when the final lineage is M. bovis or below."""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.judge import lineage as ln
from gma_core.judge.calls import BOVIS_ID, BOVIS_PZA_NOTE

POS = [100, 200, 300, 400, 500, 600]
REF = "AAAAAA"
# id, parent, allele string (v1 order = list order)
LINEAGES = [("1", "", "CAAAAA"), ("1.1", "1", "CCAAAA"), ("1.1.1", "1.1", "CCGAAA"),
            ("1.1.2", "1.1", "CCAGAA"), ("1.2", "1", "CAAAGA"), ("2", "", "AAAAAC"),
            ("3", "", "TAAAAA"), ("3.2", "3", "TAAAAT"), ("Bovis", "", "GGGGGG"),
            ("Caprae", "", "GGGGGA")]


@pytest.fixture()
def bc(tmp_path: Path) -> ln.Barcode:
    mk = ["marker_id\tchrom\tpos\tref\talt"] + [f"L{i:03d}\tNC_000962.3\t{p}\t{REF[i]}\tC"
                                                 for i, p in enumerate(POS)]
    (tmp_path / "lineage_markers.tsv").write_text("\n".join(mk) + "\n")
    lab = ["lineage_id\tv1_order\tparent\tallele_string"] + [
        f"{lid}\t{i + 1}\t{par}\t{seq}" for i, (lid, par, seq) in enumerate(LINEAGES)]
    (tmp_path / "lineage_labels.tsv").write_text("\n".join(lab) + "\n")
    (tmp_path / "caller_params.tsv").write_text("param\tvalue\nmin_depth\t10\n")
    return ln.Barcode(tmp_path)


def run(bc: ln.Barcode, sample: str, min_markers=None, min_gap=None, min_branch=None) -> ln.LineageCall:
    """sample: one base per marker; 'N' = depth below the caller minimum."""
    variants = {p: (REF[i], b) for i, (p, b) in enumerate(zip(POS, sample, strict=True))
                if b not in (REF[i], "N")}
    depths = {p: (0 if b == "N" else 50) for p, b in zip(POS, sample, strict=True)}
    return ln.call(bc, variants, depths, min_markers, min_gap, min_branch)


def test_hierarchy_helpers(bc: ln.Barcode) -> None:
    assert bc.main_of("1.1.1") == "1" and bc.ancestors("1.1.1") == ["1.1.1", "1.1", "1"]
    assert bc.common_ancestor("1.1.1", "1.2") == "1" and bc.common_ancestor("1.1", "2") is None


def test_ancestor_descendant_tie_keeps_caller_result(bc: ln.Barcode) -> None:
    c = run(bc, "TAAAAN")  # 3 = 3.2 = 100 over 5 markers; 1 = 2 = 80
    assert c.lineage_call == "3 (Tie with 3.2)" and c.status == "called"
    assert (c.main, c.sub, c.sub_lowered, c.branch_other) == ("lineage3", "lineage3 (Tie with 3.2)", "", "")
    assert c.second == "1" and c.fields()["Lineage_score_gap"] == "20.00"  # best non-lineal candidate
    d = run(bc, "TAAAAT")  # 3.2 = 100, ancestor 3 = 83.33: not a competitor, Sub not lowered
    assert (d.best, d.sub, d.sub_lowered) == ("3.2", "lineage3.2", "")


def test_sibling_tie_lowers_to_common_ancestor(bc: ln.Barcode) -> None:
    c = run(bc, "CCGGAA")  # 1.1.1 = 1.1.2 = 83.33 (siblings), 1.1 = 66.67, Caprae = 50
    assert c.lineage_call == "1.1.1 (Tie with 1.1.2)"
    assert (c.branch_other, c.branch_score_gap, c.sub_lowered) == ("1.1.2", 0.0, "branch tie")
    assert (c.main, c.sub, c.final) == ("lineage1", "lineage1.1", "1.1")
    assert c.fields()["Lineage_second"] == "lineage1.1.2" and c.fields()["Lineage_score_gap"] == "0.00"


def test_sibling_gap_against_the_minimum(bc: ln.Barcode) -> None:
    # 1.1.1 = 100; ancestors 1.1 = 83.33, 1 = 66.67; branch competitor 1.1.2 = 66.67; 3 = 50
    low = run(bc, "CCGAAA", min_branch=40.0)
    assert (low.branch_other, round(low.branch_score_gap, 2)) == ("1.1.2", 33.33)
    assert (low.sub, low.sub_lowered) == ("lineage1.1", "branch gap below minimum")
    high = run(bc, "CCGAAA", min_branch=30.0)
    assert (high.sub, high.sub_lowered, high.final) == ("lineage1.1.1", "", "1.1.1")
    assert run(bc, "CCGAAA").sub == "lineage1.1.1"  # no minimum: only a tie lowers
    assert high.main_other == "3" and high.fields()["Lineage_main_score_gap"] == "50.00"


def test_no_branch_competitor_is_not_lowered(bc: ln.Barcode) -> None:
    c = run(bc, "CAAAAA", min_branch=99.0)  # best 1 (main lineage): every same-main candidate descends
    assert (c.best, c.branch_other, c.sub, c.sub_lowered) == ("1", "", "-", "")


def test_tie_with_other_main_abstains(bc: ln.Barcode) -> None:
    c = run(bc, "AAAAAA")  # 1 = 2 = 3 = 83.33
    assert c.status == "tie" and c.main == c.sub == "Not determined (ambiguous: lineage1 vs lineage2)"


def test_main_gap_below_minimum_and_markers(bc: ln.Barcode) -> None:
    c = run(bc, "CCGAAA", min_gap=60.0)
    assert c.status == "ambiguous" and c.main == "Not determined (ambiguous: lineage1.1.1 vs lineage3)"
    assert run(bc, "CCGAAA", min_gap=50.0).status == "called"  # equal to the minimum: called
    assert run(bc, "CCGAAA", min_markers=7).main == ln.INSUFFICIENT


def test_bovis_note_only_when_final_lineage_is_bovis(bc: ln.Barcode) -> None:
    assert BOVIS_PZA_NOTE.startswith("M. bovis")
    bov = run(bc, "GGGGGG")  # Bovis 100, Caprae 83.33 (other main)
    assert bov.confirmed(BOVIS_ID) and bov.main == "lineage_Bovis"
    tied = run(bc, "GGGGGN")  # Bovis = Caprae = 100 -> tie with another main
    assert tied.status == "tie" and not tied.confirmed(BOVIS_ID)
    assert not run(bc, "GGGGGG", min_gap=20.0).confirmed(BOVIS_ID)
    assert not run(bc, "CCGAAA").confirmed(BOVIS_ID)
