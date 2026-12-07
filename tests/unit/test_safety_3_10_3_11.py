"""v2.2 registration 3.10 (deletion R needs the sample depth QC) and 3.11 (NTM-derived alleles): the NTM
fraction file, the rule objects and the deletion calls. Synthetic inputs; no environment variable is read."""

from __future__ import annotations

from pathlib import Path

from gma_core.interpret import judge_stages as js
from gma_core.interpret.species import ntm_fraction_text, read_ntm_fraction
from gma_core.judge import largedel as ld
from gma_core.judge.calls import NTM_ALLELE_NOTE, NtmAlleleRule

HEADER = (
    "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
    "fraction_total_reads\n"
)


def braken(tmp_path: Path, rows: list[tuple[str, str, float]]) -> Path:
    p = tmp_path / "S.S.braken"
    p.write_text(HEADER + "".join(f"{n}\t{t}\tS\t10\t0\t10\t{f:.5f}\n" for n, t, f in rows))
    return p


def fields(text: str) -> dict[str, str]:
    return dict(line.split("\t", 1) for line in text.splitlines()[1:])


def test_ntm_fraction_sums_non_mtbc_mycobacteriaceae_rows(tmp_path: Path) -> None:
    path = braken(
        tmp_path,
        [
            ("Mycobacterium tuberculosis", "1773", 0.70),
            ("Mycobacterium avium", "1764", 0.20),
            ("Mycobacteroides abscessus", "36809", 0.05),
            ("Escherichia coli", "562", 0.05),
        ],
    )
    family = frozenset({"1762", "1763", "1764", "1773", "36809"})
    text = ntm_fraction_text("S", "bracken_species", path, family, frozenset({"1773"}), "x", "f", "m")
    f = fields(text)
    assert (f["status"], f["ntm_fraction"], f["ntm_rows"]) == ("OK", "0.250000", "2")  # not MTB, not E. coli
    (tmp_path / "n.tsv").write_text(text)
    assert f["ntm_fraction_exact"] == "0.25000" and f["ntm_fraction_units"] == "25000"
    assert read_ntm_fraction(tmp_path / "n.tsv") == 0.25
    none = ntm_fraction_text("S", "kraken_report", path, family, frozenset({"1773"}), "x", "f", "m")
    assert fields(none)["status"].startswith("not determined") and fields(none)["ntm_fraction"] == "-"
    (tmp_path / "m.tsv").write_text(none)
    assert read_ntm_fraction(tmp_path / "m.tsv") is None


class _Rec:
    def __init__(self, pos: int, vaf: float) -> None:
        self.pos, self.ref, self.alt, self.vaf = pos, "A", "G", vaf


class _Hit:
    def __init__(self, call: str, grade: str, pos: int = 100, vaf: float = 0.5) -> None:
        self.call, self.grade, self.record = call, grade, _Rec(pos, vaf)


def test_ntm_allele_rule_scopes() -> None:
    every = NtmAlleleRule("all", 0.3)
    assert every.blocks(_Hit("R", "1")) and every.blocks(_Hit("R", "2"))
    assert (
        not every.blocks(_Hit("R", "3"))
        and not every.blocks(_Hit("U", "1"))
        and not every.blocks(_Hit("R", ""))
    )
    listed = NtmAlleleRule("listed", 0.3, ((90, 110),))
    assert listed.blocks(_Hit("R", "1", pos=100)) and not listed.blocks(_Hit("R", "1", pos=200))
    by_vaf = NtmAlleleRule("all_vaf", 0.3)
    assert by_vaf.blocks(_Hit("R", "1", vaf=0.3)) and not by_vaf.blocks(_Hit("R", "1", vaf=0.31))
    assert (
        NTM_ALLELE_NOTE.format(fraction="0.4500", vaf="0.48")
        == "Possible NTM-derived allele (NTM fraction 0.4500, VAF 0.48): not used for R"
    )


def test_ntm_allele_rule_threshold(tmp_path: Path) -> None:
    (tmp_path / "n.tsv").write_text("field\tvalue\nstatus\tOK\nntm_fraction_exact\t0.01999\n"
                                    "ntm_fraction_units\t1999\n")
    params = {"coinfection.ntm_allele_rule": "all", "coinfection.ntm_allele_min_fraction": 0.02}
    assert js.ntm_allele_rule(params, {"ntm_fraction": tmp_path / "n.tsv"}) is None
    (tmp_path / "n.tsv").write_text("field\tvalue\nstatus\tOK\nntm_fraction_exact\t0.02000\n"
                                    "ntm_fraction_units\t2000\n")
    rule = js.ntm_allele_rule(params, {"ntm_fraction": tmp_path / "n.tsv"})
    assert rule is not None and rule.scope == "all" and rule.fraction == 0.02
    assert js.ntm_allele_rule({**params, "coinfection.ntm_allele_rule": "off"}, {}) is None


def _depth(tmp_path: Path, median: str, rate: str, who: str) -> Path:
    p = tmp_path / f"d_{len(list(tmp_path.iterdir()))}.tsv"
    p.write_text(f"field\tvalue\nmedian_depth\t{median}\nge20x_rate\t{rate}\nwho_depth_qc\t{who}\n")
    return p


def test_depth_qc_reason(tmp_path: Path) -> None:
    assert js.depth_qc_reason("WGS", _depth(tmp_path, "47", "96.00", "PASS"), 15, 0.95) is None
    assert (
        js.depth_qc_reason("WGS", _depth(tmp_path, "47", "94.96", "FAIL"), 15, 0.95)
        == "Deletion not used for R: sample depth QC not passed (median 47x, 94.96% ≥20x)"
    )
    assert js.depth_qc_reason("Hyb", _depth(tmp_path, "15", "95.00", "N/A"), 15, 0.95) is None
    assert js.depth_qc_reason("Hyb", _depth(tmp_path, "14", "99.00", "N/A"), 15, 0.95) is not None
    assert js.depth_qc_reason("Hyb", _depth(tmp_path, "400", "94.99", "N/A"), 15, 0.95) is not None


def test_depth_qc_calls() -> None:
    reason = "Deletion not used for R: sample depth QC not passed (median 29x, 83.57% ≥20x)"
    partial = ld.Deletion(
        "ethA",
        [(1, 2)],
        False,
        ["ETO"],
        "",
        "-",
        ["n"],
        lof_partial=True,
        lof_r=True,
        drug_calls={"ETO": "R"},
        definite_partial=True,
        r_row_calls={"ETO": "R"},
    )
    whole = ld.Deletion("katG", [(1, 9)], True, ["INH"], "R", "WHO v3", [])
    unknown = ld.Deletion(
        "pncA",
        [(1, 2)],
        False,
        ["PZA"],
        "",
        "-",
        ["n"],
        lof_partial=True,
        drug_calls={"PZA": "U"},
        definite_partial=True,
    )
    js.depth_qc_calls([partial, whole, unknown], reason)
    assert partial.drug_calls == {"ETO": "NA"} and partial.r_row_calls == {"ETO": "NA"}
    assert partial.drug_notes == {"ETO": [reason]} and partial.notes == ["n"]
    assert (whole.call, whole.evidence, whole.notes) == ("NA", "-", [reason])
    assert unknown.drug_calls == {"PZA": "U"} and unknown.drug_notes == {}  # U rows unchanged
    same = ld.Deletion("katG", [(1, 9)], True, ["INH"], "R", "WHO v3", [])
    js.depth_qc_calls([same], None)
    assert same.call == "R"  # the sample passes: nothing changes


def test_family_lists_are_pinned_and_rooted() -> None:
    from gma_core.interpret.stages import FAMILY_TAXID, family_list
    from gma_core.resources.taxonomy import parse_taxid_list

    for db, n in (("K2_DB_standard_251015", 430), ("species_v1", 194)):
        path = family_list(db)
        assert path is not None
        taxids, _ = parse_taxid_list(path, FAMILY_TAXID)
        assert len(taxids) == n and "1762" in taxids and "1773" in taxids and "1764" in taxids
    assert family_list("fixture") is None


def test_ntm_note_kept_on_a_low_depth_row() -> None:
    """PI 12-04 morning 3: a WHO Group 1-2 R hit that 3.11 turns into U in a drug whose region is low depth
    gives 'Not assessable (low depth)' (the low depth comes first) and the row keeps the NTM note."""
    from types import SimpleNamespace

    from gma_core.judge.calls import Judge

    note = NTM_ALLELE_NOTE.format(fraction="0.0450", vaf="0.30")
    rdb = SimpleNamespace(drug_in_mode=lambda d, m: True, parent=lambda d: d)
    judge = SimpleNamespace(rdb=rdb, mode="whov3")
    hit = SimpleNamespace(call="U", notes=[note], evidence="WHO v3", name="rpoB_p.Ser450Leu",
                          record=SimpleNamespace(vaf=0.30, extra_notes=[]), resistance_level="", flags=[])
    low = ("Not assessable (low depth)", "Partial low depth: rpoB")
    call = Judge.drug_call(judge, "RIF", [hit], low, [], None, None)
    assert call.value == "Not assessable (low depth)" and note in call.notes
    call = Judge.drug_call(judge, "RIF", [hit], None, [], None, None)  # depth fine: U with the note
    assert call.value == "U" and note in call.notes
