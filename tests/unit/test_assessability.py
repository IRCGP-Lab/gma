"""F13 stage 1: position sets, depth table and the rules A, B, C (synthetic depths)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.errors import InputError, ResourceError
from gma_core.interpret import assessability as asm

DA_HEADER = ("drug\tgene\tlocus_tag\ttier\trole\tevidence\tpart\tstart\tend\ttotal_bp\tcovered_bp\t"
             "fraction\tuncovered_intervals")
G12_HEADER = "drug\tgene\tlocus_tag\tvariant\tgroup\ttier\tlevel\tbasis\tstart\tend\tlength\tWGS\tHyb\tAmp"


def mini_rdb(tmp_path: Path, uncovered: str = "") -> dict[str, Path]:
    """Two drugs: DRG (Tier 1 gene 101-120 + Tier 2 gene 201-210), its derived drug DRV."""
    da = tmp_path / "da.tsv"
    da.write_text("\n".join([
        DA_HEADER,
        f"DRG\tgA\tL1\t1\tgrading\tWHO v3\tbody\t101\t120\t20\t20\t1.0\t{uncovered}",
        "DRG\tgB\tL2\t2\tgrading\tWHO v3\tbody\t201\t210\t10\t10\t1.0\t",
        f"DRV\tgA\tL1\t1\tgrading\tWHO v3\tbody\t101\t120\t20\t20\t1.0\t{uncovered}",
    ]) + "\n")
    g12 = tmp_path / "g12.tsv"
    g12.write_text("\n".join([
        G12_HEADER,
        "DRG\tgA\tL1\tgA_p.X1Y\t1\t1\tprotein\tcodon 1\t101\t103\t3\tcovered\tcovered\tcovered",
        "DRG\tgA\tL1\tgA_LoF\t1\t1\trule\tgene body\t110\t112\t3\tcovered\tcovered\tcovered",
        "DRG\tgB\tL2\tgB_c.1A>G\t2\t2\tnucleotide\tposition\t205\t205\t1\tcovered\tcovered\tcovered",
        "DRG\tgB\tL2\tgB_big_del\t2\t2\tnucleotide\tposition\t209\t215\t7\tcovered\tcovered\tcovered",
    ]) + "\n")
    drugs = tmp_path / "drugs.tsv"
    drugs.write_text("code\tname\tgroup_label\torder\twho_v3_graded\tinherit_from\tmodes\t"
                     "research_use\tnote\nDRG\tD\tx\t1\tyes\t\tm\tno\t\nDRV\tV\tx\t2\tno\tDRG\tm\tno\t\n")
    seqless = tmp_path / "seqless.tsv"
    seqless.write_text("who_name\tgene\tlocus_tag\tchrom\tstart\tend\tlength\tsources\tentry_ids\t"
                       "min_reciprocal_overlap\n")
    return {"rdb_drug_assessability": da, "rdb_group12_variants": g12, "rdb_drugs": drugs,
            "rdb_seqless_deletions": seqless}


def test_position_sets(tmp_path: Path) -> None:
    sets = asm.load_position_sets(mini_rdb(tmp_path))
    drg = sets["DRG"]
    assert drg.a == frozenset(range(101, 121))  # Tier 1 only
    assert sorted(drg.b) == [101, 102, 103, 110, 111, 112, 205, 209, 210]
    assert drg.b[205] == ("gB",) and drg.b_outside_regions == 5  # 211-215 outside every row
    assert drg.b_critical == frozenset({101, 102, 103})  # Group 1 variant, not the Group 1 rule row
    assert sets["DRV"].b_from == "DRG" and sorted(sets["DRV"].b) == sorted(drg.b)
    assert asm.pileup_regions(sets.values()) == [(101, 120), (205, 205), (209, 210)]


def test_untargeted_positions_are_not_judged(tmp_path: Path) -> None:
    sets = asm.load_position_sets(mini_rdb(tmp_path, uncovered="101-105;119-120"))
    drg = sets["DRG"]
    assert drg.a == frozenset(range(106, 119)) and drg.a_not_targeted == 7
    assert 101 not in drg.b and drg.b_not_targeted == 3
    with pytest.raises(ResourceError, match="malformed interval"):
        asm.load_position_sets(mini_rdb(tmp_path, uncovered="105-101"))
    files = mini_rdb(tmp_path)
    da = files["rdb_drug_assessability"]
    da.write_text(da.read_text()[:-1] + "101-102\n")  # DRV row: 101-102 uncovered, DRG row covers it
    with pytest.raises(ResourceError, match="both covered and uncovered"):
        asm.load_position_sets(files)


def counts(a=10, a_below=0, b=4, b_below=0, genes=(("gA", 0, 4),)) -> asm.DrugCounts:
    return asm.DrugCounts("DRG", "DRG", a, a_below, 0, b, b_below, 0, 0, genes)


@pytest.mark.parametrize("a_below, b_below, expected", [
    # (A below, B below) -> rule A, rule B, rule C, B partial
    (0, 0, ("Assessable", "Assessable", "Assessable", False)),
    (1, 0, ("Not assessable (low depth)", "Assessable", "Assessable", False)),  # A boundary
    (1, 1, ("Not assessable (low depth)", "Assessable", "Not assessable (low depth)", True)),
    (4, 3, ("Not assessable (low depth)", "Assessable", "Not assessable (low depth)", True)),
    (4, 4, ("Not assessable (low depth)",) * 3 + (False,)),  # B boundary: all below
])
def test_rule_boundaries(a_below: int, b_below: int, expected) -> None:
    c = counts(a_below=a_below, b_below=b_below)
    assert (c.rule_value("A"), c.rule_value("B"), c.rule_value("C"), c.b_partial) == expected


def test_threshold_is_strict_and_counts(tmp_path: Path) -> None:
    sets = asm.load_position_sets(mini_rdb(tmp_path))["DRG"]
    depth = dict.fromkeys(range(101, 121), 31) | {205: 30, 209: 31, 210: 0}
    c = asm.count_drug(sets, depth, 30)  # DP > 30 assessable: 31 is assessable, 30 is below
    assert (c.a_below, c.b_below, c.b_positions) == (0, 2, 9)
    assert c.b_genes_below == (("gA", 0, 6), ("gB", 2, 3))
    assert c.rule_value("A") == "Assessable" and c.rule_value("C") == asm.NOT_ASSESSABLE
    assert asm.decide(c, "B") == ("Assessable", "Partial low depth: gB")
    assert asm.decide(c, "B", call="S") == ("S", "Partial low depth: gB")
    c32 = asm.count_drug(sets, depth, 31)
    assert c32.a_below == 20 and c32.rule_value("A") == asm.NOT_ASSESSABLE


def test_r_call_is_kept_whatever_the_depth() -> None:
    c = counts(a_below=10, b_below=4)
    for rule in asm.RULES:
        assert c.rule_value(rule) == asm.NOT_ASSESSABLE
        assert asm.decide(c, rule, call="R") == ("R", "")
        assert asm.decide(c, rule, call="S") == (asm.NOT_ASSESSABLE, "")


def test_empty_sets_are_not_targeted() -> None:
    c = counts(a=0, b=0, genes=())
    assert {c.rule_value(r) for r in asm.RULES} == {asm.NOT_TARGETED}
    assert asm.decide(c, "B") == (asm.NOT_TARGETED, "")
    with pytest.raises(ValueError):
        c.rule_value("D")


def test_depth_table_round_trip_and_query_parsing(tmp_path: Path) -> None:
    q = tmp_path / "q.tsv"
    q.write_text("NC_000962.3\t101\t40\t.\nNC_000962.3\t101\t42\t1\nNC_000962.3\t103\t7\t.\n")
    depth = asm.parse_query(q)
    assert depth == {101: 40, 103: 7}  # the indel record does not count
    data = asm.depth_table([101, 102, 103], depth)
    assert data == asm.depth_table([103, 101, 102], depth)  # deterministic gzip
    p = tmp_path / "d.tsv.gz"
    p.write_bytes(data)
    assert asm.read_depth_table(p) == {101: 40, 102: 0, 103: 7}
    q.write_text("chr1\t1\t1\t0\n")
    with pytest.raises(InputError, match="unexpected bcftools query line"):
        asm.parse_query(q)


def test_drug_row_columns() -> None:
    row = asm.drug_row("S1", counts(a_below=2, b_below=1, genes=(("gA", 1, 4),)), "B")
    assert list(row) == asm.DRUG_TABLE_COLUMNS
    assert row["result"] == "Assessable" and row["note"] == "Partial low depth: gA"
    assert row["a_fraction_below"] == "0.2000" and row["b_genes_below"] == "gA:1/4"


def test_large_deletions_are_not_depth_positions(tmp_path: Path) -> None:
    """DECISIONS §81: sequence-less WHO deletions and <gene>_deletion rule rows leave B."""
    files = mini_rdb(tmp_path)
    g12 = files["rdb_group12_variants"]
    g12.write_text(g12.read_text()
                   + "DRG\tgA\tL1\tgA_deletion\t2\t1\trule\tgene body\t101\t120\t20\tc\tc\tc\n"
                   + "DRG\tgA\tL1\tgA_c.10_*5del\t2\t1\tnucleotide\tposition\t114\t125\t12\tc\tc\tc\n")
    seq = files["rdb_seqless_deletions"]
    seq.write_text(seq.read_text() + "gA_c.10_*5del\tgA\tL1\tNC_000962.3\t114\t125\t12\tg\tW\t0.90\n")
    drg = asm.load_position_sets(files)["DRG"]
    assert sorted(drg.b) == [101, 102, 103, 110, 111, 112, 205, 209, 210]  # unchanged
    # positions only the two large-deletion rows cover: 104-109, 113-125 minus B -> 19 (121-125 too)
    assert drg.b_large_deletion_excluded == 19 and drg.b_outside_regions == 5


@pytest.mark.parametrize("b_below, critical_below, expected", [
    (0, 0, "Assessable"),
    (1, 0, "Assessable"),                       # partial, no core position below
    (1, 1, "Not assessable (low depth)"),       # boundary: one Group 1 / RRDR position below
    (3, 0, "Assessable"),                       # all but one below, none core
    (4, 0, "Not assessable (low depth)"),       # boundary: all B positions below
])
def test_bplus_rule_boundaries(b_below: int, critical_below: int, expected: str) -> None:
    c = asm.DrugCounts("DRG", "DRG", 10, 0, 0, 4, b_below, 0, 0, (("gA", b_below, 4),),
                       b_critical_positions=2, b_critical_below=critical_below)
    assert c.rule_value("B+") == expected
    value, note = asm.decide(c, "B+")
    assert value == expected
    assert note == ("Partial low depth: gA" if expected == "Assessable" and 0 < b_below < 4 else "")
    assert asm.decide(c, "B+", call="R") == ("R", "")


def test_bplus_on_synthetic_depths(tmp_path: Path) -> None:
    sets = asm.load_position_sets(mini_rdb(tmp_path))["DRG"]
    deep = dict.fromkeys(range(101, 121), 40) | {205: 40, 209: 40, 210: 40}
    c = asm.count_drug(sets, deep | {205: 30}, 30)          # Group 2 position low only
    assert (c.rule_value("B"), c.rule_value("B+"), c.rule_value("C")) == (
        "Assessable", "Assessable", asm.NOT_ASSESSABLE)
    c = asm.count_drug(sets, deep | {102: 30}, 30)          # Group 1 position low
    assert (c.rule_value("B"), c.rule_value("B+")) == ("Assessable", asm.NOT_ASSESSABLE)
    assert c.b_critical_positions == 3 and c.b_critical_below == 1
    row = asm.drug_row("S1", c, "B+")
    assert row["rule_Bplus"] == asm.NOT_ASSESSABLE and row["result"] == asm.NOT_ASSESSABLE
    assert asm.rule_column("B+") == "rule_Bplus"


# --- LoF gene supplement (§84) -------------------------------------------------------------
def _lof_counts(tmp_path: Path, low: set[int]):
    sets = asm.load_position_sets(mini_rdb(tmp_path))
    depth = {p: (5 if p in low else 50) for s in sets.values() for p in (*s.a, *s.b)}
    return sets, asm.count_drug(sets["DRG"], depth, 30)


def test_lof_genes_read_from_the_db_rule_rows(tmp_path: Path) -> None:
    sets = asm.load_position_sets(mini_rdb(tmp_path))
    assert sets["DRG"].lof == (("gA", frozenset({110, 111, 112})),)
    assert sets["DRV"].lof == sets["DRG"].lof  # derived drug: B set (and LoF genes) of the parent


def test_lof_gene_fraction_at_or_above_the_value_is_not_assessable(tmp_path: Path) -> None:
    _, c = _lof_counts(tmp_path, {110, 111})  # gA 2/3 below; B+ core (101-103) fine
    assert c.lof_genes_below == (("gA", 2, 3),) and c.rule_value("B+") == asm.ASSESSABLE
    assert asm.decide(c, "B+", lof_max_fraction=0.50) == (asm.NOT_ASSESSABLE, "LoF gene low depth: gA 2/3")
    assert asm.decide(c, "B+")[0] == asm.ASSESSABLE  # supplement off
    row = asm.drug_row("s", c, "B+", 0.50)
    assert (row["result"], row["lof_genes_over"], row["lof_genes_below"]) == (
        asm.NOT_ASSESSABLE, "gA", "gA:2/3")


def test_lof_gene_fraction_below_the_value_keeps_the_partial_note(tmp_path: Path) -> None:
    _, c = _lof_counts(tmp_path, {110})  # gA 1/3 below
    assert asm.decide(c, "B+", lof_max_fraction=0.50) == (asm.ASSESSABLE, "Partial low depth: gA")


def test_lof_gene_rule_keeps_an_r_call(tmp_path: Path) -> None:
    _, c = _lof_counts(tmp_path, {110, 111, 112})
    assert asm.decide(c, "B+", call="R", lof_max_fraction=0.50) == ("R", "")


def test_lof_gene_with_a_wgs_large_deletion_is_left_out(tmp_path: Path) -> None:
    from gma_core.interpret.judge_stages import f13_value
    _, c = _lof_counts(tmp_path, {110, 111})
    row = asm.drug_row("s", c, "B+", 0.50)
    assert f13_value(row, set()) == (asm.NOT_ASSESSABLE, "LoF gene low depth: gA 2/3")
    assert f13_value(row, {"gA"}) == (asm.ASSESSABLE, "Partial low depth: gA")  # B+ result stands
