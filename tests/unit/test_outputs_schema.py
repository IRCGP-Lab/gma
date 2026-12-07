"""Output column schemas (generated from output map r5) and table writing."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from gma_core.errors import SchemaError
from gma_core.outputs import SUMMARY_FILE, columns_for, render_table

DRUGS = ["RIF", "INH", "EMB", "PZA", "LFX", "MFX", "BDQ", "LZD", "CFZ", "CYC", "DLM", "AMK", "STM",
         "ETO", "PAS", "PMD", "RPT", "PTO", "TRD", "KAN", "CAP"]


def test_repo_and_package_schema_copies_identical(repo_root: Path) -> None:
    for name in ("output_columns.tsv", "SOURCE.tsv"):
        repo = (repo_root / "schemas" / name).read_bytes()
        pkg = (repo_root / "packages/gma_core/src/gma_core/schemas" / name).read_bytes()
        assert repo == pkg, name


def test_schema_source_records_r5(repo_root: Path) -> None:
    rows = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    r5 = next(r for r in rows if r["kind"] == "output_map")
    assert r5["path"].endswith("v1_to_v2_output_map_r5.tsv")
    assert len(r5["commit"]) == 40 and len(r5["sha256"]) == 64


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_summary_columns(assay: str) -> None:
    cols = columns_for(SUMMARY_FILE, assay)
    assert cols[:4] == ["Sample", "Species", "Species_Reads", "Species_Fraction"]
    assert cols[4:18] == [*SPECIES_R66, "Species_erm41_state", *V21_SUMMARY, "Classified_rate"]  # r6.6-r6.14
    assert "WGS_QC" not in cols and "QC_Status" in cols
    depth_qc = {"WGS": ["WHO_depth_QC", "Genome_median_depth", "Genome_20X_rate"],
                "Hyb": ["Target_median_depth", "Target_20X_rate"],
                "Amp": ["Target_median_depth", "Target_20X_rate", "Amplicon_pass_rate"]}[assay]  # r6.4, r6.14
    at = cols.index("QC_Status") + 1
    assert cols[at:at + len(depth_qc)] == depth_qc
    assert cols[at + len(depth_qc)] == "Interpretation_mode"
    assert cols[cols.index("DR_Type") + 1] == "Note"
    assert cols[-42:] == [f"{d}_Mutation" for d in DRUGS] + [f"{d}_gDST" for d in DRUGS]
    has_panel_cols = assay in ("Hyb", "Amp")
    assert ("On_Target_Rate" in cols) == has_panel_cols
    assert ("SpikeIn_1_Depth" in cols) == has_panel_cols
    assert len(cols) == len(set(cols))


def test_other_tables() -> None:
    assert columns_for("drug_calls.tsv", "WGS") == [
        "Sample", "Drug", "gDST", "Evidence_level", "Resistance_level", "Mutation", "Note"]
    v = columns_for("variants.tsv", "Amp")
    assert v[:8] == ["Sample", "Position", "REF", "ALT", "Depth", "VAF", "Variant", "Other_names"]
    assert v[-2:] == ["CSQ_check", "Reported"]


@pytest.mark.resources
def test_drug_order_matches_gma_rdb(resources_dir: Path) -> None:
    rows = list(csv.DictReader((resources_dir / "gma_rdb_2.0.0-rc5/drugs.tsv").open(), delimiter="\t"))
    assert [r["code"] for r in sorted(rows, key=lambda r: int(r["order"]))] == DRUGS


def test_render_table_validation() -> None:
    cols = ["A", "B"]
    assert render_table(cols, [{"A": "1", "B": "2"}]) == "A\tB\n1\t2\n"
    with pytest.raises(SchemaError, match="missing"):
        render_table(cols, [{"A": "1"}])
    with pytest.raises(SchemaError, match="extra"):
        render_table(cols, [{"A": "1", "B": "2", "C": "3"}])
    with pytest.raises(SchemaError, match="tab or line break"):
        render_table(cols, [{"A": "1\t", "B": "2"}])
    with pytest.raises(SchemaError, match="empty value"):
        render_table(cols, [{"A": "", "B": "2"}])
    with pytest.raises(SchemaError, match="not text"):
        render_table(cols, [{"A": 1, "B": "2"}])


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_1_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.1 (DECISIONS §83): lineage columns after Sub_lineage; every column of
    variants.tsv and drug_calls.tsv of the map is in the schema, in map order."""
    cols = columns_for(SUMMARY_FILE, assay)
    i = cols.index("Sub_lineage")
    assert cols[i - 1:i + 6] == ["Main_lineage", "Sub_lineage", "Lineage_score", "Lineage_second",
                                 "Lineage_score_gap", "Lineage_main_score_gap", "Lineage_markers_used"]
    rows = [r for r in csv.reader((repo_root / "schemas/output_map_r6_1.tsv").open(), delimiter="\t")
            if r and not r[0].startswith("#")]
    head = rows[0]
    m = [dict(zip(head, r, strict=True)) for r in rows[1:]]
    for area, file in (("variants", "variants.tsv"), ("drug_calls", "drug_calls.tsv")):
        mapped = [r["v2_column"] for r in m if r["area"] == area and r["v2_column"]
                  and not r["v2_column"].startswith("(")]
        assert [c for c in columns_for(file, assay) if c in mapped] == mapped
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    assert any(r["kind"] == "output_map_r6_1" for r in src)


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_2_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.2 (§84(draft)): Lineage_main_score_gap after Lineage_score_gap; every summary,
    variants.tsv and drug_calls.tsv column of the map is in the schema, in map order."""
    rows = [r for r in csv.reader((repo_root / "schemas/output_map_r6_2.tsv").open(), delimiter="\t")
            if r and not r[0].startswith("#")]
    m = [dict(zip(rows[0], r, strict=True)) for r in rows[1:]]
    for area, file in (("summary", SUMMARY_FILE), ("variants", "variants.tsv"),
                       ("drug_calls", "drug_calls.tsv")):
        mapped = [r["v2_column"] for r in m if r["area"] == area and r["v2_column"]
                  and not r["v2_column"].startswith("(") and r["change"] != "removed"
                  and not r["v2_column"].startswith("<DRUG>") and "(" not in r["v2_column"]]
        cols = columns_for(file, assay)
        if area == "summary":  # summary order follows v1; every r6.2 lineage column is present
            assert {"Lineage_score", "Lineage_second", "Lineage_score_gap", "Lineage_main_score_gap",
                    "Lineage_markers_used"} <= set(cols)
        else:
            assert [c for c in cols if c in mapped] == mapped
    cols = columns_for(SUMMARY_FILE, assay)
    assert cols[cols.index("Lineage_score_gap") + 1] == "Lineage_main_score_gap"
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    assert any(r["kind"] == "output_map_r6_2" for r in src)


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_3_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.3 (§84): every summary, variants.tsv and drug_calls.tsv column of the map is in the
    schema (variants and drug_calls in map order); the low-depth table columns of the map are the F13
    drug-table columns (LoF supplement columns after b_genes_below)."""
    from gma_core.interpret.assessability import DRUG_TABLE_COLUMNS
    rows = [r for r in csv.reader((repo_root / "schemas/output_map_r6_3.tsv").open(), delimiter="\t")
            if r and not r[0].startswith("#")]
    m = [dict(zip(rows[0], r, strict=True)) for r in rows[1:]]
    for area, file in (("summary", SUMMARY_FILE), ("variants", "variants.tsv"),
                       ("drug_calls", "drug_calls.tsv")):
        mapped = [r["v2_column"] for r in m if r["area"] == area and r["v2_column"]
                  and not r["v2_column"].startswith("(") and r["change"] != "removed"
                  and not r["v2_column"].startswith("<DRUG>") and "(" not in r["v2_column"]]
        cols = columns_for(file, assay)
        if area == "summary":  # assay-specific QC columns; every lineage column is present
            lineage = {c for c in mapped if c.startswith(("Main_lineage", "Sub_lineage", "Lineage_"))}
            assert lineage <= set(cols)
        else:
            assert [c for c in cols if c in mapped] == mapped
    low = next(r for r in m if r["area"] == "low_depth")
    assert [c.strip() for c in low["v2_column"].split(",")] == DRUG_TABLE_COLUMNS
    i = DRUG_TABLE_COLUMNS.index("b_genes_below")
    assert DRUG_TABLE_COLUMNS[i + 1:i + 3] == ["lof_genes_below", "lof_genes_over"]
    changes = {r["r6_3_change"] for r in m} - {""}
    assert {"R6.3-1", "R6.3-2", "R6.3-3", "R6.3-4", "R6.3-5"} <= {c for x in changes for c in x.split(",")}
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    assert any(r["kind"] == "output_map_r6_3" for r in src)


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_4_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.4 (§85): the schema has exactly the sample depth QC columns of the assay after
    QC_Status (WGS WHO criteria; Hyb and Amp target metrics), every summary column of the map with an
    r6.4 change is in some assay schema, variants.tsv and drug_calls.tsv keep the map order, and the
    six r6.4 changes are recorded."""
    rows = [r for r in csv.reader((repo_root / "schemas/output_map_r6_4.tsv").open(), delimiter="\t")
            if r and not r[0].startswith("#")]
    m = [dict(zip(rows[0], r, strict=True)) for r in rows[1:]]
    new = [r["v2_column"] for r in m if r["area"] == "summary" and r["change"] == "new"
           and r["r6_4_change"] in ("R6.4-2", "R6.4-3") and "(" not in r["v2_column"]]
    assert new == ["WHO_depth_QC", "Genome_median_depth", "Genome_20X_rate", "Target_median_depth",
                   "Target_20X_rate"]
    cols = columns_for(SUMMARY_FILE, assay)
    own = new[:3] if assay == "WGS" else new[3:]
    at = cols.index("QC_Status") + 1
    assert cols[at:at + len(own)] == own and not (set(new) - set(own)) & set(cols)
    for area, file in (("variants", "variants.tsv"), ("drug_calls", "drug_calls.tsv")):
        mapped = [r["v2_column"] for r in m if r["area"] == area and r["v2_column"]
                  and not r["v2_column"].startswith("(") and r["change"] != "removed"
                  and "(" not in r["v2_column"]]
        assert [c for c in columns_for(file, assay) if c in mapped] == mapped
    changes = {c for r in m for c in r["r6_4_change"].split(",") if c}
    assert changes == {"R6.4-1", "R6.4-2", "R6.4-3", "R6.4-4", "R6.4-5", "R6.4-6"}
    nc = next(r for r in m if r["v2_column"] == "NC_Change")["v2_rule"]
    assert "c.<start>_<end>del<ref>ins<alt>" in nc and "delins<seq> on the coding strand" not in nc
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    assert any(r["kind"] == "output_map_r6_4" for r in src)


def _map_rows(repo_root: Path, name: str) -> list[dict[str, str]]:
    rows = [r for r in csv.reader((repo_root / "schemas" / name).open(encoding="utf-8"), delimiter="\t")
            if r and not r[0].startswith("#")]
    return [dict(zip(rows[0], r, strict=True)) for r in rows[1:]]


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_5_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.5 (§88(draft)): the same rows as r6.4 (no column added, removed or moved), one
    change R6.5-1 (WHO note wording); the column schema of every table of the assay is the r6.4 one
    (summary: the depth QC columns after QC_Status; variants / drug_calls in map order); the engine
    note template is the map wording and holds no '; ' (the sample Note separator)."""
    from gma_core.interpret.sample_qc import WHO_NOTE
    r4, r5 = _map_rows(repo_root, "output_map_r6_4.tsv"), _map_rows(repo_root, "output_map_r6_5.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in r5] == [tuple(r[k] for k in key) for r in r4]
    changed = [r for r in r5 if r["r6_5_change"]]
    assert [(r["v2_column"], r["r6_5_change"]) for r in changed] == [("Note (WHO depth QC)", "R6.5-1")]
    rule = changed[0]["v2_rule"]
    wording = WHO_NOTE.format(median="<x>", rate="<y>")
    assert f"'{wording}'" in rule and "; " not in wording and "<x>x; " not in rule
    for a, b in zip(r4, r5, strict=True):
        if not b["r6_5_change"]:
            assert a == {k: v for k, v in b.items() if k != "r6_5_change"}
    cols = columns_for(SUMMARY_FILE, assay)
    own = {"WGS": ["WHO_depth_QC", "Genome_median_depth", "Genome_20X_rate"],
           "Hyb": ["Target_median_depth", "Target_20X_rate"],
           "Amp": ["Target_median_depth", "Target_20X_rate", "Amplicon_pass_rate"]}[assay]  # + r6.14 (E2)
    at = cols.index("QC_Status") + 1
    assert cols[at:at + len(own)] + [cols[at + len(own)]] == own + ["Interpretation_mode"]
    for area, file in (("variants", "variants.tsv"), ("drug_calls", "drug_calls.tsv")):
        mapped = [r["v2_column"] for r in r5 if r["area"] == area and r["v2_column"]
                  and not r["v2_column"].startswith("(") and r["change"] != "removed"
                  and "(" not in r["v2_column"]]
        assert [c for c in columns_for(file, assay) if c in mapped] == mapped
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    r65 = next(r for r in src if r["kind"] == "output_map_r6_5")
    import hashlib
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_5.tsv").read_bytes()).hexdigest()
    assert r65["sha256"] == sha


SPECIES_R66 = ["Species_call", "Species_category", "Species_group", "Species_evidence", "Species_ANI",
               "Species_second", "Species_note"]


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_6_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.6 (§87-§89): r6.5 rows plus seven summary rows after Species_Fraction (R6.6-1), the v1
    Species correspondence on the Species row (R6.6-2) and three per-sample species file rows (R6.6-3); the
    summary schema of every assay has the seven columns after Species_Fraction; other tables unchanged."""
    r5, r6 = _map_rows(repo_root, "output_map_r6_5.tsv"), _map_rows(repo_root, "output_map_r6_6.tsv")
    old = [r for r in r6 if r["r6_6_change"] not in ("R6.6-1", "R6.6-3")]
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in old] == [tuple(r[k] for k in key) for r in r5]
    assert [r["v2_column"] for r in r6 if r["r6_6_change"] == "R6.6-1"] == SPECIES_R66
    assert [r["v2_column"] for r in r6 if r["r6_6_change"] == "R6.6-2"] == ["Species"]
    assert len([r for r in r6 if r["r6_6_change"] == "R6.6-3"]) == 3
    at = [r["v2_column"] for r in r6].index("Species_Fraction")
    assert [r["v2_column"] for r in r6][at + 1:at + 8] == SPECIES_R66
    cols = columns_for(SUMMARY_FILE, assay)
    i = cols.index("Species_Fraction")
    assert cols[i + 1:i + 8] == SPECIES_R66
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    r66 = next(r for r in src if r["kind"] == "output_map_r6_6")
    import hashlib
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_6.tsv").read_bytes()).hexdigest()
    assert r66["sha256"] == sha


SPECIES_R67 = [*SPECIES_R66, "Species_erm41_state"]
V21_SUMMARY = ["Species_level", "Species_level_score", "Species_candidates", "Species_confidence",
               "Mixed_infection_status"]  # r6.14 (v2.1, output column spec v2.5 #13-#17)


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_r6_7_columns(assay: str, repo_root: Path) -> None:
    """Output map r6.7 (§91): r6.6 rows plus Species_erm41_state after Species_note (R6.7-1), new rules of
    five species columns (R6.7-2) and of two per-sample species files (R6.7-3); the summary schema of every
    assay has the eight species columns after Species_Fraction."""
    r6, r7 = _map_rows(repo_root, "output_map_r6_6.tsv"), _map_rows(repo_root, "output_map_r6_7.tsv")
    old = [r for r in r7 if r["r6_7_change"] != "R6.7-1"]
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in old] == [tuple(r[k] for k in key) for r in r6]
    assert [r["v2_column"] for r in r7 if r["r6_7_change"] == "R6.7-1"] == ["Species_erm41_state"]
    assert [r["v2_column"] for r in r7 if r["r6_7_change"] == "R6.7-2"] == [
        "Species_call", "Species_evidence", "Species_ANI", "Species_second", "Species_note"]
    assert len([r for r in r7 if r["r6_7_change"] == "R6.7-3"]) == 2
    at = [r["v2_column"] for r in r7].index("Species_Fraction")
    assert [r["v2_column"] for r in r7][at + 1:at + 9] == SPECIES_R67
    cols = columns_for(SUMMARY_FILE, assay)
    i = cols.index("Species_Fraction")
    assert cols[i + 1:i + 9] == SPECIES_R67 and cols[i + 9:i + 14] == V21_SUMMARY  # r6.14 after them
    from gma_core.interpret.species_stages import SPECIES_FIELDS
    from gma_core.interpret.stages import SPECIES_COLUMNS
    assert SPECIES_FIELDS == SPECIES_COLUMNS[:8] == SPECIES_R67  # v2.1 adds four more (r6.14)
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    r67 = next(r for r in src if r["kind"] == "output_map_r6_7")
    import hashlib
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_7.tsv").read_bytes()).hexdigest()
    assert r67["sha256"] == sha


def test_r6_8_rows(repo_root: Path) -> None:
    """Output map r6.8 (PI decision 2026-11-23): r6.7 rows plus the two limitation output files (R6.8-2), the
    display rule on six species columns (R6.8-1) and the Hyb Spoligotype rule (R6.8-3); schemas unchanged."""
    r7, r8 = _map_rows(repo_root, "output_map_r6_7.tsv"), _map_rows(repo_root, "output_map_r6_8.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in r8 if r["r6_8_change"] != "R6.8-2"] == [
        tuple(r[k] for k in key) for r in r7]
    assert [r["v2_file"] for r in r8 if r["r6_8_change"] == "R6.8-2"] == [
        "11_Species/<s>.limitations.tsv", "<batch>.limitations.tsv"]
    assert len([r for r in r8 if r["r6_8_change"] == "R6.8-1"]) == 6
    spo = next(r for r in r8 if r["r6_8_change"] == "R6.8-3")
    assert spo["v2_column"] == "Spoligotype" and "reference only" in spo["v2_rule"]
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    import hashlib
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_8.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_8")["sha256"] == sha


def test_r6_9_rows(repo_root: Path) -> None:
    """Output map r6.9 (§92 output rules 1-7, D11): r6.8 rows plus the mixed-lineage Note row, the provenance
    file and its columns (= the engine's PROVENANCE_COLUMNS) and the low_depth.rule default; list_separator
    equals outputs.LIST_COLUMNS; no '(reference only)' left; schemas unchanged."""
    from gma_core.interpret.provenance_table import (
        PROVENANCE_COLUMNS,
        PROVENANCE_COLUMNS_V21,
        PROVENANCE_COLUMNS_V22,
    )
    from gma_core.outputs import LIST_COLUMNS
    r8, r9 = _map_rows(repo_root, "output_map_r6_8.tsv"), _map_rows(repo_root, "output_map_r6_9.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    old = [r for r in r9 if r["area"] not in ("provenance",) and r["v2_column"] not in (
        "Note (mixed lineage)", "low_depth.rule")]
    assert [tuple(r[k] for k in key) for r in old] == [tuple(r[k] for k in key) for r in r8]
    prov = [r["v2_column"] for r in r9 if r["area"] == "provenance"]
    r610 = ("MTBC_fraction", "MTBC_gate_cutoff", "MTBC_gate_source")  # added in r6.10
    later = (*r610, *PROVENANCE_COLUMNS_V21, *PROVENANCE_COLUMNS_V22)
    assert prov == ["(file)", *(c for c in PROVENANCE_COLUMNS if c not in later)]
    seps = {(r["v2_file"].replace("<batch>.", ""), r["v2_column"]): r["list_separator"] for r in r9
            if r["list_separator"]}
    assert seps == LIST_COLUMNS
    assert not any("(reference only)" in r["v2_rule"] for r in r9)
    dr = next(r for r in r9 if r["v2_column"] == "DR_Type")
    assert "Not determined (incomplete)" in dr["v2_rule"] and "R6.9-1" in dr["r6_9_change"]
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    import hashlib
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_9.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_9")["sha256"] == sha


def test_r6_10_rows(repo_root: Path) -> None:
    """Output map r6.10 (§94 A): r6.9 rows plus the three MTBC gate columns of the provenance table, which
    equal the engine's PROVENANCE_COLUMNS."""
    import hashlib

    from gma_core.interpret.provenance_table import (
        PROVENANCE_COLUMNS,
        PROVENANCE_COLUMNS_V21,
        PROVENANCE_COLUMNS_V22,
    )
    r9, r10 = _map_rows(repo_root, "output_map_r6_9.tsv"), _map_rows(repo_root, "output_map_r6_10.tsv")
    key = ("area", "v2_file", "v2_column", "change", "v2_rule")
    assert [tuple(r[k] for k in key) for r in r10 if r["r6_10_change"] != "R6.10-1"] == [
        tuple(r[k] for k in key) for r in r9]
    assert [r["v2_column"] for r in r10 if r["area"] == "provenance"] == [
        "(file)", *(c for c in PROVENANCE_COLUMNS if c not in (*PROVENANCE_COLUMNS_V21,
                                                               *PROVENANCE_COLUMNS_V22))
    ]  # v2.1 columns: r6.14; v2.2: r6.15
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_10.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_10")["sha256"] == sha


def test_r6_11_rows(repo_root: Path) -> None:
    """Output map r6.11 (§93-1): r6.10 rows with the Species_note and limitations rules extended, nothing
    else changed."""
    import hashlib

    r10, r11 = _map_rows(repo_root, "output_map_r6_10.tsv"), _map_rows(repo_root, "output_map_r6_11.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in r11] == [tuple(r[k] for k in key) for r in r10]
    changed = {r["v2_column"] if r["v2_column"] != "(file)" else r["v2_file"]: r["r6_11_change"]
               for r in r11 if r["r6_11_change"]}
    assert changed == {"Species_note": "R6.11-1", "11_Species/<s>.limitations.tsv": "R6.11-2",
                       "<batch>.limitations.tsv": "R6.11-2"}
    note = next(r for r in r11 if r["v2_column"] == "Species_note")["v2_rule"]
    assert "Species call from locus evidence only" in note
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_11.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_11")["sha256"] == sha


def test_r6_12_rows(repo_root: Path) -> None:
    """Output map r6.12: only the Non_default_parameters rule of the provenance table changes."""
    import hashlib

    r11, r12 = _map_rows(repo_root, "output_map_r6_11.tsv"), _map_rows(repo_root, "output_map_r6_12.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in r12] == [tuple(r[k] for k in key) for r in r11]
    assert [r["v2_column"] for r in r12 if r["r6_12_change"]] == ["Non_default_parameters"]
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_12.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_12")["sha256"] == sha


def test_r6_13_rows(repo_root: Path) -> None:
    """Output map r6.13 (§96 C): no NA_DEV left, the 7 unimplemented QC columns and the species columns N/A,
    Spoligotype implemented, the build_status row."""
    import hashlib

    from gma_core.interpret.read_stats import READ_STATS_COLUMNS
    from gma_core.interpret.stages import unimplemented_columns
    r12, r13 = _map_rows(repo_root, "output_map_r6_12.tsv"), _map_rows(repo_root, "output_map_r6_13.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    assert [tuple(r[k] for k in key) for r in r13[:-1]] == [tuple(r[k] for k in key) for r in r12]
    assert r13[-1]["v2_column"] == "build_status" and r13[-1]["r6_13_change"] == "R6.13-4"
    assert not any("NA_DEV" in v for r in r13 for v in r.values())
    qc7 = {r["v2_column"] for r in r13 if "v2.0 (2.0.0-rc1) does not implement" in r["v2_rule"]}
    assert qc7 == set(READ_STATS_COLUMNS)  # implemented in v2.2 (item 24): nothing unimplemented is left
    assert unimplemented_columns("WGS") == unimplemented_columns("Hyb") == unimplemented_columns("Amp") == []
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_13.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_13")["sha256"] == sha


def test_r6_14_rows(repo_root: Path) -> None:
    """Output map r6.14 (v2.1; GPDB 045; output column spec v2.5): r6.13 rows plus the five summary columns
    after Species_erm41_state (R6.14-1), the provenance rule settings and evidence engine check (R6.14-2, =
    PROVENANCE_COLUMNS_V21 with the H1 option 2 settings R6.14-5 and the H1 tier settings
    R6.14-6, PI 11-30) and the Overlap_level value (R6.14-3)."""
    import hashlib

    from gma_core.interpret.provenance_table import (
        PROVENANCE_COLUMNS,
        PROVENANCE_COLUMNS_V21,
        PROVENANCE_COLUMNS_V22,
    )
    r13, r14 = _map_rows(repo_root, "output_map_r6_13.tsv"), _map_rows(repo_root, "output_map_r6_14.tsv")
    key = ("area", "v2_file", "v2_column", "change", "v2_rule")
    assert [tuple(r[k] for k in key) for r in r14 if r["r6_14_change"] not in ("R6.14-1", "R6.14-2",
                                                                               "R6.14-4", "R6.14-5",
                                                                               "R6.14-6")] == [
        tuple(r[k] for k in key) for r in r13]
    assert [r["v2_column"] for r in r14 if r["r6_14_change"] == "R6.14-4"] == ["Amplicon_pass_rate"]  # E2
    assert [r["v2_column"] for r in r14 if r["r6_14_change"] == "R6.14-1"] == V21_SUMMARY
    v21 = [r["v2_column"] for r in r14 if r["r6_14_change"] in ("R6.14-2", "R6.14-5", "R6.14-6")]
    assert v21 == PROVENANCE_COLUMNS_V21
    assert [r["v2_column"] for r in r14 if r["area"] == "provenance" and r["v2_file"].endswith(
        "provenance.tsv")][1:] == [c for c in PROVENANCE_COLUMNS if c not in PROVENANCE_COLUMNS_V22]  # r6.15
    assert [r["v2_column"] for r in r14 if r["r6_14_change"] == "R6.14-3"] == ["Overlap_level"]
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_14.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_14")["sha256"] == sha


def test_r6_15_rows(repo_root: Path) -> None:
    """Output map r6.15 (v2.2 registration draft 5, PI 12-03): r6.14 rows with the rule texts of the v2.2
    items appended (R6.15-3 to -6, -10), the provenance settings and per-sample columns after
    Evidence_engine_check (R6.15-1, -2, -15 = PROVENANCE_COLUMNS_V22) and the new files (R6.15-7 to -9, -11,
    -12); built by scripts/build_output_map_r6_15.py; SOURCE.tsv records it."""
    import hashlib

    from gma_core.interpret.provenance_table import PROVENANCE_COLUMNS, PROVENANCE_COLUMNS_V22
    r14, r15 = _map_rows(repo_root, "output_map_r6_14.tsv"), _map_rows(repo_root, "output_map_r6_15.tsv")
    key = ("area", "v2_file", "v2_column", "change")
    added = {f"R6.15-{i}" for i in (1, 2, 7, 8, 9, 11, 12, 14, 15)}  # new rows; the others append to r6.14
    kept = [r for r in r15 if r["r6_15_change"] not in added]
    assert [tuple(r[k] for k in key) for r in kept] == [tuple(r[k] for k in key) for r in r14]
    for old, new in zip(r14, kept, strict=True):  # appended only
        assert new["v2_rule"].startswith(old["v2_rule"])
        assert (new["v2_rule"] == old["v2_rule"]) == (not new["r6_15_change"])
    v22 = [r["v2_column"] for r in r15 if r["r6_15_change"] in ("R6.15-1", "R6.15-2", "R6.15-15")]
    assert v22 == PROVENANCE_COLUMNS_V22
    assert [r["v2_column"] for r in r15 if r["area"] == "provenance" and r["v2_file"].endswith(
        "provenance.tsv")][1:] == PROVENANCE_COLUMNS
    files = {r["v2_file"] for r in r15 if r["v2_column"] == "(file)" and r["r6_15_change"]}
    assert files == {"13_Report/<s>.report.html", "13_Report/<s>.report.pdf",
                     "11_Species/<s>.species_levels.tsv", "12_Evidence/<s>.breakpoint_reads.tsv",
                     "8_Kraken2/<s>.ntm_fraction.tsv",
                     "2_Filtered_Fastq/<s>.filtered_fastq_source.tsv", "12_Coinfection/<s>.run_qc.tsv",
                     "12_Coinfection/run_qc_runs.tsv", "5_QC/<s>.read_stats.tsv"}  # 14: item 24
    path = repo_root / "schemas/output_map_r6_15_changes.tsv"
    changes = [r for r in csv.reader(path.open(), delimiter="\t") if r and not r[0].startswith("#")]
    assert [r[0] for r in changes[1:]] == [f"R6.15-{i}" for i in range(1, 16)]  # 15: GPDB 049-1
    from gma_core.interpret.read_stats import READ_STATS_COLUMNS  # R6.15-13: item 24 (PI 12-03 night)
    assert [r["v2_column"] for r in r15 if r["r6_15_change"] == "R6.15-13"] == READ_STATS_COLUMNS
    src = list(csv.DictReader((repo_root / "schemas/SOURCE.tsv").open(), delimiter="\t"))
    sha = hashlib.sha256((repo_root / "schemas/output_map_r6_15.tsv").read_bytes()).hexdigest()
    assert next(r for r in src if r["kind"] == "output_map_r6_15")["sha256"] == sha
